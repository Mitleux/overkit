// Copyright (c) 2020 Matthew J. Smith and Overkit contributors
// License: MIT (http://opensource.org/licenses/MIT)

#include <overkit.hpp>

#include "examples/Common.hpp"

#include <ovk/core/FieldOps.hpp>

#ifdef OVK_HAVE_CGNS
#include <cgnslib.h>
#endif

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <memory>
#include <utility>
#include <vector>

using examples::DecomposeDomain;
using examples::CreateCartesianDecompDims;
using examples::CartesianDecomp;
using examples::PI;
using examples::command_args;
using examples::command_args_parser;

namespace {
void GetCommandLineArguments(int argc, char **argv, bool &Help, int &N, double &RotateAngle);
void BoxInBox(int N, double RotateAngle);
}

int main(int argc, char **argv) {

  MPI_Init(&argc, &argv);

  int WorldRank;
  MPI_Comm_rank(MPI_COMM_WORLD, &WorldRank);

  try {
    bool Help;
    int N;
    double RotateAngle;
    GetCommandLineArguments(argc, argv, Help, N, RotateAngle);
    if (!Help) {
      BoxInBox(N, RotateAngle);
    }
  } catch (const std::exception &Exception) {
    MPI_Barrier(MPI_COMM_WORLD);
    if (WorldRank == 0) {
      std::fprintf(stderr, "Encountered error:\n%s\n", Exception.what()); std::fflush(stderr);
    }
  } catch (...) {
    MPI_Barrier(MPI_COMM_WORLD);
    if (WorldRank == 0) {
      std::fprintf(stderr, "Unknown error occurred.\n"); std::fflush(stderr);
    }
  }

  MPI_Finalize();

  return 0;

}

namespace {

void GetCommandLineArguments(int argc, char **argv, bool &Help, int &N, double &RotateAngle) {

  int WorldRank;
  MPI_Comm_rank(MPI_COMM_WORLD, &WorldRank);

  command_args_parser CommandArgsParser(WorldRank == 0);
  CommandArgsParser.SetHelpUsage("BoxInBox [<options> ...]");
  CommandArgsParser.SetHelpDescription("Generates an overset mesh consisting of a uniform grid "
    "with another uniform grid inside it.");
  CommandArgsParser.AddOption<int>("size", 'N', "Characteristic size of grids [ Default: 81 ]");
  CommandArgsParser.AddOption<double>("rotate", 'r', "Angle in degrees by which to rotate"
    " foreground box [ Default: 5. ]");

  command_args CommandArgs = CommandArgsParser.Parse({{argc}, argv});

  Help = CommandArgs.GetOptionValue<bool>("help", false);
  N = CommandArgs.GetOptionValue<int>("size", 81);

  double RotateAngleDegrees = CommandArgs.GetOptionValue<double>("rotate", 5.);
  RotateAngle = (RotateAngleDegrees*PI)/180.;

}

struct grid_data {
  MPI_Comm Comm = MPI_COMM_NULL;
  std::array<int,3> Size = {{0,0,1}}; // 网格尺寸，默认为一个1×1的二维网格，第三维为1表示不分解
  std::array<bool,3> Periodic = {{false,false,false}}; // 网格的周期性设置，默认为非周期性
  std::array<int,6> LocalRange = {{0,0,0,0,0,1}}; // 网格在当前进程上的本地范围，默认为一个空的范围，第三维为1表示不分解
  long long NumLocalPoints = 0; // 网格在当前进程上的本地点数，默认为0
  std::array<int,6> ExtendedRange = {{0,0,0,0,0,1}}; // 网格在当前进程上的扩展范围，默认为本地范围，第三维为1表示不分解
  long long NumExtendedPoints = 0; // 网格在当前进程上的扩展点数，默认为0
  ~grid_data() noexcept {
    if (Comm != MPI_COMM_NULL) {
      MPI_Comm_free(&Comm);
    }
  }
};

#ifdef OVK_HAVE_CGNS

void FailCgns(const char *Where) {
  const char *Error = cg_get_error();
  std::fprintf(stderr, "%s", Where);
  if (Error && Error[0] != '\0') {
    std::fprintf(stderr, ": %s", Error);
  }
  std::fprintf(stderr, "\n");
  std::fflush(stderr);
  cg_error_print();
  std::exit(1);
}

void CheckCgns(int ErrorCode, const char *Where) {
  if (ErrorCode != CG_OK) {
    FailCgns(Where);
  }
}

void WriteCGNSGrid(int File, int Base, const char *ZoneName, const std::array<int,3> &GridSize,
  const ovk::array<ovk::distributed_field<double>> &Coords, const ovk::field<int> &OutputState) {

  int Zone = 0;
  int Coord = 0;
  int Sol = 0;
  int Field = 0;

  const ovk::range &LocalRange = Coords(0).LocalRange();

  const cgsize_t ZoneSize[3][3] = {
    {cgsize_t(GridSize[0]), cgsize_t(GridSize[1]), cgsize_t(GridSize[2])},
    {cgsize_t(GridSize[0] - 1), cgsize_t(GridSize[1] - 1), cgsize_t(GridSize[2] - 1)},
    {cgsize_t(GridSize[0]), cgsize_t(GridSize[1]), cgsize_t(GridSize[2])}
  };

  CheckCgns(cg_zone_write(File, Base, ZoneName, reinterpret_cast<const cgsize_t *>(ZoneSize),
    CGNS_ENUMV(Structured), &Zone), "cg_zone_write");

  const cgsize_t RMin[3] = {
    cgsize_t(LocalRange.Begin(0) + 1),
    cgsize_t(LocalRange.Begin(1) + 1),
    cgsize_t(LocalRange.Begin(2) + 1)
  };
  const cgsize_t RMax[3] = {
    cgsize_t(LocalRange.End(0)),
    cgsize_t(LocalRange.End(1)),
    cgsize_t(LocalRange.End(2))
  };

  long long NumLocalPoints =
    (long long)(LocalRange.End(0) - LocalRange.Begin(0)) *
    (long long)(LocalRange.End(1) - LocalRange.Begin(1)) *
    (long long)(LocalRange.End(2) - LocalRange.Begin(2));

  std::vector<double> X((size_t)NumLocalPoints);
  std::vector<double> Y((size_t)NumLocalPoints);
  std::vector<double> Z((size_t)NumLocalPoints);
  std::vector<int> State((size_t)NumLocalPoints);

  long long iPoint = 0;
  for (int k = LocalRange.Begin(2); k < LocalRange.End(2); ++k) {
    for (int j = LocalRange.Begin(1); j < LocalRange.End(1); ++j) {
      for (int i = LocalRange.Begin(0); i < LocalRange.End(0); ++i, ++iPoint) {
        X[(size_t)iPoint] = Coords(0)(i,j,k);
        Y[(size_t)iPoint] = Coords(1)(i,j,k);
        Z[(size_t)iPoint] = 0.;
        ovk::tuple<int> Point = {i,j,k};
        State[(size_t)iPoint] = OutputState(Point);
      }
    }
  }

  CheckCgns(cg_coord_partial_write(File, Base, Zone, CGNS_ENUMV(RealDouble), "CoordinateX",
    RMin, RMax, X.data(), &Coord), "cg_coord_partial_write(X)");
  CheckCgns(cg_coord_partial_write(File, Base, Zone, CGNS_ENUMV(RealDouble), "CoordinateY",
    RMin, RMax, Y.data(), &Coord), "cg_coord_partial_write(Y)");
  CheckCgns(cg_coord_partial_write(File, Base, Zone, CGNS_ENUMV(RealDouble), "CoordinateZ",
    RMin, RMax, Z.data(), &Coord), "cg_coord_partial_write(Z)");

  CheckCgns(cg_sol_write(File, Base, Zone, "OverkitState", CGNS_ENUMV(Vertex), &Sol),
    "cg_sol_write");
  CheckCgns(cg_field_partial_write(File, Base, Zone, Sol, CGNS_ENUMV(Integer), "State",
    RMin, RMax, State.data(), &Field), "cg_field_partial_write(State)");

}

#endif

void BoxInBox(int N, double RotateAngle) {

  int NumWorldProcs, WorldRank;// 获得MPI_COMM_WORLD的进程数和当前进程的Rank(排名？)
  MPI_Comm_size(MPI_COMM_WORLD, &NumWorldProcs);
  MPI_Comm_rank(MPI_COMM_WORLD, &WorldRank);

  auto Context = std::make_shared<ovk::context>(ovk::CreateContext(ovk::context::params()
    .SetComm(MPI_COMM_WORLD)
    .SetStatusLoggingThreshold(4)
  )); // 创建一个共享指针指向一个ovk::context对象，使用CreateContext函数创建上下文，并传入一些参数，包括通信器和状态日志记录的阈值，这里设置为4表示记录所有状态日志

  ovk::domain Domain = ovk::CreateDomain(Context, ovk::domain::params()
    .SetDimension(2)
    .SetComm(MPI_COMM_WORLD)
  ); // 创建一个ovk::domain对象，表示一个域，使用CreateDomain函数创建域，并传入上下文和一些参数，包括维度和通信器，这里设置维度为2表示二维域，通信器为MPI_COMM_WORLD表示所有进程参与域的创建

  std::array<int,3> BackgroundSize = {{N,N,1}}; // 定义背景网格和前景网格的尺寸，这里都是一个N×N的二维网格，第三维为1表示不分解
  std::array<int,3> ForegroundSize = {{N,N,1}};

  long long NumBackgroundPoints = BackgroundSize[0]*BackgroundSize[1]; // 计算背景网格和前景网格的总点数，等于尺寸的第0维和第1维的乘积，因为第三维为1所以不影响点数
  long long NumForegroundPoints = ForegroundSize[0]*ForegroundSize[1]; 

  std::array<long long,2> NumPointsPerGrid = {{
    NumBackgroundPoints,
    NumForegroundPoints
  }}; // 将背景网格和前景网格的点数保存到一个数组中，方便后续使用

  std::array<int,4> GridProcRanges; // 定义一个数组来保存每个网格在所有进程上的点数区间，长度为4表示两个网格分别有开始和结束的索引

  DecomposeDomain(NumPointsPerGrid, NumWorldProcs, GridProcRanges); // 将两个网格的点分配到所有进程上，得到每个网格在每个进程上的点数区间

  bool BackgroundIsLocal = WorldRank >= GridProcRanges[0] && WorldRank < GridProcRanges[1]; // 判断当前进程是否拥有背景网格的点，如果当前进程的Rank在背景网格的点数区间内则为true，否则为false
  bool ForegroundIsLocal = WorldRank >= GridProcRanges[2] && WorldRank < GridProcRanges[3]; // 判断当前进程是否拥有前景网格的点，如果当前进程的Rank在前景网格的点数区间内则为true，否则为false

  MPI_Comm BackgroundComm, ForegroundComm;

  MPI_Comm_split(MPI_COMM_WORLD, BackgroundIsLocal ? 0 : MPI_UNDEFINED, WorldRank, &BackgroundComm); // 将所有拥有背景网格点的进程分成一个通信器，其他进程不参与通信
  MPI_Comm_split(MPI_COMM_WORLD, ForegroundIsLocal ? 0 : MPI_UNDEFINED, WorldRank, &ForegroundComm); // 将所有拥有前景网格点的进程分成一个通信器，其他进程不参与通信

  grid_data BackgroundData, ForegroundData; // 定义两个grid_data结构体来保存背景网格和前景网格的相关信息，包括通信器、网格尺寸、周期性设置、本地范围、扩展范围等

  if (BackgroundIsLocal) {
    grid_data &Data = BackgroundData;
    int NumGridProcs; // 获得背景网格通信器的进程数
    MPI_Comm_size(BackgroundComm, &NumGridProcs);
    std::array<int,3> CartDims = CreateCartesianDecompDims(NumGridProcs, 2, {{0,0,1}}); // 根据背景网格通信器的进程数和网格维度创建一个二维笛卡尔分解的维度数组，第三维为1表示不分解
    std::array<int,3> CartPeriods = {{0,0,0}}; // 定义一个二维笛卡尔分解的周期性设置数组，全部为0表示非周期性
    MPI_Cart_create(BackgroundComm, 2, CartDims.data(), CartPeriods.data(), 1, &Data.Comm); // 在背景网格通信器上创建一个二维笛卡尔通信器，使用前面定义的维度和周期性设置，允许重排序进程，并将新的通信器保存到Data.Comm中
    MPI_Comm_free(&BackgroundComm); // 释放原来的背景网格通信器，因为我们已经有了新的笛卡尔通信器可以使用了
    Data.Size = BackgroundSize;
    Data.Periodic = {{false,false,false}}; // 设置背景网格的尺寸和周期性设置，这里是一个N×N的二维网格，非周期性
    Data.LocalRange = CartesianDecomp(2, Data.Size, Data.Comm); // 根据背景网格的尺寸和笛卡尔通信器，计算出每个进程上背景网格的本地范围，即每个进程负责的点的索引区间
    Data.NumLocalPoints =
      (long long)(Data.LocalRange[3] - Data.LocalRange[0]) *
      (long long)(Data.LocalRange[4] - Data.LocalRange[1]) *
      (long long)(Data.LocalRange[5] - Data.LocalRange[2]); // 计算出每个进程上背景网格的本地点数，即本地范围在每个维度上的长度的乘积，因为第三维为1所以不影响点数
    // Pretend we have a halo
    Data.ExtendedRange = Data.LocalRange; // 将背景网格的扩展范围初始化为本地范围，后续会根据是否有邻居进程来调整扩展范围的大小
    for (int iDim = 0; iDim < 2; ++iDim) {
      if (Data.LocalRange[iDim] > 0) --Data.ExtendedRange[iDim];
      if (Data.LocalRange[3+iDim] < Data.Size[iDim]) ++Data.ExtendedRange[3+iDim];
    } // 调整背景网格的扩展范围，如果当前进程在某个维度上有左邻居进程，则将扩展范围的开始索引减1，如果当前进程在某个维度上有右邻居进程，则将扩展范围的结束索引加1，这样就为每个进程的网格增加了一个halo层
    Data.NumExtendedPoints =
      (long long)(Data.ExtendedRange[3] - Data.ExtendedRange[0]) *
      (long long)(Data.ExtendedRange[4] - Data.ExtendedRange[1]) *
      (long long)(Data.ExtendedRange[5] - Data.ExtendedRange[2]);
  } // 如果当前进程拥有背景网格的点，则根据背景网格的通信器、尺寸、周期性设置等信息，计算出背景网格在当前进程上的本地范围和扩展范围，并计算出本地点数和扩展点数

  if (ForegroundIsLocal) {
    grid_data &Data = ForegroundData;
    int NumGridProcs;
    MPI_Comm_size(ForegroundComm, &NumGridProcs);
    std::array<int,3> CartDims = CreateCartesianDecompDims(NumGridProcs, 2, {{0,0,1}});
    std::array<int,3> CartPeriods = {{0,0,0}};
    MPI_Cart_create(ForegroundComm, 2, CartDims.data(), CartPeriods.data(), 1, &Data.Comm);
    MPI_Comm_free(&ForegroundComm);
    Data.Size = ForegroundSize;
    Data.Periodic = {{false,false,false}};
    Data.LocalRange = CartesianDecomp(2, Data.Size, Data.Comm);
    Data.NumLocalPoints =
      (long long)(Data.LocalRange[3] - Data.LocalRange[0]) *
      (long long)(Data.LocalRange[4] - Data.LocalRange[1]) *
      (long long)(Data.LocalRange[5] - Data.LocalRange[2]);
    // Pretend we have a halo
    Data.ExtendedRange = Data.LocalRange;
    for (int iDim = 0; iDim < 2; ++iDim) {
      if (Data.LocalRange[iDim] > 0) --Data.ExtendedRange[iDim];
      if (Data.LocalRange[3+iDim] < Data.Size[iDim]) ++Data.ExtendedRange[3+iDim];
    }
    Data.NumExtendedPoints =
      (long long)(Data.ExtendedRange[3] - Data.ExtendedRange[0]) *
      (long long)(Data.ExtendedRange[4] - Data.ExtendedRange[1]) *
      (long long)(Data.ExtendedRange[5] - Data.ExtendedRange[2]);
  }

  constexpr int BACKGROUND_ID = 1; // 定义背景网格和前景网格的组件ID，这里约定背景网格的ID为1，前景网格的ID为2
  constexpr int FOREGROUND_ID = 2;

  std::array<int,2> GridIDs = {{
    BACKGROUND_ID,
    FOREGROUND_ID,
  }};

  std::array<ovk::optional<ovk::grid::params>,2> MaybeGridParams; // 定义一个包含两个ovk::optional<ovk::grid::params>元素的数组，用于保存背景网格和前景网格的参数，如果某个网格在当前进程上不可见，则对应的参数保持为std::nullopt，否则根据网格的数据设置相应的参数，包括名称、维度、通信器、全局范围和本地范围等

  if (BackgroundIsLocal) {
    const grid_data &Data = BackgroundData;
    MaybeGridParams[0] = ovk::grid::params()
      .SetName("Background")
      .SetDimension(2)
      .SetComm(Data.Comm)
      .SetGlobalRange({Data.Size})
      .SetLocalRange({&Data.LocalRange[0], &Data.LocalRange[3]});
  }

  if (ForegroundIsLocal) {
    const grid_data &Data = ForegroundData;
    MaybeGridParams[1] = ovk::grid::params()
      .SetName("Foreground")
      .SetDimension(2)
      .SetComm(Data.Comm)
      .SetGlobalRange({Data.Size})
      .SetLocalRange({&Data.LocalRange[0], &Data.LocalRange[3]});
  }

  Domain.CreateGrids(GridIDs, MaybeGridParams); // 在域上创建两个网格，使用前面定义的GridIDs和MaybeGridParams数组，如果某个网格在当前进程上不可见，则对应的参数为std::nullopt，CreateGrids会根据参数自动处理不可见网格的创建

  constexpr int GEOMETRY_ID = 1;
  constexpr int STATE_ID = 2;
  constexpr int OVERLAP_ID = 3;
  constexpr int CONNECTIVITY_ID = 4;

  Domain.CreateComponent<ovk::geometry_component>(GEOMETRY_ID);
  Domain.CreateComponent<ovk::state_component>(STATE_ID);
  Domain.CreateComponent<ovk::overlap_component>(OVERLAP_ID);
  Domain.CreateComponent<ovk::connectivity_component>(CONNECTIVITY_ID);

  {

    auto GeometryComponentHandle = Domain.EditComponent<ovk::geometry_component>(GEOMETRY_ID);  // 获取域上几何组件的编辑句柄，并通过解引用获得几何组件的引用，以便后续对几何组件进行操作
    ovk::geometry_component &GeometryComponent = *GeometryComponentHandle; // 获取域上状态组件的编辑句柄，并通过解引用获得状态组件的引用，以便后续对状态组件进行操作

    auto StateComponentHandle = Domain.EditComponent<ovk::state_component>(STATE_ID);
    ovk::state_component &StateComponent = *StateComponentHandle;

    std::array<ovk::optional<ovk::geometry::params>,2> MaybeGeometryParams; // 定义一个包含两个ovk::optional<ovk::geometry::params>元素的数组，用于保存背景网格和前景网格的几何参数，如果某个网格在当前进程上不可见，则对应的参数保持为std::nullopt，否则根据网格的数据设置相应的参数，包括类型（均匀或定向均匀）等，这里如果旋转角度不为0，则前景网格使用定向均匀类型，否则使用均匀类型
    if (BackgroundIsLocal) {
      MaybeGeometryParams[0] = ovk::geometry::params()
        .SetType(ovk::geometry_type::UNIFORM);
    }
    if (ForegroundIsLocal) {
      MaybeGeometryParams[1] = ovk::geometry::params()
        .SetType(RotateAngle != 0. ? ovk::geometry_type::ORIENTED_UNIFORM :
          ovk::geometry_type::UNIFORM);
    }

    GeometryComponent.CreateGeometries(GridIDs, MaybeGeometryParams);  // 在几何组件上创建两个几何体，使用前面定义的GridIDs和MaybeGeometryParams数组，如果某个网格在当前进程上不可见，则对应的参数为std::nullopt，CreateGeometries会根据参数自动处理不可见网格的创建

    StateComponent.CreateStates(GridIDs);

    if (BackgroundIsLocal) {
      const grid_data &Data = BackgroundData;
      const std::array<int,6> &LocalRange = Data.LocalRange; // 获取背景网格的本地范围，即每个进程上背景网格的点的索引区间
      auto GeometryHandle = GeometryComponent.EditGeometry(BACKGROUND_ID); // 获取背景网格对应的几何体的编辑句柄，并通过解引用获得几何体的引用，以便后续对几何体进行操作
      ovk::geometry &Geometry = *GeometryHandle;
      auto CoordsHandle = Geometry.EditCoords(); // 获取背景网格对应的几何体的坐标的编辑句柄，并通过解引用获得坐标的引用，以便后续对坐标进行操作
      ovk::array<ovk::distributed_field<double>> &Coords = *CoordsHandle; // 获取背景网格对应的几何体的坐标，这里是一个包含三个分量的数组，每个分量都是一个分布式场，表示每个点在该分量上的坐标值
      for (int j = LocalRange[1]; j < LocalRange[4]; ++j) { // 遍历背景网格的本地范围内的点的索引，按照j在外层，i在内层的顺序，这样可以保证内存访问的局部性，从而提高性能
        for (int i = LocalRange[0]; i < LocalRange[3]; ++i) { // 对于每个点，根据其在网格中的位置计算出对应的坐标值，这里假设背景网格是一个从-1到1的均匀网格，所以坐标值可以通过将点的索引i和j分别除以网格尺寸减1来得到一个0到1之间的值，然后再乘以2并减去1来得到一个-1到1之间的值，最后将这些值赋给对应分量的坐标场
          double U = double(i)/double(BackgroundSize[0]-1); // 计算点的索引i在网格尺寸上的相对位置，得到一个0到1之间的值
          double V = double(j)/double(BackgroundSize[1]-1); // 计算点的索引j在网格尺寸上的相对位置，得到一个0到1之间的值
          Coords(0)(i,j,0) = 2.*(U-0.5); // 将相对位置U转换为一个-1到1之间的坐标值，并赋给坐标场的第0分量
          Coords(1)(i,j,0) = 2.*(V-0.5); // 将相对位置V转换为一个-1到1之间的坐标值，并赋给坐标场的第1分量
        }
      }
    }

    if (ForegroundIsLocal) {
      std::array<std::array<double,2>,2> RotationMatrix = {{
        {{std::cos(RotateAngle), -std::sin(RotateAngle)}},
        {{std::sin(RotateAngle), std::cos(RotateAngle)}}
      }}; // 定义一个二维旋转矩阵，根据输入的旋转角度计算出对应的旋转矩阵元素，这里使用了标准的二维旋转矩阵公式，第一行是[cos(theta), -sin(theta)]，第二行是[sin(theta), cos(theta)]，其中theta是旋转角度
      const grid_data &Data = ForegroundData;
      const std::array<int,6> &LocalRange = Data.LocalRange;
      auto GeometryHandle = GeometryComponent.EditGeometry(FOREGROUND_ID);
      ovk::geometry &Geometry = *GeometryHandle;
      auto CoordsHandle = Geometry.EditCoords();
      ovk::array<ovk::distributed_field<double>> &Coords = *CoordsHandle;
      for (int j = LocalRange[1]; j < LocalRange[4]; ++j) {
        for (int i = LocalRange[0]; i < LocalRange[3]; ++i) {
          double U = double(i)/double(ForegroundSize[0]-1); // 计算点的索引i在前景网格尺寸上的相对位置，得到一个0到1之间的值
          double V = double(j)/double(ForegroundSize[1]-1);
          Coords(0)(i,j,0) = RotationMatrix[0][0]*(U-0.5)+RotationMatrix[0][1]*(V-0.5); // 将相对位置U和V通过旋转矩阵进行旋转变换，得到新的坐标值，并赋给坐标场的第0分量，这里先将U和V分别减去0.5来将它们转换为一个-0.5到0.5之间的值，然后再通过旋转矩阵进行线性变换，得到新的坐标值
          Coords(1)(i,j,0) = RotationMatrix[1][0]*(U-0.5)+RotationMatrix[1][1]*(V-0.5);
        }
      }
    }

  }

  ovk::assembler Assembler = ovk::CreateAssembler(Context);

  Assembler.Bind(Domain, ovk::assembler::bindings()
    .SetGeometryComponentID(GEOMETRY_ID)
    .SetStateComponentID(STATE_ID)
    .SetOverlapComponentID(OVERLAP_ID)
    .SetConnectivityComponentID(CONNECTIVITY_ID)
  );

  {
    auto OptionsHandle = Assembler.EditOptions();
    ovk::assembler::options &Options = *OptionsHandle;
    Options.SetOverlappable({ovk::ALL_GRIDS,ovk::ALL_GRIDS}, true);
    Options.SetInferBoundaries(ovk::ALL_GRIDS, true);
    Options.SetCutBoundaryHoles({ovk::ALL_GRIDS,ovk::ALL_GRIDS}, true);
    Options.SetOccludes({ovk::ALL_GRIDS,ovk::ALL_GRIDS}, ovk::occludes::COARSE);
    Options.SetEdgePadding({ovk::ALL_GRIDS,ovk::ALL_GRIDS}, 2);
    Options.SetEdgeSmoothing(ovk::ALL_GRIDS, 2);
    Options.SetConnectionType({ovk::ALL_GRIDS,ovk::ALL_GRIDS}, ovk::connection_type::LINEAR);
    Options.SetFringeSize(ovk::ALL_GRIDS, 2);
    Options.SetMinimizeOverlap({ovk::ALL_GRIDS,ovk::ALL_GRIDS}, true);
  }

  Assembler.Assemble();

  auto CreateOutputState = [&Domain, STATE_ID, CONNECTIVITY_ID](int GridID) -> ovk::field<int> {
    auto &StateComponent = Domain.Component<ovk::state_component>(STATE_ID);
    auto &ConnectivityComponent = Domain.Component<ovk::connectivity_component>(CONNECTIVITY_ID);
    const ovk::grid &Grid = Domain.Grid(GridID);
    const ovk::state &State = StateComponent.State(GridID);
    const ovk::distributed_field<ovk::state_flags> &Flags = State.Flags();
    const ovk::range &LocalRange = Grid.LocalRange();
    ovk::field<int> OutputState(LocalRange, 1);
    for (int k = LocalRange.Begin(2); k < LocalRange.End(2); ++k) {
      for (int j = LocalRange.Begin(1); j < LocalRange.End(1); ++j) {
        for (int i = LocalRange.Begin(0); i < LocalRange.End(0); ++i) {
          ovk::tuple<int> Point = {i,j,k};
          if ((Flags(Point) & ovk::state_flags::ACTIVE) == ovk::state_flags::NONE) {
            OutputState(Point) = 0;
          }
        }
      }
    }
    for (auto &ConnectivityID : ConnectivityComponent.LocalConnectivityNIDs()) {
      int MGridID = ConnectivityID(0);
      int NGridID = ConnectivityID(1);
      if (NGridID != GridID) continue;
      const ovk::connectivity_n &ConnectivityN = ConnectivityComponent.ConnectivityN(ConnectivityID);
      const ovk::array<int,2> &Points = ConnectivityN.Points();
      for (long long iReceiver = 0; iReceiver < ConnectivityN.Size(); ++iReceiver) {
        ovk::tuple<int> Point = {
          Points(0,iReceiver),
          Points(1,iReceiver),
          Points(2,iReceiver)
        };
        OutputState(Point) = -MGridID;
      }
    }
    return OutputState;
  };

#ifdef OVK_HAVE_CGNS
  auto &GeometryComponent = Domain.Component<ovk::geometry_component>(GEOMETRY_ID);

  int File = 0;
  int Base = 0;
  CheckCgns(cg_open("BoxInBox.cgns", CG_MODE_WRITE, &File), "cg_open(BoxInBox.cgns)");
  CheckCgns(cg_base_write(File, "BoxInBox", 3, 3, &Base), "cg_base_write");

  if (BackgroundIsLocal) {
    const ovk::geometry &Geometry = GeometryComponent.Geometry(BACKGROUND_ID);
    const ovk::array<ovk::distributed_field<double>> &Coords = Geometry.Coords();
    ovk::field<int> OutputState = CreateOutputState(BACKGROUND_ID);
    WriteCGNSGrid(File, Base, "Background", BackgroundSize, Coords, OutputState);
  }

  if (ForegroundIsLocal) {
    const ovk::geometry &Geometry = GeometryComponent.Geometry(FOREGROUND_ID);
    const ovk::array<ovk::distributed_field<double>> &Coords = Geometry.Coords();
    ovk::field<int> OutputState = CreateOutputState(FOREGROUND_ID);
    WriteCGNSGrid(File, Base, "Foreground", ForegroundSize, Coords, OutputState);
  }

  CheckCgns(cg_close(File), "cg_close(BoxInBox.cgns)");
#endif

}

}
