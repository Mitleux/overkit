// Copyright (c) 2026 Matthew J. Smith and Overkit contributors
// License: MIT (http://opensource.org/licenses/MIT)

#include <cgnslib.h>

#include <overkit.hpp>
#include "examples/Common.hpp"

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#ifdef OVK_HAVE_CGNS

using examples::CartesianDecomp;
using examples::CreateCartesianDecompDims;

namespace {

constexpr int NumDims = 3;
using GridSize = std::array<int,3>;

long long NumPoints(const GridSize &Size) {
  return (long long)Size[0] * (long long)Size[1] * (long long)Size[2];
}

struct GridData {
  std::string ZoneName;
  GridSize Size = {{0,0,0}};
  std::vector<double> X;
  std::vector<double> Y;
  std::vector<double> Z;
};

struct CgnsData {
  std::string BaseName;
  std::vector<GridData> Grids;
};

struct grid_data {
  MPI_Comm Comm = MPI_COMM_NULL;
  std::array<int,3> Size = {{0,0,0}};
  std::array<int,6> LocalRange = {{0,0,0,0,0,0}};
  long long NumLocalPoints = 0;
  std::array<int,6> ExtendedRange = {{0,0,0,0,0,0}};
  long long NumExtendedPoints = 0;
  ~grid_data() noexcept {
    if (Comm != MPI_COMM_NULL) {
      MPI_Comm_free(&Comm);
    }
  }
};

struct StateFlagField {
  const char *Name;
  ovk::state_flags Flag;
};

struct ActiveBounds {
  GridSize Begin = {{0,0,0}};
  GridSize End = {{0,0,0}};
};

std::vector<std::array<int,2>> DecomposeGrids(const std::vector<long long> &NumPointsPerGrid,
  int NumProcs) {

  int NumGrids = (int)NumPointsPerGrid.size();
  long long TotalPoints = 0;
  for (long long NumPoints : NumPointsPerGrid) {
    TotalPoints += NumPoints;
  }

  long long AvgPointsPerProc = std::max(TotalPoints/NumProcs, 1LL);

  std::vector<int> NumProcsPerGrid(NumGrids);

  int NumRemainingProcs = NumProcs;
  for (int iGrid = 0; iGrid < NumGrids; ++iGrid) {
    NumProcsPerGrid[iGrid] = std::max(int(NumPointsPerGrid[iGrid]/AvgPointsPerProc), 1);
    NumRemainingProcs -= NumProcsPerGrid[iGrid];
  }

  while (NumRemainingProcs > 0) {
    long long MaxPointsPerProc = 0;
    int iMaxPointsPerProc = 0;
    for (int iGrid = 0; iGrid < NumGrids; ++iGrid) {
      long long PointsPerProc = NumPointsPerGrid[iGrid]/NumProcsPerGrid[iGrid];
      if (PointsPerProc > MaxPointsPerProc) {
        MaxPointsPerProc = PointsPerProc;
        iMaxPointsPerProc = iGrid;
      }
    }
    NumProcsPerGrid[iMaxPointsPerProc] += 1;
    --NumRemainingProcs;
  }

  std::vector<std::array<int,2>> GridProcRanges((size_t)NumGrids);

  int ProcOffset = 0;
  for (int iGrid = 0; iGrid < NumGrids; ++iGrid) {
    GridProcRanges[iGrid][0] = ProcOffset;
    GridProcRanges[iGrid][1] = ProcOffset + NumProcsPerGrid[iGrid];
    ProcOffset = std::min(ProcOffset + GridProcRanges[iGrid][1] - GridProcRanges[iGrid][0],
      NumProcs-1);
  }

  return GridProcRanges;

}

void Fail(const char *Where) {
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

void Check(int ErrorCode, const char *Where) {
  if (ErrorCode != CG_OK) {
    Fail(Where);
  }
}

struct RunOptions {
  std::vector<std::string> InputPaths;
  std::string StateOutputPath;
  size_t MaxGrids = 0;
};

std::string GetPathStem(const std::string &Path) {
  size_t SlashPos = Path.find_last_of("/\\");
  size_t NamePos = (SlashPos == std::string::npos ? 0 : SlashPos + 1);
  size_t DotPos = Path.find_last_of('.');
  if (DotPos == std::string::npos || DotPos < NamePos) {
    DotPos = Path.size();
  }
  return Path.substr(0, DotPos);
}

std::string MakeDerivedOutputPath(const std::string &InputPath, const char *Suffix) {
  return GetPathStem(InputPath) + Suffix + ".cgns";
}

void PrintUsage() {
  std::fprintf(stderr,
    "Usage: CGNSMinimal [--state state.cgns] [--max-grids N] input1.cgns [input2.cgns ...]\n");
}

RunOptions ParseArguments(int argc, char **argv) {
  RunOptions Options;

  for (int i = 1; i < argc; ++i) {
    std::string Arg = argv[i];
    if (Arg == "-h" || Arg == "--help") {
      PrintUsage();
      std::exit(0);
    } else if (Arg == "--state") {
      if (i + 1 >= argc) {
        Fail("missing value for --state");
      }
      Options.StateOutputPath = argv[++i];
    } else if (Arg == "--max-grids") {
      if (i + 1 >= argc) {
        Fail("missing value for --max-grids");
      }
      Options.MaxGrids = (size_t)std::strtoull(argv[++i], nullptr, 10);
    } else if (!Arg.empty() && Arg[0] == '-') {
      std::ostringstream Error;
      Error << "unknown option: " << Arg;
      Fail(Error.str().c_str());
    } else {
      Options.InputPaths.push_back(Arg);
    }
  }

  if (Options.InputPaths.empty()) {
    PrintUsage();
    Fail("no input CGNS files were provided");
  }

  if (Options.StateOutputPath.empty()) {
    Options.StateOutputPath = MakeDerivedOutputPath(Options.InputPaths.front(), "-state");
  }

  return Options;
}

long long PointIndex(const GridSize &Size, int i, int j, int k) {
  return (long long)k * (long long)Size[1] * (long long)Size[0] +
    (long long)j * (long long)Size[0] + (long long)i;
}

void FillGridGeometryAndState(ovk::geometry_component &GeometryComponent,
  ovk::state_component &StateComponent, int GridID, const GridData &Data) {

  GeometryComponent.CreateGeometry(GridID, ovk::optional<ovk::geometry::params>(ovk::geometry::params()
    .SetType(ovk::geometry_type::CURVILINEAR)
  ));

  StateComponent.CreateState(GridID);

  auto GeometryHandle = GeometryComponent.EditGeometry(GridID);
  ovk::geometry &Geometry = *GeometryHandle;
  auto CoordsHandle = Geometry.EditCoords();
  ovk::array<ovk::distributed_field<double>> &Coords = *CoordsHandle;

  int iPoint = 0;
  for (int k = 0; k < Data.Size[2]; ++k) {
    for (int j = 0; j < Data.Size[1]; ++j) {
      for (int i = 0; i < Data.Size[0]; ++i, ++iPoint) {
        Coords(0)(i,j,k) = Data.X[iPoint];
        Coords(1)(i,j,k) = Data.Y[iPoint];
        Coords(2)(i,j,k) = Data.Z[iPoint];
      }
    }
  }

  auto StateHandle = StateComponent.EditState(GridID);
  ovk::distributed_field<ovk::state_flags> &Flags = *StateHandle->EditFlags();
  for (int k = 0; k < Data.Size[2]; ++k) {
    for (int j = 0; j < Data.Size[1]; ++j) {
      for (int i = 0; i < Data.Size[0]; ++i) {
        if (i == 0 || j == 0 || k == 0 || i == Data.Size[0]-1 || j == Data.Size[1]-1 ||
          k == Data.Size[2]-1) {
          Flags(i,j,k) |= ovk::state_flags::DOMAIN_BOUNDARY;
        }
      }
    }
  }

}

void PrintStateFlagSummary(const ovk::state_component &StateComponent, int GridID,
  const char *ZoneName) {

  const ovk::state &State = StateComponent.State(GridID);
  const ovk::distributed_field<ovk::state_flags> &Flags = State.Flags();
  const ovk::range &LocalRange = State.Grid().LocalRange();

  long long NumBoundaryHoles = 0;
  long long NumInferredBoundaries = 0;
  long long NumOverlapped = 0;
  long long NumOverlapMinimized = 0;
  long long NumOrphans = 0;

  for (int k = LocalRange.Begin(2); k < LocalRange.End(2); ++k) {
    for (int j = LocalRange.Begin(1); j < LocalRange.End(1); ++j) {
      for (int i = LocalRange.Begin(0); i < LocalRange.End(0); ++i) {
        ovk::state_flags PointFlags = Flags(i,j,k);
        if ((PointFlags & ovk::state_flags::BOUNDARY_HOLE) != ovk::state_flags::NONE) {
          ++NumBoundaryHoles;
        }
        if ((PointFlags & ovk::state_flags::INFERRED_DOMAIN_BOUNDARY) != ovk::state_flags::NONE) {
          ++NumInferredBoundaries;
        }
        if ((PointFlags & ovk::state_flags::OVERLAPPED) != ovk::state_flags::NONE) {
          ++NumOverlapped;
        }
        if ((PointFlags & ovk::state_flags::OVERLAP_MINIMIZED) != ovk::state_flags::NONE) {
          ++NumOverlapMinimized;
        }
        if ((PointFlags & ovk::state_flags::ORPHAN) != ovk::state_flags::NONE) {
          ++NumOrphans;
        }
      }
    }
  }

  std::printf("  State summary for %s:\n", ZoneName);
  std::printf("    boundary holes: %lld\n", NumBoundaryHoles);
  std::printf("    inferred boundaries: %lld\n", NumInferredBoundaries);
  std::printf("    overlapped points: %lld\n", NumOverlapped);
  std::printf("    overlap minimized points: %lld\n", NumOverlapMinimized);
  std::printf("    orphan points: %lld\n", NumOrphans);

}

void PrintReceiverSelectionSummary(const ovk::state_component &StateComponent, int GridID,
  const char *ZoneName) {

  const ovk::state &State = StateComponent.State(GridID);
  const ovk::distributed_field<ovk::state_flags> &Flags = State.Flags();
  const ovk::range &LocalRange = State.Grid().LocalRange();

  long long NumFringe = 0;
  long long NumOuterFringe = 0;
  long long NumInnerFringe = 0;
  long long NumOccluded = 0;
  long long NumReceivers = 0;
  long long NumOrphans = 0;

  for (int k = LocalRange.Begin(2); k < LocalRange.End(2); ++k) {
    for (int j = LocalRange.Begin(1); j < LocalRange.End(1); ++j) {
      for (int i = LocalRange.Begin(0); i < LocalRange.End(0); ++i) {
        ovk::state_flags PointFlags = Flags(i,j,k);
        if ((PointFlags & ovk::state_flags::FRINGE) != ovk::state_flags::NONE) {
          ++NumFringe;
        }
        if ((PointFlags & ovk::state_flags::OUTER_FRINGE) != ovk::state_flags::NONE) {
          ++NumOuterFringe;
        }
        if ((PointFlags & ovk::state_flags::INNER_FRINGE) != ovk::state_flags::NONE) {
          ++NumInnerFringe;
        }
        if ((PointFlags & ovk::state_flags::OCCLUDED) != ovk::state_flags::NONE) {
          ++NumOccluded;
        }
        if ((PointFlags & ovk::state_flags::RECEIVER) != ovk::state_flags::NONE) {
          ++NumReceivers;
        }
        if ((PointFlags & ovk::state_flags::ORPHAN) != ovk::state_flags::NONE) {
          ++NumOrphans;
        }
      }
    }
  }

  std::printf("  Receiver selection summary for %s:\n", ZoneName);
  std::printf("    fringe points: %lld\n", NumFringe);
  std::printf("    outer fringe points: %lld\n", NumOuterFringe);
  std::printf("    inner fringe points: %lld\n", NumInnerFringe);
  std::printf("    occluded points: %lld\n", NumOccluded);
  std::printf("    receiver points: %lld\n", NumReceivers);
  std::printf("    orphan points: %lld\n", NumOrphans);

}

void PrintDonorSelectionSummary(const ovk::connectivity_component &ConnectivityComponent,
  int GridID, const char *ZoneName) {

  long long NumDonors = 0;

  for (const auto &ConnectivityID : ConnectivityComponent.LocalConnectivityMIDs()) {
    if (ConnectivityID(0) != GridID) continue;
    const ovk::connectivity_m &Connectivity = ConnectivityComponent.ConnectivityM(ConnectivityID);
    NumDonors += Connectivity.Size();
  }

  std::printf("  Donor selection summary for %s:\n", ZoneName);
  std::printf("    donor stencils: %lld\n", NumDonors);

  for (const auto &ConnectivityID : ConnectivityComponent.LocalConnectivityMIDs()) {
    if (ConnectivityID(0) != GridID) continue;
    const ovk::connectivity_m &Connectivity = ConnectivityComponent.ConnectivityM(ConnectivityID);
    std::printf("    connectivity %d -> %d: %lld donor cells, max stencil size %d\n",
      ConnectivityID(0), ConnectivityID(1), Connectivity.Size(), Connectivity.MaxStencilSize());
    if (Connectivity.Size() > 0) {
      const ovk::array<int,3> &Extents = Connectivity.Extents();
      const ovk::array<double,2> &Coords = Connectivity.Coords();
      const ovk::array<double,3> &InterpCoefs = Connectivity.InterpCoefs();
      const ovk::array<int,2> &Destinations = Connectivity.Destinations();
      std::printf("      first donor cell extent: [(%d, %d), (%d, %d), (%d, %d)]\n",
        Extents(0,0,0), Extents(1,0,0), Extents(0,1,0), Extents(1,1,0), Extents(0,2,0), Extents(1,2,0));
      std::printf("      first donor coords: (%.3f, %.3f)\n", Coords(0,0), Coords(1,0));
      std::printf("      first donor interp coefs: [%.3f, %.3f, %.3f]\n", InterpCoefs(0,0,0),
        InterpCoefs(1,0,0), InterpCoefs(2,0,0));
      std::printf("      first donor destination: (%d, %d)\n", Destinations(0,0), Destinations(1,0));
    }
  }

}

void WriteStateResultFile(const char *Path, const CgnsData &Data,
  const ovk::state_component &StateComponent) {

  std::fprintf(stderr, "Writing assembled state CGNS file: %s\n", Path);

  int File = 0;
  int Base = 0;
  int Zone = 0;
  int Coord = 0;
  int Sol = 0;
  int Field = 0;

  constexpr StateFlagField StateFlagFields[] = {
    {"SF_ACTIVE", ovk::state_flags::ACTIVE}, // 这个状态标志表示一个点是活跃的，即它在计算中被使用，通常是指它在某个网格上，并且没有被标记为边界洞、重叠、孤立等特殊状态
    {"SF_DOMAIN_BOUNDARY", ovk::state_flags::DOMAIN_BOUNDARY}, // 这个状态标志表示一个点是域边界点，即它位于网格的边界上，通常是指它在某个维度上具有最小或最大索引值
    {"SF_INTERNAL_BOUNDARY", ovk::state_flags::INTERNAL_BOUNDARY}, // 这个状态标志表示一个点是内部边界点，即它位于某个网格的内部边界上，通常是指它在某个维度上具有最小或最大索引值，但不一定是整个网格的边界点
    {"SF_OVERLAPPED", ovk::state_flags::OVERLAPPED}, // 这个状态标志表示一个点是重叠的，即它在多个网格上都有对应的点，通常是指它在某个网格上被标记为重叠点，并且在另一个网格上也有对应的点
    {"SF_INFERRED_DOMAIN_BOUNDARY", ovk::state_flags::INFERRED_DOMAIN_BOUNDARY}, // 这个状态标志表示一个点是推断的域边界点，即它被推断为一个域边界点，通常是指它在某个网格上没有被标记为边界点，但根据其他信息（如几何、连接性等）推断出它应该是一个边界点
    {"SF_BOUNDARY_HOLE", ovk::state_flags::BOUNDARY_HOLE}, // 这个状态标志表示一个点是边界洞点，即它位于一个边界洞内，通常是指它在某个网格上被标记为边界洞点，并且在另一个网格上没有对应的点
    {"SF_OCCLUDED", ovk::state_flags::OCCLUDED}, // 这个状态标志表示一个点是被遮挡的，即它在某个网格上被标记为被遮挡点，通常是指它在某个网格上被标记为被遮挡点，并且在另一个网格上有对应的点
    {"SF_FRINGE", ovk::state_flags::FRINGE}, // 这个状态标志表示一个点是边缘点，即它在某个网格上被标记为边缘点，通常是指它在某个网格上被标记为边缘点，并且在另一个网格上有对应的点
    {"SF_OUTER_FRINGE", ovk::state_flags::OUTER_FRINGE}, // 这个状态标志表示一个点是外部边缘点，即它位于某个网格的外部边缘上，通常是指它在某个维度上具有最小或最大索引值
    {"SF_INNER_FRINGE", ovk::state_flags::INNER_FRINGE}, // 这个状态标志表示一个点是内部边缘点，即它位于某个网格的内部边缘上，通常是指它在某个维度上具有最小或最大索引值
    {"SF_OVERLAP_MINIMIZED", ovk::state_flags::OVERLAP_MINIMIZED}, // 这个状态标志表示一个点是重叠最小化的，即它在多个网格上都有对应的点，但通过某种方式减少了重叠
    {"SF_RECEIVER", ovk::state_flags::RECEIVER}, // 这个状态标志表示一个点是接收者，即它接收来自其他网格的信息或数据，它的值为1时表示它是一个接收者点，值为0时表示它不是一个接收者点
    {"SF_ORPHAN", ovk::state_flags::ORPHAN}, // 这个状态标志表示一个点是孤立的，即它在某个网格上没有对应的点，通常是指它在某个网格上被标记为孤立点，当前网格上没有对应的点时，它的值为 1，否则为 0
    {"SF_DEBUG1", ovk::state_flags::DEBUG1},
    {"SF_DEBUG2", ovk::state_flags::DEBUG2},
    {"SF_DEBUG3", ovk::state_flags::DEBUG3},
    {"SF_DEBUG4", ovk::state_flags::DEBUG4},
    {"SF_DEBUG5", ovk::state_flags::DEBUG5}
  };

  Check(cg_open(Path, CG_MODE_WRITE, &File), "cg_open(state write)");
  Check(cg_base_write(File, Data.BaseName.c_str(), NumDims, NumDims, &Base), "cg_base_write");

  for (size_t iGrid = 0; iGrid < Data.Grids.size(); ++iGrid) {
    const GridData &Grid = Data.Grids[iGrid];
    const cgsize_t GridZoneSize[3][3] = {
      {Grid.Size[0], Grid.Size[1], Grid.Size[2]},
      {Grid.Size[0] - 1, Grid.Size[1] - 1, Grid.Size[2] - 1},
      {Grid.Size[0], Grid.Size[1], Grid.Size[2]}
    };
    Check(cg_zone_write(File, Base, Data.Grids[iGrid].ZoneName.c_str(),
      reinterpret_cast<const cgsize_t *>(GridZoneSize), CGNS_ENUMV(Structured), &Zone),
      "cg_zone_write");

    Check(cg_coord_write(File, Base, Zone, CGNS_ENUMV(RealDouble), "CoordinateX",
      Data.Grids[iGrid].X.data(), &Coord), "cg_coord_write(X)");
    Check(cg_coord_write(File, Base, Zone, CGNS_ENUMV(RealDouble), "CoordinateY",
      Data.Grids[iGrid].Y.data(), &Coord), "cg_coord_write(Y)");
    Check(cg_coord_write(File, Base, Zone, CGNS_ENUMV(RealDouble), "CoordinateZ",
      Data.Grids[iGrid].Z.data(), &Coord), "cg_coord_write(Z)");

    Check(cg_sol_write(File, Base, Zone, "OverkitState", CGNS_ENUMV(Vertex), &Sol),
      "cg_sol_write");

    const ovk::state &State = StateComponent.State(iGrid + 1);
    const ovk::distributed_field<ovk::state_flags> &Flags = State.Flags();
    const ovk::range &LocalRange = State.Grid().LocalRange();

    for (const StateFlagField &StateFlagFieldInfo : StateFlagFields) {
      std::vector<int> StateFlagValues((size_t)NumPoints(Grid.Size));

      int iPoint = 0;
      for (int k = LocalRange.Begin(2); k < LocalRange.End(2); ++k) {
        for (int j = LocalRange.Begin(1); j < LocalRange.End(1); ++j) {
          for (int i = LocalRange.Begin(0); i < LocalRange.End(0); ++i, ++iPoint) {
            StateFlagValues[iPoint] =
              ((Flags(i,j,k) & StateFlagFieldInfo.Flag) != ovk::state_flags::NONE) ? 1 : 0;
          }
        }
      }

      Check(cg_field_write(File, Base, Zone, Sol, CGNS_ENUMV(Integer), StateFlagFieldInfo.Name,
        StateFlagValues.data(), &Field), "cg_field_write(StateFlag)");
    }
  }

  Check(cg_close(File), "cg_close(state write)");

}

void ConfigureOverkitDomain(const CgnsData &Data, MPI_Comm Comm, const char *StateOutputPath) {

  int WorldRank = 0;
  int NumWorldProcs = 0;
  MPI_Comm_rank(Comm, &WorldRank);
  MPI_Comm_size(Comm, &NumWorldProcs);

  // 先创建 Overkit 的共享上下文，所有后续的域、网格和组件都依赖它。
  // 这里把当前 MPI 通信器传进去，并关闭状态日志阈值，便于示例输出更直接。
  auto Context = std::make_shared<ovk::context>(ovk::CreateContext(ovk::context::params()
    .SetComm(Comm)
    .SetStatusLoggingThreshold(4)
  ));

  // 创建一个 3 维域，并绑定到同一个 MPI 通信器上。
  // 这个域是多个网格、几何、状态、重叠和连通性组件的容器。
  ovk::domain Domain = ovk::CreateDomain(Context, ovk::domain::params()
    .SetDimension(3)
    .SetComm(Comm)
  );

  std::vector<long long> NumPointsPerGrid(Data.Grids.size());
  for (size_t iGrid = 0; iGrid < Data.Grids.size(); ++iGrid) {
    NumPointsPerGrid[iGrid] = NumPoints(Data.Grids[iGrid].Size);
  }

  std::vector<std::array<int,2>> GridProcRanges = DecomposeGrids(NumPointsPerGrid, NumWorldProcs);

  if (WorldRank == 0) {
    std::printf("MPI grid decomposition:\n");
    for (size_t iGrid = 0; iGrid < Data.Grids.size(); ++iGrid) {
      std::printf("  %s -> ranks [%d, %d)\n", Data.Grids[iGrid].ZoneName.c_str(),
        GridProcRanges[iGrid][0], GridProcRanges[iGrid][1]);
    }
  }

  std::vector<grid_data> RuntimeGrids(Data.Grids.size());
  ovk::array<int> GridIDs;
  ovk::array<ovk::optional<ovk::grid::params>> MaybeGridParams;
  for (size_t iGrid = 0; iGrid < Data.Grids.size(); ++iGrid) {
    GridIDs.Append(int(iGrid) + 1);
    RuntimeGrids[iGrid].Size = Data.Grids[iGrid].Size;

    bool IsLocal = WorldRank >= GridProcRanges[iGrid][0] && WorldRank < GridProcRanges[iGrid][1];
    if (!IsLocal) {
      MaybeGridParams.Append(ovk::optional<ovk::grid::params>());
      continue;
    }

    MPI_Comm LocalGridComm = MPI_COMM_NULL;
    MPI_Comm_split(Comm, int(iGrid) + 1, WorldRank, &LocalGridComm);
    int NumGridProcs = 0;
    MPI_Comm_size(LocalGridComm, &NumGridProcs);

    std::array<int,3> CartDims = CreateCartesianDecompDims(NumGridProcs, 3, {{0,0,0}});
    std::array<int,3> CartPeriods = {{0,0,0}};
    MPI_Cart_create(LocalGridComm, 3, CartDims.data(), CartPeriods.data(), 1,
      &RuntimeGrids[iGrid].Comm);
    MPI_Comm_free(&LocalGridComm);

    ovk::range GlobalRange = ovk::MakeEmptyRange(3);
    GlobalRange.Begin(0) = 0;
    GlobalRange.End(0) = Data.Grids[iGrid].Size[0];
    GlobalRange.Begin(1) = 0;
    GlobalRange.End(1) = Data.Grids[iGrid].Size[1];
    GlobalRange.Begin(2) = 0;
    GlobalRange.End(2) = Data.Grids[iGrid].Size[2];

    std::array<int,6> LocalRange = CartesianDecomp(3, Data.Grids[iGrid].Size,
      RuntimeGrids[iGrid].Comm);
    RuntimeGrids[iGrid].LocalRange = LocalRange;
    RuntimeGrids[iGrid].NumLocalPoints =
      (long long)(RuntimeGrids[iGrid].LocalRange[3] - RuntimeGrids[iGrid].LocalRange[0]) *
      (long long)(RuntimeGrids[iGrid].LocalRange[4] - RuntimeGrids[iGrid].LocalRange[1]) *
      (long long)(RuntimeGrids[iGrid].LocalRange[5] - RuntimeGrids[iGrid].LocalRange[2]);

    RuntimeGrids[iGrid].ExtendedRange = RuntimeGrids[iGrid].LocalRange;
    for (int iDim = 0; iDim < 3; ++iDim) {
      if (RuntimeGrids[iGrid].LocalRange[iDim] > 0) --RuntimeGrids[iGrid].ExtendedRange[iDim];
      if (RuntimeGrids[iGrid].LocalRange[3+iDim] < RuntimeGrids[iGrid].Size[iDim]) {
        ++RuntimeGrids[iGrid].ExtendedRange[3+iDim];
      }
    }
    RuntimeGrids[iGrid].NumExtendedPoints =
      (long long)(RuntimeGrids[iGrid].ExtendedRange[3] - RuntimeGrids[iGrid].ExtendedRange[0]) *
      (long long)(RuntimeGrids[iGrid].ExtendedRange[4] - RuntimeGrids[iGrid].ExtendedRange[1]) *
      (long long)(RuntimeGrids[iGrid].ExtendedRange[5] - RuntimeGrids[iGrid].ExtendedRange[2]);

    MaybeGridParams.Append(ovk::optional<ovk::grid::params>(Domain.MakeGridParams()
      .SetName(Data.Grids[iGrid].ZoneName)
      .SetComm(RuntimeGrids[iGrid].Comm)
      .SetGlobalRange(GlobalRange)
      .SetLocalRange({&RuntimeGrids[iGrid].LocalRange[0], &RuntimeGrids[iGrid].LocalRange[3]})
      .SetPeriodic(ovk::MakeUniformTuple<bool>(3, false))
      .SetPeriodicStorage(ovk::periodic_storage::UNIQUE)
    ));
  }

  // 批量创建所有网格。
  // 这里会一次性把所有 zone 建成 domain 内的独立 grid，并在后续装配阶段统一参与匹配。
  Domain.CreateGrids(GridIDs, MaybeGridParams);

  // 约定组件 ID：几何、状态、重叠和连通性各自独立存放在 domain 里。
  constexpr int GEOMETRY_ID = 1;
  constexpr int STATE_ID = 2;
  constexpr int OVERLAP_ID = 3;
  constexpr int CONNECTIVITY_ID = 4;

  // 创建几何组件，用于保存每个网格的坐标信息。
  Domain.CreateComponent<ovk::geometry_component>(GEOMETRY_ID);
  // 创建状态组件，用于保存每个网格上的状态标志位。
  Domain.CreateComponent<ovk::state_component>(STATE_ID);
  // 创建重叠组件，用于记录 receiver/overlap 点信息。
  Domain.CreateComponent<ovk::overlap_component>(OVERLAP_ID);
  // 创建连通性组件，用于记录 donor / interpolation stencil 信息。
  Domain.CreateComponent<ovk::connectivity_component>(CONNECTIVITY_ID);

  // 取出几何组件的可编辑句柄，准备写入每个网格的坐标。
  auto GeometryComponentHandle = Domain.EditComponent<ovk::geometry_component>(GEOMETRY_ID);
  ovk::geometry_component &GeometryComponent = *GeometryComponentHandle;

  // 取出状态组件的可编辑句柄，准备写入每个网格的状态标志。
  auto StateComponentHandle = Domain.EditComponent<ovk::state_component>(STATE_ID);
  ovk::state_component &StateComponent = *StateComponentHandle;

  // 对每个网格分别填充几何坐标和状态信息。
  // 这里使用与 GridIDs 一致的编号，因此每个 zone 的数据会写到对应的 Overkit 网格中。
  for (size_t iGrid = 0; iGrid < Data.Grids.size(); ++iGrid) {
    if (WorldRank >= GridProcRanges[iGrid][0] && WorldRank < GridProcRanges[iGrid][1]) {
      FillGridGeometryAndState(GeometryComponent, StateComponent, int(iGrid) + 1,
        Data.Grids[iGrid]);
    }
  }

  // 创建装配器，并把刚才创建的组件绑定进去。
  // 这样装配器就能基于几何和状态计算网格之间的 overlap 与 connectivity。
  ovk::assembler Assembler = ovk::CreateAssembler(Context);
  Assembler.Bind(Domain, ovk::assembler::bindings()
    .SetGeometryComponentID(GEOMETRY_ID)
    .SetStateComponentID(STATE_ID)
    .SetOverlapComponentID(OVERLAP_ID)
    .SetConnectivityComponentID(CONNECTIVITY_ID)
  );

  // 设置装配器选项：这里把所有网格两两配对处理，因此会计算全域的重叠和连通性关系。
  // 这些选项控制边界推断、边界切割、遮挡关系、边缘填充、平滑、插值类型和 fringe 宽度等行为。
  {
    auto OptionsHandle = Assembler.EditOptions();
    ovk::assembler::options &Options = *OptionsHandle;
    Options.SetOverlappable({ovk::ALL_GRIDS, ovk::ALL_GRIDS}, true);
    Options.SetInferBoundaries(ovk::ALL_GRIDS, true);
    Options.SetCutBoundaryHoles({ovk::ALL_GRIDS, ovk::ALL_GRIDS}, true);
    Options.SetOccludes({ovk::ALL_GRIDS, ovk::ALL_GRIDS}, ovk::occludes::COARSE);
    Options.SetEdgePadding({ovk::ALL_GRIDS, ovk::ALL_GRIDS}, 2);
    Options.SetEdgeSmoothing(ovk::ALL_GRIDS, 2);
    Options.SetConnectionType({ovk::ALL_GRIDS, ovk::ALL_GRIDS}, ovk::connection_type::LINEAR);
    Options.SetFringeSize(ovk::ALL_GRIDS, 2);
    Options.SetMinimizeOverlap({ovk::ALL_GRIDS, ovk::ALL_GRIDS}, true);
    Options.SetDisjointConnections({ovk::ALL_GRIDS, ovk::ALL_GRIDS}, true);
  }

  // 执行装配：Overkit 会根据几何与选项生成 overlap 和 connectivity。
  Assembler.Assemble();

  // 装配完成后，从域中取出重叠和连通性组件，输出统计信息。
  auto &OverlapComponent = Domain.Component<ovk::overlap_component>(OVERLAP_ID);
  auto &ConnectivityComponent = Domain.Component<ovk::connectivity_component>(CONNECTIVITY_ID);

  // 打印当前域的总体情况，确认已经配置了多少个网格。
  std::printf("Overkit domain configured for %zu grid(s) with geometry, state, overlap, and connectivity.\n",
    Data.Grids.size());

  // 输出所有本地 overlap 记录，便于检查 receiver 区域是否正确生成。
  std::printf("  Overlap records: %d (local M: %d, local N: %d)\n", OverlapComponent.OverlapCount(),
    OverlapComponent.LocalOverlapMCount(), OverlapComponent.LocalOverlapNCount());
  for (const auto &OverlapID : OverlapComponent.LocalOverlapNIDs()) {
    const ovk::overlap_n &Overlap = OverlapComponent.OverlapN(OverlapID);
    std::printf("    overlap %d -> %d: %lld receiver points\n", OverlapID(0), OverlapID(1),
      Overlap.Size());
    if (Overlap.Size() > 0) {
      const ovk::array<int,2> &Points = Overlap.Points();
      const ovk::array<int,2> &Sources = Overlap.Sources();
      std::printf("      first receiver point: (%d, %d, %d) from source (%d, %d, %d)\n",
        Points(0,0), Points(1,0), Points(2,0), Sources(0,0), Sources(1,0), Sources(2,0));
    }
  }

  // 输出所有本地 connectivity 记录，检查 donor stencils 和插值连接是否生成。
  std::printf("  Connectivity records: %d (local M: %d, local N: %d)\n",
    ConnectivityComponent.ConnectivityCount(), ConnectivityComponent.LocalConnectivityMCount(),
    ConnectivityComponent.LocalConnectivityNCount());
  for (const auto &ConnectivityID : ConnectivityComponent.LocalConnectivityNIDs()) {
    const ovk::connectivity_n &Connectivity = ConnectivityComponent.ConnectivityN(ConnectivityID);
    std::printf("    connectivity %d -> %d: %lld receiver points\n", ConnectivityID(0),
      ConnectivityID(1), Connectivity.Size());
    if (Connectivity.Size() > 0) {
      const ovk::array<int,2> &Points = Connectivity.Points();
      const ovk::array<int,2> &Sources = Connectivity.Sources();
      std::printf("      first receiver point: (%d, %d, %d) from source (%d, %d, %d)\n",
        Points(0,0), Points(1,0), Points(2,0), Sources(0,0), Sources(1,0), Sources(2,0));
    }
  }

  // 对每个网格分别打印状态标志、receiver 选择和 donor 选择的统计结果。
  for (size_t iGrid = 0; iGrid < Data.Grids.size(); ++iGrid) {
    int GridID = int(iGrid) + 1;
    PrintStateFlagSummary(StateComponent, GridID, Data.Grids[iGrid].ZoneName.c_str());
    PrintReceiverSelectionSummary(StateComponent, GridID, Data.Grids[iGrid].ZoneName.c_str());
    PrintDonorSelectionSummary(ConnectivityComponent, GridID, Data.Grids[iGrid].ZoneName.c_str());
  }

  // 将装配后的状态结果写回 CGNS 文件，方便后续可视化或二次分析。
  std::fprintf(stderr, "Writing state output...\n");
  WriteStateResultFile(StateOutputPath, Data, StateComponent);
  std::fprintf(stderr, "State output finished.\n");

  for (grid_data &DataItem : RuntimeGrids) {
    if (DataItem.Comm != MPI_COMM_NULL) {
      MPI_Comm_free(&DataItem.Comm);
      DataItem.Comm = MPI_COMM_NULL;
    }
  }

}

CgnsData ReadStructuredFile(const char *Path) {

  std::fprintf(stderr, "Reading CGNS file: %s\n", Path);
  int File = 0;
  int NumBases = 0;
  int NumZones = 0;
  int NumCoords = 0;
  int CellDim = 0;
  int PhysDim = 0;
  cgsize_t ZoneSize[9] = {};
  char BaseName[33] = {};
  char ZoneName[33] = {};
  CgnsData Data;

  Check(cg_open(Path, CG_MODE_READ, &File), "cg_open(read)");
  Check(cg_nbases(File, &NumBases), "cg_nbases");
  if (NumBases < 1) {
    Fail("cg_nbases: file has no bases");
  }

  Check(cg_base_read(File, 1, BaseName, &CellDim, &PhysDim), "cg_base_read");
  Check(cg_nzones(File, 1, &NumZones), "cg_nzones");
  if (NumZones < 1) {
    Fail("cg_nzones: file has no zones");
  }

  Data.BaseName = BaseName;

  for (int iGrid = 0; iGrid < NumZones; ++iGrid) {
    Check(cg_zone_read(File, 1, iGrid + 1, ZoneName, ZoneSize), "cg_zone_read");
    Check(cg_ncoords(File, 1, iGrid + 1, &NumCoords), "cg_ncoords");
    if (NumCoords < 3) {
      Fail("cg_ncoords: expected at least 3 coordinate arrays");
    }

    Data.Grids.emplace_back();
    GridData &Grid = Data.Grids.back();
    Grid.ZoneName = ZoneName;
    Grid.Size = {{int(ZoneSize[0]), int(ZoneSize[1]), int(ZoneSize[2])}};
    long long Count = NumPoints(Grid.Size);
    Grid.X.resize((size_t)Count);
    Grid.Y.resize((size_t)Count);
    Grid.Z.resize((size_t)Count);

    const cgsize_t RMin[3] = {1, 1, 1};
    const cgsize_t RMax[3] = {
      cgsize_t(Grid.Size[0]),
      cgsize_t(Grid.Size[1]),
      cgsize_t(Grid.Size[2])
    };

    Check(cg_coord_read(File, 1, iGrid + 1, "CoordinateX", CGNS_ENUMV(RealDouble), RMin, RMax,
      Grid.X.data()), "cg_coord_read(X)");
    Check(cg_coord_read(File, 1, iGrid + 1, "CoordinateY", CGNS_ENUMV(RealDouble), RMin, RMax,
      Grid.Y.data()), "cg_coord_read(Y)");
    Check(cg_coord_read(File, 1, iGrid + 1, "CoordinateZ", CGNS_ENUMV(RealDouble), RMin, RMax,
      Grid.Z.data()), "cg_coord_read(Z)");
  }

  Check(cg_close(File), "cg_close(read)");
  return Data;

}

CgnsData ReadStructuredFiles(const std::vector<std::string> &Paths, size_t MaxGrids = 0) {

  CgnsData Data;
  bool HaveBaseName = false;

  for (const std::string &Path : Paths) {
    if (MaxGrids != 0 && Data.Grids.size() >= MaxGrids) {
      break;
    }

    CgnsData FileData = ReadStructuredFile(Path.c_str());
    if (!HaveBaseName) {
      Data.BaseName = FileData.BaseName;
      HaveBaseName = true;
    }
    for (GridData &Grid : FileData.Grids) {
      if (MaxGrids != 0 && Data.Grids.size() >= MaxGrids) {
        break;
      }
      Data.Grids.push_back(std::move(Grid));
    }
  }

  for (size_t iGrid = 0; iGrid < Data.Grids.size(); ++iGrid) {
    char ZoneName[32] = {};
    std::snprintf(ZoneName, sizeof(ZoneName), "Zone%04zu", iGrid + 1);
    Data.Grids[iGrid].ZoneName = ZoneName;
  }

  if (MaxGrids != 0 && Data.Grids.size() >= MaxGrids) {
    std::fprintf(stderr, "Grid count capped at %zu for this run.\n", MaxGrids);
  }

  return Data;

}

void PrintSummary(const char *Label, const char *Path, const CgnsData &Data) {

  std::printf("%s: %s\n", Label, Path);
  std::printf("  Base: %s\n", Data.BaseName.c_str());
  for (size_t iGrid = 0; iGrid < Data.Grids.size(); ++iGrid) {
    const GridData &Grid = Data.Grids[iGrid];
    std::printf("  Zone %zu: %s\n", iGrid + 1, Grid.ZoneName.c_str());
    long long Count = NumPoints(Grid.Size);
    std::printf("    Size: (%d, %d, %d)\n", Grid.Size[0], Grid.Size[1], Grid.Size[2]);
    std::printf("    First point: (%.1f, %.1f, %.1f)\n", Grid.X[0], Grid.Y[0], Grid.Z[0]);
    std::printf("    Last point:  (%.1f, %.1f, %.1f)\n", Grid.X[(size_t)Count - 1],
      Grid.Y[(size_t)Count - 1], Grid.Z[(size_t)Count - 1]);
  }

}

void PrintExceptionChain(const std::exception &Exception, int Indent = 0) {
  for (int i = 0; i < Indent; ++i) {
    std::fprintf(stderr, " ");
  }
  std::fprintf(stderr, "%s\n", Exception.what());

  try {
    std::rethrow_if_nested(Exception);
  } catch (const std::exception &NestedException) {
    PrintExceptionChain(NestedException, Indent + 2);
  } catch (...) {
    for (int i = 0; i < Indent + 2; ++i) {
      std::fprintf(stderr, " ");
    }
    std::fprintf(stderr, "<unknown nested exception>\n");
  }

}

}

int main(int argc, char **argv) {

  MPI_Init(&argc, &argv);

  int WorldRank;
  MPI_Comm_rank(MPI_COMM_WORLD, &WorldRank);

  try {
    RunOptions Options = ParseArguments(argc, argv);

    {
      CgnsData InputData = ReadStructuredFiles(Options.InputPaths, Options.MaxGrids);
      ConfigureOverkitDomain(InputData, MPI_COMM_WORLD, Options.StateOutputPath.c_str());

      if (WorldRank == 0) {
        for (const std::string &Path : Options.InputPaths) {
          std::printf("Input file: %s\n", Path.c_str());
        }
        PrintSummary("Combined input", (Options.InputPaths.size() == 1 ? Options.InputPaths[0].c_str() : "(multiple files)"), InputData);
        std::printf("Processed existing CGNS files for overlap handling using the third-party CGNS library.\n");
      }
    }

  } catch (const std::exception &Exception) {
    MPI_Barrier(MPI_COMM_WORLD);
    if (WorldRank == 0) {
      std::fprintf(stderr, "Encountered exception:\n");
      PrintExceptionChain(Exception);
      std::fflush(stderr);
    }
  } catch (...) {
    MPI_Barrier(MPI_COMM_WORLD);
    if (WorldRank == 0) {
      std::fprintf(stderr, "Encountered unknown exception.\n");
      std::fflush(stderr);
    }
  }

  MPI_Finalize();
  return 0;

}

#else

int main(int argc, char **argv) {
  (void)argc;
  (void)argv;

  MPI_Init(&argc, &argv);
  int WorldRank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &WorldRank);
  if (WorldRank == 0) {
    std::fprintf(stderr, "CGNS support is not enabled in this build.\n");
  }
  MPI_Finalize();
  return 1;
}

#endif