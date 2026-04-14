// Copyright (c) 2026 Matthew J. Smith and Overkit contributors
// License: MIT (http://opensource.org/licenses/MIT)

#include <cgnslib.h>

#include <overkit.hpp>

#include <mpi.h>

#include <array>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#ifdef OVK_HAVE_CGNS

namespace {

constexpr int NumDims = 3;
constexpr int NumGrids = 2;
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
  std::array<GridData, NumGrids> Grids;
};

struct ActiveBounds {
  GridSize Begin = {{0,0,0}};
  GridSize End = {{0,0,0}};
};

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
  std::string OutputPath = "cgns-minimal-output.cgns";
  std::string StateOutputPath = "cgns-minimal-state.cgns";
  std::string CutGridOutputPath = "cgns-minimal-cut.cgns";
};

void PrintUsage() {
  std::fprintf(stderr,
    "Usage: CGNSMinimal [--output output.cgns] [--state state.cgns] [--cut cut.cgns] input1.cgns [input2.cgns ...]\n");
}

RunOptions ParseArguments(int argc, char **argv) {
  RunOptions Options;

  for (int i = 1; i < argc; ++i) {
    std::string Arg = argv[i];
    if (Arg == "-h" || Arg == "--help") {
      PrintUsage();
      std::exit(0);
    } else if (Arg == "-o" || Arg == "--output") {
      if (i + 1 >= argc) {
        Fail("missing value for --output");
      }
      Options.OutputPath = argv[++i];
    } else if (Arg == "--state") {
      if (i + 1 >= argc) {
        Fail("missing value for --state");
      }
      Options.StateOutputPath = argv[++i];
    } else if (Arg == "--cut") {
      if (i + 1 >= argc) {
        Fail("missing value for --cut");
      }
      Options.CutGridOutputPath = argv[++i];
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

  return Options;
}

long long PointIndex(const GridSize &Size, int i, int j, int k) {
  return (long long)k * (long long)Size[1] * (long long)Size[0] +
    (long long)j * (long long)Size[0] + (long long)i;
}

bool IsBoundaryHole(const ovk::state_flags &Flags) {
  return (Flags & ovk::state_flags::BOUNDARY_HOLE) != ovk::state_flags::NONE;
}

ActiveBounds GetActiveBounds(const ovk::state &State) {

  const ovk::distributed_field<ovk::state_flags> &Flags = State.Flags();
  const ovk::range &LocalRange = State.Grid().LocalRange();

  ActiveBounds Bounds;
  Bounds.Begin = {{State.Grid().GlobalRange().End(0), State.Grid().GlobalRange().End(1),
    State.Grid().GlobalRange().End(2)}};
  Bounds.End = {{State.Grid().GlobalRange().Begin(0), State.Grid().GlobalRange().Begin(1),
    State.Grid().GlobalRange().Begin(2)}};

  bool FoundActive = false;
  for (int k = LocalRange.Begin(2); k < LocalRange.End(2); ++k) {
    for (int j = LocalRange.Begin(1); j < LocalRange.End(1); ++j) {
      for (int i = LocalRange.Begin(0); i < LocalRange.End(0); ++i) {
        if (IsBoundaryHole(Flags(i,j,k))) continue;
        FoundActive = true;
        if (i < Bounds.Begin[0]) Bounds.Begin[0] = i;
        if (j < Bounds.Begin[1]) Bounds.Begin[1] = j;
        if (k < Bounds.Begin[2]) Bounds.Begin[2] = k;
        if (i + 1 > Bounds.End[0]) Bounds.End[0] = i + 1;
        if (j + 1 > Bounds.End[1]) Bounds.End[1] = j + 1;
        if (k + 1 > Bounds.End[2]) Bounds.End[2] = k + 1;
      }
    }
  }

  if (!FoundActive) {
    Fail("cannot crop grid: no active points remain after boundary hole cutting");
  }

  for (int k = LocalRange.Begin(2); k < LocalRange.End(2); ++k) {
    for (int j = LocalRange.Begin(1); j < LocalRange.End(1); ++j) {
      for (int i = LocalRange.Begin(0); i < LocalRange.End(0); ++i) {
        bool Inside = i >= Bounds.Begin[0] && i < Bounds.End[0] &&
          j >= Bounds.Begin[1] && j < Bounds.End[1] &&
          k >= Bounds.Begin[2] && k < Bounds.End[2];
        bool Hole = IsBoundaryHole(Flags(i,j,k));
        if (Inside && Hole) {
          Fail("cannot crop grid: active bounds contain boundary-hole points; structured export would be ambiguous");
        }
      }
    }
  }

  return Bounds;

}

GridData CropGridToActiveBounds(const GridData &Input, const ovk::state &State) {

  ActiveBounds Bounds = GetActiveBounds(State);

  GridData Output;
  Output.ZoneName = Input.ZoneName + "_Cut";
  Output.Size = {{
    Bounds.End[0] - Bounds.Begin[0],
    Bounds.End[1] - Bounds.Begin[1],
    Bounds.End[2] - Bounds.Begin[2]
  }};

  long long Count = NumPoints(Output.Size);
  Output.X.resize((size_t)Count);
  Output.Y.resize((size_t)Count);
  Output.Z.resize((size_t)Count);

  int iPoint = 0;
  for (int k = Bounds.Begin[2]; k < Bounds.End[2]; ++k) {
    for (int j = Bounds.Begin[1]; j < Bounds.End[1]; ++j) {
      for (int i = Bounds.Begin[0]; i < Bounds.End[0]; ++i, ++iPoint) {
        long long SourcePoint = PointIndex(Input.Size, i, j, k);
        Output.X[iPoint] = Input.X[(size_t)SourcePoint];
        Output.Y[iPoint] = Input.Y[(size_t)SourcePoint];
        Output.Z[iPoint] = Input.Z[(size_t)SourcePoint];
      }
    }
  }

  return Output;

}

CgnsData MakeCutGridData(const CgnsData &Input, const ovk::state_component &StateComponent) {

  CgnsData Output;
  Output.BaseName = Input.BaseName + "_Cut";
  for (int iGrid = 0; iGrid < NumGrids; ++iGrid) {
    Output.Grids[iGrid] = CropGridToActiveBounds(Input.Grids[iGrid], StateComponent.State(iGrid + 1));
  }
  return Output;

}

GridData MakeGridData(const std::string &ZoneName, const GridSize &Size, double XOffset,
  double YOffset, double ZOffset) {

  GridData Data;
  Data.ZoneName = ZoneName;
  Data.Size = Size;

  long long Count = NumPoints(Size);
  Data.X.resize((size_t)Count);
  Data.Y.resize((size_t)Count);
  Data.Z.resize((size_t)Count);

  int iPoint = 0;
  for (int k = 0; k < Size[2]; ++k) {
    for (int j = 0; j < Size[1]; ++j) {
      for (int i = 0; i < Size[0]; ++i, ++iPoint) {
        Data.X[iPoint] = static_cast<double>(i) + XOffset;
        Data.Y[iPoint] = static_cast<double>(j) + YOffset;
        Data.Z[iPoint] = static_cast<double>(k) + ZOffset;
      }
    }
  }

  return Data;

}

CgnsData MakeInputData() {

  CgnsData Data;
  Data.BaseName = "Base";
  Data.Grids[0] = MakeGridData("Left", {{10,8,6}}, 0.0, 0.0, 0.0);
  Data.Grids[1] = MakeGridData("Right", {{60,4,4}}, 2.0, 1.0, 1.0);

  return Data;

}

CgnsData TransformData(const CgnsData &Input) {

  CgnsData Output = Input;
  for (int iGrid = 0; iGrid < NumGrids; ++iGrid) {
    long long Count = NumPoints(Input.Grids[iGrid].Size);
    for (long long iPoint = 0; iPoint < Count; ++iPoint) {
      Output.Grids[iGrid].X[iPoint] = Input.Grids[iGrid].X[iPoint] + 0.1;
      Output.Grids[iGrid].Y[iPoint] = Input.Grids[iGrid].Y[iPoint] + 0.2;
      Output.Grids[iGrid].Z[iPoint] = Input.Grids[iGrid].Z[iPoint] + 0.05;
    }
  }
  return Output;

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

  Check(cg_open(Path, CG_MODE_WRITE, &File), "cg_open(state write)");
  Check(cg_base_write(File, Data.BaseName.c_str(), NumDims, NumDims, &Base), "cg_base_write");

  for (int iGrid = 0; iGrid < NumGrids; ++iGrid) {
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
    std::vector<int> StateFlags((size_t)NumPoints(Grid.Size));

    int iPoint = 0;
    for (int k = LocalRange.Begin(2); k < LocalRange.End(2); ++k) {
      for (int j = LocalRange.Begin(1); j < LocalRange.End(1); ++j) {
        for (int i = LocalRange.Begin(0); i < LocalRange.End(0); ++i, ++iPoint) {
          StateFlags[iPoint] = static_cast<int>(Flags(i,j,k));
        }
      }
    }

    Check(cg_field_write(File, Base, Zone, Sol, CGNS_ENUMV(Integer), "StateFlags",
      StateFlags.data(), &Field), "cg_field_write(StateFlags)");
  }

  Check(cg_close(File), "cg_close(state write)");

}

void WriteStructuredFile(const char *Path, const CgnsData &Data);

void WriteCutGridFile(const char *Path, const CgnsData &Data,
  const ovk::state_component &StateComponent) {

  std::fprintf(stderr, "Writing BOUNDARY_HOLE-cut CGNS file: %s\n", Path);
  CgnsData CutData = MakeCutGridData(Data, StateComponent);
  WriteStructuredFile(Path, CutData);

}

void ConfigureOverkitDomain(const CgnsData &Data, MPI_Comm Comm, const char *StateOutputPath,
  const char *CutGridOutputPath) {

  auto Context = std::make_shared<ovk::context>(ovk::CreateContext(ovk::context::params()
    .SetComm(Comm)
    .SetStatusLoggingThreshold(0)
  ));

  ovk::domain Domain = ovk::CreateDomain(Context, ovk::domain::params()
    .SetDimension(3)
    .SetComm(Comm)
  );

  ovk::array<int> GridIDs;
  GridIDs.Append(1);
  GridIDs.Append(2);

  ovk::array<ovk::optional<ovk::grid::params>> MaybeGridParams;
  for (int iGrid = 0; iGrid < NumGrids; ++iGrid) {
    ovk::range GlobalRange = ovk::MakeEmptyRange(3);
    GlobalRange.Begin(0) = 0;
    GlobalRange.End(0) = Data.Grids[iGrid].Size[0];
    GlobalRange.Begin(1) = 0;
    GlobalRange.End(1) = Data.Grids[iGrid].Size[1];
    GlobalRange.Begin(2) = 0;
    GlobalRange.End(2) = Data.Grids[iGrid].Size[2];
    MaybeGridParams.Append(ovk::optional<ovk::grid::params>(Domain.MakeGridParams()
      .SetName(Data.Grids[iGrid].ZoneName)
      .SetComm(Comm)
      .SetGlobalRange(GlobalRange)
      .SetLocalRange(GlobalRange)
      .SetPeriodic(ovk::MakeUniformTuple<bool>(3, false))
      .SetPeriodicStorage(ovk::periodic_storage::UNIQUE)
    ));
  }

  Domain.CreateGrids(GridIDs, MaybeGridParams);

  constexpr int GEOMETRY_ID = 1;
  constexpr int STATE_ID = 2;
  constexpr int OVERLAP_ID = 3;
  constexpr int CONNECTIVITY_ID = 4;

  Domain.CreateComponent<ovk::geometry_component>(GEOMETRY_ID);
  Domain.CreateComponent<ovk::state_component>(STATE_ID);
  Domain.CreateComponent<ovk::overlap_component>(OVERLAP_ID);
  Domain.CreateComponent<ovk::connectivity_component>(CONNECTIVITY_ID);

  auto GeometryComponentHandle = Domain.EditComponent<ovk::geometry_component>(GEOMETRY_ID);
  ovk::geometry_component &GeometryComponent = *GeometryComponentHandle;

  auto StateComponentHandle = Domain.EditComponent<ovk::state_component>(STATE_ID);
  ovk::state_component &StateComponent = *StateComponentHandle;
  FillGridGeometryAndState(GeometryComponent, StateComponent, 1, Data.Grids[0]);
  FillGridGeometryAndState(GeometryComponent, StateComponent, 2, Data.Grids[1]);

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

  Assembler.Assemble();

  auto &OverlapComponent = Domain.Component<ovk::overlap_component>(OVERLAP_ID);
  auto &ConnectivityComponent = Domain.Component<ovk::connectivity_component>(CONNECTIVITY_ID);

  if (OverlapComponent.OverlapCount() == 0) {
    Fail("overlap detection: no overlaps were detected");
  }
  if (ConnectivityComponent.ConnectivityCount() == 0) {
    Fail("overlap detection: no connectivities were detected");
  }

  std::printf("Overkit domain configured for two overlapping grids with geometry, state, overlap, and connectivity.\n");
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

  PrintStateFlagSummary(StateComponent, 1, Data.Grids[0].ZoneName.c_str());
  PrintStateFlagSummary(StateComponent, 2, Data.Grids[1].ZoneName.c_str());
  PrintReceiverSelectionSummary(StateComponent, 1, Data.Grids[0].ZoneName.c_str());
  PrintReceiverSelectionSummary(StateComponent, 2, Data.Grids[1].ZoneName.c_str());
  PrintDonorSelectionSummary(ConnectivityComponent, 1, Data.Grids[0].ZoneName.c_str());
  PrintDonorSelectionSummary(ConnectivityComponent, 2, Data.Grids[1].ZoneName.c_str());

  WriteStateResultFile(StateOutputPath, Data, StateComponent);
  WriteCutGridFile(CutGridOutputPath, Data, StateComponent);

}

void WriteStructuredFile(const char *Path, const CgnsData &Data) {

  std::fprintf(stderr, "Writing CGNS file: %s\n", Path);

  int File = 0;
  int Base = 0;
  int Zone = 0;
  int Coord = 0;

  Check(cg_open(Path, CG_MODE_WRITE, &File), "cg_open(write)");
  Check(cg_base_write(File, Data.BaseName.c_str(), NumDims, NumDims, &Base), "cg_base_write");

  for (int iGrid = 0; iGrid < NumGrids; ++iGrid) {
    const GridData &Grid = Data.Grids[iGrid];
    const cgsize_t ZoneSize[3][3] = {
      {Grid.Size[0], Grid.Size[1], Grid.Size[2]},
      {Grid.Size[0] - 1, Grid.Size[1] - 1, Grid.Size[2] - 1},
      {Grid.Size[0], Grid.Size[1], Grid.Size[2]}
    };
    Check(cg_zone_write(File, Base, Data.Grids[iGrid].ZoneName.c_str(),
      reinterpret_cast<const cgsize_t *>(ZoneSize), CGNS_ENUMV(Structured), &Zone),
      "cg_zone_write");

    Check(cg_coord_write(File, Base, Zone, CGNS_ENUMV(RealDouble), "CoordinateX",
      Data.Grids[iGrid].X.data(), &Coord), "cg_coord_write(X)");
    Check(cg_coord_write(File, Base, Zone, CGNS_ENUMV(RealDouble), "CoordinateY",
      Data.Grids[iGrid].Y.data(), &Coord), "cg_coord_write(Y)");
    Check(cg_coord_write(File, Base, Zone, CGNS_ENUMV(RealDouble), "CoordinateZ",
      Data.Grids[iGrid].Z.data(), &Coord), "cg_coord_write(Z)");
  }

  Check(cg_close(File), "cg_close(write)");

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
  if (NumZones < NumGrids) {
    Fail("cg_nzones: file has fewer than two zones");
  }

  Data.BaseName = BaseName;

  for (int iGrid = 0; iGrid < NumGrids; ++iGrid) {
    Check(cg_zone_read(File, 1, iGrid + 1, ZoneName, ZoneSize), "cg_zone_read");
    Check(cg_ncoords(File, 1, iGrid + 1, &NumCoords), "cg_ncoords");
    if (NumCoords < 3) {
      Fail("cg_ncoords: expected at least 3 coordinate arrays");
    }

    GridData &Grid = Data.Grids[iGrid];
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

CgnsData ReadStructuredFiles(const std::vector<std::string> &Paths) {

  CgnsData Data;
  bool HaveBaseName = false;

  for (const std::string &Path : Paths) {
    CgnsData FileData = ReadStructuredFile(Path.c_str());
    if (!HaveBaseName) {
      Data.BaseName = FileData.BaseName;
      HaveBaseName = true;
    }
    for (GridData &Grid : FileData.Grids) {
      Data.Grids.push_back(std::move(Grid));
    }
  }

  return Data;

}

void PrintSummary(const char *Label, const char *Path, const CgnsData &Data) {

  std::printf("%s: %s\n", Label, Path);
  std::printf("  Base: %s\n", Data.BaseName.c_str());
  for (int iGrid = 0; iGrid < NumGrids; ++iGrid) {
    const GridData &Grid = Data.Grids[iGrid];
    std::printf("  Zone %d: %s\n", iGrid + 1, Grid.ZoneName.c_str());
    long long Count = NumPoints(Grid.Size);
    std::printf("    Size: (%d, %d, %d)\n", Grid.Size[0], Grid.Size[1], Grid.Size[2]);
    std::printf("    First point: (%.1f, %.1f, %.1f)\n", Grid.X[0], Grid.Y[0], Grid.Z[0]);
    std::printf("    Last point:  (%.1f, %.1f, %.1f)\n", Grid.X[(size_t)Count - 1],
      Grid.Y[(size_t)Count - 1], Grid.Z[(size_t)Count - 1]);
  }

}

}

int main(int argc, char **argv) {

  MPI_Init(&argc, &argv);

  int WorldRank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &WorldRank);

  RunOptions Options = ParseArguments(argc, argv);

  {
    CgnsData InputData = ReadStructuredFiles(Options.InputPaths);
    ConfigureOverkitDomain(InputData, MPI_COMM_WORLD, Options.StateOutputPath.c_str(),
      Options.CutGridOutputPath.c_str());
    WriteStructuredFile(Options.OutputPath.c_str(), InputData);

    if (WorldRank == 0) {
      for (const std::string &Path : Options.InputPaths) {
        std::printf("Input file: %s\n", Path.c_str());
      }
      PrintSummary("Combined input", (Options.InputPaths.size() == 1 ? Options.InputPaths[0].c_str() : "(multiple files)"), InputData);
      PrintSummary("Output", Options.OutputPath.c_str(), InputData);
      std::printf("Processed existing CGNS files for overlap handling using the third-party CGNS library.\n");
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