// Copyright (c) 2026 Matthew J. Smith and Overkit contributors
// License: MIT (http://opensource.org/licenses/MIT)

#include "support/CGNS.hpp"

#ifdef OVK_HAVE_CGNS

#include <ovk/core/Array.hpp>
#include <ovk/core/Cart.hpp>
#include <ovk/core/Debug.hpp>
#include <ovk/core/Exception.hpp>
#include <ovk/core/Global.hpp>
#include <ovk/core/Domain.hpp>
#include <ovk/core/Optional.hpp>
#include <ovk/core/Range.hpp>
#include <ovk/core/Tuple.hpp>

#include <cstdio>
#include <utility>

namespace support {

cgns::cgns(std::string &&Path, ovk::comm &&Comm, ovk::array<cgns_base_meta> &&Bases,
  ovk::array<cgns_zone_meta> &&Zones, ovk::array<cgns_attribute_meta> &&Attributes):
  Path_(std::move(Path)),
  Comm_(std::move(Comm)),
  Bases_(std::move(Bases)),
  Zones_(std::move(Zones)),
  Attributes_(std::move(Attributes))
{}

cgns cgns::internal_Create(std::string &&Path, ovk::comm_view Comm,
  ovk::array<cgns_base_meta> &&Bases, ovk::array<cgns_zone_meta> &&Zones,
  ovk::array<cgns_attribute_meta> &&Attributes) {

  if (Path == "") {
    throw cgns_file_create_error(Path);
  }

  std::FILE *File = std::fopen(Path.c_str(), "wb");
  if (!File) {
    throw cgns_file_create_error(Path);
  }
  std::fclose(File);

  return {std::move(Path), ovk::DuplicateComm(Comm), std::move(Bases), std::move(Zones),
    std::move(Attributes)};

}

cgns CreateCGNS(std::string Path, ovk::comm_view Comm, ovk::array<cgns_base_meta> Bases,
  ovk::array<cgns_zone_meta> Zones, ovk::array<cgns_attribute_meta> Attributes) {
  return cgns::internal_Create(std::move(Path), Comm, std::move(Bases), std::move(Zones),
    std::move(Attributes));
}

ovk::optional<cgns> CreateCGNS(std::string Path, ovk::comm_view Comm,
  ovk::array<cgns_base_meta> Bases, ovk::array<cgns_zone_meta> Zones,
  ovk::array<cgns_attribute_meta> Attributes, captured_cgns_error &Error) {

  Error.Reset();
  ovk::optional<cgns> MaybeCGNS;

  try {
    MaybeCGNS = cgns::internal_Create(std::move(Path), Comm, std::move(Bases), std::move(Zones),
      std::move(Attributes));
  } catch (const cgns_error &CreateError) {
    Error = CreateError.Capture();
  }

  return MaybeCGNS;

}

cgns cgns::internal_Open(std::string &&Path, ovk::comm_view Comm) {

  if (Path == "") {
    throw cgns_file_open_error(Path);
  }

  std::FILE *File = std::fopen(Path.c_str(), "rb");
  if (!File) {
    throw cgns_file_open_error(Path);
  }
  std::fclose(File);

  return {std::move(Path), ovk::DuplicateComm(Comm), {}, {}, {}};

}

cgns OpenCGNS(std::string Path, ovk::comm_view Comm) {
  return cgns::internal_Open(std::move(Path), Comm);
}

ovk::optional<cgns> OpenCGNS(std::string Path, ovk::comm_view Comm, captured_cgns_error &Error) {

  Error.Reset();
  ovk::optional<cgns> MaybeCGNS;

  try {
    MaybeCGNS = cgns::internal_Open(std::move(Path), Comm);
  } catch (const cgns_error &OpenError) {
    Error = OpenError.Capture();
  }

  return MaybeCGNS;

}

ovk::range MakeCGNSZoneRange(const cgns_zone_meta &Zone, int NumDims) {

  OVK_DEBUG_ASSERT(NumDims == 2 || NumDims == 3, "Invalid dimension.");

  ovk::range ZoneRange = ovk::MakeEmptyRange(NumDims);
  for (int iDim = 0; iDim < NumDims; ++iDim) {
    ZoneRange.Begin(iDim) = 0;
    ZoneRange.End(iDim) = Zone.Size()(iDim);
  }
  return ZoneRange;

}

ovk::domain::params MakeCGNSDomainParams(const cgns_base_meta &Base, MPI_Comm Comm) {

  return ovk::domain::params().SetName(Base.Name()).SetDimension(Base.CellDimension()).SetComm(
    Comm);

}

ovk::grid::params MakeCGNSGridParams(const cgns_base_meta &Base, const cgns_zone_meta &Zone,
  MPI_Comm Comm) {

  int NumDims = Base.CellDimension();
  ovk::range GlobalRange = MakeCGNSZoneRange(Zone, NumDims);
  ovk::tuple<bool> Periodic = ovk::MakeUniformTuple<bool>(NumDims, false);

  return ovk::grid::params().SetName(Zone.Name()).SetDimension(NumDims).SetComm(Comm).SetGlobalRange(
    GlobalRange).SetLocalRange(GlobalRange).SetPeriodic(Periodic).SetPeriodicStorage(
    ovk::periodic_storage::UNIQUE);

}

ovk::array<cgns_base_meta> MakeCGNSBases(const ovk::domain &Domain) {

  ovk::array<cgns_base_meta> Bases;
  Bases.Append(cgns_base_meta(Domain.Name(), Domain.Dimension(), Domain.Dimension()));
  return Bases;

}

ovk::array<cgns_zone_meta> MakeCGNSZones(const ovk::domain &Domain) {

  ovk::array<cgns_zone_meta> Zones;
  for (int GridID : Domain.GridIDs()) {
    const ovk::grid_info &GridInfo = Domain.GridInfo(GridID);
    ovk::tuple<int> Size = ovk::MakeUniformTuple<int>(Domain.Dimension(), 1, 1);
    for (int iDim = 0; iDim < Domain.Dimension(); ++iDim) {
      Size(iDim) = GridInfo.GlobalRange().Size(iDim);
    }
    Zones.Append(cgns_zone_meta(GridInfo.Name(), Size));
  }
  return Zones;

}

ovk::domain CreateDomainFromCGNS(std::shared_ptr<ovk::context> Context, const cgns &CGNS) {

  OVK_DEBUG_ASSERT(Context, "Invalid context.");

  if (CGNS.Bases().Count() == 0) {
    throw cgns_invalid_data_error();
  }

  const cgns_base_meta &Base = CGNS.Bases()(0);
  ovk::domain Domain = ovk::CreateDomain(std::move(Context), MakeCGNSDomainParams(Base,
    CGNS.Comm()));

  for (int iZone = 0; iZone < CGNS.Zones().Count(); ++iZone) {
    Domain.CreateGrid(iZone, ovk::optional<ovk::grid::params>(MakeCGNSGridParams(Base,
      CGNS.Zones()(iZone), CGNS.Comm())));
  }

  return Domain;

}

cgns CreateCGNSFromDomain(std::string Path, ovk::comm_view Comm, const ovk::domain &Domain) {

  ovk::array<cgns_base_meta> Bases = MakeCGNSBases(Domain);
  ovk::array<cgns_zone_meta> Zones = MakeCGNSZones(Domain);
  ovk::array<cgns_attribute_meta> Attributes;
  return cgns::internal_Create(std::move(Path), Comm, std::move(Bases), std::move(Zones),
    std::move(Attributes));

}

}

#endif