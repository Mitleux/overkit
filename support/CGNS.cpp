// Copyright (c) 2026 Matthew J. Smith and Overkit contributors
// License: MIT (http://opensource.org/licenses/MIT)

#include "support/CGNS.hpp"

#ifdef OVK_HAVE_CGNS

#include <ovk/core/Array.hpp>
#include <ovk/core/Debug.hpp>
#include <ovk/core/Exception.hpp>
#include <ovk/core/Global.hpp>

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

}

#endif