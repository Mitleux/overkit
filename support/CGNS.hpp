// Copyright (c) 2026 Matthew J. Smith and Overkit contributors
// License: MIT (http://opensource.org/licenses/MIT)

#ifndef OVK_SUPPORT_CGNS_HPP_LOADED
#define OVK_SUPPORT_CGNS_HPP_LOADED

#include <support/CGNS.h>

#ifdef OVK_HAVE_CGNS

#include <ovk/core/Global.hpp>
#include <ovk/core/Tuple.hpp>
#include <ovk/core/Exception.hpp>
#include <ovk/core/Debug.hpp>
#include <ovk/core/Optional.hpp>
#include <ovk/core/Comm.hpp>
#include <ovk/core/Array.hpp>
#include <ovk/core/Cart.hpp>
#include <ovk/core/Context.hpp>
#include <ovk/core/Domain.hpp>
#include <ovk/core/Grid.hpp>
#include <ovk/core/Range.hpp>

#include <mpi.h>

#include <stdexcept>
#include <type_traits>
#include <memory>
#include <string>
#include <utility>

namespace support {

enum class cgns_error_code : typename std::underlying_type<support_cgns_error>::type {
  NONE = SUPPORT_CGNS_ERROR_NONE,
  FILE_CREATE = SUPPORT_CGNS_ERROR_FILE_CREATE,
  FILE_OPEN = SUPPORT_CGNS_ERROR_FILE_OPEN,
  FILE_READ = SUPPORT_CGNS_ERROR_FILE_READ,
  FILE_WRITE = SUPPORT_CGNS_ERROR_FILE_WRITE,
  INVALID_DATA = SUPPORT_CGNS_ERROR_INVALID_DATA
};

class cgns_error;

using captured_cgns_error = ovk::core::captured_exception<cgns_error>;

}

namespace ovk {
namespace core {
template <> struct exception_traits<support::cgns_error> {
  using code_type = support::cgns_error_code;
  using underlying_type = typename std::underlying_type<support::cgns_error_code>::type;
  static constexpr support::cgns_error_code SuccessCode = support::cgns_error_code::NONE;
  static support::captured_cgns_error CaptureFromCode(support::cgns_error_code Code);
  static support::cgns_error_code GetCode(const support::cgns_error &Error);
  static void SyncAuxData(support::cgns_error &Error, int Root, ovk::comm_view Comm);
};
}}

namespace support {

class cgns_error : public std::runtime_error {
public:
  cgns_error(cgns_error_code Code, const char *ErrorString):
    runtime_error(ErrorString),
    Code_(Code)
  {}

  virtual ~cgns_error() noexcept {}

  cgns_error_code Code() const { return Code_; }

  virtual captured_cgns_error Capture() const = 0;
  virtual void SyncAuxData(int Root, ovk::comm_view Comm) {}

private:
  cgns_error_code Code_;
};

class cgns_file_create_error : public cgns_error {
public:
  cgns_file_create_error():
    cgns_error(cgns_error_code::FILE_CREATE, "support::cgns_file_create_error")
  {}
  explicit cgns_file_create_error(std::string FilePath):
    cgns_file_create_error()
  {
    FilePath_ = std::move(FilePath);
  }
  virtual captured_cgns_error Capture() const override { return *this; }
  virtual void SyncAuxData(int Root, ovk::comm_view Comm) override {
    ovk::core::BroadcastString(FilePath_, Root, Comm);
  }
private:
  std::string FilePath_;
};

class cgns_file_open_error : public cgns_error {
public:
  cgns_file_open_error():
    cgns_error(cgns_error_code::FILE_OPEN, "support::cgns_file_open_error")
  {}
  explicit cgns_file_open_error(std::string FilePath):
    cgns_file_open_error()
  {
    FilePath_ = std::move(FilePath);
  }
  virtual captured_cgns_error Capture() const override { return *this; }
  virtual void SyncAuxData(int Root, ovk::comm_view Comm) override {
    ovk::core::BroadcastString(FilePath_, Root, Comm);
  }
private:
  std::string FilePath_;
};

class cgns_file_read_error : public cgns_error {
public:
  cgns_file_read_error():
    cgns_error(cgns_error_code::FILE_READ, "support::cgns_file_read_error")
  {}
  explicit cgns_file_read_error(std::string FilePath):
    cgns_file_read_error()
  {
    FilePath_ = std::move(FilePath);
  }
  virtual captured_cgns_error Capture() const override { return *this; }
  virtual void SyncAuxData(int Root, ovk::comm_view Comm) override {
    ovk::core::BroadcastString(FilePath_, Root, Comm);
  }
private:
  std::string FilePath_;
};

class cgns_file_write_error : public cgns_error {
public:
  cgns_file_write_error():
    cgns_error(cgns_error_code::FILE_WRITE, "support::cgns_file_write_error")
  {}
  explicit cgns_file_write_error(std::string FilePath):
    cgns_file_write_error()
  {
    FilePath_ = std::move(FilePath);
  }
  virtual captured_cgns_error Capture() const override { return *this; }
  virtual void SyncAuxData(int Root, ovk::comm_view Comm) override {
    ovk::core::BroadcastString(FilePath_, Root, Comm);
  }
private:
  std::string FilePath_;
};

class cgns_invalid_data_error : public cgns_error {
public:
  cgns_invalid_data_error():
    cgns_error(cgns_error_code::INVALID_DATA, "support::cgns_invalid_data_error")
  {}
  virtual captured_cgns_error Capture() const override { return *this; }
};

class cgns_base_meta {
public:
  cgns_base_meta(std::string Name, int CellDimension, int PhysicalDimension):
    Name_(std::move(Name)),
    CellDimension_(CellDimension),
    PhysicalDimension_(PhysicalDimension)
  {}
  const std::string &Name() const { return Name_; }
  int CellDimension() const { return CellDimension_; }
  int PhysicalDimension() const { return PhysicalDimension_; }
private:
  std::string Name_;
  int CellDimension_ = 0;
  int PhysicalDimension_ = 0;
};

class cgns_zone_meta {
public:
  cgns_zone_meta(std::string Name, const ovk::tuple<int> &Size):
    Name_(std::move(Name)),
    Size_(Size)
  {}
  const std::string &Name() const { return Name_; }
  const ovk::tuple<int> &Size() const { return Size_; }
private:
  std::string Name_;
  ovk::tuple<int> Size_;
};

class cgns_grid_meta {
public:
  cgns_grid_meta(std::string Name, const ovk::tuple<int> &Size):
    Name_(std::move(Name)),
    Size_(Size)
  {}

  const std::string &Name() const { return Name_; }
  const ovk::tuple<int> &Size() const { return Size_; }

private:
  std::string Name_;
  ovk::tuple<int> Size_;
};

enum class cgns_attribute_type : typename std::underlying_type<support_cgns_attribute_type>::type {
  INT = SUPPORT_CGNS_ATTRIBUTE_TYPE_INT,
  LONG_LONG = SUPPORT_CGNS_ATTRIBUTE_TYPE_LONG_LONG,
  DOUBLE = SUPPORT_CGNS_ATTRIBUTE_TYPE_DOUBLE
};

class cgns_attribute_meta {
public:
  cgns_attribute_meta(std::string Name, cgns_attribute_type Type):
    Name_(std::move(Name)),
    Type_(Type)
  {}

  const std::string &Name() const { return Name_; }
  cgns_attribute_type Type() const { return Type_; }

private:
  std::string Name_;
  cgns_attribute_type Type_;
};

class cgns {

public:

  cgns() = default;

  explicit operator bool() const { return Path_ != ""; }

  cgns &Close() {
    *this = cgns();
    return *this;
  }

  const std::string &Path() const { return Path_; }
  const ovk::comm &Comm() const { return Comm_; }
  const ovk::array<cgns_base_meta> &Bases() const { return Bases_; }
  const ovk::array<cgns_zone_meta> &Zones() const { return Zones_; }
  const ovk::array<cgns_attribute_meta> &Attributes() const { return Attributes_; }
  int BaseCount() const { return Bases_.Count(); }
  int ZoneCount() const { return Zones_.Count(); }
  int AttributeCount() const { return Attributes_.Count(); }
  const cgns_base_meta &Base(int Index) const { return Bases_(Index); }
  const cgns_zone_meta &Zone(int Index) const { return Zones_(Index); }
  const cgns_attribute_meta &Attribute(int Index) const { return Attributes_(Index); }

  static cgns internal_Create(std::string &&Path, ovk::comm_view Comm,
    ovk::array<cgns_base_meta> &&Bases, ovk::array<cgns_zone_meta> &&Zones,
    ovk::array<cgns_attribute_meta> &&Attributes);

  static cgns internal_Open(std::string &&Path, ovk::comm_view Comm);

private:

  std::string Path_;
  ovk::comm Comm_;
  ovk::array<cgns_base_meta> Bases_;
  ovk::array<cgns_zone_meta> Zones_;
  ovk::array<cgns_attribute_meta> Attributes_;

  cgns(std::string &&Path, ovk::comm &&Comm, ovk::array<cgns_base_meta> &&Bases,
    ovk::array<cgns_zone_meta> &&Zones, ovk::array<cgns_attribute_meta> &&Attributes);

};

cgns CreateCGNS(std::string Path, ovk::comm_view Comm, ovk::array<cgns_base_meta> Bases,
  ovk::array<cgns_zone_meta> Zones, ovk::array<cgns_attribute_meta> Attributes);
ovk::optional<cgns> CreateCGNS(std::string Path, ovk::comm_view Comm,
  ovk::array<cgns_base_meta> Bases, ovk::array<cgns_zone_meta> Zones,
  ovk::array<cgns_attribute_meta> Attributes, captured_cgns_error &Error);

cgns OpenCGNS(std::string Path, ovk::comm_view Comm);
ovk::optional<cgns> OpenCGNS(std::string Path, ovk::comm_view Comm, captured_cgns_error &Error);

ovk::range MakeCGNSZoneRange(const cgns_zone_meta &Zone, int NumDims);
ovk::domain::params MakeCGNSDomainParams(const cgns_base_meta &Base, MPI_Comm Comm);
ovk::grid::params MakeCGNSGridParams(const cgns_base_meta &Base, const cgns_zone_meta &Zone,
  MPI_Comm Comm);
ovk::array<cgns_base_meta> MakeCGNSBases(const ovk::domain &Domain);
ovk::array<cgns_zone_meta> MakeCGNSZones(const ovk::domain &Domain);
ovk::domain CreateDomainFromCGNS(std::shared_ptr<ovk::context> Context, const cgns &CGNS);
cgns CreateCGNSFromDomain(std::string Path, ovk::comm_view Comm, const ovk::domain &Domain);

}

namespace ovk {
namespace core {
inline support::captured_cgns_error exception_traits<support::cgns_error>::CaptureFromCode(
  support::cgns_error_code Code) {
  switch (Code) {
  case support::cgns_error_code::FILE_CREATE:
    return support::cgns_file_create_error();
  case support::cgns_error_code::FILE_OPEN:
    return support::cgns_file_open_error();
  case support::cgns_error_code::FILE_READ:
    return support::cgns_file_read_error();
  case support::cgns_error_code::FILE_WRITE:
    return support::cgns_file_write_error();
  case support::cgns_error_code::INVALID_DATA:
    return support::cgns_invalid_data_error();
  default:
    OVK_DEBUG_ASSERT(false, "Unhandled enum value.");
    return {};
  }
}
inline support::cgns_error_code exception_traits<support::cgns_error>::GetCode(const
  support::cgns_error &Error) {
  return Error.Code();
}
inline void exception_traits<support::cgns_error>::SyncAuxData(support::cgns_error &Error, int Root,
  ovk::comm_view Comm) {
  Error.SyncAuxData(Root, Comm);
}
}}

#endif

#endif