// Copyright (c) 2026 Matthew J. Smith and Overkit contributors
// License: MIT (http://opensource.org/licenses/MIT)

#ifndef OVK_SUPPORT_CGNS_HPP_LOADED
#define OVK_SUPPORT_CGNS_HPP_LOADED

#include <support/CGNS.h>

#ifdef OVK_HAVE_CGNS

#include <ovk/core/Global.hpp>
#include <ovk/core/Tuple.hpp>

#include <stdexcept>
#include <type_traits>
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

class cgns_error : public std::runtime_error {
public:
  cgns_error(cgns_error_code Code, const char *ErrorString):
    runtime_error(ErrorString),
    Code_(Code)
  {}

  virtual ~cgns_error() noexcept {}

  cgns_error_code Code() const { return Code_; }

private:
  cgns_error_code Code_;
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

}

#endif

#endif