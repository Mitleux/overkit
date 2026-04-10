// Copyright (c) 2026 Matthew J. Smith and Overkit contributors
// License: MIT (http://opensource.org/licenses/MIT)

#ifndef OVK_SUPPORT_CGNS_H_LOADED
#define OVK_SUPPORT_CGNS_H_LOADED

#include <ovk/core/Global.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifdef OVK_HAVE_CGNS

#define OVK_HAVE_CGNS 1

typedef enum {
  SUPPORT_CGNS_ERROR_NONE = 0,
  SUPPORT_CGNS_ERROR_FILE_CREATE,
  SUPPORT_CGNS_ERROR_FILE_OPEN,
  SUPPORT_CGNS_ERROR_FILE_READ,
  SUPPORT_CGNS_ERROR_FILE_WRITE,
  SUPPORT_CGNS_ERROR_INVALID_DATA
} support_cgns_error;

typedef enum {
  SUPPORT_CGNS_ATTRIBUTE_TYPE_INT = 0,
  SUPPORT_CGNS_ATTRIBUTE_TYPE_LONG_LONG,
  SUPPORT_CGNS_ATTRIBUTE_TYPE_DOUBLE
} support_cgns_attribute_type;

#endif

#ifdef __cplusplus
}
#endif

#endif