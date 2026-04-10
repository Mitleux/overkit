// Copyright (c) 2026 Matthew J. Smith and Overkit contributors
// License: MIT (http://opensource.org/licenses/MIT)

#ifndef OVK_SUPPORT_CGNS_C_H_LOADED
#define OVK_SUPPORT_CGNS_C_H_LOADED

#include <support/CGNS.h>

#include <mpi.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifdef OVK_HAVE_CGNS

struct support_cgns_base_meta;
typedef struct support_cgns_base_meta support_cgns_base_meta;

struct support_cgns_zone_meta;
typedef struct support_cgns_zone_meta support_cgns_zone_meta;

struct support_cgns_attribute_meta;
typedef struct support_cgns_attribute_meta support_cgns_attribute_meta;

struct support_cgns;
typedef struct support_cgns support_cgns;

void support_CreateCGNSBaseMeta(support_cgns_base_meta **Base, const char *Name, int CellDimension,
  int PhysicalDimension);
void support_DestroyCGNSBaseMeta(support_cgns_base_meta **Base);

void support_GetCGNSBaseMetaName(const support_cgns_base_meta *Base, char *Name);
void support_GetCGNSBaseMetaCellDimension(const support_cgns_base_meta *Base, int *CellDimension);
void support_GetCGNSBaseMetaPhysicalDimension(const support_cgns_base_meta *Base, int *PhysicalDimension);

void support_CreateCGNSZoneMeta(support_cgns_zone_meta **Zone, const char *Name, const int *Size);
void support_DestroyCGNSZoneMeta(support_cgns_zone_meta **Zone);

void support_GetCGNSZoneMetaName(const support_cgns_zone_meta *Zone, char *Name);
void support_GetCGNSZoneMetaSize(const support_cgns_zone_meta *Zone, int *Size);

void support_CreateCGNSAttributeMeta(support_cgns_attribute_meta **Attribute, const char *Name,
  support_cgns_attribute_type Type);
void support_DestroyCGNSAttributeMeta(support_cgns_attribute_meta **Attribute);

void support_GetCGNSAttributeMetaName(const support_cgns_attribute_meta *Attribute, char *Name);
void support_GetCGNSAttributeMetaType(const support_cgns_attribute_meta *Attribute,
  support_cgns_attribute_type *Type);

void support_CreateCGNS(support_cgns **CGNS, const char *Path, MPI_Comm Comm, int NumBases,
  support_cgns_base_meta **Bases, int NumZones, support_cgns_zone_meta **Zones, int NumAttributes,
  support_cgns_attribute_meta **Attributes, support_cgns_error *Error);
void support_OpenCGNS(support_cgns **CGNS, const char *Path, MPI_Comm Comm, support_cgns_error *Error);
void support_CloseCGNS(support_cgns **CGNS);

void support_GetCGNSPath(const support_cgns *CGNS, char *Path);
void support_GetCGNSComm(const support_cgns *CGNS, MPI_Comm *Comm);
int support_GetCGNSBaseCount(const support_cgns *CGNS);
void support_GetCGNSBase(const support_cgns *CGNS, int Index, const support_cgns_base_meta **Base);
int support_GetCGNSZoneCount(const support_cgns *CGNS);
void support_GetCGNSZone(const support_cgns *CGNS, int Index, const support_cgns_zone_meta **Zone);
int support_GetCGNSAttributeCount(const support_cgns *CGNS);
void support_GetCGNSAttribute(const support_cgns *CGNS, int Index,
  const support_cgns_attribute_meta **Attribute);

#endif

#ifdef __cplusplus
}
#endif

#endif