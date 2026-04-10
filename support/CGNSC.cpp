// Copyright (c) 2026 Matthew J. Smith and Overkit contributors
// License: MIT (http://opensource.org/licenses/MIT)

#include "support/CGNSC.h"

#include "support/CGNS.hpp"

#include <ovk/core/Array.hpp>
#include <ovk/core/Debug.hpp>
#include <ovk/core/Global.hpp>

#include <algorithm>
#include <cstring>
#include <utility>

#ifdef __cplusplus
extern "C" {
#endif

#ifdef OVK_HAVE_CGNS

struct support_cgns_base_meta {};
struct support_cgns_zone_meta {};
struct support_cgns_attribute_meta {};
struct support_cgns {};

void support_CreateCGNSBaseMeta(support_cgns_base_meta **Base, const char *Name, int CellDimension,
  int PhysicalDimension) {

  OVK_DEBUG_ASSERT(Base, "Invalid base pointer.");

  auto BaseCPPPtr = new support::cgns_base_meta(Name, CellDimension, PhysicalDimension);
  *Base = reinterpret_cast<support_cgns_base_meta *>(BaseCPPPtr);

}

void support_DestroyCGNSBaseMeta(support_cgns_base_meta **Base) {

  OVK_DEBUG_ASSERT(Base, "Invalid base pointer.");
  OVK_DEBUG_ASSERT(*Base, "Invalid base pointer.");

  auto BaseCPPPtr = reinterpret_cast<support::cgns_base_meta *>(*Base);
  delete BaseCPPPtr;
  *Base = nullptr;

}

void support_GetCGNSBaseMetaName(const support_cgns_base_meta *Base, char *Name) {

  OVK_DEBUG_ASSERT(Base, "Invalid base pointer.");
  OVK_DEBUG_ASSERT(Name, "Invalid name pointer.");

  auto &BaseCPP = *reinterpret_cast<const support::cgns_base_meta *>(Base);
  std::strcpy(Name, BaseCPP.Name().c_str());

}

void support_GetCGNSBaseMetaCellDimension(const support_cgns_base_meta *Base, int *CellDimension) {

  OVK_DEBUG_ASSERT(Base, "Invalid base pointer.");
  OVK_DEBUG_ASSERT(CellDimension, "Invalid cell-dimension pointer.");

  auto &BaseCPP = *reinterpret_cast<const support::cgns_base_meta *>(Base);
  *CellDimension = BaseCPP.CellDimension();

}

void support_GetCGNSBaseMetaPhysicalDimension(const support_cgns_base_meta *Base, int *PhysicalDimension) {

  OVK_DEBUG_ASSERT(Base, "Invalid base pointer.");
  OVK_DEBUG_ASSERT(PhysicalDimension, "Invalid physical-dimension pointer.");

  auto &BaseCPP = *reinterpret_cast<const support::cgns_base_meta *>(Base);
  *PhysicalDimension = BaseCPP.PhysicalDimension();

}

void support_CreateCGNSZoneMeta(support_cgns_zone_meta **Zone, const char *Name, const int *Size) {

  OVK_DEBUG_ASSERT(Zone, "Invalid zone pointer.");

  auto ZoneCPPPtr = new support::cgns_zone_meta(Name, Size);
  *Zone = reinterpret_cast<support_cgns_zone_meta *>(ZoneCPPPtr);

}

void support_DestroyCGNSZoneMeta(support_cgns_zone_meta **Zone) {

  OVK_DEBUG_ASSERT(Zone, "Invalid zone pointer.");
  OVK_DEBUG_ASSERT(*Zone, "Invalid zone pointer.");

  auto ZoneCPPPtr = reinterpret_cast<support::cgns_zone_meta *>(*Zone);
  delete ZoneCPPPtr;
  *Zone = nullptr;

}

void support_GetCGNSZoneMetaName(const support_cgns_zone_meta *Zone, char *Name) {

  OVK_DEBUG_ASSERT(Zone, "Invalid zone pointer.");
  OVK_DEBUG_ASSERT(Name, "Invalid name pointer.");

  auto &ZoneCPP = *reinterpret_cast<const support::cgns_zone_meta *>(Zone);
  std::strcpy(Name, ZoneCPP.Name().c_str());

}

void support_GetCGNSZoneMetaSize(const support_cgns_zone_meta *Zone, int *Size) {

  OVK_DEBUG_ASSERT(Zone, "Invalid zone pointer.");
  OVK_DEBUG_ASSERT(Size, "Invalid size pointer.");

  auto &ZoneCPP = *reinterpret_cast<const support::cgns_zone_meta *>(Zone);
  for (int iDim = 0; iDim < ovk::MAX_DIMS; ++iDim) {
    Size[iDim] = ZoneCPP.Size()(iDim);
  }

}

void support_CreateCGNSAttributeMeta(support_cgns_attribute_meta **Attribute, const char *Name,
  support_cgns_attribute_type Type) {

  OVK_DEBUG_ASSERT(Attribute, "Invalid attribute pointer.");

  auto AttributeCPPPtr = new support::cgns_attribute_meta(Name,
    support::cgns_attribute_type(Type));
  *Attribute = reinterpret_cast<support_cgns_attribute_meta *>(AttributeCPPPtr);

}

void support_DestroyCGNSAttributeMeta(support_cgns_attribute_meta **Attribute) {

  OVK_DEBUG_ASSERT(Attribute, "Invalid attribute pointer.");
  OVK_DEBUG_ASSERT(*Attribute, "Invalid attribute pointer.");

  auto AttributeCPPPtr = reinterpret_cast<support::cgns_attribute_meta *>(*Attribute);
  delete AttributeCPPPtr;
  *Attribute = nullptr;

}

void support_GetCGNSAttributeMetaName(const support_cgns_attribute_meta *Attribute, char *Name) {

  OVK_DEBUG_ASSERT(Attribute, "Invalid attribute pointer.");
  OVK_DEBUG_ASSERT(Name, "Invalid name pointer.");

  auto &AttributeCPP = *reinterpret_cast<const support::cgns_attribute_meta *>(Attribute);
  std::strcpy(Name, AttributeCPP.Name().c_str());

}

void support_GetCGNSAttributeMetaType(const support_cgns_attribute_meta *Attribute,
  support_cgns_attribute_type *Type) {

  OVK_DEBUG_ASSERT(Attribute, "Invalid attribute pointer.");
  OVK_DEBUG_ASSERT(Type, "Invalid type pointer.");

  auto &AttributeCPP = *reinterpret_cast<const support::cgns_attribute_meta *>(Attribute);
  *Type = support_cgns_attribute_type(AttributeCPP.Type());

}

void support_CreateCGNS(support_cgns **CGNS, const char *Path, MPI_Comm Comm, int NumBases,
  support_cgns_base_meta **Bases, int NumZones, support_cgns_zone_meta **Zones, int NumAttributes,
  support_cgns_attribute_meta **Attributes, support_cgns_error *Error) {

  OVK_DEBUG_ASSERT(CGNS, "Invalid cgns pointer.");
  OVK_DEBUG_ASSERT(Bases, "Invalid bases pointer.");
  OVK_DEBUG_ASSERT(Zones, "Invalid zones pointer.");
  OVK_DEBUG_ASSERT(Attributes, "Invalid attributes pointer.");
  OVK_DEBUG_ASSERT(Error, "Invalid error pointer.");

  ovk::array<support::cgns_base_meta> BasesCPP;
  BasesCPP.Reserve(NumBases);
  for (int iBase = 0; iBase < NumBases; ++iBase) {
    auto BaseCPPPtr = reinterpret_cast<support::cgns_base_meta *>(Bases[iBase]);
    BasesCPP.Append(std::move(*BaseCPPPtr));
    delete BaseCPPPtr;
    Bases[iBase] = nullptr;
  }

  ovk::array<support::cgns_zone_meta> ZonesCPP;
  ZonesCPP.Reserve(NumZones);
  for (int iZone = 0; iZone < NumZones; ++iZone) {
    auto ZoneCPPPtr = reinterpret_cast<support::cgns_zone_meta *>(Zones[iZone]);
    ZonesCPP.Append(std::move(*ZoneCPPPtr));
    delete ZoneCPPPtr;
    Zones[iZone] = nullptr;
  }

  ovk::array<support::cgns_attribute_meta> AttributesCPP;
  AttributesCPP.Reserve(NumAttributes);
  for (int iAttribute = 0; iAttribute < NumAttributes; ++iAttribute) {
    auto AttributeCPPPtr = reinterpret_cast<support::cgns_attribute_meta *>(Attributes[iAttribute]);
    AttributesCPP.Append(std::move(*AttributeCPPPtr));
    delete AttributeCPPPtr;
    Attributes[iAttribute] = nullptr;
  }

  support::captured_cgns_error ErrorCPP;
  auto MaybeCGNSCPP = support::CreateCGNS(Path, Comm, std::move(BasesCPP), std::move(ZonesCPP),
    std::move(AttributesCPP), ErrorCPP);

  if (!ErrorCPP) {
    auto CGNSCPPPtr = new support::cgns(MaybeCGNSCPP.Release());
    *CGNS = reinterpret_cast<support_cgns *>(CGNSCPPPtr);
  } else {
    *CGNS = nullptr;
  }

  *Error = support_cgns_error(ErrorCPP.Code());

}

void support_OpenCGNS(support_cgns **CGNS, const char *Path, MPI_Comm Comm,
  support_cgns_error *Error) {

  OVK_DEBUG_ASSERT(CGNS, "Invalid cgns pointer.");
  OVK_DEBUG_ASSERT(Path, "Invalid path pointer.");
  OVK_DEBUG_ASSERT(Error, "Invalid error pointer.");

  support::captured_cgns_error ErrorCPP;
  auto MaybeCGNSCPP = support::OpenCGNS(Path, Comm, ErrorCPP);

  if (!ErrorCPP) {
    auto CGNSCPPPtr = new support::cgns(MaybeCGNSCPP.Release());
    *CGNS = reinterpret_cast<support_cgns *>(CGNSCPPPtr);
  } else {
    *CGNS = nullptr;
  }

  *Error = support_cgns_error(ErrorCPP.Code());

}

void support_CloseCGNS(support_cgns **CGNS) {

  OVK_DEBUG_ASSERT(CGNS, "Invalid cgns pointer.");
  OVK_DEBUG_ASSERT(*CGNS, "Invalid cgns pointer.");

  auto CGNSCPPPtr = reinterpret_cast<support::cgns *>(*CGNS);
  delete CGNSCPPPtr;
  *CGNS = nullptr;

}

void support_GetCGNSPath(const support_cgns *CGNS, char *Path) {

  OVK_DEBUG_ASSERT(CGNS, "Invalid cgns pointer.");
  OVK_DEBUG_ASSERT(Path, "Invalid path pointer.");

  auto &CGNSCPP = *reinterpret_cast<const support::cgns *>(CGNS);
  std::strcpy(Path, CGNSCPP.Path().c_str());

}

void support_GetCGNSComm(const support_cgns *CGNS, MPI_Comm *Comm) {

  OVK_DEBUG_ASSERT(CGNS, "Invalid cgns pointer.");
  OVK_DEBUG_ASSERT(Comm, "Invalid comm pointer.");

  auto &CGNSCPP = *reinterpret_cast<const support::cgns *>(CGNS);
  *Comm = CGNSCPP.Comm();

}

int support_GetCGNSBaseCount(const support_cgns *CGNS) {

  OVK_DEBUG_ASSERT(CGNS, "Invalid cgns pointer.");

  auto &CGNSCPP = *reinterpret_cast<const support::cgns *>(CGNS);
  return CGNSCPP.Bases().Count();

}

void support_GetCGNSBase(const support_cgns *CGNS, int Index, const support_cgns_base_meta **Base) {

  OVK_DEBUG_ASSERT(CGNS, "Invalid cgns pointer.");
  OVK_DEBUG_ASSERT(Base, "Invalid base pointer.");

  auto &CGNSCPP = *reinterpret_cast<const support::cgns *>(CGNS);
  *Base = reinterpret_cast<const support_cgns_base_meta *>(&CGNSCPP.Bases()(Index));

}

int support_GetCGNSZoneCount(const support_cgns *CGNS) {

  OVK_DEBUG_ASSERT(CGNS, "Invalid cgns pointer.");

  auto &CGNSCPP = *reinterpret_cast<const support::cgns *>(CGNS);
  return CGNSCPP.Zones().Count();

}

void support_GetCGNSZone(const support_cgns *CGNS, int Index, const support_cgns_zone_meta **Zone) {

  OVK_DEBUG_ASSERT(CGNS, "Invalid cgns pointer.");
  OVK_DEBUG_ASSERT(Zone, "Invalid zone pointer.");

  auto &CGNSCPP = *reinterpret_cast<const support::cgns *>(CGNS);
  *Zone = reinterpret_cast<const support_cgns_zone_meta *>(&CGNSCPP.Zones()(Index));

}

int support_GetCGNSAttributeCount(const support_cgns *CGNS) {

  OVK_DEBUG_ASSERT(CGNS, "Invalid cgns pointer.");

  auto &CGNSCPP = *reinterpret_cast<const support::cgns *>(CGNS);
  return CGNSCPP.Attributes().Count();

}

void support_GetCGNSAttribute(const support_cgns *CGNS, int Index,
  const support_cgns_attribute_meta **Attribute) {

  OVK_DEBUG_ASSERT(CGNS, "Invalid cgns pointer.");
  OVK_DEBUG_ASSERT(Attribute, "Invalid attribute pointer.");

  auto &CGNSCPP = *reinterpret_cast<const support::cgns *>(CGNS);
  *Attribute = reinterpret_cast<const support_cgns_attribute_meta *>(&CGNSCPP.Attributes()(Index));

}

#endif

#ifdef __cplusplus
}
#endif