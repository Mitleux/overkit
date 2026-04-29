/*
 * overkit_wing_body.cpp
 *
 * 编译命令示例 (需设置 include/lib 路径)：
 * mpicxx -std=c++11 -I/path/to/overkit/include -I/path/to/cgns/include \
 *        -L/path/to/overkit/lib -L/path/to/cgns/lib \
 *        overkit_wing_body.cpp -loverkit -lcgns -o overkit_wing_body
 *
 * 运行：mpiexec -n 1 ./overkit_wing_body
 */

#include <iostream>
#include <vector>
#include <string>
#include <memory>
#include <array>
#include <algorithm>
#include <cctype>
#include <sstream>
#include <stdexcept>

#include <mpi.h>
#include <cgnslib.h>
#include <cgnstypes.h>
#include <overkit.hpp>

#define CGNS_CHECK(call) do { \
    int err = (call); \
    if (err != CG_OK) cg_error_exit(); \
} while(0)

static const int WING_ID = 1;
static const int BODY_ID = 2;

#define CGNS_BCType_t CGNS_ENUMT(BCType_t)
#define CGNS_PointSetType_t CGNS_ENUMT(PointSetType_t)

static ovk::range MakeRange3(int ni, int nj, int nk) {
    ovk::range range;
    range.Begin(0) = 0;
    range.End(0) = ni;
    range.Begin(1) = 0;
    range.End(1) = nj;
    range.Begin(2) = 0;
    range.End(2) = nk;
    return range;
}

static long long FlattenIndex(int i, int j, int k, int ni, int nj) {
    return (static_cast<long long>(k) * nj + j) * ni + i;
}

static std::string ToLowerCopy(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return text;
}

static bool CaseInsensitiveContains(const std::string &text, const std::string &pattern) {
    if (pattern.empty()) {
        return true;
    }
    return ToLowerCopy(text).find(ToLowerCopy(pattern)) != std::string::npos;
}

struct CgnsZoneSelection {
    int base = 0;
    int zone = 0;
    std::string baseName;
    std::string zoneName;
    int indexDim = 0;
    CGNS_ENUMT(ZoneType_t) zoneType = CGNS_ENUMV(ZoneTypeNull);
    cgsize_t size[3][3] = {{0}};
};

static CgnsZoneSelection FindStructuredZone(int fn, const std::string &preferredName) {
    int numBases = 0;
    CGNS_CHECK(cg_nbases(fn, &numBases));
    if (numBases < 1) {
        throw std::runtime_error("CGNS file has no bases.");
    }

    std::vector<CgnsZoneSelection> candidates;
    for (int base = 1; base <= numBases; ++base) {
        char baseName[33] = {0};
        int cellDim = 0;
        int physDim = 0;
        CGNS_CHECK(cg_base_read(fn, base, baseName, &cellDim, &physDim));

        int numZones = 0;
        CGNS_CHECK(cg_nzones(fn, base, &numZones));
        for (int zone = 1; zone <= numZones; ++zone) {
            CgnsZoneSelection candidate;
            candidate.base = base;
            candidate.zone = zone;
            candidate.baseName = baseName;

            char zoneName[33] = {0};
            CGNS_CHECK(cg_zone_read(fn, base, zone, zoneName, &candidate.size[0][0]));
            candidate.zoneName = zoneName;

            CGNS_CHECK(cg_zone_type(fn, base, zone, &candidate.zoneType));
            if (candidate.zoneType != CGNS_ENUMV(Structured)) {
                continue;
            }

            CGNS_CHECK(cg_index_dim(fn, base, zone, &candidate.indexDim));
            candidates.push_back(candidate);
        }
    }

    if (candidates.empty()) {
        throw std::runtime_error("CGNS file has no structured zones.");
    }

    if (!preferredName.empty()) {
        for (size_t i = 0; i < candidates.size(); ++i) {
            if (CaseInsensitiveContains(candidates[i].zoneName, preferredName) ||
                CaseInsensitiveContains(candidates[i].baseName, preferredName)) {
                return candidates[i];
            }
        }
    }

    if (candidates.size() == 1) {
        return candidates[0];
    }

    for (size_t i = 0; i < candidates.size(); ++i) {
        if (candidates[i].indexDim == 0) {
            continue;
        }
        bool uniqueIndexDim = true;
        for (size_t j = 0; j < candidates.size(); ++j) {
            if (i != j && candidates[j].indexDim == candidates[i].indexDim) {
                uniqueIndexDim = false;
                break;
            }
        }
        if (uniqueIndexDim) {
            return candidates[i];
        }
    }

    std::string message = "Multiple structured zones found; unable to choose one automatically. Candidates:";
    for (size_t i = 0; i < candidates.size(); ++i) {
        message += " [base ";
        message += std::to_string(candidates[i].base);
        message += " zone ";
        message += std::to_string(candidates[i].zone);
        message += ": ";
        message += candidates[i].zoneName;
        message += ", indexDim=";
        message += std::to_string(candidates[i].indexDim);
        message += "]";
    }
    throw std::runtime_error(message);
}

static std::vector<long long> GetBoundaryPoints(int fn, int base, int zone, int indexDim,
    const std::string &bcNameToMatch, const ovk::range &globalRange) {

    std::vector<long long> points;
    int nbocos = 0;
    CGNS_CHECK(cg_nbocos(fn, base, zone, &nbocos));

    const int ni = globalRange.Size(0);
    const int nj = globalRange.Size(1);

    for (int iBoco = 1; iBoco <= nbocos; ++iBoco) {
        char name[33] = {};
        CGNS_BCType_t type;
        CGNS_PointSetType_t ptsetType;
        cgsize_t npnts = 0;
        int normalIndex[3] = {0, 0, 0};
        cgsize_t normalListSize = 0;
        CGNS_ENUMT(DataType_t) normalDataType = CGNS_ENUMV(RealDouble);
        int ndataset = 0;

        CGNS_CHECK(cg_boco_info(fn, base, zone, iBoco, name, &type, &ptsetType, &npnts,
            normalIndex, &normalListSize, &normalDataType, &ndataset));

        if (type == CGNS_ENUMV(BCTypeNull)) continue;
        if (bcNameToMatch != name) continue;

        if (ptsetType == CGNS_ENUMV(PointRange)) {
            cgsize_t bocoRange[6] = {0, 0, 0, 0, 0, 0};
            CGNS_CHECK(cg_boco_read(fn, base, zone, iBoco, bocoRange, nullptr));

            int kBegin = 0;
            int kEnd = 1;
            if (indexDim == 3) {
                kBegin = int(bocoRange[4]) - 1;
                kEnd = int(bocoRange[5]);
            }

            for (int k = kBegin; k < kEnd; ++k) {
                for (int j = int(bocoRange[2]) - 1; j < int(bocoRange[3]); ++j) {
                    for (int i = int(bocoRange[0]) - 1; i < int(bocoRange[1]); ++i) {
                        points.push_back(FlattenIndex(i, j, k, ni, nj));
                    }
                }
            }
        } else if (ptsetType == CGNS_ENUMV(PointList)) {
            std::vector<cgsize_t> nodeList((size_t)npnts * (size_t)indexDim);
            CGNS_CHECK(cg_boco_read(fn, base, zone, iBoco, nodeList.data(), nullptr));

            for (cgsize_t p = 0; p < npnts; ++p) {
                int i = int(nodeList[(size_t)indexDim * p]) - 1;
                int j = int(nodeList[(size_t)indexDim * p + 1]) - 1;
                int k = 0;
                if (indexDim == 3) {
                    k = int(nodeList[(size_t)indexDim * p + 2]) - 1;
                }
                points.push_back(FlattenIndex(i, j, k, ni, nj));
            }
        } else {
            throw std::runtime_error("Unsupported CGNS point set type.");
        }
    }

    return points;
}

static void FillGeometryFromCGNS(int fn, int base, int zone, int ni, int nj, int nk,
    int indexDim, ovk::geometry &geom) {

    auto coordsHandle = geom.EditCoords();
    auto &coords = *coordsHandle;

    std::cerr << "  [debug] FillGeometryFromCGNS: ni=" << ni << ", nj=" << nj
        << ", nk=" << nk << ", indexDim=" << indexDim << std::endl;

    std::vector<double> coordX((size_t)ni * nj * nk);
    std::vector<double> coordY((size_t)ni * nj * nk);
    std::vector<double> coordZ((size_t)ni * nj * nk, 0.0);

    if (ni <= 0 || nj <= 0 || nk <= 0 || coordX.empty()) {
        throw std::runtime_error("CGNS zone has invalid structured dimensions.");
    }

    cgsize_t rmin2d[2] = {1, 1};
    cgsize_t rmax2d[2] = {cgsize_t(ni), cgsize_t(nj)};
    cgsize_t rmin3d[3] = {1, 1, 1};
    cgsize_t rmax3d[3] = {cgsize_t(ni), cgsize_t(nj), cgsize_t(nk)};

    const cgsize_t *readRMin = (indexDim == 2 ? rmin2d : rmin3d);
    const cgsize_t *readRMax = (indexDim == 2 ? rmax2d : rmax3d);

    int ncoords = 0;
    CGNS_CHECK(cg_ncoords(fn, base, zone, &ncoords));
    std::cerr << "  [debug] ncoords=" << ncoords << std::endl;

    bool haveX = false;
    bool haveY = false;
    bool haveZ = false;

    for (int iCoord = 1; iCoord <= ncoords; ++iCoord) {
        char coordName[33] = {0};
        CGNS_ENUMT(DataType_t) coordType = CGNS_ENUMV(RealDouble);
        CGNS_CHECK(cg_coord_info(fn, base, zone, iCoord, &coordType, coordName));
        std::cerr << "  [debug] coord " << iCoord << ": " << coordName << std::endl;

        if (std::string(coordName) == "CoordinateX") {
            std::cerr << "  [debug] reading CoordinateX" << std::endl;
            CGNS_CHECK(cg_coord_read(fn, base, zone, coordName, CGNS_ENUMV(RealDouble), readRMin,
                readRMax, coordX.data()));
            std::cerr << "  [debug] read CoordinateX ok" << std::endl;
            haveX = true;
        } else if (std::string(coordName) == "CoordinateY") {
            std::cerr << "  [debug] reading CoordinateY" << std::endl;
            CGNS_CHECK(cg_coord_read(fn, base, zone, coordName, CGNS_ENUMV(RealDouble), readRMin,
                readRMax, coordY.data()));
            std::cerr << "  [debug] read CoordinateY ok" << std::endl;
            haveY = true;
        } else if (std::string(coordName) == "CoordinateZ") {
            std::cerr << "  [debug] reading CoordinateZ" << std::endl;
            CGNS_CHECK(cg_coord_read(fn, base, zone, coordName, CGNS_ENUMV(RealDouble), readRMin,
                readRMax, coordZ.data()));
            std::cerr << "  [debug] read CoordinateZ ok" << std::endl;
            haveZ = true;
        }
    }

    if (!haveX || !haveY) {
        throw std::runtime_error("CGNS zone is missing CoordinateX or CoordinateY.");
    }

    std::cerr << "  [debug] copying coordinates into Overkit geometry" << std::endl;

    for (int k = 0; k < nk; ++k) {
        for (int j = 0; j < nj; ++j) {
            for (int i = 0; i < ni; ++i) {
                size_t idx = (size_t)(k * nj + j) * ni + i;
                coords(0)(i, j, k) = coordX[idx];
                coords(1)(i, j, k) = coordY[idx];
                coords(2)(i, j, k) = coordZ[idx];
            }
        }
    }

    std::cerr << "  [debug] FillGeometryFromCGNS done" << std::endl;
}

static void FillStateFromCGNS(int fn, int base, int zone, int indexDim, const ovk::range &globalRange,
    ovk::state &state, const std::string &domainBoundaryName, const std::string &internalBoundaryName) {

    auto flagsHandle = state.EditFlags();
    auto &flags = *flagsHandle;

    for (int k = globalRange.Begin(2); k < globalRange.End(2); ++k) {
        for (int j = globalRange.Begin(1); j < globalRange.End(1); ++j) {
            for (int i = globalRange.Begin(0); i < globalRange.End(0); ++i) {
                flags(i, j, k) = ovk::state_flags::ACTIVE;
            }
        }
    }

    const int ni = globalRange.Size(0);
    const int nj = globalRange.Size(1);

    std::vector<long long> boundaryPoints = GetBoundaryPoints(fn, base, zone, indexDim,
        domainBoundaryName, globalRange);
    for (size_t i = 0; i < boundaryPoints.size(); ++i) {
        long long flat = boundaryPoints[i];
        int k = int(flat / (static_cast<long long>(ni) * nj));
        int j = int((flat % (static_cast<long long>(ni) * nj)) / ni);
        int iPoint = int(flat % ni);
        flags(iPoint, j, k) |= ovk::state_flags::DOMAIN_BOUNDARY;
    }

    std::vector<long long> internalPoints = GetBoundaryPoints(fn, base, zone, indexDim,
        internalBoundaryName, globalRange);
    for (size_t i = 0; i < internalPoints.size(); ++i) {
        long long flat = internalPoints[i];
        int k = int(flat / (static_cast<long long>(ni) * nj));
        int j = int((flat % (static_cast<long long>(ni) * nj)) / ni);
        int iPoint = int(flat % ni);
        flags(iPoint, j, k) |= ovk::state_flags::INTERNAL_BOUNDARY;
    }
}

static int CountOrphans(const ovk::state &state) {
    const ovk::distributed_field<ovk::state_flags> &flags = state.Flags();
    const ovk::range &range = state.Grid().LocalRange();

    int orphanCount = 0;
    for (int k = range.Begin(2); k < range.End(2); ++k) {
        for (int j = range.Begin(1); j < range.End(1); ++j) {
            for (int i = range.Begin(0); i < range.End(0); ++i) {
                if ((flags(i, j, k) & ovk::state_flags::ORPHAN) != ovk::state_flags::NONE) {
                    ++orphanCount;
                }
            }
        }
    }

    return orphanCount;
}

static void PrintGeometryBounds(const ovk::geometry &geom, const char *label) {
    const ovk::array<ovk::distributed_field<double>> &coords = geom.Coords();
    const ovk::range &range = geom.Grid().LocalRange();

    double minX = 0.0, maxX = 0.0;
    double minY = 0.0, maxY = 0.0;
    double minZ = 0.0, maxZ = 0.0;
    bool first = true;

    for (int k = range.Begin(2); k < range.End(2); ++k) {
        for (int j = range.Begin(1); j < range.End(1); ++j) {
            for (int i = range.Begin(0); i < range.End(0); ++i) {
                double x = coords(0)(i, j, k);
                double y = coords(1)(i, j, k);
                double z = coords(2)(i, j, k);
                if (first) {
                    minX = maxX = x;
                    minY = maxY = y;
                    minZ = maxZ = z;
                    first = false;
                } else {
                    if (x < minX) minX = x;
                    if (x > maxX) maxX = x;
                    if (y < minY) minY = y;
                    if (y > maxY) maxY = y;
                    if (z < minZ) minZ = z;
                    if (z > maxZ) maxZ = z;
                }
            }
        }
    }

    std::cout << label << " bounds: "
        << "X[" << minX << ", " << maxX << "] "
        << "Y[" << minY << ", " << maxY << "] "
        << "Z[" << minZ << ", " << maxZ << "]" << std::endl;
}

static void PrintConnectivitySummary(const ovk::connectivity_component &connComp,
    int donorGrid, int recvGrid) {

    const ovk::elem<int,2> connID(donorGrid, recvGrid);
    const ovk::connectivity_m &connM = connComp.ConnectivityM(connID);
    const ovk::connectivity_n &connN = connComp.ConnectivityN(connID);

    std::cout << "Number of donor stencils: " << connM.Size() << "\n";
    std::cout << "Number of receiver points: " << connN.Size() << "\n";

    const ovk::array<int,3> &extents = connM.Extents();
    const ovk::array<double,2> &coords = connM.Coords();
    const ovk::array<double,3> &interpCoefs = connM.InterpCoefs();
    const ovk::array<int,2> &destinations = connM.Destinations();
    const ovk::array<int> &destinationRanks = connM.DestinationRanks();

    const ovk::array<int,2> &points = connN.Points();
    const ovk::array<int,2> &sources = connN.Sources();
    const ovk::array<int> &sourceRanks = connN.SourceRanks();

    long long donorSampleCount = connM.Size() < 5 ? connM.Size() : 5;
    std::cout << "\n--- Sample donor stencils (first " << donorSampleCount << ") ---\n";
    for (long long d = 0; d < donorSampleCount; ++d) {
        std::cout << "Donor " << d << ": extent ["
            << extents(0, 0, int(d)) << ", " << extents(1, 0, int(d)) << "] x ["
            << extents(0, 1, int(d)) << ", " << extents(1, 1, int(d)) << "] x ["
            << extents(0, 2, int(d)) << ", " << extents(1, 2, int(d)) << "]\n";
        std::cout << "  coords: (" << coords(0, int(d)) << ", " << coords(1, int(d)) << ")\n";
        std::cout << "  interp coefs: [" << interpCoefs(0, 0, int(d)) << ", "
            << interpCoefs(1, 0, int(d)) << ", " << interpCoefs(2, 0, int(d)) << "]\n";
        std::cout << "  destination: (" << destinations(0, int(d)) << ", "
            << destinations(1, int(d)) << ") rank " << destinationRanks(int(d)) << "\n";
    }

    long long receiverSampleCount = connN.Size() < 5 ? connN.Size() : 5;
    std::cout << "\n--- Sample receiver points (first " << receiverSampleCount << ") ---\n";
    for (long long r = 0; r < receiverSampleCount; ++r) {
        std::cout << "Receiver " << r << ": point (" << points(0, int(r)) << ", "
            << points(1, int(r)) << ", " << points(2, int(r)) << ")"
            << ", source (" << sources(0, int(r)) << ", " << sources(1, int(r))
            << ", " << sources(2, int(r)) << ")"
            << ", source rank " << sourceRanks(int(r)) << "\n";
    }
}

int main(int argc, char *argv[]) {
    MPI_Init(&argc, &argv);

    int rank = 0;
    int size = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    if (size != 1) {
        std::cerr << "This example expects a single MPI process." << std::endl;
        MPI_Finalize();
        return 1;
    }

    int fnWing = 0;
    int fnBody = 0;

    try {
        auto context = std::make_shared<ovk::context>(ovk::CreateContext(ovk::context::params()
            .SetComm(MPI_COMM_WORLD)
            .SetStatusLoggingThreshold(1)));

        ovk::domain domain = ovk::CreateDomain(context, ovk::domain::params()
            .SetName("WingBody")
            .SetDimension(3)
            .SetComm(MPI_COMM_WORLD));

        CGNS_CHECK(cg_open("wing.cgns", CG_MODE_READ, &fnWing));
        CGNS_CHECK(cg_open("body.cgns", CG_MODE_READ, &fnBody));

        CgnsZoneSelection wingZone = FindStructuredZone(fnWing, "Wing");
        CgnsZoneSelection bodyZone = FindStructuredZone(fnBody, "Body");

        if (wingZone.indexDim != bodyZone.indexDim) {
            throw std::runtime_error("Wing and body CGNS files must use the same index dimension.");
        }
        if (wingZone.indexDim != 2 && wingZone.indexDim != 3) {
            throw std::runtime_error("Only 2D or 3D structured CGNS zones are supported.");
        }

        std::cout << "Selected Wing zone: base " << wingZone.base << " zone " << wingZone.zone
            << " (" << wingZone.zoneName << ")" << std::endl;
        std::cout << "Selected Body zone: base " << bodyZone.base << " zone " << bodyZone.zone
            << " (" << bodyZone.zoneName << ")" << std::endl;

        int niW = int(wingZone.size[0][0]);
        int njW = int(wingZone.size[0][1]);
        int nkW = (wingZone.indexDim == 3) ? int(wingZone.size[0][2]) : 1;
        int niB = int(bodyZone.size[0][0]);
        int njB = int(bodyZone.size[0][1]);
        int nkB = (bodyZone.indexDim == 3) ? int(bodyZone.size[0][2]) : 1;

        ovk::range wingRange = MakeRange3(niW, njW, nkW);
        ovk::range bodyRange = MakeRange3(niB, njB, nkB);

        std::array<int,2> gridIDs = {{WING_ID, BODY_ID}};
        std::array<ovk::optional<ovk::grid::params>,2> maybeGridParams;
        maybeGridParams[0] = ovk::grid::params()
            .SetName("Wing")
            .SetDimension(3)
            .SetComm(MPI_COMM_WORLD)
            .SetGlobalRange(wingRange)
            .SetLocalRange(wingRange);
        maybeGridParams[1] = ovk::grid::params()
            .SetName("Body")
            .SetDimension(3)
            .SetComm(MPI_COMM_WORLD)
            .SetGlobalRange(bodyRange)
            .SetLocalRange(bodyRange);

        domain.CreateGrids(gridIDs, maybeGridParams);

        domain.CreateComponent<ovk::geometry_component>(1);
        {
            auto geomCompHandle = domain.EditComponent<ovk::geometry_component>(1);
            auto &geomComp = *geomCompHandle;
            geomComp.CreateGeometries(gridIDs);

            {
                auto geomHandle = geomComp.EditGeometry(WING_ID);
                ovk::geometry &geom = *geomHandle;
                FillGeometryFromCGNS(fnWing, wingZone.base, wingZone.zone, niW, njW, nkW,
                    wingZone.indexDim, geom);
            }

            {
                auto geomHandle = geomComp.EditGeometry(BODY_ID);
                ovk::geometry &geom = *geomHandle;
                FillGeometryFromCGNS(fnBody, bodyZone.base, bodyZone.zone, niB, njB, nkB,
                    bodyZone.indexDim, geom);
            }

            {
                const ovk::geometry &wingGeom = geomComp.Geometry(WING_ID);
                const ovk::geometry &bodyGeom = geomComp.Geometry(BODY_ID);
                PrintGeometryBounds(wingGeom, "Wing");
                PrintGeometryBounds(bodyGeom, "Body");
            }
        }

        domain.CreateComponent<ovk::state_component>(2);
        {
            auto stateCompHandle = domain.EditComponent<ovk::state_component>(2);
            auto &stateComp = *stateCompHandle;
            stateComp.CreateStates(gridIDs);

            {
                auto stateHandle = stateComp.EditState(WING_ID);
                ovk::state &state = *stateHandle;
                FillStateFromCGNS(fnWing, wingZone.base, wingZone.zone, wingZone.indexDim, wingRange, state, "FarField",
                    "ViscousWall");
            }

            {
                auto stateHandle = stateComp.EditState(BODY_ID);
                ovk::state &state = *stateHandle;
                FillStateFromCGNS(fnBody, bodyZone.base, bodyZone.zone, bodyZone.indexDim, bodyRange, state, "FarField",
                    "ViscousWall");
            }
        }

        cg_close(fnWing);
        cg_close(fnBody);
        fnWing = 0;
        fnBody = 0;

        domain.CreateComponent<ovk::overlap_component>(3);
        domain.CreateComponent<ovk::connectivity_component>(4);

        ovk::assembler assembler = ovk::CreateAssembler(context);
        assembler.Bind(domain, ovk::assembler::bindings()
            .SetGeometryComponentID(1)
            .SetStateComponentID(2)
            .SetOverlapComponentID(3)
            .SetConnectivityComponentID(4));

        {
            auto optsHandle = assembler.EditOptions();
            auto &opts = *optsHandle;

            opts.SetOverlappable(ovk::elem<int,2>(WING_ID, BODY_ID), true);
            opts.SetOverlappable(ovk::elem<int,2>(BODY_ID, WING_ID), true);
            opts.SetCutBoundaryHoles(ovk::elem<int,2>(WING_ID, BODY_ID), true);
            opts.SetOccludes(ovk::elem<int,2>(WING_ID, BODY_ID), ovk::occludes::ALL);
            opts.SetOccludes(ovk::elem<int,2>(BODY_ID, WING_ID), ovk::occludes::NONE);
            opts.SetConnectionType(ovk::elem<int,2>(WING_ID, BODY_ID),
                ovk::connection_type::LINEAR);
            opts.SetConnectionType(ovk::elem<int,2>(BODY_ID, WING_ID),
                ovk::connection_type::LINEAR);
            opts.SetFringeSize(WING_ID, 2);
            opts.SetFringeSize(BODY_ID, 2);
            opts.SetEdgePadding(ovk::elem<int,2>(WING_ID, BODY_ID), 1);
            opts.SetMinimizeOverlap(ovk::elem<int,2>(WING_ID, BODY_ID), true);
            opts.SetDisjointConnections(ovk::elem<int,2>(WING_ID, BODY_ID), true);
            opts.SetDisjointConnections(ovk::elem<int,2>(BODY_ID, WING_ID), true);
        }

        std::cout << "Starting overset assembly..." << std::endl;
        assembler.Assemble();
        std::cout << "Assembly finished." << std::endl;

        {
            const auto &stateComp = domain.Component<ovk::state_component>(2);
            const ovk::state &wingState = stateComp.State(WING_ID);
            const ovk::state &bodyState = stateComp.State(BODY_ID);

            std::cout << "Wing orphan points: " << CountOrphans(wingState) << std::endl;
            std::cout << "Body orphan points: " << CountOrphans(bodyState) << std::endl;
        }

        const auto &connComp = domain.Component<ovk::connectivity_component>(4);

        std::array<std::pair<int, int>, 2> gridPairs = {{
            std::make_pair(WING_ID, BODY_ID),
            std::make_pair(BODY_ID, WING_ID)
        }};

        for (size_t iPair = 0; iPair < gridPairs.size(); ++iPair) {
            int donorGrid = gridPairs[iPair].first;
            int recvGrid = gridPairs[iPair].second;

            std::cout << "\n=== Connections: Grid " << donorGrid
                << " (donor) -> Grid " << recvGrid << " (receiver) ===\n";

            try {
                PrintConnectivitySummary(connComp, donorGrid, recvGrid);
            } catch (const std::exception &) {
                std::cout << "No connectivity data for this grid pair.\n";
            }
        }

        std::cout << "\nDone.\n";
    } catch (const std::exception &e) {
        std::cerr << "Exception: " << e.what() << std::endl;
        if (fnWing != 0) cg_close(fnWing);
        if (fnBody != 0) cg_close(fnBody);
        MPI_Finalize();
        return 1;
    }

    MPI_Finalize();
    return 0;
}