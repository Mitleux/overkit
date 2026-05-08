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
#include <cmath>
#include <sstream>
#include <set>
#include <map>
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
// 将 3D 索引 (i,j,k) 转换为 1D 索引，假设数据以 C 顺序存储（i 变化最快，k 变化最慢）
static long long FlattenIndex(int i, int j, int k, int ni, int nj) {
    return (static_cast<long long>(k) * nj + j) * ni + i;
}
// 将字符串转换为小写副本，以便进行不区分大小写的比较
static std::string ToLowerCopy(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return text;
}
// 检查文本中是否包含指定的 token，比较时不区分大小写
static bool ContainsToken(const std::string &text, const std::string &token) {
    if (token.empty()) {
        return false;
    }
    return ToLowerCopy(text).find(ToLowerCopy(token)) != std::string::npos;
}

static std::vector<std::string> SplitBoundaryTokens(const std::string &text) {
    std::vector<std::string> tokens;
    std::string current;

    for (size_t i = 0; i < text.size(); ++i) {
        unsigned char c = static_cast<unsigned char>(text[i]);
        if (std::isalnum(c)) {
            if (!current.empty()) {
                unsigned char prev = static_cast<unsigned char>(text[i - 1]);
                bool camelBreak = std::islower(prev) && std::isupper(c);
                bool alphaDigitBreak = (std::isalpha(prev) && std::isdigit(c)) ||
                    (std::isdigit(prev) && std::isalpha(c));
                if (camelBreak || alphaDigitBreak) {
                    tokens.push_back(ToLowerCopy(current));
                    current.clear();
                }
            }

            current.push_back(static_cast<char>(std::tolower(c)));
        } else if (!current.empty()) {
            tokens.push_back(ToLowerCopy(current));
            current.clear();
        }
    }

    if (!current.empty()) {
        tokens.push_back(ToLowerCopy(current));
    }

    return tokens;
}

// 通用边界名模糊匹配：
// - 支持精确匹配
// - 支持不区分大小写的整体子串匹配
// - 支持按下划线/连字符/CamelCase 拆分后的 token 互相匹配
static bool MatchesBoundaryName(const std::string &name, const std::string &target) {
    if (name == target) {
        return true;
    }

    if (ContainsToken(name, target) || ContainsToken(target, name)) {
        return true;
    }

    std::vector<std::string> nameTokens = SplitBoundaryTokens(name);
    std::vector<std::string> targetTokens = SplitBoundaryTokens(target);

    for (size_t i = 0; i < targetTokens.size(); ++i) {
        for (size_t j = 0; j < nameTokens.size(); ++j) {
            if (ContainsToken(nameTokens[j], targetTokens[i]) ||
                ContainsToken(targetTokens[i], nameTokens[j])) {
                return true;
            }
        }
    }

    return false;
}

struct BoundaryMatchConfig {
    std::vector<std::string> DomainBoundaryNames = {"Far"};
    std::vector<std::string> InternalBoundaryNames = {"ViscousWall"};
};

static bool StartsWith(const std::string &text, const std::string &prefix) {
    return text.size() >= prefix.size() && text.compare(0, prefix.size(), prefix) == 0;
}

static bool IsOptionToken(const std::string &text) {
    return !text.empty() && text[0] == '-';
}

static bool MatchesAnyBoundaryName(const std::string &name, const std::vector<std::string> &targets) {
    for (size_t i = 0; i < targets.size(); ++i) {
        if (MatchesBoundaryName(name, targets[i])) {
            return true;
        }
    }
    return false;
}

static BoundaryMatchConfig ParseBoundaryMatchConfig(int argc, char *argv[]) {
    BoundaryMatchConfig config;
    std::vector<std::string> positional;
    bool collectingDomain = false;
    bool collectingInternal = false;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];

        if (collectingDomain && IsOptionToken(arg)) {
            collectingDomain = false;
        }
        if (collectingInternal && IsOptionToken(arg)) {
            collectingInternal = false;
        }

        if (arg == "-d" || arg == "--domain-boundary") {
            collectingDomain = true;
            collectingInternal = false;
            continue;
        }
        if (StartsWith(arg, "--domain-boundary=")) {
            config.DomainBoundaryNames.clear();
            config.DomainBoundaryNames.push_back(
                arg.substr(std::string("--domain-boundary=").size()));
            collectingDomain = true;
            collectingInternal = false;
            continue;
        }

        if (arg == "-i" || arg == "--internal-boundary") {
            collectingInternal = true;
            collectingDomain = false;
            continue;
        }
        if (StartsWith(arg, "--internal-boundary=")) {
            config.InternalBoundaryNames.clear();
            config.InternalBoundaryNames.push_back(
                arg.substr(std::string("--internal-boundary=").size()));
            collectingInternal = true;
            continue;
        }

        if (collectingDomain && !IsOptionToken(arg)) {
            config.DomainBoundaryNames.push_back(arg);
            continue;
        }
        if (collectingInternal && !IsOptionToken(arg)) {
            config.InternalBoundaryNames.push_back(arg);
            continue;
        }

        if (!IsOptionToken(arg)) {
            positional.push_back(arg);
        }
    }

    if (config.DomainBoundaryNames.empty() && !positional.empty()) {
        config.DomainBoundaryNames.push_back(positional[0]);
    }

    if (config.InternalBoundaryNames.empty() && positional.size() > 1) {
        for (size_t i = 1; i < positional.size(); ++i) {
            config.InternalBoundaryNames.push_back(positional[i]);
        }
    }

    if (config.DomainBoundaryNames.empty()) {
        config.DomainBoundaryNames.push_back("Far");
    }
    if (config.InternalBoundaryNames.empty()) {
        config.InternalBoundaryNames.push_back("ViscousWall");
    }

    return config;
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

struct CgnsBocoInfo {
    std::string name;
    CGNS_ENUMT(BCType_t) type = CGNS_ENUMV(BCTypeNull);
    CGNS_ENUMT(PointSetType_t) ptsetType = CGNS_ENUMV(PointList);
    CGNS_ENUMT(GridLocation_t) location = CGNS_ENUMV(Vertex);
    cgsize_t npnts = 0;
    std::vector<cgsize_t> points;
    std::string familyName;
};

struct CgnsFamilyInfo {
    std::string name;
};

struct BoundingBox {
    std::array<double,3> Min = {{0.0, 0.0, 0.0}};
    std::array<double,3> Max = {{0.0, 0.0, 0.0}};
    bool Valid = false;
};

struct StateFlagField {
    const char *Name;
    ovk::state_flags Flag;
};
// 从 CGNS 文件中收集所有结构化区域的信息，包括它们所属的基、区域名称、尺寸、类型等
static std::vector<CgnsZoneSelection> CollectStructuredZones(int fn) {
    int numBases = 0;
    CGNS_CHECK(cg_nbases(fn, &numBases));
    if (numBases < 1) {
        throw std::runtime_error("CGNS file has no bases.");
    }

    std::vector<CgnsZoneSelection> zones;
    for (int base = 1; base <= numBases; ++base) {
        char baseName[33] = {0};
        int cellDim = 0;
        int physDim = 0;
        CGNS_CHECK(cg_base_read(fn, base, baseName, &cellDim, &physDim));

        std::cout << "[CGNS] base " << base << ": " << baseName
            << " (cellDim=" << cellDim << ", physDim=" << physDim << ")" << std::endl;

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

            std::cout << "  [CGNS] zone " << zone << ": " << candidate.zoneName << std::endl;

            CGNS_CHECK(cg_zone_type(fn, base, zone, &candidate.zoneType));
            if (candidate.zoneType != CGNS_ENUMV(Structured)) {
                continue;
            }

            CGNS_CHECK(cg_index_dim(fn, base, zone, &candidate.indexDim));
            zones.push_back(candidate);
        }
    }

    if (zones.empty()) {
        throw std::runtime_error("CGNS file has no structured zones.");
    }

    return zones;
}

struct LoadedGridSpec {
    int id = 0;
    int fn = 0;
    std::string sourceLabel;
    std::string role;
    CgnsZoneSelection zone;
    ovk::range range;
    BoundingBox bounds;
    std::vector<CgnsBocoInfo> bocos;
    std::vector<CgnsFamilyInfo> families;
    bool hasWingTag = false;
    bool hasFarTag = false;
    bool isOverlapCandidate = false;
};

static std::vector<CgnsBocoInfo> CollectZoneBocos(int fn, int base, int zone) {
    std::vector<CgnsBocoInfo> bocos;
    int nbocos = 0;
    int indexDim = 0;
    CGNS_CHECK(cg_nbocos(fn, base, zone, &nbocos));
    CGNS_CHECK(cg_index_dim(fn, base, zone, &indexDim));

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

        CgnsBocoInfo info;
        info.name = name;
        info.type = type;
        info.ptsetType = ptsetType;
        info.npnts = npnts;

        CGNS_ENUMT(GridLocation_t) gridLocation = CGNS_ENUMV(Vertex);
        if (cg_boco_gridlocation_read(fn, base, zone, iBoco, &gridLocation) == CG_OK) {
            info.location = gridLocation;
        }

        if (ptsetType == CGNS_ENUMV(PointRange)) {
            info.points.resize((size_t)2 * (size_t)indexDim);
            CGNS_CHECK(cg_boco_read(fn, base, zone, iBoco, info.points.data(), nullptr));
        } else if (ptsetType == CGNS_ENUMV(PointList)) {
            info.points.resize((size_t)npnts * (size_t)indexDim);
            CGNS_CHECK(cg_boco_read(fn, base, zone, iBoco, info.points.data(), nullptr));
        }

        bocos.push_back(info);
    }

    return bocos;
}

static std::vector<CgnsFamilyInfo> CollectBaseFamilies(int fn, int base) {
    std::vector<CgnsFamilyInfo> families;
    int nfamilies = 0;
    CGNS_CHECK(cg_nfamilies(fn, base, &nfamilies));

    for (int iFam = 1; iFam <= nfamilies; ++iFam) {
        char familyName[33] = {0};
        int nboco = 0;
        int ngeos = 0;
        CGNS_CHECK(cg_family_read(fn, base, iFam, familyName, &nboco, &ngeos));

        CgnsFamilyInfo info;
        info.name = familyName;
        families.push_back(info);
    }

    return families;
}

static bool HasTag(const std::vector<CgnsBocoInfo> &bocos, const std::vector<CgnsFamilyInfo> &families,
    const std::string &zoneName, const std::string &token) {

    if (ContainsToken(zoneName, token)) {
        return true;
    }

    for (size_t i = 0; i < bocos.size(); ++i) {
        if (ContainsToken(bocos[i].name, token) || ContainsToken(bocos[i].familyName, token)) {
            return true;
        }
    }

    for (size_t i = 0; i < families.size(); ++i) {
        if (ContainsToken(families[i].name, token)) {
            return true;
        }
    }

    return false;
}

static std::string DetermineRole(const LoadedGridSpec &spec) {
    if (spec.hasWingTag) return "WING";
    if (spec.hasFarTag) return "FAR";
    return "LIVE";
}

static void PrintZoneIdentity(const LoadedGridSpec &spec) {
    std::cout << "\n[Zone info] " << spec.sourceLabel << ":" << spec.zone.zoneName << std::endl;
    std::cout << "  zone name: " << spec.zone.zoneName << std::endl;

    std::cout << "  BC names:";
    if (spec.bocos.empty()) {
        std::cout << " <none>";
    } else {
        for (size_t i = 0; i < spec.bocos.size(); ++i) {
            std::cout << (i == 0 ? " " : ", ") << spec.bocos[i].name;
        }
    }
    std::cout << std::endl;

    std::cout << "  Family names:";
    if (spec.families.empty()) {
        std::cout << " <none>";
    } else {
        for (size_t i = 0; i < spec.families.size(); ++i) {
            std::cout << (i == 0 ? " " : ", ") << spec.families[i].name;
        }
    }
    std::cout << std::endl;

    std::cout << "  tag match: WING=" << (spec.hasWingTag ? "yes" : "no")
        << ", FAR=" << (spec.hasFarTag ? "yes" : "no")
        << ", overlapCandidate=" << (spec.isOverlapCandidate ? "yes" : "no")
        << std::endl;
}

static void WriteAssembledCgns(const char *path, const std::vector<LoadedGridSpec> &grids,
    const ovk::geometry_component &geomComp, const ovk::state_component &stateComp) {

    std::cerr << "Writing assembled CGNS file: " << path << std::endl;

    constexpr StateFlagField StateFlagFields[] = {
        {"SF_ACTIVE", ovk::state_flags::ACTIVE},
        {"SF_DOMAIN_BOUNDARY", ovk::state_flags::DOMAIN_BOUNDARY},
        {"SF_INTERNAL_BOUNDARY", ovk::state_flags::INTERNAL_BOUNDARY},
        {"SF_OVERLAPPED", ovk::state_flags::OVERLAPPED},
        {"SF_INFERRED_DOMAIN_BOUNDARY", ovk::state_flags::INFERRED_DOMAIN_BOUNDARY},
        {"SF_BOUNDARY_HOLE", ovk::state_flags::BOUNDARY_HOLE},
        {"SF_OCCLUDED", ovk::state_flags::OCCLUDED},
        {"SF_FRINGE", ovk::state_flags::FRINGE},
        {"SF_OUTER_FRINGE", ovk::state_flags::OUTER_FRINGE},
        {"SF_INNER_FRINGE", ovk::state_flags::INNER_FRINGE},
        {"SF_OVERLAP_MINIMIZED", ovk::state_flags::OVERLAP_MINIMIZED},
        {"SF_RECEIVER", ovk::state_flags::RECEIVER},
        {"SF_ORPHAN", ovk::state_flags::ORPHAN},
        {"SF_DEBUG1", ovk::state_flags::DEBUG1},
        {"SF_DEBUG2", ovk::state_flags::DEBUG2},
        {"SF_DEBUG3", ovk::state_flags::DEBUG3},
        {"SF_DEBUG4", ovk::state_flags::DEBUG4},
        {"SF_DEBUG5", ovk::state_flags::DEBUG5}
    };

    int file = 0;
    int base = 0;
    int zone = 0;
    int coord = 0;
    int sol = 0;
    int field = 0;
    int family = 0;
    int familyName = 0;
    int boco = 0;

    CGNS_CHECK(cg_open(path, CG_MODE_WRITE, &file));
    CGNS_CHECK(cg_base_write(file, "WingBodyAssembled", 3, 3, &base));

    std::set<std::string> zoneRoleNames;
    std::set<std::string> inputBocoNames;
    std::set<std::string> inputFamilyNames;
    for (size_t iGrid = 0; iGrid < grids.size(); ++iGrid) {
        zoneRoleNames.insert(grids[iGrid].role);
        for (size_t i = 0; i < grids[iGrid].bocos.size(); ++i) {
            inputBocoNames.insert(grids[iGrid].bocos[i].name);
        }
        for (size_t i = 0; i < grids[iGrid].families.size(); ++i) {
            inputFamilyNames.insert(grids[iGrid].families[i].name);
        }
    }

    std::map<std::string, int> roleFamilies;
    for (std::set<std::string>::const_iterator it = zoneRoleNames.begin(); it != zoneRoleNames.end(); ++it) {
        CGNS_CHECK(cg_family_write(file, base, it->c_str(), &family));
        roleFamilies[*it] = family;
    }

    CGNS_CHECK(cg_family_write(file, base, "INPUT_BCS", &family));
    roleFamilies["INPUT_BCS"] = family;
    CGNS_CHECK(cg_family_write(file, base, "INPUT_FAMILIES", &family));
    roleFamilies["INPUT_FAMILIES"] = family;

    for (std::set<std::string>::const_iterator it = inputBocoNames.begin(); it != inputBocoNames.end(); ++it) {
        CGNS_CHECK(cg_family_name_write(file, base, roleFamilies["INPUT_BCS"], it->c_str(), "INPUT_BCS"));
    }
    for (std::set<std::string>::const_iterator it = inputFamilyNames.begin(); it != inputFamilyNames.end(); ++it) {
        CGNS_CHECK(cg_family_name_write(file, base, roleFamilies["INPUT_FAMILIES"], it->c_str(), "INPUT_FAMILIES"));
    }

    for (size_t iGrid = 0; iGrid < grids.size(); ++iGrid) {
        const LoadedGridSpec &spec = grids[iGrid];
        const ovk::geometry &geom = geomComp.Geometry(spec.id);
        const ovk::state &state = stateComp.State(spec.id);
        const ovk::array<ovk::distributed_field<double>> &coords = geom.Coords();
        const ovk::distributed_field<ovk::state_flags> &flags = state.Flags();
        const ovk::range &range = geom.Grid().LocalRange();

        const int ni = range.Size(0);
        const int nj = range.Size(1);
        const int nk = range.Size(2);

        const cgsize_t zoneSize[3][3] = {
            {cgsize_t(ni), cgsize_t(nj), cgsize_t(nk)},
            {cgsize_t(ni - 1), cgsize_t(nj - 1), cgsize_t(nk - 1)},
            {cgsize_t(ni), cgsize_t(nj), cgsize_t(nk)}
        };

        std::string zoneName = spec.role + "_" + spec.sourceLabel + "_" + spec.zone.zoneName;
        CGNS_CHECK(cg_zone_write(file, base, zoneName.c_str(), reinterpret_cast<const cgsize_t *>(zoneSize),
            CGNS_ENUMV(Structured), &zone));

        if (roleFamilies.find(spec.role) != roleFamilies.end()) {
            CGNS_CHECK(cg_family_name_write(file, base, roleFamilies[spec.role], zoneName.c_str(),
                spec.role.c_str()));
        }

        std::vector<double> x((size_t)ni * nj * nk);
        std::vector<double> y((size_t)ni * nj * nk);
        std::vector<double> z((size_t)ni * nj * nk);
        std::vector<int> packedStateValues((size_t)ni * nj * nk);
        std::vector<int> stateValues((size_t)ni * nj * nk);

        long long iPoint = 0;
        for (int k = range.Begin(2); k < range.End(2); ++k) {
            for (int j = range.Begin(1); j < range.End(1); ++j) {
                for (int i = range.Begin(0); i < range.End(0); ++i, ++iPoint) {
                    x[(size_t)iPoint] = coords(0)(i, j, k);
                    y[(size_t)iPoint] = coords(1)(i, j, k);
                    z[(size_t)iPoint] = coords(2)(i, j, k);
                }
            }
        }

        CGNS_CHECK(cg_coord_write(file, base, zone, CGNS_ENUMV(RealDouble), "CoordinateX",
            x.data(), &coord));
        CGNS_CHECK(cg_coord_write(file, base, zone, CGNS_ENUMV(RealDouble), "CoordinateY",
            y.data(), &coord));
        CGNS_CHECK(cg_coord_write(file, base, zone, CGNS_ENUMV(RealDouble), "CoordinateZ",
            z.data(), &coord));

        for (size_t iBoco = 0; iBoco < spec.bocos.size(); ++iBoco) {
            const CgnsBocoInfo &bocoInfo = spec.bocos[iBoco];
            if (bocoInfo.type == CGNS_ENUMV(BCTypeNull) || bocoInfo.points.empty()) {
                continue;
            }

            CGNS_CHECK(cg_boco_write(file, base, zone, bocoInfo.name.c_str(), bocoInfo.type,
                bocoInfo.ptsetType, bocoInfo.npnts, bocoInfo.points.data(), &boco));
            CGNS_CHECK(cg_boco_gridlocation_write(file, base, zone, boco, bocoInfo.location));
        }

        CGNS_CHECK(cg_sol_write(file, base, zone, "OverkitState", CGNS_ENUMV(Vertex), &sol));

        iPoint = 0;
        for (int k = range.Begin(2); k < range.End(2); ++k) {
            for (int j = range.Begin(1); j < range.End(1); ++j) {
                for (int i = range.Begin(0); i < range.End(0); ++i, ++iPoint) {
                    packedStateValues[(size_t)iPoint] = static_cast<int>(flags(i, j, k));
                }
            }
        }

        CGNS_CHECK(cg_field_write(file, base, zone, sol, CGNS_ENUMV(Integer), "StateFlags",
            packedStateValues.data(), &field));

        for (size_t f = 0; f < sizeof(StateFlagFields)/sizeof(StateFlagFields[0]); ++f) {
            iPoint = 0;
            for (int k = range.Begin(2); k < range.End(2); ++k) {
                for (int j = range.Begin(1); j < range.End(1); ++j) {
                    for (int i = range.Begin(0); i < range.End(0); ++i, ++iPoint) {
                        stateValues[(size_t)iPoint] =
                            ((flags(i, j, k) & StateFlagFields[f].Flag) != ovk::state_flags::NONE) ? 1 : 0;
                    }
                }
            }

            CGNS_CHECK(cg_field_write(file, base, zone, sol, CGNS_ENUMV(Integer),
                StateFlagFields[f].Name, stateValues.data(), &field));
        }
    }

    CGNS_CHECK(cg_close(file));
}

static std::vector<long long> GetBoundaryPoints(int fn, int base, int zone, int indexDim,
    const std::string &bcNameToMatch, const ovk::range &globalRange) {

    std::vector<long long> points;
    int nbocos = 0;
    CGNS_CHECK(cg_nbocos(fn, base, zone, &nbocos));

    const int ni = globalRange.Size(0);
    const int nj = globalRange.Size(1);
    const int nk = globalRange.Size(2);
    const long long totalPoints = static_cast<long long>(ni) * nj * nk;

    auto PointSetTypeName = [](CGNS_PointSetType_t ptsetType) -> const char * {
        if (ptsetType == CGNS_ENUMV(PointRange)) return "PointRange";
        if (ptsetType == CGNS_ENUMV(PointList)) return "PointList";
        return "Other";
    };

    std::cerr << "[debug] GetBoundaryPoints: base=" << base
        << ", zone=" << zone
        << ", indexDim=" << indexDim
        << ", match=\"" << bcNameToMatch << "\""
        << ", globalRange=[" << globalRange.Begin(0) << ":" << globalRange.End(0)
        << ", " << globalRange.Begin(1) << ":" << globalRange.End(1)
        << ", " << globalRange.Begin(2) << ":" << globalRange.End(2) << "]"
        << std::endl;
    std::cerr << "[debug]   zone dimensions: ni=" << ni << ", nj=" << nj
        << ", nbocos=" << nbocos << std::endl;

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

        std::cerr << "[debug]   boco " << iBoco
            << ": name=\"" << name << "\""
            << ", type=" << int(type)
            << ", ptsetType=" << PointSetTypeName(ptsetType)
            << " (" << int(ptsetType) << ")"
            << ", npnts=" << npnts
            << ", ndataset=" << ndataset
            << std::endl;

        if (type == CGNS_ENUMV(BCTypeNull)) {
            std::cerr << "[debug]     skipped: BCTypeNull" << std::endl;
            continue;
        }
        if (!MatchesBoundaryName(name, bcNameToMatch)) {
            std::cerr << "[debug]     skipped: name does not match target (exact/fuzzy)" << std::endl;
            continue;
        }

        std::cerr << "[debug]     matched target BC name, reading points..." << std::endl;

        if (ptsetType == CGNS_ENUMV(PointRange)) {
            cgsize_t bocoRange[6] = {0, 0, 0, 0, 0, 0};
            CGNS_CHECK(cg_boco_read(fn, base, zone, iBoco, bocoRange, nullptr));

            std::cerr << "[debug]     PointRange raw = ["
                << bocoRange[0] << ", " << bocoRange[1] << ", "
                << bocoRange[2] << ", " << bocoRange[3] << ", "
                << bocoRange[4] << ", " << bocoRange[5] << "]"
                << std::endl;

            int kBegin = 0;
            int kEnd = 1;
            if (indexDim == 3) {
                kBegin = int(bocoRange[4]) - 1;
                kEnd = int(bocoRange[5]);
            }

            std::cerr << "[debug]     expanded loops: i=[" << int(bocoRange[0]) - 1 << ", "
                << int(bocoRange[1]) << "), j=[" << int(bocoRange[2]) - 1 << ", "
                << int(bocoRange[3]) << "), k=[" << kBegin << ", " << kEnd << ")"
                << std::endl;

            for (int k = kBegin; k < kEnd; ++k) {
                for (int j = int(bocoRange[2]) - 1; j < int(bocoRange[3]); ++j) {
                    for (int i = int(bocoRange[0]) - 1; i < int(bocoRange[1]); ++i) {
                        if (i < 0 || i >= ni || j < 0 || j >= nj || k < 0 || k >= nk) {
                            std::cerr << "[debug]       skipped out-of-range point (i,j,k)=("
                                << i << ", " << j << ", " << k << ")"
                                << " for size (" << ni << ", " << nj << ", " << nk << ")"
                                << std::endl;
                            continue;
                        }

                        long long flat = FlattenIndex(i, j, k, ni, nj);
                        if (flat < 0 || flat >= totalPoints) {
                            std::cerr << "[debug]       skipped invalid flat index " << flat
                                << " for point (i,j,k)=(" << i << ", " << j << ", " << k
                                << ")" << std::endl;
                            continue;
                        }

                        std::cerr << "[debug]       point (i,j,k)=(" << i << ", " << j
                            << ", " << k << ") -> flat=" << flat << std::endl;
                        points.push_back(flat);
                    }
                }
            }
        } else if (ptsetType == CGNS_ENUMV(PointList)) {
            std::vector<cgsize_t> nodeList((size_t)npnts * (size_t)indexDim);
            CGNS_CHECK(cg_boco_read(fn, base, zone, iBoco, nodeList.data(), nullptr));

            std::cerr << "[debug]     PointList raw nodes:" << std::endl;

            for (cgsize_t p = 0; p < npnts; ++p) {
                int i = int(nodeList[(size_t)indexDim * p]) - 1;
                int j = int(nodeList[(size_t)indexDim * p + 1]) - 1;
                int k = 0;
                if (indexDim == 3) {
                    k = int(nodeList[(size_t)indexDim * p + 2]) - 1;
                }

                if (i < 0 || i >= ni || j < 0 || j >= nj || k < 0 || k >= nk) {
                    std::cerr << "[debug]       skipped out-of-range point list entry " << (p + 1)
                        << ": (i,j,k)=(" << i << ", " << j << ", " << k << ")"
                        << " for size (" << ni << ", " << nj << ", " << nk << ")"
                        << std::endl;
                    continue;
                }

                long long flat = FlattenIndex(i, j, k, ni, nj);
                if (flat < 0 || flat >= totalPoints) {
                    std::cerr << "[debug]       skipped invalid flat index " << flat
                        << " for point list entry " << (p + 1) << std::endl;
                    continue;
                }

                std::cerr << "[debug]       point " << (p + 1)
                    << ": (i,j,k)=(" << i << ", " << j << ", " << k
                    << ") -> flat=" << flat << std::endl;
                points.push_back(flat);
            }
        } else {
            std::cerr << "[debug]     unsupported point set type, aborting" << std::endl;
            throw std::runtime_error("Unsupported CGNS point set type.");
        }
    }

    std::cerr << "[debug] GetBoundaryPoints finished: matched points=" << points.size();
    if (!points.empty()) {
        std::cerr << ", first=" << points.front() << ", last=" << points.back();
    }
    std::cerr << std::endl;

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
    ovk::state &state, const std::vector<std::string> &domainBoundaryNames,
    const std::vector<std::string> &internalBoundaryNames) {

    // 取得当前网格对应的状态标志场。后续会直接在这个数组里标记
    // ACTIVE / DOMAIN_BOUNDARY / INTERNAL_BOUNDARY 等状态位。
    auto flagsHandle = state.EditFlags();
    auto &flags = *flagsHandle;

    // 先把整个网格的所有点都标记为 ACTIVE，表示这些点最初都参与求解。
    // 之后再根据 CGNS 里的边界信息，把部分点额外标记为域边界或内部边界。
    for (int k = globalRange.Begin(2); k < globalRange.End(2); ++k) {
        for (int j = globalRange.Begin(1); j < globalRange.End(1); ++j) {
            for (int i = globalRange.Begin(0); i < globalRange.End(0); ++i) {
                flags(i, j, k) = ovk::state_flags::ACTIVE;
            }
        }
    }

    // 计算当前网格在 i/j 方向上的尺寸。
    // 这里用于把 CGNS 里返回的三维点编号，转换成 Overkit 内部的一维 flat 索引。
    const int ni = globalRange.Size(0);
    const int nj = globalRange.Size(1);

    // 读取并处理“域边界”对应的 BC 名称，例如 Far / FarField / FAR_1。
    // 这些点通常代表计算域的外边界，需要被标记成 DOMAIN_BOUNDARY。
    std::vector<long long> boundaryPoints;
    std::set<long long> boundaryPointSet;
    for (size_t i = 0; i < domainBoundaryNames.size(); ++i) {
        std::vector<long long> matchedPoints = GetBoundaryPoints(fn, base, zone, indexDim,
            domainBoundaryNames[i], globalRange);
        for (size_t p = 0; p < matchedPoints.size(); ++p) {
            boundaryPointSet.insert(matchedPoints[p]);
        }
    }
    boundaryPoints.assign(boundaryPointSet.begin(), boundaryPointSet.end());
    for (size_t i = 0; i < boundaryPoints.size(); ++i) {
        long long flat = boundaryPoints[i];
        // flat 索引 -> (i, j, k)
        int k = int(flat / (static_cast<long long>(ni) * nj));
        int j = int((flat % (static_cast<long long>(ni) * nj)) / ni);
        int iPoint = int(flat % ni);

        // 将这些点标记为域边界点：求解器通常会在这里施加远场或外边界条件。
        flags(iPoint, j, k) |= ovk::state_flags::DOMAIN_BOUNDARY;
    }

    // 读取并处理“内部边界”对应的 BC 名称，例如 ViscousWall。
    // 这类点通常是实体壁面或机体表面，需要保留为内部边界。
    std::vector<long long> internalPoints;

    if (internalBoundaryNames.empty()) {
        std::cerr << "[debug] No internal boundary patterns provided." << std::endl;
    } else {
        std::cerr << "[debug] Internal boundary patterns:";
        for (size_t i = 0; i < internalBoundaryNames.size(); ++i) {
            std::cerr << (i == 0 ? " " : ", ") << '"' << internalBoundaryNames[i] << '"';
        }
        std::cerr << std::endl;
    }

    internalPoints.clear();
    int nbocos = 0;
    CGNS_CHECK(cg_nbocos(fn, base, zone, &nbocos));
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

        if (type == CGNS_ENUMV(BCTypeNull)) {
            continue;
        }

        if (!MatchesAnyBoundaryName(name, internalBoundaryNames)) {
            continue;
        }

        std::vector<long long> matchedPoints = GetBoundaryPoints(fn, base, zone, indexDim,
            name, globalRange);
        internalPoints.insert(internalPoints.end(), matchedPoints.begin(), matchedPoints.end());
    }

    for (size_t i = 0; i < internalPoints.size(); ++i) {
        long long flat = internalPoints[i];
        // flat 索引 -> (i, j, k)
        int k = int(flat / (static_cast<long long>(ni) * nj));
        int j = int((flat % (static_cast<long long>(ni) * nj)) / ni);
        int iPoint = int(flat % ni);

        // 将这些点标记为内部边界点：求解器通常会在这些点上施加壁面条件、
        // 无滑移条件或其他实体表面相关条件。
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

static BoundingBox ComputeGeometryBounds(const ovk::geometry &geom) {
    const ovk::array<ovk::distributed_field<double>> &coords = geom.Coords();
    const ovk::range &range = geom.Grid().LocalRange();

    BoundingBox bounds;
    bool first = true;

    for (int k = range.Begin(2); k < range.End(2); ++k) {
        for (int j = range.Begin(1); j < range.End(1); ++j) {
            for (int i = range.Begin(0); i < range.End(0); ++i) {
                double x = coords(0)(i, j, k);
                double y = coords(1)(i, j, k);
                double z = coords(2)(i, j, k);
                if (first) {
                    bounds.Min[0] = bounds.Max[0] = x;
                    bounds.Min[1] = bounds.Max[1] = y;
                    bounds.Min[2] = bounds.Max[2] = z;
                    first = false;
                } else {
                    if (x < bounds.Min[0]) bounds.Min[0] = x;
                    if (x > bounds.Max[0]) bounds.Max[0] = x;
                    if (y < bounds.Min[1]) bounds.Min[1] = y;
                    if (y > bounds.Max[1]) bounds.Max[1] = y;
                    if (z < bounds.Min[2]) bounds.Min[2] = z;
                    if (z > bounds.Max[2]) bounds.Max[2] = z;
                }
            }
        }
    }

    bounds.Valid = !first;
    return bounds;
}

static void PrintGeometryBounds(const BoundingBox &bounds, const char *label) {
    if (!bounds.Valid) {
        std::cout << label << " bounds: <empty>" << std::endl;
        return;
    }

    std::cout << label << " bounds: "
        << "X[" << bounds.Min[0] << ", " << bounds.Max[0] << "] "
        << "Y[" << bounds.Min[1] << ", " << bounds.Max[1] << "] "
        << "Z[" << bounds.Min[2] << ", " << bounds.Max[2] << "]" << std::endl;
}

static double GeometryBoundsDiagonal(const BoundingBox &bounds) {
    if (!bounds.Valid) return 0.0;
    double dx = bounds.Max[0] - bounds.Min[0];
    double dy = bounds.Max[1] - bounds.Min[1];
    double dz = bounds.Max[2] - bounds.Min[2];
    return std::sqrt(dx*dx + dy*dy + dz*dz);
}

static double AxisSeparation(double minA, double maxA, double minB, double maxB) {
    if (maxA < minB) return minB - maxA;
    if (maxB < minA) return minA - maxB;
    return 0.0;
}

static double AxisOverlap(double minA, double maxA, double minB, double maxB) {
    return std::min(maxA, maxB) - std::max(minA, minB);
}

static bool ShouldEnableOverlappable(const BoundingBox &a, const BoundingBox &b,
    double nearDistance, double minThicknessRatio) {

    if (!a.Valid || !b.Valid) return false;

    double gapX = AxisSeparation(a.Min[0], a.Max[0], b.Min[0], b.Max[0]);
    double gapY = AxisSeparation(a.Min[1], a.Max[1], b.Min[1], b.Max[1]);
    double gapZ = AxisSeparation(a.Min[2], a.Max[2], b.Min[2], b.Max[2]);

    bool separated = (gapX > 0.0 || gapY > 0.0 || gapZ > 0.0);
    double gapDistance = std::sqrt(gapX*gapX + gapY*gapY + gapZ*gapZ);

    double overlapX = AxisOverlap(a.Min[0], a.Max[0], b.Min[0], b.Max[0]);
    double overlapY = AxisOverlap(a.Min[1], a.Max[1], b.Min[1], b.Max[1]);
    double overlapZ = AxisOverlap(a.Min[2], a.Max[2], b.Min[2], b.Max[2]);

    int overlapAxes = 0;
    if (overlapX > 0.0) ++overlapAxes;
    if (overlapY > 0.0) ++overlapAxes;
    if (overlapZ > 0.0) ++overlapAxes;

    double diagA = GeometryBoundsDiagonal(a);
    double diagB = GeometryBoundsDiagonal(b);
    double refScale = std::max(diagA, diagB);
    double minThickness = minThicknessRatio * refScale;

    // 1) AABB 相交：必须有实际重叠厚度，不能只是“贴边”。
    if (!separated) {
        double thickness = std::min(overlapX, std::min(overlapY, overlapZ));
        return thickness > minThickness && overlapAxes >= 2;
    }

    // 2) AABB 不相交但距离很近：需要在至少两个方向上具有有效邻近关系，
    //    这样才更像候选 overset 区，而不是完全无关的块。
    if (gapDistance > nearDistance) {
        return false;
    }

    return overlapAxes >= 2;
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
    BoundaryMatchConfig boundaryConfig = ParseBoundaryMatchConfig(argc, argv);

    try {
        std::cout << "[config] domain boundary patterns:";
        for (size_t i = 0; i < boundaryConfig.DomainBoundaryNames.size(); ++i) {
            std::cout << (i == 0 ? " " : ", ") << boundaryConfig.DomainBoundaryNames[i];
        }
        std::cout << std::endl;
        std::cout << "[config] internal boundary patterns:";
        for (size_t i = 0; i < boundaryConfig.InternalBoundaryNames.size(); ++i) {
            std::cout << (i == 0 ? " " : ", ") << boundaryConfig.InternalBoundaryNames[i];
        }
        std::cout << std::endl;

        auto context = std::make_shared<ovk::context>(ovk::CreateContext(ovk::context::params()
            .SetComm(MPI_COMM_WORLD)
            .SetStatusLoggingThreshold(1)));

        ovk::domain domain = ovk::CreateDomain(context, ovk::domain::params()
            .SetName("WingBody")
            .SetDimension(3)
            .SetComm(MPI_COMM_WORLD));

        CGNS_CHECK(cg_open("wing.cgns", CG_MODE_READ, &fnWing));
        CGNS_CHECK(cg_open("body.cgns", CG_MODE_READ, &fnBody));

        std::vector<CgnsZoneSelection> wingZones = CollectStructuredZones(fnWing);
        std::vector<CgnsZoneSelection> bodyZones = CollectStructuredZones(fnBody);

        std::vector<LoadedGridSpec> loadedGrids;
        loadedGrids.reserve(wingZones.size() + bodyZones.size());

        int nextGridID = 1;
        for (size_t i = 0; i < wingZones.size(); ++i) {
            LoadedGridSpec spec;
            spec.id = nextGridID++;
            spec.fn = fnWing;
            spec.sourceLabel = "Wing";
            spec.zone = wingZones[i];
            int ni = int(spec.zone.size[0][0]);
            int nj = int(spec.zone.size[0][1]);
            int nk = (spec.zone.indexDim == 3) ? int(spec.zone.size[0][2]) : 1;
            spec.range = MakeRange3(ni, nj, nk);
            spec.bocos = CollectZoneBocos(fnWing, spec.zone.base, spec.zone.zone);
            spec.families = CollectBaseFamilies(fnWing, spec.zone.base);
            spec.hasWingTag = HasTag(spec.bocos, spec.families, spec.zone.zoneName, "WING");
            spec.hasFarTag = HasTag(spec.bocos, spec.families, spec.zone.zoneName, "FAR");
            spec.isOverlapCandidate = spec.hasWingTag || spec.hasFarTag;
            spec.role = DetermineRole(spec);
            loadedGrids.push_back(spec);
        }

        for (size_t i = 0; i < bodyZones.size(); ++i) {
            LoadedGridSpec spec;
            spec.id = nextGridID++;
            spec.fn = fnBody;
            spec.sourceLabel = "Body";
            spec.zone = bodyZones[i];
            int ni = int(spec.zone.size[0][0]);
            int nj = int(spec.zone.size[0][1]);
            int nk = (spec.zone.indexDim == 3) ? int(spec.zone.size[0][2]) : 1;
            spec.range = MakeRange3(ni, nj, nk);
            spec.bocos = CollectZoneBocos(fnBody, spec.zone.base, spec.zone.zone);
            spec.families = CollectBaseFamilies(fnBody, spec.zone.base);
            spec.hasWingTag = HasTag(spec.bocos, spec.families, spec.zone.zoneName, "WING");
            spec.hasFarTag = HasTag(spec.bocos, spec.families, spec.zone.zoneName, "FAR");
            spec.isOverlapCandidate = spec.hasWingTag || spec.hasFarTag;
            spec.role = DetermineRole(spec);
            loadedGrids.push_back(spec);
        }

        std::cout << "Wing structured zones loaded: " << wingZones.size() << std::endl;
        std::cout << "Body structured zones loaded: " << bodyZones.size() << std::endl;

        std::vector<int> gridIDs;
        gridIDs.reserve(loadedGrids.size());
        std::vector<int> wingGridIDs;
        std::vector<int> bodyGridIDs;
        for (size_t i = 0; i < loadedGrids.size(); ++i) {
            gridIDs.push_back(loadedGrids[i].id);
            if (loadedGrids[i].sourceLabel == "Wing") {
                wingGridIDs.push_back(loadedGrids[i].id);
            } else if (loadedGrids[i].sourceLabel == "Body") {
                bodyGridIDs.push_back(loadedGrids[i].id);
            }
        }

        for (size_t i = 0; i < loadedGrids.size(); ++i) {
            const LoadedGridSpec &spec = loadedGrids[i];
            ovk::grid::params gridParams = ovk::grid::params()
                .SetName(spec.sourceLabel + ":" + spec.zone.zoneName)
                .SetDimension(3)
                .SetComm(MPI_COMM_WORLD)
                .SetGlobalRange(spec.range)
                .SetLocalRange(spec.range);
            domain.CreateGrid(spec.id, ovk::optional<ovk::grid::params>(gridParams));
        }

        domain.CreateComponent<ovk::geometry_component>(1);
        domain.CreateComponent<ovk::state_component>(2);
        {
            auto geomCompHandle = domain.EditComponent<ovk::geometry_component>(1);
            auto &geomComp = *geomCompHandle;
            auto stateCompHandle = domain.EditComponent<ovk::state_component>(2);
            auto &stateComp = *stateCompHandle;

            for (size_t i = 0; i < loadedGrids.size(); ++i) {
                const LoadedGridSpec &spec = loadedGrids[i];
                int ni = int(spec.zone.size[0][0]);
                int nj = int(spec.zone.size[0][1]);
                int nk = (spec.zone.indexDim == 3) ? int(spec.zone.size[0][2]) : 1;

                geomComp.CreateGeometry(spec.id, ovk::optional<ovk::geometry::params>(ovk::geometry::params()
                    .SetType(ovk::geometry_type::CURVILINEAR)));
                stateComp.CreateState(spec.id);

                auto geomHandle = geomComp.EditGeometry(spec.id);
                ovk::geometry &geom = *geomHandle;
                FillGeometryFromCGNS(spec.fn, spec.zone.base, spec.zone.zone, ni, nj, nk,
                    spec.zone.indexDim, geom);

                auto stateHandle = stateComp.EditState(spec.id);
                ovk::state &state = *stateHandle;
                FillStateFromCGNS(spec.fn, spec.zone.base, spec.zone.zone, spec.zone.indexDim,
                    spec.range, state, boundaryConfig.DomainBoundaryNames,
                    boundaryConfig.InternalBoundaryNames);

                std::string label = spec.sourceLabel + ":" + spec.zone.zoneName;
                loadedGrids[i].bounds = ComputeGeometryBounds(geomComp.Geometry(spec.id));
                PrintGeometryBounds(loadedGrids[i].bounds, label.c_str());
                PrintZoneIdentity(loadedGrids[i]);
            }
        }

        std::cout << "Loaded " << loadedGrids.size() << " grids from both CGNS files." << std::endl;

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

            opts.SetInferBoundaries(ovk::ALL_GRIDS, true);
            opts.SetEdgeSmoothing(ovk::ALL_GRIDS, 2);
            opts.SetFringeSize(ovk::ALL_GRIDS, 2);

            int overlappablePairCount = 0;
            for (size_t iWing = 0; iWing < loadedGrids.size(); ++iWing) {
                if (loadedGrids[iWing].sourceLabel != "Wing") continue;
                if (!loadedGrids[iWing].isOverlapCandidate) continue;
                for (size_t iBody = 0; iBody < loadedGrids.size(); ++iBody) {
                    if (loadedGrids[iBody].sourceLabel != "Body") continue;
                    if (!loadedGrids[iBody].isOverlapCandidate) continue;

                    const double nearDistance = 0.10 * std::max(
                        GeometryBoundsDiagonal(loadedGrids[iWing].bounds),
                        GeometryBoundsDiagonal(loadedGrids[iBody].bounds));

                    if (!ShouldEnableOverlappable(loadedGrids[iWing].bounds,
                            loadedGrids[iBody].bounds, nearDistance, 0.01)) {
                        continue;
                    }

                    std::cout << "Overlappable candidate: Wing zone "
                        << loadedGrids[iWing].zone.zoneName
                        << " <-> Body zone "
                        << loadedGrids[iBody].zone.zoneName << std::endl;
                    std::cout << "  Wing tags: WING=" << (loadedGrids[iWing].hasWingTag ? "yes" : "no")
                        << ", FAR=" << (loadedGrids[iWing].hasFarTag ? "yes" : "no") << std::endl;
                    std::cout << "  Body tags: WING=" << (loadedGrids[iBody].hasWingTag ? "yes" : "no")
                        << ", FAR=" << (loadedGrids[iBody].hasFarTag ? "yes" : "no") << std::endl;

                    const ovk::elem<int,2> wingBody(loadedGrids[iWing].id, loadedGrids[iBody].id);
                    const ovk::elem<int,2> bodyWing(loadedGrids[iBody].id, loadedGrids[iWing].id);

                    opts.SetOverlappable(wingBody, true);
                    opts.SetOverlappable(bodyWing, true);
                    opts.SetCutBoundaryHoles(wingBody, true);
                    opts.SetOccludes(wingBody, ovk::occludes::ALL);
                    opts.SetOccludes(bodyWing, ovk::occludes::NONE);
                    opts.SetConnectionType(wingBody, ovk::connection_type::LINEAR);
                    opts.SetConnectionType(bodyWing, ovk::connection_type::LINEAR);
                    opts.SetEdgePadding(wingBody, 1);
                    opts.SetMinimizeOverlap(wingBody, true);
                    opts.SetDisjointConnections(wingBody, true);
                    opts.SetDisjointConnections(bodyWing, true);
                    ++overlappablePairCount;
                }
            }

            std::cout << "Enabled overlappable Wing/Body pairs: " << overlappablePairCount << std::endl;
        }

        std::cout << "Starting overset assembly..." << std::endl;
        assembler.Assemble();
        std::cout << "Assembly finished." << std::endl;

        {
            const auto &geomComp = domain.Component<ovk::geometry_component>(1);
            const auto &stateComp = domain.Component<ovk::state_component>(2);
            WriteAssembledCgns("wing_body_assembled.cgns", loadedGrids, geomComp, stateComp);
        }

        {
            const auto &stateComp = domain.Component<ovk::state_component>(2);
            for (size_t i = 0; i < loadedGrids.size(); ++i) {
                const LoadedGridSpec &spec = loadedGrids[i];
                const ovk::state &state = stateComp.State(spec.id);
                std::cout << spec.sourceLabel << ":" << spec.zone.zoneName
                    << " orphan points: " << CountOrphans(state) << std::endl;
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