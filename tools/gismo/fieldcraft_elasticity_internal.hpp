#pragma once

#include <gismo.h>
#include <boost/property_tree/ptree.hpp>
#include <json/json.h>
#include <array>
#include <map>
#include <string>
#include <vector>

namespace fieldcraft {
using Json = boost::property_tree::ptree;
using JsonOut = ::Json::Value;
using Geometry = gismo::gsTensorNurbs<3>;

constexpr int kLocalScalarDofs=27, kComponents=3;
constexpr double kXmlReadbackTolerance=1.0e-12;
constexpr double kYoungsModulusMpa=210000.0, kPoissonsRatio=0.3, kTractionMpa=6.25;
index_t mapperLocalIndex(int nativeLocal);

struct Side {
    index_t patch=-1, axis=-1;
    int boundary_id=-1;
    bool upper=false;
    std::string patch_name, side_name;
    gismo::patchSide asPatchSide() const;
    std::string key() const;
    std::string designId() const;
};

struct Bundle {
    std::string directory;
    std::string case_name;
    int level=0, patch_count=0, interface_count=0, boundary_count=0;
    int scalar_dofs=0;
    Json geometry_map, boundary_map, analysis_map, export_audit, source_manifest;
    std::map<std::string,std::string> input_hashes;
    std::vector<std::string> patch_names;
    std::vector<Side> support, load, external;
    std::vector<gismo::boundaryInterface> interfaces;
    gismo::gsMultiPatch<> geometry;
    gismo::gsMultiBasis<> basis;
    std::array<gismo::gsDofMapper,3> free_mappers;
    int checked_trace_pairs=0;
};

struct Arguments {
    std::string bundle, output, mode, supplement_sha, authorization_record_sha256;
    std::vector<std::string> argv;
    int quadrature_order=0;
};

std::string readBytes(const std::string &path);
std::string sha256(const std::string &bytes);
std::string pathJoin(const std::string &a, const std::string &b);
std::string fileHash(const std::string &path);
Json parseJson(const std::string &path);
Bundle loadBundle(const Arguments &args);
JsonOut validationOutput(const Bundle &bundle, const Arguments &args, const std::string &binaryPath);
void writeOutput(const std::string &filename, const JsonOut &value);
std::string requireFrozenPilotGate(const Arguments &args, const std::string &binaryPath);
void runFrozenPilot(Bundle &bundle, const Arguments &args, const std::string &binaryPath);
Arguments parseArguments(int argc, char **argv);
} // namespace fieldcraft
