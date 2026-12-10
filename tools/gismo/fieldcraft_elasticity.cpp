// Capability: solve-free G+Smo XML and C0-mapper validation for FieldCraft bundles.

#include "fieldcraft_elasticity_internal.hpp"
#include <boost/property_tree/json_parser.hpp>
#include <openssl/evp.h>

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits.h>
#include <set>
#include <sstream>
#include <stdexcept>
#include <sys/stat.h>
#include <tuple>
#include <unistd.h>

#ifndef SCT_GISMO_SHA
#define SCT_GISMO_SHA "unknown"
#endif

namespace fieldcraft {

using namespace gismo;

gismo::patchSide Side::asPatchSide() const {
    return gismo::patchSide(patch, gismo::boxSide(gismo::boxSide::index(static_cast<short_t>(axis), upper)));
}
std::string Side::key() const {
    return std::to_string(patch) + ":" + std::to_string(axis) + ":" + (upper ? "1" : "0");
}
std::string Side::designId() const { return patch_name + ":" + side_name; }

std::string readBytes(const std::string &path) {
    std::ifstream input(path.c_str(), std::ios::binary);
    if (!input) throw std::runtime_error("cannot read file: " + path);
    std::ostringstream bytes;
    bytes << input.rdbuf();
    if (!input.good() && !input.eof()) throw std::runtime_error("failed while reading: " + path);
    return bytes.str();
}

std::string sha256(const std::string &bytes) {
    unsigned char digest[EVP_MAX_MD_SIZE];
    unsigned int length = 0;
    if (EVP_Digest(bytes.data(), bytes.size(), digest, &length, EVP_sha256(), nullptr) != 1)
        throw std::runtime_error("OpenSSL SHA-256 calculation failed");
    std::ostringstream hex;
    hex << std::hex;
    for (unsigned int i = 0; i < length; ++i)
        hex << (digest[i] < 16 ? "0" : "") << static_cast<unsigned>(digest[i]);
    return hex.str();
}

Json parseJson(const std::string &path) {
    Json value;
    try { boost::property_tree::read_json(path, value); }
    catch (const std::exception &error) {
        throw std::runtime_error("invalid JSON in " + path + ": " + error.what());
    }
    return value;
}

template <typename T>
std::vector<T> arrayValues(const Json &array, const std::string &label) {
    std::vector<T> result;
    for (const auto &entry : array) {
        try { result.push_back(entry.second.get_value<T>()); }
        catch (const std::exception &) { throw std::runtime_error("malformed array: " + label); }
    }
    return result;
}

std::vector<int> intArray(const Json &parent, const std::string &key) {
    return arrayValues<int>(parent.get_child(key), key);
}

Json jsonArray(const std::vector<std::string> &values) {
    Json array;
    for (const auto &value : values) { Json item; item.put_value(value); array.push_back({"", item}); }
    return array;
}

Json intJsonArray(const std::vector<int> &values) {
    Json array;
    for (int value : values) { Json item; item.put_value(value); array.push_back({"", item}); }
    return array;
}

Json doubleJsonArray(const std::vector<double> &values) {
    Json array;
    for (double value : values) { Json item; item.put_value(value); array.push_back({"", item}); }
    return array;
}

std::string pathJoin(const std::string &a, const std::string &b) {
    return a + (a.empty() || a.back() == '/' ? "" : "/") + b;
}

std::string fileHash(const std::string &path) { return sha256(readBytes(path)); }

boxSide makeSide(index_t axis, bool upper) {
    if (axis < 0 || axis > 2) throw std::runtime_error("side axis is outside the 3D parameter domain");
    return boxSide(boxSide::index(static_cast<short_t>(axis), upper));
}

boundaryInterface makeInterface(const Side &first, const Side &second,
                                bool swap, bool flipFirst, bool flipSecond) {
    gsVector<index_t> directionMap(3);
    gsVector<bool> directionOrientation(3);
    directionMap.setZero();
    directionOrientation.setConstant(true);
    directionMap(first.axis) = second.axis;
    directionOrientation(first.axis) = first.upper == second.upper;
    std::array<index_t, 2> firstTangents{};
    std::array<index_t, 2> secondTangents{};
    for (index_t axis = 0, i = 0, j = 0; axis < 3; ++axis) {
        if (axis != first.axis) firstTangents[i++] = axis;
        if (axis != second.axis) secondTangents[j++] = axis;
    }
    for (index_t outputAxis = 0; outputAxis < 2; ++outputAxis) {
        const index_t sourceAxis = swap ? 1 - outputAxis : outputAxis;
        const bool flip = outputAxis == 0 ? flipFirst : flipSecond;
        directionMap(firstTangents[outputAxis]) = secondTangents[sourceAxis];
        directionOrientation(firstTangents[outputAxis]) = !flip;
    }
    return boundaryInterface(first.asPatchSide(), second.asPatchSide(),
                             directionMap, directionOrientation);
}

Side readSide(const Json &entry, const std::vector<std::string> &names,
              bool requireSideName = false) {
    Side side;
    side.patch = entry.get<index_t>("patch_id");
    side.axis = entry.get<index_t>("axis");
    side.upper = entry.get<bool>("upper");
    side.boundary_id = entry.get<int>("boundary_id", -1);
    side.patch_name = entry.get<std::string>("patch");
    if (side.patch < 0 || side.patch >= static_cast<index_t>(names.size()) || side.axis < 0 || side.axis > 2)
        throw std::runtime_error("boundary side has an out-of-range patch or axis");
    if (names[side.patch] != side.patch_name)
        throw std::runtime_error("boundary side patch identity disagrees with geometry-map order");
    const std::string sideAxis = std::string("uvw").substr(static_cast<std::size_t>(side.axis), 1);
    side.side_name = sideAxis + (side.upper ? "1" : "0");
    if (requireSideName && entry.get<std::string>("side") != side.side_name)
        throw std::runtime_error("boundary side string disagrees with axis/upper mapping");
    return side;
}

index_t mapperLocalIndex(int nativeLocal) {
    if (nativeLocal < 0 || nativeLocal >= kLocalScalarDofs)
        throw std::runtime_error("native local node is outside the Q2 patch");
    const index_t u = nativeLocal / 9;
    const index_t v = (nativeLocal / 3) % 3;
    const index_t w = nativeLocal % 3;
    return u + 3 * v + 9 * w;
}

void validateSchema(Bundle &bundle,
                    const Json &analysisMap, const Json &exportAudit,
                    std::vector<std::string> &patchNames) {
    const Json &geometryMap = bundle.geometry_map;
    const Json &boundaryMap = bundle.boundary_map;
    bundle.case_name = analysisMap.get<std::string>("case");
    bundle.level = analysisMap.get<int>("level");
    const bool h0 = bundle.level == 0;
    if (geometryMap.get<std::string>("schema") != "gismo_geometry_map_v1"
        || boundaryMap.get<std::string>("schema") != "gismo_boundary_map_v1"
        || analysisMap.get<std::string>("schema") != "gismo_fieldcraft_analysis_map_v1"
        || (h0 && exportAudit.get<std::string>("schema") != "gismo_fieldcraft_h0_bundle_audit_v1")
        || (!h0 && !exportAudit.empty()))
        throw std::runtime_error("unsupported G+Smo bundle schema");
    const auto &parents = geometryMap.get_child("parents");
    const auto &patchOrder = analysisMap.get_child("patch_order");
    bundle.patch_count = static_cast<int>(parents.size());
    bundle.interface_count = static_cast<int>(boundaryMap.get_child("interfaces").size());
    bundle.boundary_count = static_cast<int>(boundaryMap.get_child("external_sides").size());
    const Json &space = analysisMap.get_child("space");
    bundle.scalar_dofs = space.get<int>("scalar_dof_count");
    if (bundle.patch_count <= 0 || bundle.interface_count <= 0 || bundle.boundary_count <= 0
        || bundle.scalar_dofs <= 0)
        throw std::runtime_error("bundle has an empty patch, topology, or analysis dimension");
    if (patchOrder.size() != static_cast<std::size_t>(bundle.patch_count))
        throw std::runtime_error("analysis-map patch count differs from geometry-map");
    std::vector<std::string> orderedNames = arrayValues<std::string>(patchOrder, "analysis patch_order");
    if (orderedNames != patchNames)
        throw std::runtime_error("analysis patch order differs from geometry-map manifest order");
    const Json &manifestCells = bundle.source_manifest.get_child("cells");
    const Json &manifestInterfaces = bundle.source_manifest.get_child("c0_faces");
    const Json &manifestBoundary = bundle.source_manifest.get_child("boundary_faces");
    if (manifestCells.size() != static_cast<std::size_t>(bundle.patch_count)
        || manifestInterfaces.size() != static_cast<std::size_t>(bundle.interface_count)
        || manifestBoundary.size() != static_cast<std::size_t>(bundle.boundary_count)
        || bundle.source_manifest.get<int>("space.scalar_ndof") != bundle.scalar_dofs)
        throw std::runtime_error("bundle maps disagree with source-manifest topology counts");
    if (bundle.case_name != "x64_y64" || bundle.level < 0 || bundle.level > 3
        || bundle.case_name != bundle.source_manifest.get<std::string>("case")
        || bundle.level != bundle.source_manifest.get<int>("space.level"))
        throw std::runtime_error("bundle is outside the frozen x64_y64 h0-h3 geometry class");
    int parentIndex = 0;
    for (const auto &entry : parents) {
        const Json &parent = entry.second;
        const int id = parent.get<int>("gismo_id");
        if (id != parentIndex)
            throw std::runtime_error("geometry-map G+Smo IDs are not contiguous manifest-order ordinals");
        const auto degree = intArray(parent, "degrees");
        const auto shape = intArray(parent, "shape");
        if (degree != std::vector<int>({2, 2, 2}) || shape != std::vector<int>({3, 3, 3}))
            throw std::runtime_error("only one-span Q2 3x3x3 h0 patches are admitted");
        const std::string name = parent.get<std::string>("native_parent_id");
        if (patchNames[parentIndex] != name)
            throw std::runtime_error("geometry-map parent identity differs from cached manifest order");
        ++parentIndex;
    }
    if (h0 && (exportAudit.get<int>("patch_count") != bundle.patch_count
        || exportAudit.get<int>("interface_count") != bundle.interface_count
        || exportAudit.get<int>("boundary_face_count") != bundle.boundary_count
        || exportAudit.get<int>("scalar_dof_count") != bundle.scalar_dofs
        || exportAudit.get<int>("vector_dof_count") != kComponents * bundle.scalar_dofs
        || exportAudit.get<bool>("mechanics_assembled_or_solved")))
        throw std::runtime_error("h0 export-audit counts or solve-free declaration disagree with bundle maps");
    if (space.get<int>("vector_dof_count") != kComponents * bundle.scalar_dofs
        || intArray(space, "degree") != std::vector<int>({2, 2, 2}))
        throw std::runtime_error("analysis-map does not declare the supported vector Q2 space");
    if (bundle.source_manifest.get<std::string>("schema") != "fieldcraft_rational_q2_c0_manifest_v1")
        throw std::runtime_error("source manifest is not a rational C0 Q2 manifest");
    const std::string sourceHash = analysisMap.get<std::string>("source_manifest_sha256");
    if (sourceHash != boundaryMap.get<std::string>("source_manifest_sha256")
        || sourceHash != geometryMap.get<std::string>("source_manifest_sha256")
        || (h0 && sourceHash != exportAudit.get<std::string>("source_manifest_sha256")))
        throw std::runtime_error("boundary and analysis maps refer to different source manifests");
}

void readPatchOrder(const Json &geometryMap, std::vector<std::string> &names) {
    names.clear();
    const auto &parents = geometryMap.get_child("parents");
    for (const auto &entry : parents) names.push_back(entry.second.get<std::string>("native_parent_id"));
}

void verifyPayloadHashes(const std::string &bundleDir, const Json &audit,
                         std::map<std::string, std::string> &hashes) {
    const Json &expected = audit.get_child("payload_sha256_excluding_audit");
    for (const auto &entry : expected) {
        const std::string actual = fileHash(pathJoin(bundleDir, entry.first));
        const std::string declared = entry.second.get_value<std::string>();
        if (actual != declared) throw std::runtime_error("bundle payload hash mismatch: " + entry.first);
        hashes[entry.first] = actual;
    }
    hashes["export-audit.json"] = fileHash(pathJoin(bundleDir, "export-audit.json"));
    if (hashes.size() != 6) throw std::runtime_error("bundle must contain exactly six hashed files");
}

Side findSelectedSide(const Json &entry, const std::vector<std::string> &names,
                      const std::set<std::string> &externalKeys) {
    Side side = readSide(entry, names, true);
    if (externalKeys.count(side.key()) == 0)
        throw std::runtime_error("support/load selector references a side not declared external: " + side.designId());
    return side;
}

std::vector<Side> readBoundarySet(const Json &root, const std::string &name,
                                  const std::vector<std::string> &names,
                                  const std::set<std::string> &externalKeys) {
    const Json &set = root.get_child(name);
    const Json &faces = set.get_child("faces");
    std::vector<Side> result;
    std::set<std::string> unique;
    for (const auto &face : faces) {
        Side side = findSelectedSide(face.second, names, externalKeys);
        if (!unique.insert(side.key()).second)
            throw std::runtime_error(name + " contains a duplicate face");
        result.push_back(side);
    }
    if (result.empty()) throw std::runtime_error(name + " is empty");
    return result;
}

void validateSelectedRegionIdentity(const Json &boundaryMap, const std::string &setName,
                                    const std::vector<Side> &selected) {
    const Json &set = boundaryMap.get_child(setName);
    const std::string feature = set.get<std::string>("feature");
    const Json &plane = set.get_child("plane");
    const int planeAxis = plane.get<int>("axis");
    const double planeCoordinate = plane.get<double>("coordinate_mm");
    std::map<std::string, const Json *> catalogue;
    for (const auto &entry : boundaryMap.get_child("design_boundary_regions")) {
        const Json &region = entry.second;
        const int axis = region.get<int>("axis");
        const bool upper = region.get<bool>("upper");
        const int patch = region.get<int>("patch_id");
        const std::string key = std::to_string(patch) + ":" + std::to_string(axis) + ":" + (upper ? "1" : "0");
        if (!catalogue.emplace(key, &region).second)
            throw std::runtime_error("design-boundary catalogue contains a duplicate side");
    }
    for (const Side &side : selected) {
        auto found = catalogue.find(side.key());
        if (found == catalogue.end()) throw std::runtime_error("selected side is absent from design-boundary catalogue");
        const Json &region = *found->second;
        if (region.get<std::string>("feature") != feature)
            throw std::runtime_error(setName + " feature does not match the selected design region");
        bool planeMatch = false;
        for (const auto &tagEntry : region.get_child("plane_tags")) {
            const Json &tag = tagEntry.second;
            if (tag.get<int>("axis") == planeAxis
                && tag.get<double>("coordinate_mm") == planeCoordinate)
                planeMatch = true;
        }
        if (!planeMatch)
            throw std::runtime_error(setName + " plane does not match the selected design region tags");
        if (region.get<int>("boundary_id") < 0)
            throw std::runtime_error("design boundary ID must be nonnegative");
        if (side.boundary_id >= 0 && side.boundary_id != region.get<int>("boundary_id"))
            throw std::runtime_error(setName + " boundary ID disagrees with design-region provenance");
    }
}

void validateJobAndQuadrature(const Json &analysis, const Bundle &bundle, int q) {
    const Json &space = analysis.get_child("space");
    if (space.get<int>("scalar_dof_count") != bundle.scalar_dofs
        || space.get<int>("vector_dof_count") != kComponents * bundle.scalar_dofs
        || space.get<std::string>("continuity") != "C0"
        || space.get<std::string>("canonical_vector_rule") != "3*canonical_scalar_id+component_index")
        throw std::runtime_error("analysis-map does not declare the mapped Q2 C0 scalar/vector space");
    if (intArray(space, "degree") != std::vector<int>({2, 2, 2}))
        throw std::runtime_error("analysis-map degree is not Q2 in all three axes");
    const Json &quadrature = analysis.get_child("quadrature_request");
    if (quadrature.get<std::string>("family") != "Gauss-Legendre"
        || quadrature.get<int>("qA") != 0 || quadrature.get<int>("qB") != q
        || quadrature.get<int>("requested_order") != q
        || quadrature.get<int>("volume_points_per_direction") != q
        || quadrature.get<int>("boundary_points_per_direction") != q
        || quadrature.get<std::string>("scope").find(bundle.case_name) == std::string::npos
        || quadrature.get<std::string>("scope").find("h" + std::to_string(bundle.level)) == std::string::npos)
        throw std::runtime_error("quadrature metadata does not match the requested bundle case and order");
    const Json &gismoOptions = quadrature.get_child("gismo_options");
    if (gismoOptions.get<int>("quA") != 0 || gismoOptions.get<int>("quB") != q)
        throw std::runtime_error("G+Smo quA/quB options disagree with the bundle quadrature request");
    const Json &job = analysis.get_child("mechanics_job");
    const auto traction = arrayValues<double>(job.get_child("traction.traction_xyz_mpa"), "traction vector");
    const auto support = arrayValues<double>(job.get_child("support.displacement_xyz_mm"), "support displacement");
    const auto bodyForce = arrayValues<double>(job.get_child("body_force_n_per_mm3"), "body force");
    if (job.get<std::string>("support.boundary_set") != "support_set"
        || job.get<std::string>("traction.boundary_set") != "load_set"
        || job.get<double>("material.young_mpa") != kYoungsModulusMpa
        || job.get<double>("material.poisson_ratio") != kPoissonsRatio
        || traction != std::vector<double>({kTractionMpa, 0.0, 0.0})
        || support != std::vector<double>({0.0, 0.0, 0.0})
        || bodyForce != std::vector<double>({0.0, 0.0, 0.0}))
        throw std::runtime_error("mechanics_job differs from frozen FieldCraft h0 loads or material");
    if (analysis.get<bool>("mechanics_assembled_or_solved"))
        throw std::runtime_error("input bundle must declare mechanics_assembled_or_solved=false");
}

void validateActualGeometry(Bundle &bundle, const std::string &xmlPath) {
    gsFileData<> data(xmlPath);
    const auto patches = data.getAll<Geometry>();
    if (patches.size() != static_cast<std::size_t>(bundle.patch_count))
        throw std::runtime_error("G+Smo XML patch count differs from the bundle maps");
    const auto &sourceCells = bundle.source_manifest.get_child("cells");
    if (sourceCells.size() != patches.size())
        throw std::runtime_error("source manifest and G+Smo XML patch counts differ");
    auto sourceCell = sourceCells.begin();
    for (int p = 0; p < bundle.patch_count; ++p) {
        if (patches[p]->degree(0) != 2 || patches[p]->degree(1) != 2 || patches[p]->degree(2) != 2)
            throw std::runtime_error("loaded G+Smo patch is not Q2 in every parametric direction");
        const auto &source = dynamic_cast<const gsTensorBSplineBasis<3, real_t>&>(patches[p]->basis().source());
        if (source.size() != kLocalScalarDofs)
            throw std::runtime_error("loaded patch does not have 27 Q2 basis functions");
        const gsMatrix<real_t> range = patches[p]->parameterRange();
        if (range.rows() != 3 || range.cols() != 2)
            throw std::runtime_error("loaded patch does not have a three-dimensional parameter range");
        if (sourceCell == sourceCells.end())
            throw std::runtime_error("source manifest patch order is incomplete");
        const auto controls = sourceCell->second.get_child("controls_homogeneous");
        if (controls.size() != kLocalScalarDofs)
            throw std::runtime_error("source manifest patch does not have 27 homogeneous controls");
        if (patches[p]->coefs().rows() != kLocalScalarDofs || patches[p]->coefs().cols() != 3
            || patches[p]->weights().size() != kLocalScalarDofs)
            throw std::runtime_error("loaded G+Smo patch controls do not have a 27x3 net and 27 weights");
        std::vector<std::array<long double, 4>> homogeneous;
        long double gauge = 0.0L;
        for (const auto &control : controls) {
            const auto values = arrayValues<long double>(control.second, "homogeneous source controls");
            if (values.size() != 4 || !(values[3] > 0.0L))
                throw std::runtime_error("source manifest has malformed positive homogeneous controls");
            homogeneous.push_back({values[0], values[1], values[2], values[3]});
            gauge = std::max(gauge, values[3]);
        }
        for (int w = 0; w < 3; ++w)
            for (int v = 0; v < 3; ++v)
                for (int u = 0; u < 3; ++u) {
                    const int gismoIndex = (w * 3 + v) * 3 + u;
                    const int nativeIndex = (u * 3 + v) * 3 + w;
                    const auto &control = homogeneous.at(static_cast<std::size_t>(nativeIndex));
                    for (int axis = 0; axis < 3; ++axis) {
                        const double expected = static_cast<double>(control[axis] / control[3]);
                        const double actual = patches[p]->coefs()(gismoIndex, axis);
                        if (!std::isfinite(actual)
                            || std::abs(actual - expected) > kXmlReadbackTolerance * std::max(1.0, std::abs(expected)))
                            throw std::runtime_error("G+Smo XML control point differs from source manifest");
                    }
                    const double expectedWeight = static_cast<double>(control[3] / gauge);
                    const double actualWeight = patches[p]->weights()(gismoIndex, 0);
                    if (!std::isfinite(actualWeight)
                        || std::abs(actualWeight - expectedWeight) > kXmlReadbackTolerance * std::max(1.0, std::abs(expectedWeight)))
                        throw std::runtime_error("G+Smo XML rational weight differs from source manifest");
                }
        ++sourceCell;
    }
    for (const auto &patch : patches) bundle.geometry.addPatch(*patch);
}

void constructExplicitTopology(Bundle &bundle) {
    const Json &root = bundle.boundary_map;
    std::set<std::string> occupied;
    std::set<std::string> externalKeys;
    std::set<std::string> interfacePairs;
    int interfaceIndex = 0;
    for (const auto &entry : root.get_child("interfaces")) {
        const Json &item = entry.second;
        if (item.get<int>("source_order") != interfaceIndex)
            throw std::runtime_error("interface source order is invalid or duplicated");
        if (item.get<std::string>("id").empty())
            throw std::runtime_error("interface lineage identifier is empty");
        const Side first = readSide(item.get_child("first"), bundle.patch_names, true);
        const Side second = readSide(item.get_child("second"), bundle.patch_names, true);
        if (!interfacePairs.insert(first.key() + "|" + second.key()).second)
            throw std::runtime_error("interface side pair is duplicated");
        if (item.get<std::string>("continuity") != "C0")
            throw std::runtime_error("all pilot interfaces must be explicitly C0");
        if (!occupied.insert(first.key()).second || !occupied.insert(second.key()).second)
            throw std::runtime_error("a patch side appears in multiple declared interfaces");
        const std::vector<int> weightRatio = intArray(item, "source_weight_ratio_first_over_second");
        if (weightRatio.size() != 2 || weightRatio[0] <= 0 || weightRatio[1] <= 0)
            throw std::runtime_error("interface lineage has an invalid positive rational weight ratio");
        const Json &orientation = item.get_child("orientation");
        bundle.interfaces.push_back(makeInterface(first, second,
            orientation.get<bool>("swap"), orientation.get<bool>("flip_first"),
            orientation.get<bool>("flip_second")));
        ++interfaceIndex;
    }
    for (const auto &entry : root.get_child("external_sides")) {
        const Side side = readSide(entry.second, bundle.patch_names);
        if (!occupied.insert(side.key()).second)
            throw std::runtime_error("external side overlaps an interface or another boundary side");
        externalKeys.insert(side.key());
        bundle.external.push_back(side);
    }
    if (bundle.interfaces.size() != static_cast<std::size_t>(bundle.interface_count)
        || bundle.external.size() != static_cast<std::size_t>(bundle.boundary_count))
        throw std::runtime_error("boundary-map counts changed while constructing explicit topology");
    if (root.get<bool>("multipatch_requires_whole_side_interfaces") != true)
        throw std::runtime_error("bundle does not declare the supported whole-side G+Smo interface contract");
    if (occupied.size() != static_cast<std::size_t>(bundle.patch_count * 6))
        throw std::runtime_error("explicit interfaces and exterior sides do not partition all patch sides");
    std::set<std::string> designKeys;
    for (const auto &entry : root.get_child("design_boundary_regions")) {
        const Json &region = entry.second;
        const int patch = region.get<int>("patch_id");
        const int axis = region.get<int>("axis");
        const bool upper = region.get<bool>("upper");
        designKeys.insert(std::to_string(patch) + ":" + std::to_string(axis) + ":" + (upper ? "1" : "0"));
    }
    if (designKeys != externalKeys || designKeys.size() != static_cast<std::size_t>(bundle.boundary_count))
        throw std::runtime_error("design boundary IDs do not exactly cover declared external sides");
    bundle.support = readBoundarySet(root, "support_set", bundle.patch_names, externalKeys);
    bundle.load = readBoundarySet(root, "load_set", bundle.patch_names, externalKeys);
    if (bundle.support.empty() || bundle.load.empty())
        throw std::runtime_error("support and load boundary sets must be nonempty");
    std::set<std::string> supportKeys;
    for (const Side &side : bundle.support) supportKeys.insert(side.key());
    for (const Side &side : bundle.load)
        if (supportKeys.count(side.key())) throw std::runtime_error("support and load face sets overlap");
    validateSelectedRegionIdentity(root, "support_set", bundle.support);
    validateSelectedRegionIdentity(root, "load_set", bundle.load);
    for (const auto &interface : bundle.interfaces) bundle.geometry.addInterface(interface);
    for (const Side &side : bundle.external) bundle.geometry.addBoundary(side.patch, makeSide(side.axis, side.upper));
    if (bundle.geometry.nInterfaces() != bundle.interface_count
        || bundle.geometry.nBoundary() != bundle.boundary_count)
        throw std::runtime_error("G+Smo multipatch did not preserve the explicit interface and boundary map");
}

void validateMapper(Bundle &bundle) {
    bundle.basis = gsMultiBasis<>(bundle.geometry);
    if (bundle.basis.nPieces() != bundle.patch_count)
        throw std::runtime_error("G+Smo basis changed the bundle patch order/count");
    gsBoundaryConditions<> emptyConditions;
    for (index_t component = 0; component < 3; ++component) {
        bundle.free_mappers[component] = createMapper(bundle.basis, emptyConditions,
            1, component, true, true);
        if (!bundle.free_mappers[component].allFree())
            throw std::runtime_error("empty mapper unexpectedly removed coefficients");
        if (component > 0 && bundle.free_mappers[component].size() != bundle.free_mappers[0].size())
            throw std::runtime_error("G+Smo component scalar mapper sizes differ");
    }
    if (static_cast<int>(bundle.free_mappers[0].size()) != bundle.scalar_dofs
        || bundle.basis.totalSize() != bundle.patch_count * kLocalScalarDofs)
        throw std::runtime_error("G+Smo C0 mapper dimensions disagree with the bundle analysis map");

    const Json &canonicalRows = bundle.analysis_map.get_child("canonical_scalar_maps");
    const Json &canonicalVectorRows = bundle.analysis_map.get_child("canonical_vector_maps");
    const Json &mapper = bundle.analysis_map.get_child("gismo_mapper");
    const Json &localRows = mapper.get_child("local_to_global_scalar_by_patch");
    const std::vector<int> globalToCanonical = arrayValues<int>(
        mapper.get_child("global_scalar_to_canonical_scalar"), "global_scalar_to_canonical_scalar");
    const std::vector<int> canonicalToGismo = arrayValues<int>(
        mapper.get_child("canonical_scalar_to_global_scalar"), "canonical_scalar_to_global_scalar");
    const auto &globalToCanonicalVector = mapper.get_child("global_scalar_to_canonical_vector_by_component");
    if (canonicalRows.size() != static_cast<std::size_t>(bundle.patch_count)
        || canonicalVectorRows.size() != static_cast<std::size_t>(bundle.patch_count)
        || localRows.size() != static_cast<std::size_t>(bundle.patch_count)
        || globalToCanonical.size() != static_cast<std::size_t>(bundle.scalar_dofs))
        throw std::runtime_error("analysis-map has incomplete canonical/G+Smo scalar maps");
    if (canonicalToGismo.size() != static_cast<std::size_t>(bundle.scalar_dofs)
        || globalToCanonicalVector.size() != kComponents)
        throw std::runtime_error("analysis-map has incomplete vector or inverse G+Smo maps");
    for (int scalar = 0; scalar < bundle.scalar_dofs; ++scalar) {
        const int gismo = canonicalToGismo[scalar];
        if (gismo < 0 || gismo >= bundle.scalar_dofs || globalToCanonical[gismo] != scalar)
            throw std::runtime_error("G+Smo scalar forward/inverse permutations are inconsistent");
    }
    std::array<std::vector<int>, 3> gismoToCanonicalVector;
    int componentIndex = 0;
    for (const auto &component : globalToCanonicalVector) {
        if (componentIndex >= 3) throw std::runtime_error("analysis-map has too many component vector maps");
        gismoToCanonicalVector[componentIndex] = arrayValues<int>(component.second, "canonical vector component map");
        if (gismoToCanonicalVector[componentIndex].size() != static_cast<std::size_t>(bundle.scalar_dofs))
            throw std::runtime_error("G+Smo component vector map has an invalid scalar dimension");
        for (int gismo = 0; gismo < bundle.scalar_dofs; ++gismo)
            if (gismoToCanonicalVector[componentIndex][gismo] != 3 * globalToCanonical[gismo] + componentIndex)
                throw std::runtime_error("G+Smo component map violates the interleaved canonical vector rule");
        ++componentIndex;
    }
    std::vector<std::vector<int>> canonical(bundle.patch_count), expectedGismo(bundle.patch_count);
    int patchIndex = 0;
    for (const auto &entry : canonicalRows) {
        const Json &row = entry.second;
        if (row.get<int>("patch_id") != patchIndex || row.get<std::string>("patch") != bundle.patch_names[patchIndex])
            throw std::runtime_error("canonical scalar map patch order differs from geometry XML");
        canonical[patchIndex] = intArray(row, "local_to_global");
        ++patchIndex;
    }
    patchIndex = 0;
    for (const auto &entry : localRows) {
        expectedGismo[patchIndex++] = arrayValues<int>(entry.second, "local_to_global_scalar_by_patch row");
    }
    if (patchIndex != bundle.patch_count) throw std::runtime_error("G+Smo mapper map has an invalid patch count");
    for (int p = 0; p < bundle.patch_count; ++p) {
        if (canonical[p].size() != kLocalScalarDofs || expectedGismo[p].size() != kLocalScalarDofs)
            throw std::runtime_error("each scalar mapper row must contain 27 native-order coefficients");
        for (int native = 0; native < kLocalScalarDofs; ++native) {
            if (canonical[p][native] < 0 || canonical[p][native] >= bundle.scalar_dofs
                || expectedGismo[p][native] < 0 || expectedGismo[p][native] >= bundle.scalar_dofs)
                throw std::runtime_error("local scalar map contains an out-of-range global ID");
        }
    }
    patchIndex = 0;
    for (const auto &entry : canonicalVectorRows) {
        const Json &row = entry.second;
        if (row.get<int>("patch_id") != patchIndex || row.get<std::string>("patch") != bundle.patch_names[patchIndex])
            throw std::runtime_error("canonical vector map patch order differs from geometry XML");
        const std::vector<int> vectorIds = intArray(row, "local_to_global_interleaved_xyz");
        if (vectorIds.size() != 3 * kLocalScalarDofs)
            throw std::runtime_error("each canonical vector map must contain 81 entries");
        for (int native = 0; native < kLocalScalarDofs; ++native)
            for (int component = 0; component < 3; ++component)
                if (vectorIds[3 * native + component] != 3 * canonical[patchIndex][native] + component)
                    throw std::runtime_error("canonical vector map disagrees with interleaved scalar IDs");
        ++patchIndex;
    }
    for (int p = 0; p < bundle.patch_count; ++p) {
        for (int native = 0; native < kLocalScalarDofs; ++native) {
            const index_t gismoLocal = mapperLocalIndex(native);
            for (int component = 0; component < 3; ++component) {
                const index_t global = bundle.free_mappers[component].index(gismoLocal, p);
                if (global < 0 || global >= bundle.scalar_dofs)
                    throw std::runtime_error("G+Smo global scalar index is out of range");
                if (static_cast<int>(global) != expectedGismo[p][native])
                    throw std::runtime_error("actual pinned gsDofMapper differs from bundle mapping");
                if (globalToCanonical[static_cast<std::size_t>(global)] != canonical[p][native])
                    throw std::runtime_error("actual G+Smo mapper does not map to the declared canonical scalar ID");
            }
        }
    }

    int checked = 0;
    for (const auto &entry : bundle.boundary_map.get_child("interfaces")) {
        const Json &interface = entry.second;
        const Side first = readSide(interface.get_child("first"), bundle.patch_names, true);
        const Side second = readSide(interface.get_child("second"), bundle.patch_names, true);
        const auto &pairs = interface.get_child("local_node_pairs_native_order");
        const auto &canonicalPairs = interface.get_child("canonical_scalar_pairs");
        if (pairs.size() != 9 || canonicalPairs.size() != 9)
            throw std::runtime_error("each Q2 C0 interface must have nine explicit trace-node pairs");
        auto secondPair = canonicalPairs.begin();
        for (const auto &pairEntry : pairs) {
            const std::vector<int> localPair = arrayValues<int>(pairEntry.second, "interface local node pair");
            const std::vector<int> canonicalPair = arrayValues<int>(secondPair->second, "canonical trace pair");
            ++secondPair;
            if (localPair.size() != 2 || canonicalPair.size() != 2
                || localPair[0] < 0 || localPair[0] >= kLocalScalarDofs
                || localPair[1] < 0 || localPair[1] >= kLocalScalarDofs)
                throw std::runtime_error("malformed C0 interface node pair");
            const int canonicalFirst = canonical[first.patch][localPair[0]];
            const int canonicalSecond = canonical[second.patch][localPair[1]];
            if (canonicalPair[0] != canonicalFirst || canonicalPair[1] != canonicalSecond
                || canonicalFirst != canonicalSecond)
                throw std::runtime_error("manifest C0 trace pair differs from canonical maps");
            const index_t firstGismo = mapperLocalIndex(localPair[0]);
            const index_t secondGismo = mapperLocalIndex(localPair[1]);
            for (int component = 0; component < 3; ++component) {
                if (bundle.free_mappers[component].index(firstGismo, first.patch)
                    != bundle.free_mappers[component].index(secondGismo, second.patch))
                    throw std::runtime_error("G+Smo did not glue an explicit C0 trace coefficient");
            }
            ++checked;
        }
    }
    if (checked != bundle.interface_count * 9)
        throw std::runtime_error("did not verify all explicit Q2 C0 node pairs");
    bundle.checked_trace_pairs = checked;
}

Bundle loadBundle(const Arguments &args) {
    Bundle bundle;
    bundle.directory = args.bundle;
    bundle.geometry_map = parseJson(pathJoin(args.bundle, "geometry-map.json"));
    bundle.boundary_map = parseJson(pathJoin(args.bundle, "boundary-map.json"));
    bundle.analysis_map = parseJson(pathJoin(args.bundle, "analysis-map.json"));
    bundle.source_manifest = parseJson(pathJoin(args.bundle, "source-manifest.json"));
    bundle.level = bundle.analysis_map.get<int>("level");
    const std::string auditPath = pathJoin(args.bundle, "export-audit.json");
    struct stat auditStatus {};
    const bool auditExists = ::lstat(auditPath.c_str(), &auditStatus) == 0;
    if (bundle.level == 0) {
        if (!auditExists) throw std::runtime_error("h0 bundle is missing its export audit");
        bundle.export_audit = parseJson(auditPath);
    } else {
        if (auditExists) throw std::runtime_error("non-h0 bundle must not use the h0-specific export audit");
        if (errno != ENOENT) throw std::runtime_error("cannot inspect optional export audit path");
    }
    readPatchOrder(bundle.geometry_map, bundle.patch_names);
    validateSchema(bundle, bundle.analysis_map, bundle.export_audit, bundle.patch_names);
    if (bundle.level == 0) {
        verifyPayloadHashes(args.bundle, bundle.export_audit, bundle.input_hashes);
    } else {
        for (const char *name : {"geometry.xml", "geometry-map.json", "boundary-map.json",
                                 "analysis-map.json", "source-manifest.json"})
            bundle.input_hashes[name] = fileHash(pathJoin(args.bundle, name));
    }
    if (bundle.input_hashes.at("source-manifest.json")
        != bundle.analysis_map.get<std::string>("source_manifest_sha256"))
        throw std::runtime_error("source-manifest.json SHA does not match the frozen bundle maps");
    validateJobAndQuadrature(bundle.analysis_map, bundle, args.quadrature_order);
    validateActualGeometry(bundle, pathJoin(args.bundle, "geometry.xml"));
    constructExplicitTopology(bundle);
    validateMapper(bundle);
    return bundle;
}

static JsonOut sideJson(const Side &side) {
    JsonOut out(::Json::objectValue);
    out["boundary_id"] = side.boundary_id;
    out["patch_id"] = side.patch;
    out["patch"] = side.patch_name;
    out["side"] = side.side_name;
    out["axis"] = side.axis;
    out["upper"] = side.upper;
    return out;
}

JsonOut validationOutput(const Bundle &bundle, const Arguments &args, const std::string &binaryPath) {
    JsonOut out(::Json::objectValue);
    out["schema"] = "gismo_fieldcraft_bundle_validation_v1";
    out["status"] = "input_validated_no_mechanics";
    out["case"] = bundle.case_name;
    out["level"] = bundle.level;
    out["quadrature_order_per_direction"] = args.quadrature_order;
    out["command_argv"] = JsonOut(::Json::arrayValue);
    for (const std::string &argument : args.argv) out["command_argv"].append(argument);
    out["output_path"] = args.output;
    if (args.mode == "run-r2" && bundle.level == 0)
        out["pilot_protocol"] = "fieldcraft_h0_r2";
    if (args.authorization_record_sha256.empty())
        out["authorization_record_sha256"] = ::Json::Value();
    else
        out["authorization_record_sha256"] = args.authorization_record_sha256;
    if (args.supplement_sha.empty()) out["pilot_sequence_sha256"] = ::Json::Value();
    else out["pilot_sequence_sha256"] = args.supplement_sha;
    out["quadrature_options"]["quA"] = 0;
    out["quadrature_options"]["quB"] = args.quadrature_order;
    out["geometry"]["patch_count"] = bundle.patch_count;
    out["geometry"]["interface_count"] = bundle.interface_count;
    out["geometry"]["external_side_count"] = bundle.boundary_count;
    out["analysis_space"]["degree"] = "Q2 x Q2 x Q2";
    out["analysis_space"]["continuity"] = "C0";
    out["analysis_space"]["scalar_dofs"] = bundle.scalar_dofs;
    out["analysis_space"]["vector_dofs"] = kComponents * bundle.scalar_dofs;
    out["mapping"]["canonical_c0_trace_pairs_checked"] = bundle.checked_trace_pairs;
    out["mapping"]["actual_gismo_mapper_verified"] = true;
    out["mapping"]["gismo_trace_pairs_equal_for_xyz"] = bundle.checked_trace_pairs * kComponents;
    for (const auto &selection : std::array<std::pair<const char *, const std::vector<Side> *>, 2>{{
             {"support", &bundle.support}, {"load", &bundle.load}}}) {
        JsonOut &target = out["boundary"][selection.first];
        target["face_count"] = static_cast<::Json::UInt>(selection.second->size());
        target["faces"] = JsonOut(::Json::arrayValue);
        for (const Side &face : *selection.second) target["faces"].append(sideJson(face));
        const char *setName = std::string(selection.first) == "support" ? "support_set" : "load_set";
        const Json &set = bundle.boundary_map.get_child(setName);
        target["feature"] = set.get<std::string>("feature");
        const Json &plane = set.get_child("plane");
        target["plane"]["axis"] = plane.get<int>("axis");
        target["plane"]["coordinate_mm"] = plane.get<double>("coordinate_mm");
        target["identities_verified"] = true;
    }
    out["input_hashes"] = JsonOut(::Json::objectValue);
    for (const auto &hash : bundle.input_hashes) {
        std::string key = hash.first;
        std::replace(key.begin(), key.end(), '.', '_');
        out["input_hashes"][key] = hash.second;
    }
    out["gismo_version"] = GISMO_VERSION;
    out["gismo_source_sha"] = SCT_GISMO_SHA;
    out["compiler"] = __VERSION__;
    out["binary_sha256"] = fileHash(binaryPath);
    out["mechanics_assembled_or_solved"] = false;
    out["solver_invoked"] = false;
    return out;
}

void writeOutput(const std::string &filename, const JsonOut &value) {
    ::Json::StreamWriterBuilder builder;
    // Compact JSON avoids the trailing spaces JsonCpp emits before wrapped
    // nested values, keeping captured evidence byte-clean for version control.
    builder["indentation"] = "";
    const std::string serialized = ::Json::writeString(builder, value) + "\n";
    std::string temporary = filename + ".tmp.XXXXXX";
    std::vector<char> temporaryPath(temporary.begin(), temporary.end());
    temporaryPath.push_back('\0');
    int descriptor = mkstemp(temporaryPath.data());
    if (descriptor < 0) throw std::runtime_error("cannot create output temporary file: " + filename);
    bool descriptorOpen = true;
    bool published = false;
    try {
        std::size_t written = 0;
        while (written < serialized.size()) {
            const ssize_t count = ::write(descriptor, serialized.data() + written, serialized.size() - written);
            if (count < 0 && errno == EINTR) continue;
            if (count <= 0) throw std::runtime_error("failed to write output temporary file: " + filename);
            written += static_cast<std::size_t>(count);
        }
        if (::fsync(descriptor) != 0) throw std::runtime_error("failed to sync output temporary file: " + filename);
        const int closeStatus = ::close(descriptor);
        descriptorOpen = false;
        if (closeStatus != 0) throw std::runtime_error("failed to close output temporary file: " + filename);
        if (::link(temporaryPath.data(), filename.c_str()) != 0)
            throw std::runtime_error("refusing to overwrite an existing output or publish output: " + filename);
        published = true;
    } catch (...) {
        if (descriptorOpen) ::close(descriptor);
        ::unlink(temporaryPath.data());
        throw;
    }
    if (::unlink(temporaryPath.data()) != 0 && !published)
        throw std::runtime_error("failed to remove output temporary file: " + filename);
}

Arguments parseArguments(int argc, char **argv) {
    Arguments args;
    bool validateOnly = false;
    bool runPilot = false;
    bool runR2 = false;
    bool bundleSeen = false, outputSeen = false, quadratureSeen = false, modeSeen = false;
    args.argv.push_back(argv[0]);
    for (int i = 1; i < argc; ++i) {
        const std::string option = argv[i];
        args.argv.push_back(option);
        auto next = [&](const std::string &name) -> std::string {
            if (i + 1 >= argc) throw std::runtime_error("missing value after " + name);
            args.argv.push_back(argv[i + 1]);
            return argv[++i];
        };
        if (option == "--bundle") {
            if (bundleSeen) throw std::runtime_error("repeated --bundle option");
            bundleSeen = true;
            args.bundle = next(option);
        }
        else if (option == "--output") {
            if (outputSeen) throw std::runtime_error("repeated --output option");
            outputSeen = true;
            args.output = next(option);
        }
        else if (option == "--quadrature-order") {
            if (quadratureSeen) throw std::runtime_error("repeated --quadrature-order option");
            quadratureSeen = true;
            const std::string order = next(option);
            if (order != "16" && order != "32")
                throw std::runtime_error("quadrature order must be exactly 16 or 32");
            args.quadrature_order = std::stoi(order);
        }
        else if (option == "--validate-only") {
            if (modeSeen) throw std::runtime_error("repeated or conflicting mode option");
            modeSeen = true;
            validateOnly = true;
            args.mode = "validate-only";
        }
        else if (option == "--run-frozen-pilot") {
            if (modeSeen) throw std::runtime_error("repeated or conflicting mode option");
            modeSeen = true;
            runPilot = true;
            args.mode = "run-frozen-pilot";
            args.supplement_sha = next(option);
        }
        else if (option == "--run-r2") {
            if (modeSeen) throw std::runtime_error("repeated or conflicting mode option");
            modeSeen = true;
            runR2 = true;
            args.mode = "run-r2";
        }
        else throw std::runtime_error("unknown option: " + option);
    }
    if (!bundleSeen || !outputSeen || !quadratureSeen || args.bundle.empty() || args.output.empty())
        throw std::runtime_error("usage: fieldcraft_elasticity --bundle DIR --quadrature-order 16|32 --output FILE [--validate-only | --run-frozen-pilot SUPPLEMENT_SHA | --run-r2]");
    if (args.quadrature_order != 16 && args.quadrature_order != 32)
        throw std::runtime_error("quadrature order must be 16 or 32");
    if (static_cast<int>(validateOnly) + static_cast<int>(runPilot) + static_cast<int>(runR2) != 1)
        throw std::runtime_error("select exactly one of --validate-only, --run-frozen-pilot, or --run-r2");
    return args;
}

void requireNewOutputPath(const std::string &filename) {
    struct stat status {};
    if (::lstat(filename.c_str(), &status) == 0)
        throw std::runtime_error("refusing to overwrite an existing output: " + filename);
    if (errno != ENOENT)
        throw std::runtime_error("cannot inspect requested output path: " + filename);
}

} // namespace fieldcraft

int main(int argc, char **argv) {
    try {
        fieldcraft::Arguments args = fieldcraft::parseArguments(argc, argv);
        fieldcraft::requireNewOutputPath(args.output);
        char resolved[PATH_MAX];
        if (!realpath(argv[0], resolved))
            throw std::runtime_error("cannot resolve the invoked fieldcraft_elasticity executable path");
        const std::string binaryPath = resolved;
        if (args.mode == "run-frozen-pilot")
            args.authorization_record_sha256 = fieldcraft::requireFrozenPilotGate(args, binaryPath);
        fieldcraft::Bundle bundle = fieldcraft::loadBundle(args);
        if (args.mode == "validate-only") {
            fieldcraft::writeOutput(args.output, fieldcraft::validationOutput(bundle, args, binaryPath));
            std::cout << "validated frozen FieldCraft x64_y64 h" << bundle.level
                      << " bundle; q" << args.quadrature_order
                      << "; no mechanics assembly or solve performed\n";
        } else {
            if (args.mode == "run-r2")
                std::cout << "running FieldCraft x64_y64 h" << bundle.level
                          << " mechanics; q"
                          << args.quadrature_order << "\n";
            fieldcraft::runFrozenPilot(bundle, args, binaryPath);
            std::cout << "FieldCraft x64_y64 h" << bundle.level
                      << " result written to " << args.output << "\n";
        }
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "fieldcraft_elasticity: " << error.what() << "\n";
        return 1;
    }
}
