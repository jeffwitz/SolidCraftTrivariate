// Capability: frozen FieldCraft h0 driver; only the gated route assembles or solves.

#include "fieldcraft_elasticity_internal.hpp"
#include <gsElasticity/src/gsElasticityAssembler.h>
#include <gsElasticity/src/gsLinearMaterial.h>
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

#ifndef SCT_GISMO_SHA
#define SCT_GISMO_SHA "unknown"
#endif
#ifndef SCT_GSELASTICITY_SHA
#define SCT_GSELASTICITY_SHA "unknown"
#endif

namespace fieldcraft {
using namespace gismo;
constexpr double kSolverTolerance=1e-10;
constexpr int kMaximumIterations=20000;
constexpr int kH0VectorDofs=513;

template <typename T>
std::vector<T> arrayValues(const Json &array, const std::string &label) {
    std::vector<T> result;
    for (const auto &entry : array) {
        try { result.push_back(entry.second.get_value<T>()); }
        catch (const std::exception &) { throw std::runtime_error("malformed array: " + label); }
    }
    return result;
}

void writeVector(JsonOut &output, const std::string &key, const gsVector<> &value) {
    JsonOut array(::Json::arrayValue);
    for (index_t i = 0; i < value.size(); ++i) array.append(value[i]);
    output[key] = array;
}

JsonOut integerJsonArray(const std::vector<int> &values) {
    JsonOut array(::Json::arrayValue);
    for (int value : values) array.append(value);
    return array;
}

JsonOut canonicalSparseJson(const gsSparseMatrix<> &matrix,
                            const std::vector<int> &rowToCanonical,
                            const std::vector<int> &columnToCanonical,
                            int canonicalDofs) {
    if (static_cast<std::size_t>(matrix.rows()) != rowToCanonical.size()
        || static_cast<std::size_t>(matrix.cols()) != columnToCanonical.size())
        throw std::runtime_error("sparse system dimension does not match canonical DOF map");
    JsonOut out(::Json::objectValue);
    out["shape"] = JsonOut(::Json::arrayValue);
    out["shape"].append(canonicalDofs);
    out["shape"].append(canonicalDofs);
    out["index_space"] = "Rust canonical interleaved vector DOFs";
    out["storage"] = "coordinate triples [row,column,value]";
    JsonOut entries(::Json::arrayValue);
    for (index_t outer = 0; outer < matrix.outerSize(); ++outer) {
        for (gsSparseMatrix<>::InnerIterator it(matrix, outer); it; ++it) {
            const int row = rowToCanonical.at(static_cast<std::size_t>(it.row()));
            const int column = columnToCanonical.at(static_cast<std::size_t>(it.col()));
            if (row < 0 || column < 0 || row >= canonicalDofs || column >= canonicalDofs)
                throw std::runtime_error("canonical sparse matrix map contains an invalid vector ID");
            JsonOut entry(::Json::arrayValue);
            entry.append(row);
            entry.append(column);
            entry.append(it.value());
            entries.append(entry);
        }
    }
    out["entries"] = entries;
    out["nonzeros"] = static_cast<::Json::UInt64>(matrix.nonZeros());
    return out;
}

std::array<std::vector<int>, 3> gismoToCanonicalVectorMaps(const Json &analysisMap,
                                                             int scalarDofs) {
    std::array<std::vector<int>, 3> result;
    const Json &maps = analysisMap.get_child("gismo_mapper.global_scalar_to_canonical_vector_by_component");
    if (maps.size() != 3) throw std::runtime_error("analysis-map lacks three canonical component maps");
    int component = 0;
    for (const auto &entry : maps) {
        for (const auto &value : entry.second)
            result[component].push_back(value.second.get_value<int>());
        if (result[component].size() != static_cast<std::size_t>(scalarDofs))
            throw std::runtime_error("canonical component map has an invalid scalar dimension");
        ++component;
    }
    return result;
}

double relativeSymmetryDefect(const gsSparseMatrix<> &matrix) {
    if (matrix.rows() > kH0VectorDofs) {
        const gsSparseMatrix<> transpose = matrix.transpose();
        const gsSparseMatrix<> difference = matrix - transpose;
        return difference.norm() / std::max(1.0, matrix.norm());
    }
    long double defect = 0.0L;
    long double magnitude = 0.0L;
    for (index_t row = 0; row < matrix.rows(); ++row)
        for (index_t column = 0; column < matrix.cols(); ++column) {
            const long double value = matrix.coeff(row, column);
            const long double transpose = matrix.coeff(column, row);
            const long double delta = value - transpose;
            defect += delta * delta;
            magnitude += value * value;
        }
    return std::sqrt(static_cast<double>(defect / std::max(1.0L, magnitude)));
}

struct ConstraintMap {
    std::vector<int> reducedToCanonical;
    std::vector<int> fixedIds, freeIds;
    std::array<index_t, 3> blockOffsets{};
};

ConstraintMap makeConstraintMap(const Bundle &bundle, const gsElasticityAssembler<real_t> &assembler,
                                const std::array<std::vector<int>, 3> &gismoToCanonical) {
    const gsSparseSystem<real_t> &system = assembler.system();
    ConstraintMap result;
    index_t total = 0;
    for (int component = 0; component < 3; ++component) {
        result.blockOffsets[component] = total;
        total += system.colMapper(component).freeSize();
    }
    if (total != assembler.numDofs()) throw std::runtime_error("G+Smo reduced block offsets are inconsistent");
    result.reducedToCanonical.assign(static_cast<std::size_t>(total), -1);
    const int vectorDofs = kComponents * bundle.scalar_dofs;
    std::vector<int> status(vectorDofs, -1);
    std::set<int> fixed, free;
    for (int component = 0; component < 3; ++component) {
        const gsDofMapper &constrained = system.colMapper(component);
        const gsDofMapper &unconstrained = bundle.free_mappers[component];
        for (int patch = 0; patch < bundle.patch_count; ++patch)
            for (int nativeLocal = 0; nativeLocal < kLocalScalarDofs; ++nativeLocal) {
                const index_t local = mapperLocalIndex(nativeLocal);
                const index_t originalGlobal = unconstrained.index(local, patch);
                const int canonical = gismoToCanonical[component].at(static_cast<std::size_t>(originalGlobal));
                if (canonical < 0 || canonical >= vectorDofs)
                    throw std::runtime_error("G+Smo-to-canonical map has an invalid vector ID");
                const bool isFree = constrained.is_free(local, patch);
                const bool isBoundary = constrained.is_boundary(local, patch);
                if (isFree == isBoundary) throw std::runtime_error("G+Smo constrained DOF is neither uniquely free nor fixed");
                const int newStatus = isFree ? 1 : 0;
                int &oldStatus = status[canonical];
                if (oldStatus != -1 && oldStatus != newStatus)
                    throw std::runtime_error("shared interface DOF has inconsistent fixed/free classification");
                oldStatus = newStatus;
                if (isFree) {
                    const index_t reduced = result.blockOffsets[component] + constrained.freeIndex(local, patch);
                    if (reduced < 0 || reduced >= total) throw std::runtime_error("G+Smo reduced index is out of range");
                    int &mapped = result.reducedToCanonical[static_cast<std::size_t>(reduced)];
                    if (mapped != -1 && mapped != canonical)
                        throw std::runtime_error("G+Smo reduced mapper aliases distinct canonical DOFs");
                    mapped = canonical;
                    free.insert(canonical);
                } else fixed.insert(canonical);
            }
    }
    if (std::find(status.begin(), status.end(), -1) != status.end()
        || std::find(result.reducedToCanonical.begin(), result.reducedToCanonical.end(), -1)
            != result.reducedToCanonical.end())
        throw std::runtime_error("G+Smo fixed/free maps do not cover every canonical DOF and reduced row");
    result.fixedIds.assign(fixed.begin(), fixed.end());
    result.freeIds.assign(free.begin(), free.end());
    if (fixed.size() + free.size() != status.size())
        throw std::runtime_error("fixed/free canonical DOF sets overlap or omit IDs");
    return result;
}

std::vector<int> fullCanonicalVectorIds(const std::array<std::vector<int>, 3> &maps,
                                       const std::array<index_t, 3> &sizes) {
    std::vector<int> result;
    for (int component = 0; component < 3; ++component) {
        if (sizes[component] != static_cast<index_t>(maps[component].size()))
            throw std::runtime_error("unconstrained G+Smo component and canonical map dimensions differ");
        result.insert(result.end(), maps[component].begin(), maps[component].end());
    }
    if (result.size() != maps[0].size() * 3)
        throw std::runtime_error("full canonical vector map has an invalid vector dimension");
    return result;
}

gsVector<> canonicalizeBlockVector(const gsMatrix<> &blockVector,
                                   const std::vector<int> &blockToCanonical,
                                   int canonicalDofs) {
    if (blockVector.cols() != 1 || static_cast<std::size_t>(blockVector.rows()) != blockToCanonical.size())
        throw std::runtime_error("G+Smo vector dimensions disagree with canonical map");
    gsVector<> result = gsVector<>::Zero(canonicalDofs);
    std::vector<bool> written(static_cast<std::size_t>(canonicalDofs), false);
    for (index_t i = 0; i < blockVector.rows(); ++i) {
        const int canonical = blockToCanonical.at(static_cast<std::size_t>(i));
        if (canonical < 0 || canonical >= canonicalDofs || written[canonical])
            throw std::runtime_error("canonical vector map is not a bijection");
        result[canonical] = blockVector(i, 0);
        written[canonical] = true;
    }
    if (std::find(written.begin(), written.end(), false) != written.end())
        throw std::runtime_error("canonical vector map omits a degree of freedom");
    return result;
}

struct FullSystem {
    gsSparseMatrix<> matrix;
    gsVector<> load, rawLoad;
    std::vector<int> blockToCanonical;
};

struct ReducedSolution {
    gsSparseMatrix<> matrix;
    gsVector<> force, displacement;
    ConstraintMap dofs;
    int iterations=0;
    double reportedError=0.0, residual=0.0;
};

using PositionMap = std::vector<std::array<double, 3>>;

PositionMap canonicalControlPositions(const Bundle &bundle) {
    PositionMap positions(static_cast<std::size_t>(bundle.scalar_dofs));
    std::vector<bool> assigned(static_cast<std::size_t>(bundle.scalar_dofs), false);
    const auto &cells = bundle.source_manifest.get_child("cells");
    const auto &maps = bundle.analysis_map.get_child("canonical_scalar_maps");
    if (cells.size() != static_cast<std::size_t>(bundle.patch_count)
        || maps.size() != static_cast<std::size_t>(bundle.patch_count))
        throw std::runtime_error("source positions lack complete patch maps");
    auto cell = cells.begin();
    auto mapping = maps.begin();
    for (int patch = 0; patch < bundle.patch_count; ++patch, ++cell, ++mapping) {
        if (cell == cells.end() || mapping == maps.end())
            throw std::runtime_error("source position patch order is incomplete");
        const auto controls = cell->second.get_child("controls_homogeneous");
        const std::vector<int> scalarIds = arrayValues<int>(
            mapping->second.get_child("local_to_global"), "canonical scalar patch map");
        if (controls.size() != kLocalScalarDofs || scalarIds.size() != kLocalScalarDofs)
            throw std::runtime_error("source position map is not one-span Q2");
        int local = 0;
        for (const auto &control : controls) {
            const auto homogeneous = arrayValues<long double>(control.second, "homogeneous source controls");
            if (homogeneous.size() != 4 || !(homogeneous[3] > 0.0L))
                throw std::runtime_error("source position map has malformed homogeneous controls");
            const int canonical = scalarIds[local++];
            if (canonical < 0 || canonical >= bundle.scalar_dofs)
                throw std::runtime_error("source position map contains an invalid scalar ID");
            std::array<double, 3> point{};
            for (int axis = 0; axis < 3; ++axis)
                point[axis] = static_cast<double>(homogeneous[axis] / homogeneous[3]);
            if (assigned[canonical]) {
                for (int axis = 0; axis < 3; ++axis)
                    if (std::abs(positions[canonical][axis] - point[axis])
                        > kXmlReadbackTolerance * std::max(1.0, std::abs(point[axis])))
                        throw std::runtime_error("shared canonical DOF has inconsistent physical positions");
            } else {
                positions[canonical] = point;
                assigned[canonical] = true;
            }
        }
    }
    if (std::find(assigned.begin(), assigned.end(), false) != assigned.end())
        throw std::runtime_error("source positions omit canonical scalar DOFs");
    return positions;
}

std::array<double, 3> resultantMoment(const gsVector<> &force, const PositionMap &positions) {
    if (force.size() != static_cast<index_t>(3 * positions.size()))
        throw std::runtime_error("canonical force and physical position dimensions differ");
    std::array<double, 3> moment{};
    for (std::size_t scalar = 0; scalar < positions.size(); ++scalar) {
        const double fx = force[3 * scalar];
        const double fy = force[3 * scalar + 1];
        const double fz = force[3 * scalar + 2];
        moment[0] += positions[scalar][1] * fz - positions[scalar][2] * fy;
        moment[1] += positions[scalar][2] * fx - positions[scalar][0] * fz;
        moment[2] += positions[scalar][0] * fy - positions[scalar][1] * fx;
    }
    return moment;
}

FullSystem assembleFullSystem(const Bundle &bundle, int quadratureOrder) {
    gsConstantFunction<> traction(kTractionMpa, 0.0, 0.0, 3);
    gsConstantFunction<> bodyForce(0.0, 0.0, 0.0, 3);
    gsLinearMaterial<real_t> material(kYoungsModulusMpa, kPoissonsRatio, 3);
    gsBoundaryConditions<> fullConditions;
    fullConditions.setGeoMap(bundle.geometry);
    for (const Side &face : bundle.load)
        fullConditions.addCondition(face.asPatchSide(), condition_type::neumann, &traction);
    gsElasticityAssembler<real_t> fullAssembler(bundle.geometry, bundle.basis,
                                                 fullConditions, bodyForce, &material);
    fullAssembler.options().setReal("quA", 0.0);
    fullAssembler.options().setInt("quB", quadratureOrder);
    fullAssembler.assemble();
    const int vectorDofs = kComponents * bundle.scalar_dofs;
    if (fullAssembler.numDofs() != vectorDofs)
        throw std::runtime_error("unconstrained G+Smo assembly differs from the canonical vector dimension");
    std::array<index_t, 3> fullSizes{};
    for (int component = 0; component < 3; ++component)
        fullSizes[component] = fullAssembler.system().colMapper(component).freeSize();
    const auto maps = gismoToCanonicalVectorMaps(bundle.analysis_map, bundle.scalar_dofs);
    const auto blockMap = fullCanonicalVectorIds(maps, fullSizes);
    return {fullAssembler.matrix(), canonicalizeBlockVector(fullAssembler.rhs(), blockMap,
            vectorDofs), fullAssembler.rhs(), blockMap};
}

ReducedSolution solveConstrained(const Bundle &bundle, int quadratureOrder,
                                const std::array<std::vector<int>, 3> &maps) {
    gsConstantFunction<> traction(kTractionMpa, 0.0, 0.0, 3);
    gsConstantFunction<> bodyForce(0.0, 0.0, 0.0, 3);
    gsLinearMaterial<real_t> material(kYoungsModulusMpa, kPoissonsRatio, 3);
    gsBoundaryConditions<> conditions;
    conditions.setGeoMap(bundle.geometry);
    for (const Side &face : bundle.support)
        for (short_t component = 0; component < 3; ++component)
            conditions.addCondition(face.asPatchSide(), condition_type::dirichlet,
                static_cast<gsFunctionSet<real_t> *>(nullptr), component);
    for (const Side &face : bundle.load)
        conditions.addCondition(face.asPatchSide(), condition_type::neumann, &traction);
    gsElasticityAssembler<real_t> assembler(bundle.geometry, bundle.basis,
                                             conditions, bodyForce, &material);
    assembler.options().setInt("DirichletValues", dirichlet::interpolation);
    assembler.options().setReal("YoungsModulus", kYoungsModulusMpa);
    assembler.options().setReal("PoissonsRatio", kPoissonsRatio);
    assembler.options().setReal("quA", 0.0);
    assembler.options().setInt("quB", quadratureOrder);
    assembler.assemble();
    ConstraintMap dofs = makeConstraintMap(bundle, assembler, maps);
    gsSparseSolver<>::CGDiagonal solver;
    solver.setTolerance(kSolverTolerance);
    solver.setMaxIterations(kMaximumIterations);
    solver.compute(assembler.matrix());
    gsVector<> solution = solver.solve(assembler.rhs());
    if (!solver.succeed()) throw std::runtime_error("pinned CGDiagonal solver did not converge");
    const double residual = (assembler.matrix() * solution - assembler.rhs()).norm()
        / std::max(1.0, assembler.rhs().norm());
    if (!std::isfinite(residual) || residual > 1e-9)
        throw std::runtime_error("independently recomputed reduced residual exceeds the frozen gate");
    return {assembler.matrix(), assembler.rhs(), std::move(solution), std::move(dofs),
            solver.iterations(), solver.error(), residual};
}

gsVector<> expandCanonical(const gsVector<> &reduced,
                           const std::vector<int> &reducedToCanonical,
                           int canonicalDofs) {
    gsVector<> result = gsVector<>::Zero(canonicalDofs);
    for (index_t row = 0; row < reduced.size(); ++row) {
        const int id = reducedToCanonical.at(static_cast<std::size_t>(row));
        result[id] = reduced[row];
    }
    return result;
}

gsVector<> canonicalResidual(const FullSystem &full, const gsVector<> &canonicalSolution) {
    gsVector<> blockSolution(static_cast<index_t>(full.blockToCanonical.size()));
    for (std::size_t block = 0; block < full.blockToCanonical.size(); ++block)
        blockSolution[static_cast<index_t>(block)] = canonicalSolution[full.blockToCanonical[block]];
    return canonicalizeBlockVector(full.matrix * blockSolution - full.rawLoad, full.blockToCanonical,
                                   static_cast<int>(canonicalSolution.size()));
}

double freeResidualRatio(const gsVector<> &residual, const gsVector<> &load,
                         const std::vector<int> &freeIds) {
    double freeResidualSquared = 0.0;
    double freeLoadSquared = 0.0;
    for (int id : freeIds) {
        freeResidualSquared += residual[id] * residual[id];
        freeLoadSquared += load[id] * load[id];
    }
    return std::sqrt(freeResidualSquared)
        / std::max(1.0, std::sqrt(freeLoadSquared));
}

gsVector<> summedComponents(const gsVector<> &values, const std::vector<int> &ids) {
    gsVector<> result = gsVector<>::Zero(3);
    for (int id : ids) result[id % 3] += values[id];
    return result;
}

gsVector<> summedAllComponents(const gsVector<> &values) {
    gsVector<> result = gsVector<>::Zero(3);
    for (index_t id = 0; id < values.size(); ++id) result[id % 3] += values[id];
    return result;
}

JsonOut canonicalPatchMaps(const Bundle &bundle) {
    JsonOut result(::Json::arrayValue);
    for (const auto &row : bundle.analysis_map.get_child("canonical_vector_maps")) {
        JsonOut patch(::Json::objectValue);
        patch["patch_id"] = row.second.get<int>("patch_id");
        patch["patch"] = row.second.get<std::string>("patch");
        std::vector<int> ids;
        for (const auto &value : row.second.get_child("local_to_global_interleaved_xyz"))
            ids.push_back(value.second.get_value<int>());
        patch["local_to_global_interleaved_xyz"] = integerJsonArray(ids);
        result.append(patch);
    }
    return result;
}

void appendSystemFields(JsonOut &output, const Bundle &bundle, const FullSystem &full,
                        const ReducedSolution &reduced, const gsVector<> &u,
                        const gsVector<> &residual, const gsVector<> &canonicalReducedForce,
                        double reducedLoadDifference) {
    const int ndof = kComponents * bundle.scalar_dofs;
    output["schema"] = "gismo_fieldcraft_elasticity_run_v1";
    output["gismo_source_sha"] = SCT_GISMO_SHA;
    output["gselasticity_source_sha"] = SCT_GSELASTICITY_SHA;
    output["status"] = "mechanics_solved";
    output["mechanics_assembled_or_solved"] = true;
    output["solver_invoked"] = true;
    output["cg_iterations"] = reduced.iterations;
    output["cg_reported_error"] = reduced.reportedError;
    output["reduced_residual_ratio"] = reduced.residual;
    output["scalar_dofs"] = bundle.scalar_dofs;
    output["vector_dofs"] = ndof;
    output["free_vector_dofs"] = static_cast<int>(reduced.force.size());
    output["stiffness_nonzeros"] = static_cast<::Json::UInt64>(reduced.matrix.nonZeros());
    output["canonical_full_stiffness"] = canonicalSparseJson(full.matrix, full.blockToCanonical,
                                                              full.blockToCanonical, ndof);
    output["canonical_full_force"] = JsonOut(::Json::arrayValue);
    for (index_t i = 0; i < full.load.size(); ++i) output["canonical_full_force"].append(full.load[i]);
    output["canonical_reduced_stiffness"] = canonicalSparseJson(reduced.matrix,
        reduced.dofs.reducedToCanonical, reduced.dofs.reducedToCanonical, ndof);
    output["canonical_reduced_force"] = JsonOut(::Json::arrayValue);
    for (index_t i = 0; i < canonicalReducedForce.size(); ++i)
        output["canonical_reduced_force"].append(canonicalReducedForce[i]);
    output["reduced_force_vs_full_free_max_abs_difference"] = reducedLoadDifference;
    output["canonical_displacement_xyz_interleaved"] = JsonOut(::Json::arrayValue);
    for (index_t i = 0; i < u.size(); ++i) output["canonical_displacement_xyz_interleaved"].append(u[i]);
    output["canonical_full_residual"] = JsonOut(::Json::arrayValue);
    for (index_t i = 0; i < residual.size(); ++i) output["canonical_full_residual"].append(residual[i]);
    output["canonical_fixed_ids"] = integerJsonArray(reduced.dofs.fixedIds);
    output["canonical_free_ids"] = integerJsonArray(reduced.dofs.freeIds);
    output["gismo_block_index_to_canonical_vector_id"] = integerJsonArray(full.blockToCanonical);
    output["reduced_row_to_canonical_vector_id"] = integerJsonArray(reduced.dofs.reducedToCanonical);
    output["gismo_to_canonical_vector_by_component"] = JsonOut(::Json::arrayValue);
    const auto maps = gismoToCanonicalVectorMaps(bundle.analysis_map, bundle.scalar_dofs);
    for (const auto &map : maps) output["gismo_to_canonical_vector_by_component"].append(integerJsonArray(map));
    output["canonical_vector_maps_by_patch"] = canonicalPatchMaps(bundle);
}

void appendReactionFields(JsonOut &output, const ReducedSolution &reduced,
                          const gsVector<> &residual, const gsVector<> &applied,
                          const gsVector<> &appliedNodalForce, const gsVector<> &support,
                          double freeError, double energy,
                          double workBalance, double forceBalance, const gsSparseMatrix<> &matrix,
                          const PositionMap &positions, int level) {
    JsonOut reactionsByDof(::Json::arrayValue);
    gsVector<> reactionResultantMatrix = gsVector<>::Zero(3);
    for (int id : reduced.dofs.fixedIds) {
        JsonOut reaction(::Json::objectValue);
        reaction["canonical_vector_id"] = id;
        reaction["reaction_n"] = residual[id];
        reactionsByDof.append(reaction);
        reactionResultantMatrix[id % 3] += residual[id];
    }
    output["canonical_fixed_reactions"] = reactionsByDof;
    writeVector(output, "matrix_support_reaction_resultant_n", reactionResultantMatrix);
    output["canonical_free_residual_relative_error"] = freeError;
    output["stiffness_symmetry_relative_defect"] = relativeSymmetryDefect(matrix);
    writeVector(output, "applied_resultant_n", applied);
    writeVector(output, "support_reaction_resultant_n", support);
    output["strain_energy_n_mm"] = energy;
    output["compliance_n_mm"] = 2.0 * energy;
    output["work_balance_relative_error"] = workBalance;
    output["force_balance_relative_error"] = forceBalance;
    output["solver"] = "gsSparseSolver<>::CGDiagonal";
    output["solver_tolerance"] = kSolverTolerance;
    output["solver_max_iterations"] = kMaximumIterations;
    output["timing_claim"] = "not collected by the frozen numerical pilot";
    if (level > 0) {
        const auto appliedMoment = resultantMoment(appliedNodalForce, positions);
        const auto supportMoment = resultantMoment(residual, positions);
        JsonOut moment(::Json::arrayValue);
        long double momentDefect = 0.0L, momentMagnitude = 0.0L;
        for (int axis = 0; axis < 3; ++axis) {
            moment.append(appliedMoment[axis]);
            const double defect = appliedMoment[axis] + supportMoment[axis];
            momentDefect += static_cast<long double>(defect) * defect;
            momentMagnitude += static_cast<long double>(appliedMoment[axis]) * appliedMoment[axis];
        }
        output["applied_moment_n_mm"] = moment;
        output["moment_balance_relative_error"] = std::sqrt(static_cast<double>(momentDefect))
            / std::max(1.0, std::sqrt(static_cast<double>(momentMagnitude)));
    }
}

void appendSolverResult(JsonOut &output, const Bundle &bundle, const FullSystem &full,
                        const ReducedSolution &reduced, const PositionMap &positions) {
    const int ndof = kComponents * bundle.scalar_dofs;
    const gsVector<> u = expandCanonical(reduced.displacement, reduced.dofs.reducedToCanonical, ndof);
    const gsVector<> residual = canonicalResidual(full, u);
    const double freeError = freeResidualRatio(residual, full.load, reduced.dofs.freeIds);
    if (!std::isfinite(freeError) || freeError > 1e-9)
        throw std::runtime_error("canonical full-system free residual exceeds the frozen gate");
    const gsVector<> applied = summedAllComponents(full.load);
    const gsVector<> support = summedComponents(residual, reduced.dofs.fixedIds);
    const double forceBalance = (applied + support).norm() / std::max(1.0, applied.norm());
    const gsVector<> internal = residual + full.load;
    const double energy = 0.5 * u.dot(internal);
    const double workBalance = std::abs(u.dot(full.load) - 2.0 * energy)
        / std::max(1.0, std::abs(u.dot(full.load)));
    if (forceBalance > 1e-8 || workBalance > 1e-8)
        throw std::runtime_error("global force or work balance exceeds the frozen gate");
    gsVector<> reducedForce = gsVector<>::Zero(ndof);
    double reducedLoadDifference = 0.0;
    for (index_t row = 0; row < reduced.force.size(); ++row) {
        const int id = reduced.dofs.reducedToCanonical.at(static_cast<std::size_t>(row));
        reducedForce[id] = reduced.force[row];
        reducedLoadDifference = std::max(reducedLoadDifference, std::abs(reduced.force[row] - full.load[id]));
    }
    if (reducedLoadDifference > 1e-10 * std::max(1.0, full.load.norm()))
        throw std::runtime_error("constrained and unconstrained canonical force vectors disagree");
    appendSystemFields(output, bundle, full, reduced, u, residual, reducedForce, reducedLoadDifference);
    appendReactionFields(output, reduced, residual, applied, full.load, support, freeError, energy,
                         workBalance, forceBalance, full.matrix, positions, bundle.level);
    if (bundle.level > 0) {
        const double area = applied[0] / kTractionMpa;
        if (!std::isfinite(area) || area <= 0.0)
            throw std::runtime_error("integrated constant traction does not produce a positive load area");
        output["boundary"]["load"]["area_mm2"] = area;
    }
}

void runFrozenPilot(Bundle &bundle, const Arguments &args, const std::string &binaryPath) {
    JsonOut output = validationOutput(bundle, args, binaryPath);
    const auto maps = gismoToCanonicalVectorMaps(bundle.analysis_map, bundle.scalar_dofs);
    const FullSystem full = assembleFullSystem(bundle, args.quadrature_order);
    const ReducedSolution reduced = solveConstrained(bundle, args.quadrature_order, maps);
    PositionMap positions;
    if (bundle.level > 0) positions = canonicalControlPositions(bundle);
    appendSolverResult(output, bundle, full, reduced, positions);
    writeOutput(args.output, output);
}

} // namespace fieldcraft
