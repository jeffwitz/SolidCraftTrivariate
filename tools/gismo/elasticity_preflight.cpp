#include <gismo.h>
#include <gsElasticity/src/gsElasticityAssembler.h>
#include <gsElasticity/src/gsLinearMaterial.h>

#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace gismo;
using Geometry = gsTensorNurbs<3>;

const real_t kYoungsModulus = 210000.0;
const real_t kPoissonsRatio = 0.3;
const real_t kSolverTolerance = 1e-10;
const real_t kAcceptanceTolerance = 1e-8;
const index_t kQuadraturePoints = 16;

struct TopologyInput {
    std::size_t patch_count = 0;
    std::vector<patchSide> external_sides;
    std::vector<boundaryInterface> interfaces;
};

struct GateResult {
    std::size_t patches = 0;
    std::size_t interfaces = 0;
    std::size_t local_scalar_dofs = 0;
    index_t free_vector_dofs = 0;
    index_t disconnected_free_vector_dofs = 0;
    index_t shared_trace_pairs = 0;
    real_t max_displacement_error = 0;
    real_t max_gradient_error = 0;
    real_t relative_residual = 0;
    real_t max_interface_trace_jump = 0;
};

gsMultiPatch<> make_synthetic_geometry(bool two_patches) {
    gsMultiPatch<> geometry;
    auto first = gsNurbsCreator<>::BSplineCube(2);
    geometry.addPatch(*first);

    if (two_patches) {
        auto second = gsNurbsCreator<>::BSplineCube(2);
        second->coefs().col(0).array() += 1.0;
        geometry.addPatch(*second);
    }

    if (!geometry.computeTopology(1e-12))
        throw std::runtime_error("G+Smo could not compute synthetic test topology");
    if (geometry.nInterfaces() != (two_patches ? 1u : 0u))
        throw std::runtime_error("unexpected synthetic interface count");
    return geometry;
}

boxSide make_side(index_t axis, bool upper) {
    if (axis < 0 || axis > 2)
        throw std::runtime_error("topology map axis is outside the 3D parameter domain");
    return boxSide(boxSide::index(static_cast<short_t>(axis), upper));
}

boundaryInterface make_mapped_interface(index_t first_patch,
                                        index_t first_axis,
                                        bool first_upper,
                                        index_t second_patch,
                                        index_t second_axis,
                                        bool second_upper,
                                        bool swap,
                                        bool flip_first,
                                        bool flip_second) {
    if (first_axis == second_axis && first_axis < 0)
        throw std::runtime_error("invalid interface axes");
    patchSide first(first_patch, make_side(first_axis, first_upper));
    patchSide second(second_patch, make_side(second_axis, second_upper));
    gsVector<index_t> direction_map(3);
    gsVector<bool> direction_orientation(3);
    direction_map.setZero();
    direction_orientation.setConstant(true);
    direction_map(first_axis) = second_axis;
    direction_orientation(first_axis) = first_upper == second_upper;

    std::array<index_t, 2> first_tangents{};
    std::array<index_t, 2> second_tangents{};
    for (index_t axis = 0, first_count = 0, second_count = 0; axis < 3; ++axis) {
        if (axis != first_axis) first_tangents[first_count++] = axis;
        if (axis != second_axis) second_tangents[second_count++] = axis;
    }
    for (index_t output_axis = 0; output_axis < 2; ++output_axis) {
        const index_t source_axis = swap ? 1 - output_axis : output_axis;
        const bool flip = output_axis == 0 ? flip_first : flip_second;
        direction_map(first_tangents[output_axis]) = second_tangents[source_axis];
        direction_orientation(first_tangents[output_axis]) = !flip;
    }
    return boundaryInterface(first, second, direction_map, direction_orientation);
}

TopologyInput read_topology_input(const std::string &filename) {
    std::ifstream input(filename);
    if (!input) throw std::runtime_error("cannot open boundary-map transport file");

    TopologyInput result;
    std::string line;
    while (std::getline(input, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream row(line);
        char record = '\0';
        row >> record;
        if (record == 'P') {
            row >> result.patch_count;
        } else if (record == 'B') {
            index_t patch = -1;
            index_t axis = -1;
            int upper = -1;
            row >> patch >> axis >> upper;
            if (!row || (upper != 0 && upper != 1))
                throw std::runtime_error("invalid boundary record in transport file");
            result.external_sides.emplace_back(patch, make_side(axis, upper != 0));
        } else if (record == 'I') {
            index_t first_patch = -1, first_axis = -1, second_patch = -1, second_axis = -1;
            int first_upper = -1, second_upper = -1, swap = -1, flip_first = -1, flip_second = -1;
            row >> first_patch >> first_axis >> first_upper
                >> second_patch >> second_axis >> second_upper
                >> swap >> flip_first >> flip_second;
            if (!row || (first_upper != 0 && first_upper != 1)
                || (second_upper != 0 && second_upper != 1)
                || (swap != 0 && swap != 1)
                || (flip_first != 0 && flip_first != 1)
                || (flip_second != 0 && flip_second != 1))
                throw std::runtime_error("invalid interface record in transport file");
            result.interfaces.push_back(make_mapped_interface(
                first_patch, first_axis, first_upper != 0,
                second_patch, second_axis, second_upper != 0,
                swap != 0, flip_first != 0, flip_second != 0));
        } else {
            throw std::runtime_error("unknown record in boundary-map transport file");
        }
    }
    if (result.patch_count == 0)
        throw std::runtime_error("boundary-map transport file has no patch count");
    return result;
}

gsMultiPatch<> load_mapped_geometry(const std::string &xml_path,
                                    const std::string &topology_path) {
    gsFileData<> data(xml_path);
    const auto patches = data.getAll<Geometry>();
    const TopologyInput topology = read_topology_input(topology_path);
    if (patches.size() != topology.patch_count)
        throw std::runtime_error("geometry XML count disagrees with boundary-map patch count");

    gsMultiPatch<> geometry;
    for (const auto &patch : patches) geometry.addPatch(*patch);
    for (const auto &interface : topology.interfaces) geometry.addInterface(interface);
    for (const auto &side : topology.external_sides)
        geometry.addBoundary(side.patch, side.side());

    if (geometry.nInterfaces() != topology.interfaces.size()
        || geometry.nBoundary() != topology.external_sides.size())
        throw std::runtime_error("G+Smo multipatch did not preserve the explicit boundary map");
    return geometry;
}

gsFunctionExpr<> affine_displacement() {
    return gsFunctionExpr<>("0.001*(2*x+3*y-z)",
                            "0.001*(-x+4*y+2*z)",
                            "0.001*(5*x-2*y+6*z)",
                            3);
}

gsMatrix<real_t> expected_gradient() {
    gsMatrix<real_t> gradient(3, 3);
    gradient << 2.0, 3.0, -1.0,
               -1.0, 4.0,  2.0,
                5.0,-2.0,  6.0;
    return 0.001 * gradient;
}

std::array<gsFunctionExpr<>, 3> affine_components() {
    return {{gsFunctionExpr<>("0.001*(2*x+3*y-z)", 3),
             gsFunctionExpr<>("0.001*(-x+4*y+2*z)", 3),
             gsFunctionExpr<>("0.001*(5*x-2*y+6*z)", 3)}};
}

gsBoundaryConditions<> make_affine_conditions(
    const gsMultiPatch<> &geometry,
    const std::array<gsFunctionExpr<>, 3> &components) {
    gsBoundaryConditions<> conditions;
    conditions.setGeoMap(geometry);
    for (const patchSide &external_side : geometry.boundaries()) {
        for (short_t unknown = 0; unknown < 3; ++unknown) {
            conditions.addCondition(external_side, condition_type::dirichlet,
                                    components[unknown], unknown, false);
        }
    }
    return conditions;
}

real_t max_abs(const gsMatrix<real_t> &matrix) {
    return matrix.cwiseAbs().maxCoeff();
}

index_t trace_dof_count(const gsMultiBasis<> &basis,
                        const gsBoundaryConditions<> &conditions,
                        index_t &matching_pairs) {
    index_t matching_unknown_pairs = 0;
    for (short_t unknown = 0; unknown < 3; ++unknown) {
        gsDofMapper mapper = createMapper(basis, conditions, 1, unknown, true, true);
        for (const auto &interface : basis.topology().interfaces()) {
            gsMatrix<index_t> first_dofs;
            gsMatrix<index_t> second_dofs;
            const auto &first = interface.first();
            const auto &second = interface.second();
            basis.basis(first.patch).matchWith(
                interface, basis.basis(second.patch), first_dofs, second_dofs);
            if (first_dofs.rows() != second_dofs.rows())
                throw std::runtime_error("G+Smo returned unequal interface trace lists");
            for (index_t row = 0; row < first_dofs.rows(); ++row) {
                if (mapper.index(first_dofs(row, 0), first.patch)
                    != mapper.index(second_dofs(row, 0), second.patch))
                    throw std::runtime_error("C0 interface trace basis functions map to different global unknowns");
                ++matching_unknown_pairs;
            }
        }
    }
    matching_pairs = matching_unknown_pairs;
    return matching_unknown_pairs;
}

real_t interface_trace_jump(const gsMultiPatch<> &geometry,
                             const gsMultiPatch<> &displacement) {
    real_t maximum_jump = 0;
    for (const auto &interface : geometry.interfaces()) {
        const auto &first = interface.first();
        const auto &second = interface.second();
        const gsMatrix<real_t> first_range = geometry.patch(first.patch).parameterRange();
        const gsMatrix<real_t> second_range = geometry.patch(second.patch).parameterRange();
        for (const std::array<real_t, 2> fractions : {
                 std::array<real_t, 2>{{0.271, 0.683}},
                 std::array<real_t, 2>{{0.637, 0.517}}}) {
            gsMatrix<real_t> first_parameter(3, 1);
            gsMatrix<real_t> second_parameter(3, 1);
            const index_t first_normal = first.side().direction();
            const index_t second_normal = second.side().direction();
            first_parameter(first_normal, 0) = first_range(first_normal, first.side().parameter());
            second_parameter(second_normal, 0) = second_range(second_normal, second.side().parameter());

            index_t tangent_index = 0;
            for (index_t first_axis = 0; first_axis < 3; ++first_axis) {
                if (first_axis == first_normal) continue;
                const index_t second_axis = interface.dirMap()(first_axis);
                const real_t fraction = fractions[tangent_index++];
                first_parameter(first_axis, 0) = first_range(first_axis, 0)
                    + fraction * (first_range(first_axis, 1) - first_range(first_axis, 0));
                const real_t mapped_fraction = interface.dirOrientation()(first_axis)
                    ? fraction : 1.0 - fraction;
                second_parameter(second_axis, 0) = second_range(second_axis, 0)
                    + mapped_fraction * (second_range(second_axis, 1) - second_range(second_axis, 0));
            }
            maximum_jump = std::max(maximum_jump, max_abs(
                displacement.patch(first.patch).eval(first_parameter)
                - displacement.patch(second.patch).eval(second_parameter)));
        }
    }
    return maximum_jump;
}

GateResult run_affine_gate(gsMultiPatch<> geometry, const std::string &mode) {
    gsMultiBasis<> basis(geometry);
    basis.uniformRefine(1, 1);
    const auto components = affine_components();
    const auto conditions = make_affine_conditions(geometry, components);
    gsConstantFunction<> body_force(0.0, 0.0, 0.0, 3);
    gsLinearMaterial<real_t> material(kYoungsModulus, kPoissonsRatio, 3);
    gsElasticityAssembler<real_t> assembler(
        geometry, basis, conditions, body_force, &material);
    assembler.options().setInt("DirichletValues", dirichlet::interpolation);
    assembler.options().setReal("quA", 0.0);
    assembler.options().setInt("quB", kQuadraturePoints);
    assembler.assemble();

    GateResult result;
    result.patches = geometry.nPatches();
    result.interfaces = geometry.nInterfaces();
    result.local_scalar_dofs = basis.totalSize();
    result.free_vector_dofs = assembler.numDofs();
    result.shared_trace_pairs = trace_dof_count(basis, conditions, result.shared_trace_pairs);

    gsMultiBasis<> disconnected_basis = basis;
    gsBoxTopology disconnected_topology(3);
    disconnected_topology.addBox(static_cast<index_t>(geometry.nPatches()));
    disconnected_basis.setTopology(disconnected_topology);
    for (short_t unknown = 0; unknown < 3; ++unknown) {
        const gsDofMapper mapper = createMapper(
            disconnected_basis, conditions, 1, unknown, true, true);
        result.disconnected_free_vector_dofs += mapper.freeSize();
    }
    if (result.interfaces > 0
        && (result.shared_trace_pairs == 0
            || result.free_vector_dofs >= result.disconnected_free_vector_dofs))
        throw std::runtime_error("the declared interfaces did not merge C0 analysis unknowns");

    gsSparseSolver<>::CGDiagonal solver;
    solver.setTolerance(kSolverTolerance);
    solver.setMaxIterations(20000);
    solver.compute(assembler.matrix());
    const gsVector<> solution_vector = solver.solve(assembler.rhs());
    if (!solver.succeed())
        throw std::runtime_error("CGDiagonal did not converge in the affine preflight gate");

    result.relative_residual = (assembler.matrix() * solution_vector - assembler.rhs()).norm()
        / std::max<real_t>(1.0, assembler.rhs().norm());
    gsMultiPatch<> displacement;
    assembler.constructSolution(solution_vector, assembler.allFixedDofs(), displacement);

    const gsMatrix<real_t> target_gradient = expected_gradient();
    const std::array<std::array<real_t, 3>, 3> samples{{
        {{0.23, 0.41, 0.67}},
        {{0.71, 0.34, 0.12}},
        {{0.50, 0.50, 0.50}},
    }};
    const gsFunctionExpr<> exact_displacement = affine_displacement();
    for (index_t patch = 0; patch < static_cast<index_t>(geometry.nPatches()); ++patch) {
        for (const auto &sample : samples) {
            gsMatrix<real_t> parameter(3, 1);
            parameter << sample[0], sample[1], sample[2];
            const gsMatrix<real_t> physical = geometry.patch(patch).eval(parameter);
            result.max_displacement_error = std::max(result.max_displacement_error,
                max_abs(displacement.patch(patch).eval(parameter)
                        - exact_displacement.eval(physical)));
            const gsMatrix<real_t> physical_gradient =
                displacement.patch(patch).jacobian(parameter)
                * geometry.patch(patch).jacobian(parameter).inverse();
            result.max_gradient_error = std::max(result.max_gradient_error,
                max_abs(physical_gradient - target_gradient));
        }
    }
    result.max_interface_trace_jump = interface_trace_jump(geometry, displacement);

    if (result.max_displacement_error > kAcceptanceTolerance
        || result.max_gradient_error > kAcceptanceTolerance
        || result.relative_residual > kAcceptanceTolerance
        || result.max_interface_trace_jump > kAcceptanceTolerance)
        throw std::runtime_error("affine or C0 preflight gate exceeded its tolerance");
    return result;
}

void print_result(const std::string &mode,
                  const std::string &topology_source,
                  const GateResult &result) {
    std::cout << "gismo_elasticity_preflight mode=" << mode
              << " topology_source=" << topology_source
              << " patches=" << result.patches
              << " interfaces=" << result.interfaces
              << " local_scalar_dofs=" << result.local_scalar_dofs
              << " free_vector_dofs=" << result.free_vector_dofs
              << " disconnected_free_vector_dofs=" << result.disconnected_free_vector_dofs
              << " shared_trace_pairs=" << result.shared_trace_pairs
              << " max_displacement_error=" << result.max_displacement_error
              << " max_gradient_error=" << result.max_gradient_error
              << " relative_residual=" << result.relative_residual
              << " max_interface_trace_jump=" << result.max_interface_trace_jump
              << " quadrature=GaussLegendre q=" << kQuadraturePoints
              << " solver=CGDiagonal status=pass\n";
}

} // namespace

int main(int argc, char **argv) {
    if (argc == 2 && (std::string(argv[1]) == "affine-patch"
                      || std::string(argv[1]) == "c0-two-patch")) {
        try {
            const std::string mode(argv[1]);
            const bool two_patches = mode == "c0-two-patch";
            print_result(mode, "synthetic_computeTopology_only",
                         run_affine_gate(make_synthetic_geometry(two_patches), mode));
            return 0;
        } catch (const std::exception &error) {
            std::cerr << "gismo_elasticity_preflight status=fail reason=" << error.what() << "\n";
            return 1;
        }
    }

    if (argc == 4 && std::string(argv[1]) == "mapped-export-c0") {
        try {
            print_result("mapped-export-c0", "boundary_map_explicit",
                         run_affine_gate(load_mapped_geometry(argv[2], argv[3]), "mapped-export-c0"));
            return 0;
        } catch (const std::exception &error) {
            std::cerr << "gismo_elasticity_preflight status=fail reason=" << error.what() << "\n";
            return 1;
        }
    }

    std::cerr << "Usage: gismo_elasticity_preflight <affine-patch|c0-two-patch>\n"
              << "   or: gismo_elasticity_preflight mapped-export-c0 <geometry.xml> <topology.tsv>\n";
    return 2;
}
