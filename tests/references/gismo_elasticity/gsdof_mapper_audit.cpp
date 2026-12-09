#include <gismo.h>
#include <gsAssembler/gsDofMapperCreator.h>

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

struct TopologyInput {
    std::size_t patch_count = 0;
    std::vector<patchSide> external_sides;
    std::vector<boundaryInterface> interfaces;
};

boxSide make_side(index_t axis, bool upper) {
    if (axis < 0 || axis > 2)
        throw std::runtime_error("topology map axis is outside the 3D parameter domain");
    return boxSide(boxSide::index(static_cast<short_t>(axis), upper));
}

boundaryInterface make_interface(index_t first_patch,
                                 index_t first_axis,
                                 bool first_upper,
                                 index_t second_patch,
                                 index_t second_axis,
                                 bool second_upper,
                                 bool swap,
                                 bool flip_first,
                                 bool flip_second) {
    patchSide first(first_patch, make_side(first_axis, first_upper));
    patchSide second(second_patch, make_side(second_axis, second_upper));
    gsVector<index_t> direction_map(3);
    gsVector<bool> direction_orientation(3);
    direction_map.setConstant(-1);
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

TopologyInput read_topology(const std::string &filename) {
    std::ifstream input(filename);
    if (!input) throw std::runtime_error("cannot open topology transport file");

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
                throw std::runtime_error("invalid boundary record in topology transport");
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
                throw std::runtime_error("invalid interface record in topology transport");
            result.interfaces.push_back(make_interface(
                first_patch, first_axis, first_upper != 0,
                second_patch, second_axis, second_upper != 0,
                swap != 0, flip_first != 0, flip_second != 0));
        } else {
            throw std::runtime_error("unknown record in topology transport");
        }
    }
    if (result.patch_count == 0)
        throw std::runtime_error("topology transport has no patch count");
    return result;
}

gsMultiPatch<> read_geometry(const std::string &xml_path,
                             const TopologyInput &topology) {
    gsFileData<> data(xml_path);
    const auto patches = data.getAll<Geometry>();
    if (patches.size() != topology.patch_count)
        throw std::runtime_error("geometry patch count disagrees with topology transport");

    gsMultiPatch<> geometry;
    for (const auto &patch : patches) {
        if (patch->degree(0) != 2 || patch->degree(1) != 2 || patch->degree(2) != 2)
            throw std::runtime_error("expected a rational Q2 Bezier geometry patch");
        const auto &source = dynamic_cast<const gsTensorBSplineBasis<3, real_t> &>(
            patch->basis().source());
        if (source.size(0) != 3 || source.size(1) != 3 || source.size(2) != 3)
            throw std::runtime_error("Q2 patch basis does not have a 3x3x3 control lattice");
        if (patch->coefs().rows() != 27 || patch->weights().rows() != 27
            || (patch->weights().array() <= 0).any())
            throw std::runtime_error("Q2 patch controls or positive rational weights are incomplete");
        for (index_t axis = 0; axis < 3; ++axis) {
            const auto &knots = patch->knots(axis);
            if (knots.size() != 6 || knots[0] != 0 || knots[1] != 0 || knots[2] != 0
                || knots[3] != 1 || knots[4] != 1 || knots[5] != 1)
                throw std::runtime_error("expected the frozen single-span Q2 knot vector");
        }
        geometry.addPatch(*patch);
    }
    for (const auto &interface : topology.interfaces) geometry.addInterface(interface);
    for (const auto &side : topology.external_sides)
        geometry.addBoundary(side.patch, side.side());

    if (geometry.nInterfaces() != topology.interfaces.size()
        || geometry.nBoundary() != topology.external_sides.size())
        throw std::runtime_error("G+Smo multipatch did not preserve the explicit topology map");
    return geometry;
}

void emit_mapper(const gsMultiPatch<> &geometry, const TopologyInput &topology) {
    gsMultiBasis<> basis(geometry);
    if (basis.nPieces() != topology.patch_count)
        throw std::runtime_error("G+Smo multipatch basis changed patch order or count");

    std::array<gsDofMapper, 3> component_mappers;
    gsBoundaryConditions<> conditions;
    for (index_t component = 0; component < 3; ++component) {
        component_mappers[component] = createMapper(
            basis, conditions, 1, component, true, true);
        if (!component_mappers[component].allFree())
            throw std::runtime_error("empty boundary conditions unexpectedly eliminated mapper DOFs");
    }

    const index_t scalar_size = component_mappers[0].size();
    for (index_t component = 1; component < 3; ++component) {
        if (component_mappers[component].size() != scalar_size)
            throw std::runtime_error("component-specific mapper sizes disagree");
    }

    std::cout << "H " << geometry.nPatches() << ' ' << topology.interfaces.size() << ' '
              << topology.external_sides.size() << ' ' << scalar_size << "\n";
    for (index_t patch = 0; patch < static_cast<index_t>(geometry.nPatches()); ++patch) {
        const auto &source = dynamic_cast<const gsTensorBSplineBasis<3, real_t> &>(
            geometry.patch(patch).basis().source());
        if (basis.basis(patch).size() != source.size())
            throw std::runtime_error("multi-basis and geometry basis sizes differ");
        std::cout << "P " << patch << ' ' << basis.basis(patch).size() << "\n";
        for (index_t u = 0; u < 3; ++u) {
            for (index_t v = 0; v < 3; ++v) {
                for (index_t w = 0; w < 3; ++w) {
                    const index_t manifest_local = (u * 3 + v) * 3 + w;
                    const index_t basis_local = source.index(u, v, w);
                    if (basis_local != u + 3 * v + 9 * w)
                        throw std::runtime_error("G+Smo tensor basis index rule changed");
                    std::cout << "D " << patch << ' ' << manifest_local;
                    for (index_t component = 0; component < 3; ++component)
                        std::cout << ' ' << component_mappers[component].index(basis_local, patch);
                    std::cout << "\n";
                }
            }
        }
    }
}

} // namespace

int main(int argc, char **argv) {
    try {
        if (argc != 3) {
            std::cerr << "Usage: gsdof_mapper_audit <geometry.xml> <topology.tsv>\n";
            return 2;
        }
        const TopologyInput topology = read_topology(argv[2]);
        const gsMultiPatch<> geometry = read_geometry(argv[1], topology);
        emit_mapper(geometry, topology);
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "gsDofMapper audit failed: " << error.what() << "\n";
        return 1;
    }
}
