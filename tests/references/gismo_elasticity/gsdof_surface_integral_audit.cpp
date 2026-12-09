#include <gismo.h>
#include <gsAssembler/gsGaussRule.h>

#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace gismo;
using Geometry = gsTensorNurbs<3>;

struct LoadFace {
    index_t patch = -1;
    index_t axis = -1;
    bool upper = false;
};

struct Integral {
    real_t area = 0;
    gsVector<real_t, 3> resultant = gsVector<real_t, 3>::Zero();
    gsVector<real_t, 3> moment = gsVector<real_t, 3>::Zero();
};

std::vector<LoadFace> read_faces(const std::string &filename) {
    std::ifstream input(filename);
    if (!input) throw std::runtime_error("cannot open selected load-face file");
    std::vector<LoadFace> result;
    std::string line;
    while (std::getline(input, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream row(line);
        char record = '\0';
        int upper = -1;
        LoadFace face;
        row >> record >> face.patch >> face.axis >> upper;
        if (!row || record != 'L' || face.patch < 0 || face.axis < 0 || face.axis > 2
            || (upper != 0 && upper != 1))
            throw std::runtime_error("invalid selected load-face record");
        face.upper = upper != 0;
        result.push_back(face);
    }
    if (result.empty()) throw std::runtime_error("empty selected load-face set");
    return result;
}

std::vector<std::unique_ptr<Geometry>> read_geometries(const std::string &xml_path) {
    gsFileData<> data(xml_path);
    const auto patches = data.getAll<Geometry>();
    if (patches.empty()) throw std::runtime_error("no TensorNurbs3 patches in geometry XML");
    std::vector<std::unique_ptr<Geometry>> geometries;
    geometries.reserve(patches.size());
    for (const auto &patch : patches) {
        if (patch->degree(0) != 2 || patch->degree(1) != 2 || patch->degree(2) != 2)
            throw std::runtime_error("expected rational Q2 Bezier geometry patches");
        if (patch->coefs().rows() != 27 || patch->weights().rows() != 27
            || (patch->weights().array() <= 0).any())
            throw std::runtime_error("expected 27 positive-weight Q2 controls per patch");
        geometries.emplace_back(std::make_unique<Geometry>(*patch));
    }
    return geometries;
}

gsVector<real_t, 3> cross(const gsVector<real_t, 3> &left,
                          const gsVector<real_t, 3> &right) {
    gsVector<real_t, 3> result;
    result << left[1] * right[2] - left[2] * right[1],
              left[2] * right[0] - left[0] * right[2],
              left[0] * right[1] - left[1] * right[0];
    return result;
}

Integral integrate(const std::vector<std::unique_ptr<Geometry>> &geometries,
                   const std::vector<LoadFace> &faces) {
    const gsGaussRule<real_t> rule(16);
    const auto &nodes = rule.referenceNodes();
    const auto &weights = rule.referenceWeights();
    if (nodes.rows() != 1 || nodes.cols() != 16 || weights.size() != 16)
        throw std::runtime_error("G+Smo did not return a 16-point 1D Gauss-Legendre rule");

    gsVector<real_t, 3> traction;
    traction << 6.25, 0.0, 0.0;
    Integral result;
    for (const LoadFace &face : faces) {
        if (static_cast<std::size_t>(face.patch) >= geometries.size())
            throw std::runtime_error("load face refers to a missing geometry patch");
        const Geometry &geometry = *geometries[face.patch];
        const gsMatrix<real_t> range = geometry.parameterRange();
        const index_t fixed_axis = face.axis;
        const std::array<index_t, 2> tangent_axes = face.axis == 0
            ? std::array<index_t, 2>{{1, 2}}
            : face.axis == 1 ? std::array<index_t, 2>{{0, 2}}
                             : std::array<index_t, 2>{{0, 1}};
        const real_t fixed = range(fixed_axis, face.upper ? 1 : 0);
        const real_t span_a = range(tangent_axes[0], 1) - range(tangent_axes[0], 0);
        const real_t span_b = range(tangent_axes[1], 1) - range(tangent_axes[1], 0);

        for (index_t i = 0; i < 16; ++i) {
            const real_t parameter_a = range(tangent_axes[0], 0)
                + (nodes(0, i) + 1.0) * 0.5 * span_a;
            for (index_t j = 0; j < 16; ++j) {
                const real_t parameter_b = range(tangent_axes[1], 0)
                    + (nodes(0, j) + 1.0) * 0.5 * span_b;
                gsMatrix<real_t> parameter(3, 1);
                parameter(fixed_axis, 0) = fixed;
                parameter(tangent_axes[0], 0) = parameter_a;
                parameter(tangent_axes[1], 0) = parameter_b;
                const std::vector<gsMatrix<real_t>> derivatives = geometry.evalAllDers(parameter, 1);
                if (derivatives.size() < 2 || derivatives[0].rows() != 3 || derivatives[1].rows() != 9)
                    throw std::runtime_error("unexpected G+Smo geometry derivative result shape");
                gsVector<real_t, 3> tangent_a, tangent_b, point;
                for (index_t coordinate = 0; coordinate < 3; ++coordinate) {
                    point[coordinate] = derivatives[0](coordinate, 0);
                    tangent_a[coordinate] = derivatives[1](3 * coordinate + tangent_axes[0], 0);
                    tangent_b[coordinate] = derivatives[1](3 * coordinate + tangent_axes[1], 0);
                }
                const real_t jacobian = cross(tangent_a, tangent_b).norm();
                if (!std::isfinite(jacobian) || jacobian <= 0)
                    throw std::runtime_error("invalid G+Smo surface Jacobian");
                const real_t measure = jacobian * weights[i] * weights[j]
                    * span_a * span_b * 0.25;
                const gsVector<real_t, 3> force = traction * measure;
                result.area += measure;
                result.resultant += force;
                result.moment += cross(point, force);
            }
        }
    }
    return result;
}

} // namespace

int main(int argc, char **argv) {
    try {
        if (argc != 3) {
            std::cerr << "Usage: gsdof_surface_integral_audit <geometry.xml> <load-faces.tsv>\n";
            return 2;
        }
        const std::vector<std::unique_ptr<Geometry>> geometries = read_geometries(argv[1]);
        const std::vector<LoadFace> faces = read_faces(argv[2]);
        const Integral result = integrate(geometries, faces);
        std::cout << std::setprecision(17)
                  << "H " << geometries.size() << ' ' << faces.size() << "\n"
                  << "R " << result.area << ' '
                  << result.resultant[0] << ' ' << result.resultant[1] << ' ' << result.resultant[2] << ' '
                  << result.moment[0] << ' ' << result.moment[1] << ' ' << result.moment[2] << "\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "G+Smo surface integral audit failed: " << error.what() << "\n";
        return 1;
    }
}
