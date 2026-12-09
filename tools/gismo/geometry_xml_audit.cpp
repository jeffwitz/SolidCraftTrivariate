#include <gismo.h>

#include <array>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace {

using Geometry = gismo::gsTensorNurbs<3>;
using PointFractions = std::array<real_t, 3>;

const std::array<PointFractions, 2> kSampleFractions{{
    {{0.271, 0.419, 0.683}},
    {{0.637, 0.223, 0.517}},
}};

void print_vector(const char *label, const gismo::gsVector<int, 3> &value) {
    std::cout << label << "=[" << value[0] << ", " << value[1] << ", " << value[2] << "]\n";
}

void audit_geometry(const Geometry &geometry, std::size_t ordinal) {
    using namespace gismo;

    gsVector<index_t, 3> control_shape;
    geometry.basis().source().size_cwise(control_shape);

    std::cout << "patch ordinal=" << ordinal << " xml_id=" << geometry.id() << "\n";
    std::cout << "  degrees=[" << geometry.degree(0) << ", " << geometry.degree(1)
              << ", " << geometry.degree(2) << "]\n";
    print_vector("  control_shape", control_shape);
    std::cout << "  domain=[";
    for (index_t axis = 0; axis < 3; ++axis) {
        const auto &knots = geometry.knots(axis);
        if (axis != 0) std::cout << ", ";
        std::cout << "[" << *knots.domainBegin() << ", " << *knots.domainEnd() << "]";
    }
    std::cout << "]\n";

    for (index_t axis = 0; axis < 3; ++axis) {
        const auto &knots = geometry.knots(axis);
        std::cout << "  knots[" << axis << "] degree=" << knots.degree() << " values=[";
        for (index_t i = 0; i < static_cast<index_t>(knots.size()); ++i) {
            if (i != 0) std::cout << ", ";
            std::cout << knots[i];
        }
        std::cout << "]\n";
    }

    const auto &coefs = geometry.coefs();
    const auto &weights = geometry.weights();
    if (coefs.rows() != weights.rows() || coefs.rows() != control_shape.prod()) {
        throw std::runtime_error("control-net dimensions disagree with basis and weights");
    }
    std::cout << "  controls count=" << coefs.rows()
              << " (flat_index, x, y, z, weight; G+Smo basis storage order)\n";
    for (index_t i = 0; i < coefs.rows(); ++i) {
        std::cout << "    " << i << ", " << coefs(i, 0) << ", " << coefs(i, 1)
                  << ", " << coefs(i, 2) << ", " << weights(i, 0) << "\n";
    }

    for (std::size_t sample = 0; sample < kSampleFractions.size(); ++sample) {
        gsMatrix<real_t> parameter(3, 1);
        for (index_t axis = 0; axis < 3; ++axis) {
            const auto &knots = geometry.knots(axis);
            const real_t lower = *knots.domainBegin();
            const real_t upper = *knots.domainEnd();
            parameter(axis, 0) = lower + kSampleFractions[sample][axis] * (upper - lower);
        }

        const std::vector<gsMatrix<real_t>> derivatives = geometry.evalAllDers(parameter, 1);
        if (derivatives.size() < 2 || derivatives[0].rows() != 3 || derivatives[1].rows() != 9) {
            throw std::runtime_error("unexpected G+Smo first-derivative result shape");
        }

        std::cout << "  sample[" << sample << "] fraction=[" << kSampleFractions[sample][0]
                  << ", " << kSampleFractions[sample][1] << ", " << kSampleFractions[sample][2]
                  << "] parameter=[" << parameter(0, 0) << ", " << parameter(1, 0)
                  << ", " << parameter(2, 0) << "] position=[";
        for (index_t coord = 0; coord < 3; ++coord) {
            if (coord != 0) std::cout << ", ";
            std::cout << derivatives[0](coord, 0);
        }
        std::cout << "] dX_dparam=[[";
        for (index_t coord = 0; coord < 3; ++coord) {
            if (coord != 0) std::cout << "], [";
            for (index_t axis = 0; axis < 3; ++axis) {
                if (axis != 0) std::cout << ", ";
                std::cout << derivatives[1](3 * coord + axis, 0);
            }
        }
        std::cout << "]]\n";
    }
}

} // namespace

int main(int argc, char **argv) {
    using namespace gismo;

    if (argc != 2) {
        std::cerr << "Usage: gismo_xml_audit <geometry.xml>\n";
        return 2;
    }

    gsFileData<> data(argv[1]);
    const int geometry_count = data.count<Geometry>();
    if (geometry_count > 0) {
        auto geometries = data.getAll<Geometry>();
        if (static_cast<int>(geometries.size()) != geometry_count) {
            std::cerr << "G+Smo XML count/getAll mismatch for TensorNurbs3 objects\n";
            return 3;
        }
        std::cout << std::setprecision(17) << "gismo_xml_audit patches=" << geometries.size() << "\n";
        for (std::size_t i = 0; i < geometries.size(); ++i) {
            audit_geometry(*geometries[i], i);
        }
        return 0;
    }

    if (data.has<gsMultiPatch<>>()) {
        auto multi_patch = data.getFirst<gsMultiPatch<>>();
        std::cout << std::setprecision(17) << "gismo_xml_audit patches=" << multi_patch->nPatches() << "\n";
        for (std::size_t i = 0; i < multi_patch->nPatches(); ++i) {
            const auto *nurbs = dynamic_cast<const Geometry *>(&multi_patch->patch(i));
            if (nurbs == nullptr) {
                std::cerr << "Patch " << i << " is not a TensorNurbs3 geometry\n";
                return 4;
            }
            audit_geometry(*nurbs, i);
        }
        return 0;
    }

    std::cerr << "No TensorNurbs3 geometry or multipatch was found in " << argv[1] << "\n";
    return 5;
}
