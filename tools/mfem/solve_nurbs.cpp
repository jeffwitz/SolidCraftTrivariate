// Independent displacement elasticity on the rational geometry basis.
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <mfem.hpp>
#include <set>
#include <stdexcept>

using namespace mfem;

#include "fields.hpp"

static int solve(const char *mesh_path, const char *input, const char *output,
                 bool polynomial) {
  std::ifstream job(input);
  job.exceptions(std::ios::badbit | std::ios::failbit);
  double E, nu;
  int q, ns, nl;
  job >> E >> nu >> q >> ns >> nl;
  if (!(E > 0 && nu > -1 && nu < 0.5 && q >= 2 && q <= 32 && ns > 0 && nl > 0))
    throw std::invalid_argument(
        "invalid material, Gauss order or boundary counts");
  Mesh mesh(mesh_path, 1, 1, false);
  if (!mesh.NURBSext || mesh.Dimension() != 3 || mesh.SpaceDimension() != 3)
    throw std::invalid_argument("expected a 3D NURBS mesh");
  H1_FECollection polynomial_basis(2, 3);
  std::unique_ptr<FiniteElementSpace> polynomial_space;
  if (polynomial)
    polynomial_space.reset(new FiniteElementSpace(&mesh, &polynomial_basis, 3));
  auto &fes = polynomial ? *polynomial_space : *mesh.GetNodes()->FESpace();
  if (fes.GetVDim() != 3 || fes.GetTrueVSize() != fes.GetVSize())
    throw std::invalid_argument("expected a conforming serial 3D vector space");
  const int attributes = mesh.bdr_attributes.Max();
  auto read_attribute = [&]() {
    int a;
    job >> a;
    if (mesh.bdr_attributes.Find(a) < 0)
      throw std::invalid_argument("absent boundary attribute");
    return a - 1;
  };
  std::set<int> essential;
  for (int i = 0; i < ns; ++i) {
    int attr = read_attribute(), d;
    job >> d;
    if (d < 0 || d >= 3)
      throw std::invalid_argument("invalid support component");
    Array<int> mark(attributes), indices;
    mark = 0;
    mark[attr] = 1;
    fes.GetEssentialTrueDofs(mark, indices, d);
    essential.insert(indices.begin(), indices.end());
  }
  Array<int> fixed;
  for (int i : essential)
    fixed.Append(i);
  Vector values[3] = {Vector(attributes), Vector(attributes),
                      Vector(attributes)};
  for (auto &v : values)
    v = 0.0;
  for (int i = 0; i < nl; ++i) {
    int attr = read_attribute();
    for (auto &v : values) {
      double t;
      job >> t;
      v[attr] += t;
    }
  }
  VectorArrayCoefficient traction(3);
  for (int d = 0; d < 3; ++d)
    traction.Set(d, new PWConstCoefficient(values[d]));
  const auto &gauss3 = IntRules.Get(Geometry::CUBE, 2 * q - 1);
  const auto &gauss2 = IntRules.Get(Geometry::SQUARE, 2 * q - 1);
  if (gauss3.GetNPoints() != q * q * q || gauss2.GetNPoints() != q * q)
    throw std::runtime_error("unexpected effective Gauss rule");
  LinearForm force(&fes);
  auto *boundary = new VectorBoundaryLFIntegrator(traction);
  boundary->SetIntRule(&gauss2);
  force.AddBoundaryIntegrator(boundary);
  force.Assemble();
  Vector original_force(force);
  ConstantCoefficient lambda(E * nu / ((1 + nu) * (1 - 2 * nu))),
      mu(E / (2 * (1 + nu)));
  BilinearForm stiffness(&fes);
  auto *elasticity = new ElasticityIntegrator(lambda, mu);
  elasticity->SetIntRule(&gauss3);
  stiffness.AddDomainIntegrator(elasticity);
  // Essential elimination looks up each transpose slot in the finalized CSR.
  // Keep the full element connectivity even when just one entry rounds to zero.
  stiffness.Assemble(0);
  stiffness.Finalize(0);
  SparseMatrix original_stiffness(stiffness.SpMat());
  GridFunction u(&fes);
  u = 0.0;
  SparseMatrix A;
  Vector X, B;
  stiffness.FormLinearSystem(fixed, u, force, A, X, B);
  GSSmoother preconditioner(A);
  CGSolver solver;
  solver.SetOperator(A);
  solver.SetPreconditioner(preconditioner);
  solver.SetRelTol(1e-13);
  solver.SetMaxIter(20000);
  solver.SetPrintLevel(0);
  solver.Mult(B, X);
  if (!solver.GetConverged())
    throw std::runtime_error("CG did not converge");
  stiffness.RecoverFEMSolution(X, force, u);
  write_solution(output, mesh, fes, u, original_force, original_stiffness,
                 essential, q, gauss3, lambda.constant, mu.constant,
                 polynomial);
  return 0;
}

int main(int argc, char **argv) {
  const bool polynomial =
      argc == 5 && std::string(argv[4]) == "--polynomial-q2";
  if (argc != 4 && !polynomial) {
    std::cerr << "usage: solve_nurbs geometry.mesh parameters.txt result.json "
                 "[--polynomial-q2]\n";
    return 2;
  }
  try {
    return solve(argv[1], argv[2], argv[3], polynomial);
  } catch (const std::exception &err) {
    std::cerr << err.what() << "\n";
    return 1;
  }
}
