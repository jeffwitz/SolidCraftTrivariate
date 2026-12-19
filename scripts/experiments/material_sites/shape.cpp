// Point-local quadratic MLS. Freeze the polynomial frame at each evaluation
// point: changing the frame is an invertible basis change, not a change of
// the approximant. Only weights and the evaluation vector need derivatives.
#include <Eigen/Cholesky>
#include <Eigen/Core>
#include <vector>
using namespace Eigen;
using Poly = Matrix<double, 10, 1>;
using Row = Matrix<double, 1, 4>;
using Moment = Matrix<double, 10, 10>;
struct Item {
  int i;
  Poly p;
  Row w;
};
static bool eval(const double *sites, const int *start, const int *end,
                 const double *x, double R, double *out) {
  const double h = x[3], b = x[4];
  std::vector<Item> items;
  Moment m = Moment::Zero();
  for (auto j = start; j < end; ++j) {
    const double *s = sites + 3 * (*j);
    double a = (s[0] - x[0]) / h, u = (s[1] - x[1]) / b, v = (s[2] - x[2]) / b;
    double rr = u * u + v * v, t = 1 - (a * a + rr) / (R * R);
    if (t <= 0)
      continue;
    double d = 8 * t * t * t / (R * R);
    Item y;
    y.i = j - start;
    y.p << 1, a, u, v, a * a, u * u, v * v, a * u, u * v, v * a;
    y.w << t * t * t * t, d * a / h, d * (u + rr * x[5]) / b,
        d * (v + rr * x[6]) / b;
    m.selfadjointView<Lower>().rankUpdate(y.p, y.w[0]);
    items.push_back(y);
  }
  LLT<Moment> L(m);
  if (L.info() != Success)
    return false;
  Poly c = L.solve(Poly::Unit(0));
  Matrix<double, 10, 3> rhs = Matrix<double, 10, 3>::Zero();
  rhs(1, 0) = 1 / h;
  rhs(2, 1) = rhs(3, 2) = 1 / b;
  for (const auto &y : items)
    rhs.noalias() -= y.p * (c.dot(y.p) * y.w.tail<3>());
  Matrix<double, 10, 3> dc = L.solve(rhs);
  Matrix<double, 10, 4> check = Matrix<double, 10, 4>::Zero();
  for (auto &y : items) {
    Map<Row> r(out + 4 * y.i);
    r = c.dot(y.p) * y.w;
    r.tail<3>().noalias() += y.w[0] * y.p.transpose() * dc;
    check.noalias() += y.p * r;
    // Free space = height times the reproducing space (zero on clamp).
    double value = r[0];
    r *= x[2];
    r[3] += value;
  }
  check(0, 0) -= 1;
  check(1, 1) -= 1 / h;
  check(2, 2) -= 1 / b;
  check(3, 3) -= 1 / b;
  return check.allFinite() && check.cwiseAbs().maxCoeff() < 1e-8;
}
extern "C" int basis_rows(int n, const double *sites, const int *ptr,
                          const int *indices, const double *x, double R,
                          double *out) {
  int errors = 0;
#pragma omp parallel for reduction(+ : errors) schedule(dynamic, 128)
  for (int i = 0; i < n; ++i)
    if (!eval(sites, indices + ptr[i], indices + ptr[i + 1], x + 7 * i, R,
              out + 4 * ptr[i]))
      ++errors;
  return errors;
}
// Integrate gradient dyads, one output block row per worker at a time.
extern "C" void add(int n, int count, const int *ptr, const int *ids,
                    const double *g, const double *w, const int *tptr,
                    const int *trow, const int *index, const int *kptr,
                    const int *kid, double *dst) {
#pragma omp parallel
  {
    std::vector<int> slot(n);
#pragma omp for schedule(dynamic, 16)
    for (int i = 0; i < n; ++i) {
      if (tptr[i] == tptr[i + 1])
        continue;
      for (int l = kptr[i]; l < kptr[i + 1]; l++)
        slot[kid[l]] = l;
      for (int l = tptr[i]; l < tptr[i + 1]; l++) {
        int p = trow[l];
        Vector3d a = Map<const Vector3d>(g + 4 * index[l] + 1) * w[p];
        for (int k = ptr[p]; k < ptr[p + 1]; k++) {
          int j = ids[k];
          if (j < i)
            continue;
          Map<Matrix<double, 3, 3, RowMajor>> v(dst + 9 * slot[j]);
          v.noalias() += a * Map<const RowVector3d>(g + 4 * k + 1);
        }
      }
    }
  }
}
