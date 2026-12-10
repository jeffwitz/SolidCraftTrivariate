// Optional serial solver for prepared rational Q2, C0 mechanical jobs.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <gismo.h>
#include <gsElasticity/src/gsElasticityAssembler.h>
#include <gsElasticity/src/gsLinearMaterial.h>
#include <iostream>
#include <json/json.h>
#include <set>
#include <stdexcept>
#include <vector>

namespace {
using namespace gismo;
using J = Json::Value;
using SideKey = std::pair<int, int>;

void require(bool ok, const std::string &message) {
  if (!ok)
    throw std::runtime_error(message);
}
J readJson(const std::string &path) {
  std::ifstream input(path);
  J value;
  Json::CharReaderBuilder reader;
  reader["rejectDupKeys"] = true;
  std::string error;
  require(input.good() && Json::parseFromStream(reader, input, &value, &error),
          "cannot read " + path + ": " + error);
  return value;
}
int integer(const J &v) {
  require(v.isInt(), "expected an integer");
  return v.asInt();
}
double number(const J &v) {
  require(v.isNumeric() && std::isfinite(v.asDouble()),
          "expected a finite number");
  return v.asDouble();
}
bool boolean(const J &v) {
  require(v.isBool(), "expected a boolean");
  return v.asBool();
}
SideKey key(const J &r, int count) {
  int p = integer(r["gismo_id"]), a = integer(r["axis"]);
  require(p >= 0 && p < count && a >= 0 && a < 3,
          "invalid patch or axis on boundary map");
  return {p, 2 * a + int(boolean(r["upper"]))};
}
patchSide side(SideKey k) {
  return patchSide(k.first,
                   boxSide(boxSide::index(k.second / 2, k.second % 2 != 0)));
}
SideKey selected(const J &r, const std::set<SideKey> &boundary) {
  std::string s = r["side"].asString();
  require(s.size() == 2 && s[0] >= 'u' && s[0] <= 'w' &&
              (s[1] == '0' || s[1] == '1'),
          "invalid resolved side");
  SideKey k{integer(r["patch"]), 2 * (s[0] - 'u') + (s[1] - '0')};
  require(boundary.count(k), "resolved side is not external");
  return k;
}
void loadGeometry(const std::string &dir, gsMultiPatch<> &mp,
                  std::set<SideKey> &external, bool singleQ2) {
  gsFileData<> xml(dir + "/geometry.xml");
  auto patches = xml.getAll<gsTensorNurbs<3>>();
  require(!patches.empty(), "geometry lacks rational 3D patches");
  for (int ordinal = 0; ordinal < int(patches.size()); ++ordinal) {
    require(xml.hasId(ordinal), "missing geometry XML ordinal");
    auto p = xml.getId<gsTensorNurbs<3>>(ordinal);
    require(p && p->geoDim() == 3 && p->coefs().allFinite() &&
                p->weights().allFinite() && p->weights().minCoeff() > 0,
            "invalid rational solid controls");
    if (singleQ2) {
      for (int a = 0; a < 3; ++a)
        require(p->degree(a) == 2, "prepared space must be rational Q2");
      require(p->basis().size() == 27,
              "prepared cell must be a single Q2 span");
    }
    mp.addPatch(*p);
  }
  J map = readJson(dir + "/boundary-map.json");
  std::set<SideKey> used;
  for (const J &r : map["external_sides"]) {
    auto k = key(r, mp.nPatches());
    require(used.insert(k).second, "duplicate exterior side");
    external.insert(k);
    mp.addBoundary(k.first, side(k).side());
  }
  for (const J &r : map["interfaces"]) {
    auto a = key(r["first"], mp.nPatches()),
         b = key(r["second"], mp.nPatches());
    require(used.insert(a).second && used.insert(b).second,
            "duplicated interface side");
    int normal = a.second / 2, other = b.second / 2;
    gsVector<index_t> permutation(3);
    gsVector<bool> forward(3);
    permutation[normal] = other;
    forward[normal] = a.second % 2 == b.second % 2;
    const J &orientation = r["orientation"];
    bool swap = boolean(orientation["swap"]);
    std::array<int, 2> x{}, y{};
    for (int i = 0, j = 0, l = 0; i < 3; ++i) {
      if (i != normal)
        x[j++] = i;
      if (i != other)
        y[l++] = i;
    }
    for (int i = 0; i < 2; ++i) {
      permutation[x[i]] = y[swap ? 1 - i : i];
      forward[x[i]] = !boolean(orientation[i ? "flip_second" : "flip_first"]);
    }
    boundaryInterface interface(side(a), side(b), permutation, forward);
    const auto &left =
        dynamic_cast<const gsTensorNurbs<3> &>(mp.patch(a.first));
    const auto &right =
        dynamic_cast<const gsTensorNurbs<3> &>(mp.patch(b.first));
    for (int axis : x) {
      const auto &lk = left.knots(axis);
      const auto &rk = right.knots(permutation[axis]);
      require(lk.degree() == rk.degree() && lk.size() == rk.size(),
              "incompatible interface degree or knot count");
      for (index_t j = 0; j < lk.size(); ++j) {
        const double t = (lk[j] - lk.first()) / (lk.last() - lk.first());
        index_t k = forward[axis] ? j : rk.size() - 1 - j;
        const double u = (rk[k] - rk.first()) / (rk.last() - rk.first());
        require(std::abs(t - (forward[axis] ? u : 1 - u)) <= 1e-12,
                "incompatible interface knot partition");
      }
    }
    gsMatrix<index_t> ai, bi;
    left.basis().matchWith(interface, right.basis(), ai, bi);
    require(ai.size() == left.basis().component(x[0]).size() *
                             left.basis().component(x[1]).size() &&
                bi.size() == ai.size(),
            "incomplete interface trace");
    double aw = 0, bw = 0;
    for (int i = 0; i < ai.size(); ++i) {
      aw = std::max(aw, left.weights()(ai(i)));
      bw = std::max(bw, right.weights()(bi(i)));
    }
    // With matching knots the trace is determined by its coefficients,
    // up to a common homogeneous gauge. Compare after XML binary64 conversion.
    for (int i = 0; i < ai.size(); ++i) {
      const auto x = left.coefs().row(ai(i)), y = right.coefs().row(bi(i));
      require((x - y).norm() <= 1e-12 * std::max({1.0, x.norm(), y.norm()}),
              "interface control positions differ");
      require(std::abs(left.weights()(ai(i)) / aw -
                       right.weights()(bi(i)) / bw) <= 1e-12,
              "interface rational trace spaces differ");
    }
    for (const auto &pair :
         {std::make_pair(a, r["first"]), std::make_pair(b, r["second"])}) {
      const auto &domain = pair.second["domain"];
      const auto range = mp.patch(pair.first.first).parameterRange();
      require(domain.size() == 2, "missing full interface domain");
      for (int axis = 0, k = 0; axis < 3; ++axis)
        if (axis != pair.first.second / 2) {
          for (int end = 0; end < 2; ++end) {
            const auto &bound = domain[k][end];
            require(bound.size() == 2 && number(bound[1]) > 0,
                    "invalid interface interval");
            require(number(bound[0]) / number(bound[1]) == range(axis, end),
                    "partial interface unsupported");
          }
          ++k;
        }
    }
    mp.addInterface(interface);
  }
  require(used.size() == 6 * patches.size(), "incomplete multipatch topology");
}
template <typename V> J vectorJson(const V &v) {
  J values(Json::arrayValue);
  for (index_t i = 0; i < v.size(); ++i)
    values.append(v[i]);
  return values;
}
using Assembler = gsElasticityAssembler<real_t>;

void boundaryConditions(const gsMultiPatch<> &geo, const J &prepared,
                        const std::set<SideKey> &external,
                        gsBoundaryConditions<> &constrained,
                        gsBoundaryConditions<> &full,
                        std::vector<gsConstantFunction<>> &tractions) {
  constrained.setGeoMap(geo);
  full.setGeoMap(geo);
  require(prepared["supports"].isArray() && !prepared["supports"].empty(),
          "missing supports");
  require(prepared["loads"].isArray() && !prepared["loads"].empty(),
          "missing loads");
  for (const J &r : prepared["supports"]) {
    auto k = side(selected(r, external));
    require(r["components"].isArray() && !r["components"].empty(),
            "missing support components");
    for (const auto &c : r["components"]) {
      int comp = integer(c);
      require(comp >= 0 && comp < 3, "invalid support component");
      constrained.addCondition(k, condition_type::dirichlet,
                               static_cast<gsFunctionSet<real_t> *>(nullptr),
                               comp);
    }
  }
  tractions.reserve(prepared["loads"].size());
  for (const J &r : prepared["loads"]) {
    auto k = side(selected(r, external));
    const auto &t = r["vector_mpa"];
    require(t.isArray() && t.size() == 3, "invalid traction");
    tractions.emplace_back(number(t[0]), number(t[1]), number(t[2]), 3);
    for (auto *bc : {&constrained, &full})
      bc->addCondition(k, condition_type::neumann, &tractions.back());
  }
}

gsMultiBasis<> fieldBasis(const gsMultiPatch<> &geo, bool polynomial) {
  if (!polynomial)
    return gsMultiBasis<>(geo);
  gsMultiBasis<>::BasisContainer patches;
  for (int p = 0; p < int(geo.nPatches()); ++p) {
    std::vector<gsKnotVector<>> axes;
    const auto &patch = dynamic_cast<const gsTensorNurbs<3> &>(geo.patch(p));
    for (int a = 0; a < 3; ++a) {
      const auto &source = patch.knots(a);
      std::vector<real_t> values;
      for (auto k = source.ubegin(); k != source.uend(); ++k)
        values.insert(values.end(),
                      (*k == source.first() || *k == source.last()) ? 3 : 2,
                      *k);
      axes.emplace_back(2, values.begin(), values.end());
    }
    patches.push_back(new gsTensorBSplineBasis<3>(axes));
  }
  return gsMultiBasis<>(patches, geo.topology());
}

void appendMatrix(J &out, const Assembler &raw) {
  out["matrix_order"] = "G+Smo unconstrained component blocks";
  out["force_n"] = vectorJson(raw.rhs().col(0));
  const auto &matrix = raw.matrix();
  for (index_t i = 0; i < matrix.outerSize(); ++i)
    for (gsSparseMatrix<>::InnerIterator it(matrix, i); it; ++it) {
      J entry(Json::arrayValue);
      entry.append(int(it.row()));
      entry.append(int(it.col()));
      entry.append(it.value());
      out["stiffness_triplets"].append(entry);
    }
}

void outputFields(J &out, const gsMultiPatch<> &geo, const Assembler &reduced,
                  const Assembler &raw, const gsVector<> &u, bool matrices,
                  const gsMultiBasis<> &basis, bool polynomial) {
  gsVector<> global = gsVector<>::Zero(raw.numDofs());
  std::array<int, 3> offset{}, offsetFull{};
  for (int c = 1; c < 3; ++c) {
    offset[c] = offset[c - 1] + reduced.system().colMapper(c - 1).freeSize();
    offsetFull[c] =
        offsetFull[c - 1] + raw.system().colMapper(c - 1).freeSize();
  }
  gsMatrix<> positions = gsMatrix<>::Zero(raw.numDofs(), 3);
  std::vector<bool> fixed(raw.numDofs(), false);
  for (int p = 0; p < int(geo.nPatches()); ++p) {
    J coefficients(Json::arrayValue);
    const auto &field = basis.basis(p);
    int n[3];
    for (int a = 0; a < 3; ++a) {
      n[a] = field.component(a).size();
      out["patch_field_shapes"][p].append(n[a]);
      out["geometry_degrees"][p].append(int(geo.patch(p).degree(a)));
      out["field_degrees"][p].append(int(field.degree(a)));
    }
    for (int i = 0; i < field.size(); ++i) {
      int j = i / (n[1] * n[2]) + n[0] * ((i / n[2]) % n[1]) +
              n[0] * n[1] * (i % n[2]);
      J xyz(Json::arrayValue);
      for (int c = 0; c < 3; ++c) {
        const auto &m = reduced.system().colMapper(c);
        double value = m.is_free(j, p) ? u[offset[c] + m.freeIndex(j, p)] : 0.;
        const int rawIndex =
            offsetFull[c] + raw.system().colMapper(c).freeIndex(j, p);
        global[rawIndex] = value;
        fixed[rawIndex] = !m.is_free(j, p);
        if (!polynomial)
          positions.row(rawIndex) = geo.patch(p).coefs().row(j);
        xyz.append(value);
      }
      coefficients.append(xyz);
    }
    out["patch_displacements_mm"].append(coefficients);
  }
  gsVector<> reactions = raw.matrix() * global - raw.rhs();
  gsVector<> forceMoment = gsVector<>::Zero(3),
             reactionMoment = gsVector<>::Zero(3);
  for (int c = 0; c < 3; ++c) {
    int n = raw.system().colMapper(c).freeSize();
    for (int i = offsetFull[c]; i < offsetFull[c] + n; ++i) {
      if (!fixed[i])
        reactions[i] = 0;
      int a = (c + 1) % 3, b = (c + 2) % 3;
      forceMoment[a] += positions(i, b) * raw.rhs()(i, 0);
      forceMoment[b] -= positions(i, a) * raw.rhs()(i, 0);
      reactionMoment[a] += positions(i, b) * reactions[i];
      reactionMoment[b] -= positions(i, a) * reactions[i];
    }
    out["applied_force_n"].append(
        raw.rhs().col(0).segment(offsetFull[c], n).sum());
    out["reaction_force_n"].append(reactions.segment(offsetFull[c], n).sum());
  }
  if (!polynomial) {
    out["applied_moment_n_mm"] = vectorJson(forceMoment);
    out["reaction_moment_n_mm"] = vectorJson(reactionMoment);
  }
  double work = global.dot(raw.rhs().col(0));
  out["compliance_n_mm"] = work;
  out["strain_energy_n_mm"] = 0.5 * global.dot(raw.matrix() * global);
  out["scalar_dofs"] = int(raw.system().colMapper(0).freeSize());
  out["vector_dofs"] = int(raw.numDofs());
  out["free_dofs"] = int(reduced.numDofs());
  out["status"] = "solved";
  if (matrices)
    appendMatrix(out, raw);
}

J run(const std::string &dir, const J &job, bool validate, bool matrices,
      const std::string &field) {
  require(job["schema"] == "solidcraft_mechanical_job_v1" &&
              job["formulation"] == "displacement",
          "unsupported mechanical job");
  double E = number(job["material"]["young_mpa"]),
         nu = number(job["material"]["poisson"]);
  int q = integer(job["order"]);
  require(E > 0 && nu > -1 && nu < 0.5 && q >= 2 && q <= 32,
          "invalid material or quadrature");
  gsMultiPatch<> geo;
  std::set<SideKey> external;
  require(field == "rational-q2" || field == "native-isoparametric" ||
              field == "polynomial-q2-c0",
          "unknown field basis");
  bool polynomial = field == "polynomial-q2-c0";
  loadGeometry(dir, geo, external, field == "rational-q2");
  gsMultiBasis<> basis = fieldBasis(geo, polynomial);
  J prepared = readJson(dir + "/resolved-job.json");
  gsBoundaryConditions<> constrained, full;
  std::vector<gsConstantFunction<>> tractions;
  boundaryConditions(geo, prepared, external, constrained, full, tractions);
  J out;
  out["engine"] = "gismo";
  out["field_space"] = field;
  out["patches"] = int(geo.nPatches());
  out["quadrature_points_per_axis"] = q;
  if (validate) {
    out["status"] = "input_validated";
    return out;
  }
  gsLinearMaterial<real_t> material(E, nu, 3);
  gsConstantFunction<> zero(0., 0., 0., 3);
  gsElasticityAssembler<real_t> reduced(geo, basis, constrained, zero,
                                        &material),
      raw(geo, basis, full, zero, &material);
  for (auto *a : {&reduced, &raw}) {
    a->options().setReal("YoungsModulus", E);
    a->options().setReal("PoissonsRatio", nu);
    a->options().setReal("quA", 0.0);
    a->options().setInt("quB", q);
    a->assemble();
  }
  gsSparseSolver<>::SimplicialLDLT solver;
  solver.compute(reduced.matrix());
  require(solver.succeed(), "factorization failed");
  auto pivots = solver.vectorD();
  require(pivots.size() &&
              pivots.minCoeff() > std::numeric_limits<double>::epsilon() *
                                      pivots.maxCoeff() * 16,
          "singular or numerically indeterminate constrained stiffness");
  gsVector<> u = solver.solve(reduced.rhs());
  require(solver.succeed() && u.allFinite(), "linear solve failed");
  const gsVector<> residual = reduced.matrix() * u - reduced.rhs();
  double forceNorm = reduced.rhs().norm();
  out["relative_residual"] =
      forceNorm ? residual.norm() / forceNorm : residual.norm();
  require(out["relative_residual"].asDouble() <= 1e-8,
          "linear solve residual exceeds 1e-8");
  outputFields(out, geo, reduced, raw, u, matrices, basis, polynomial);
  return out;
}
} // namespace
int main(int argc, char **argv) {
  try {
    std::string bundle, job, output, field = "rational-q2";
    bool validate = false, matrices = false;
    for (int i = 1; i < argc; ++i) {
      std::string s = argv[i];
      if (s == "--validate")
        validate = true;
      else if (s == "--matrices")
        matrices = true;
      else if (s == "--field" && i + 1 < argc)
        field = argv[++i];
      else if (s == "--bundle" && i + 1 < argc)
        bundle = argv[++i];
      else if (s == "--job" && i + 1 < argc)
        job = argv[++i];
      else if (s == "--output" && i + 1 < argc)
        output = argv[++i];
      else
        throw std::runtime_error("unknown or incomplete argument: " + s);
    }
    require(!bundle.empty() && !job.empty() && !output.empty(),
            "expected --bundle DIR --job JOB.json --output RESULT.json");
    auto result = run(bundle, readJson(job), validate, matrices, field);
    // Avoid truncating a mechanical input or an existing result on a mistyped
    // path.
    require(!std::ifstream(output).good(),
            "output exists: choose a fresh path");
    std::ofstream out(output);
    out << result << '\n';
    out.close();
    require(bool(out), "output write failed");
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
