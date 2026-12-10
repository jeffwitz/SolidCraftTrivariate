#pragma once

static void triple(std::ostream &o, const std::array<double, 3> &v) {
  o << "[" << v[0] << "," << v[1] << "," << v[2] << "]";
}

static void write_field(std::ostream &out, GridFunction &u,
                        ElementTransformation *tr, const IntegrationPoint &ip,
                        double lam, double shear) {
  Vector displacement(3);
  u.GetVectorValue(*tr, ip, displacement);
  DenseMatrix grad;
  u.GetVectorGradient(*tr, grad);
  // Mandel order xx, yy, zz, yz, xz, xy; strain and stress have the same
  // metric.
  const double trace = grad(0, 0) + grad(1, 1) + grad(2, 2);
  std::array<double, 6> eps{grad(0, 0),
                            grad(1, 1),
                            grad(2, 2),
                            (grad(1, 2) + grad(2, 1)) / std::sqrt(2.0),
                            (grad(0, 2) + grad(2, 0)) / std::sqrt(2.0),
                            (grad(0, 1) + grad(1, 0)) / std::sqrt(2.0)};
  std::array<double, 6> stress;
  for (int d = 0; d < 6; ++d)
    stress[d] = 2 * shear * eps[d] + (d < 3 ? lam * trace : 0);
  const double mean = (stress[0] + stress[1] + stress[2]) / 3;
  double dev2 = 0;
  for (int d = 0; d < 6; ++d)
    dev2 += std::pow(stress[d] - (d < 3 ? mean : 0), 2);
  out << "],\"u_mm\":";
  triple(out, {displacement[0], displacement[1], displacement[2]});
  out << ",\"strain_mandel\":[";
  for (int d = 0; d < 6; ++d) {
    if (d)
      out << ",";
    out << eps[d];
  }
  out << "],\"stress_mandel_mpa\":[";
  for (int d = 0; d < 6; ++d) {
    if (d)
      out << ",";
    out << stress[d];
  }
  out << "],\"von_mises_mpa\":" << std::sqrt(1.5 * dev2) << "}";
}
// Each row uses element-local Lagrange nodes (0, 1/2, 1), w varying fastest.
static void write_cell_samples(std::ostream &out, Mesh &mesh, GridFunction &u) {
  out << ",\"sampled_cells\":[";
  for (int e = 0; e < mesh.GetNE(); ++e) {
    const int patch = mesh.NURBSext->GetElementPatch(e);
    Array<int> ijk(3);
    Array<const KnotVector *> kv;
    mesh.NURBSext->GetElementIJK(e, ijk);
    mesh.NURBSext->GetPatchKnotVectors(patch, kv);
    if (e)
      out << ",";
    out << "{\"patch\":" << patch << ",\"domain\":[";
    for (int d = 0; d < 3; ++d) {
      const auto &knots = *kv[d];
      const int i = ijk[d] + knots.GetOrder();
      if (d)
        out << ",";
      out << "[" << knots[i] << "," << knots[i + 1] << "]";
    }
    out << "],\"u_mm\":[";
    for (int i = 0; i < 27; ++i) {
      IntegrationPoint ip;
      ip.Set3((i / 9) * 0.5, ((i / 3) % 3) * 0.5, (i % 3) * 0.5);
      Vector v(3);
      u.GetVectorValue(e, ip, v);
      if (i)
        out << ",";
      triple(out, {v[0], v[1], v[2]});
    }
    out << "]}";
  }
  out << "]";
}
static void write_maps(std::ostream &out, Mesh &mesh, GridFunction &u,
                       const IntegrationRule &gauss3, double lam,
                       double shear) {
  out << ",\"map_samples\":[";
  double volume = 0.0, minimum_det = std::numeric_limits<double>::infinity();
  for (int e = 0; e < mesh.GetNE(); ++e) {
    auto *tr = mesh.GetElementTransformation(e);
    for (int j = 0; j < gauss3.GetNPoints(); ++j) {
      const auto &ip = gauss3.IntPoint(j);
      tr->SetIntPoint(&ip);
      const double det = tr->Jacobian().Det();
      if (!(det > 0))
        throw std::runtime_error("nonpositive sampled Jacobian");
      minimum_det = std::min(minimum_det, det);
      volume += det * ip.weight;
    }
    for (int j = 0; j < 3; ++j) {
      IntegrationPoint ip;
      ip.Set3((j + 1) / 7., (4 - j) / 9., (3 + j) / 8.);
      Vector x(3);
      tr->Transform(ip, x);
      tr->SetIntPoint(&ip);
      if (e || j)
        out << ",";
      out << "{\"patch\":" << mesh.NURBSext->GetElementPatch(e)
          << ",\"cell\":" << e << ",\"uvw\":";
      triple(out, {ip.x, ip.y, ip.z});
      out << ",\"xyz\":";
      triple(out, {x[0], x[1], x[2]});
      out << ",\"jacobian_columns\":[";
      for (int d = 0; d < 3; ++d) {
        if (d)
          out << ",";
        const auto &J = tr->Jacobian();
        triple(out, {J(0, d), J(1, d), J(2, d)});
      }
      write_field(out, u, tr, ip, lam, shear);
    }
  }
  out << "],\"volume_mm3\":" << volume
      << ",\"minimum_sampled_det\":" << minimum_det << "}\n";
}
static void write_solution(const char *output, Mesh &mesh,
                           FiniteElementSpace &fes, GridFunction &u,
                           const Vector &original_force,
                           const SparseMatrix &original_stiffness,
                           const std::set<int> &essential, int q,
                           const IntegrationRule &gauss3, double lam,
                           double shear, bool polynomial) {
  Vector internal(u.Size());
  original_stiffness.Mult(u, internal);
  const double energy = 0.5 * (u * internal), compliance = u * original_force;
  Vector balance(internal);
  balance -= original_force;
  std::array<double, 3> applied{}, reactions{}, force_moment{},
      reaction_moment{};
  const auto &nodes = *mesh.GetNodes();
  for (int i = 0; i < fes.GetNDofs(); ++i)
    for (int d = 0; d < 3; ++d) {
      int id = fes.DofToVDof(i, d);
      applied[d] += original_force[id];
      if (!polynomial) {
        const int b = (d + 1) % 3, c = (d + 2) % 3;
        const double xb = nodes[fes.DofToVDof(i, b)],
                     xc = nodes[fes.DofToVDof(i, c)];
        force_moment[b] += xc * original_force[id];
        force_moment[c] -= xb * original_force[id];
        if (essential.count(id)) {
          reaction_moment[b] += xc * balance[id];
          reaction_moment[c] -= xb * balance[id];
        }
      }
      if (essential.count(id)) {
        reactions[d] += balance[id];
        balance[id] = 0.0;
      }
    }
  std::ofstream out(output);
  out.exceptions(std::ios::badbit | std::ios::failbit);
  out << std::setprecision(17)
      << "{\"engine\":\"mfem\",\"cells\":" << mesh.GetNE() << ",\"q\":" << q
      << ",\"scalar_dofs\":" << fes.GetNDofs()
      << ",\"vector_dofs\":" << fes.GetVSize()
      << ",\"free_dofs\":" << u.Size() - essential.size()
      << ",\"strain_energy_n_mm\":" << energy
      << ",\"compliance_n_mm\":" << compliance << ",\"relative_residual\":"
      << (original_force.Norml2() > 0
              ? balance.Norml2() / original_force.Norml2()
              : balance.Norml2())
      << ",\"applied_force_n\":";
  triple(out, applied);
  out << ",\"reaction_force_n\":";
  triple(out, reactions);
  if (!polynomial) {
    out << ",\"applied_moment_n_mm\":";
    triple(out, force_moment);
    out << ",\"reaction_moment_n_mm\":";
    triple(out, reaction_moment);
  }
  if (polynomial) {
    out << ",\"field_basis\":\"polynomial_Q2_C0\"";
    write_cell_samples(out, mesh, u);
    write_maps(out, mesh, u, gauss3, lam, shear);
    return;
  }
  out << ",\"patch_displacements_mm\":[";
  for (int e = 0; e < mesh.GetNE(); ++e) {
    Array<int> dofs;
    fes.GetElementDofs(e, dofs);
    if (dofs.Size() != 27)
      throw std::invalid_argument("expected Q2");
    if (e)
      out << ",";
    out << "[";
    for (int i = 0; i < dofs.Size(); ++i) {
      if (i)
        out << ",";
      std::array<double, 3> value{};
      for (int d = 0; d < 3; ++d)
        value[d] = u[fes.DofToVDof(
            dofs[(i / 9) + 3 * ((i / 3) % 3) + 9 * (i % 3)], d)];
      triple(out, value);
    }
    out << "]";
  }
  out << "]";
  write_maps(out, mesh, u, gauss3, lam, shear);
}
