// Independent displacement elasticity on the rational geometry basis.
#include <mfem.hpp>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <set>
#include <stdexcept>

using namespace mfem;

static void triple(std::ostream &o, const std::array<double,3> &v)
{
   o << "[" << v[0] << "," << v[1] << "," << v[2] << "]";
}

static int solve(const char *mesh_path, const char *input, const char *output)
{
   std::ifstream job(input);
   job.exceptions(std::ios::badbit | std::ios::failbit);
   double E, nu;
   int q, ns, nl;
   job >> E >> nu >> q >> ns >> nl;
   if (!(E > 0 && nu > -1 && nu < 0.5 && q >= 2 && q <= 32 && ns > 0 && nl > 0))
      throw std::invalid_argument("invalid material, Gauss order or boundary counts");
   Mesh mesh(mesh_path, 1, 1, false);
   if (!mesh.NURBSext || mesh.Dimension() != 3 || mesh.SpaceDimension() != 3)
      throw std::invalid_argument("expected a 3D NURBS mesh");
   auto &fes = *mesh.GetNodes()->FESpace();
   if (fes.GetVDim() != 3 || fes.GetTrueVSize() != fes.GetVSize())
      throw std::invalid_argument("expected a conforming serial 3D vector space");
   const int attributes = mesh.bdr_attributes.Max();
   auto read_attribute = [&]() {
      int a; job >> a;
      if (mesh.bdr_attributes.Find(a) < 0) throw std::invalid_argument("absent boundary attribute");
      return a-1;
   };
   std::set<int> essential;
   for (int i=0; i<ns; ++i)
   {
      int attr=read_attribute(), d; job >> d;
      if (d<0 || d>=3) throw std::invalid_argument("invalid support component");
      Array<int> mark(attributes), indices;
      mark=0; mark[attr]=1;
      fes.GetEssentialTrueDofs(mark,indices,d);
      essential.insert(indices.begin(),indices.end());
   }
   Array<int> fixed;
   for (int i : essential) fixed.Append(i);
   Vector values[3] = {Vector(attributes),Vector(attributes),Vector(attributes)};
   for (auto &v: values) v=0.0;
   for (int i=0; i<nl; ++i)
   {
      int attr=read_attribute();
      for (auto &v: values) { double t; job >> t; v[attr]+=t; }
   }
   VectorArrayCoefficient traction(3);
   for (int d=0; d<3; ++d) traction.Set(d,new PWConstCoefficient(values[d]));
   const auto &gauss3 = IntRules.Get(Geometry::CUBE,2*q-1);
   const auto &gauss2 = IntRules.Get(Geometry::SQUARE,2*q-1);
   if (gauss3.GetNPoints()!=q*q*q || gauss2.GetNPoints()!=q*q)
      throw std::runtime_error("unexpected effective Gauss rule");
   LinearForm force(&fes);
   auto *boundary = new VectorBoundaryLFIntegrator(traction);
   boundary->SetIntRule(&gauss2); force.AddBoundaryIntegrator(boundary);
   force.Assemble();
   Vector original_force(force);
   ConstantCoefficient lambda(E*nu/((1+nu)*(1-2*nu))), mu(E/(2*(1+nu)));
   BilinearForm stiffness(&fes);
   auto *elasticity = new ElasticityIntegrator(lambda,mu);
   elasticity->SetIntRule(&gauss3); stiffness.AddDomainIntegrator(elasticity);
   stiffness.Assemble(); stiffness.Finalize();
   SparseMatrix original_stiffness(stiffness.SpMat());
   GridFunction u(&fes); u=0.0;
   SparseMatrix A; Vector X, B;
   stiffness.FormLinearSystem(fixed,u,force,A,X,B);
   GSSmoother preconditioner(A);
   CGSolver solver; solver.SetOperator(A); solver.SetPreconditioner(preconditioner);
   solver.SetRelTol(1e-13); solver.SetMaxIter(20000); solver.SetPrintLevel(0);
   solver.Mult(B,X);
   if (!solver.GetConverged()) throw std::runtime_error("CG did not converge");
   stiffness.RecoverFEMSolution(X,force,u);
   Vector internal(u.Size()); original_stiffness.Mult(u,internal);
   const double energy=0.5*(u*internal), compliance=u*original_force;
   Vector balance(internal); balance-=original_force;
   std::array<double,3> applied{}, reactions{}, force_moment{}, reaction_moment{};
   const auto &nodes=*mesh.GetNodes();
   for (int i=0; i<fes.GetNDofs(); ++i)
      for (int d=0; d<3; ++d)
      {
         int id=fes.DofToVDof(i,d);
         applied[d]+=original_force[id];
         const int b=(d+1)%3, c=(d+2)%3;
         const double xb=nodes[fes.DofToVDof(i,b)], xc=nodes[fes.DofToVDof(i,c)];
         force_moment[b]+=xc*original_force[id]; force_moment[c]-=xb*original_force[id];
         if (essential.count(id)) {
            reaction_moment[b]+=xc*balance[id]; reaction_moment[c]-=xb*balance[id];
         }
         if (essential.count(id)) { reactions[d]+=balance[id]; balance[id]=0.0; }
      }
   std::ofstream out(output); out.exceptions(std::ios::badbit|std::ios::failbit);
   out << std::setprecision(17) << "{\"engine\":\"mfem\",\"cells\":" << mesh.GetNE()
       << ",\"q\":" << q << ",\"scalar_dofs\":" << fes.GetNDofs()
       << ",\"vector_dofs\":" << fes.GetVSize() << ",\"free_dofs\":" << u.Size()-fixed.Size()
       << ",\"strain_energy_n_mm\":" << energy << ",\"compliance_n_mm\":" << compliance
       << ",\"relative_residual\":" << (original_force.Norml2()>0 ? balance.Norml2()/original_force.Norml2() : balance.Norml2())
       << ",\"applied_force_n\":"; triple(out,applied); out << ",\"reaction_force_n\":"; triple(out,reactions);
   out << ",\"applied_moment_n_mm\":"; triple(out,force_moment);
   out << ",\"reaction_moment_n_mm\":"; triple(out,reaction_moment);
   out << ",\"patch_displacements_mm\":[";
   for (int e=0; e<mesh.GetNE(); ++e)
   {
      Array<int> dofs; fes.GetElementDofs(e,dofs);
      if (dofs.Size()!=27) throw std::invalid_argument("expected Q2");
      if (e) out << ",";
      out << "[";
      for (int i=0; i<dofs.Size(); ++i)
      {
         if (i) out << ",";
         std::array<double,3> value{};
         for (int d=0; d<3; ++d) value[d]=u[fes.DofToVDof(dofs[(i/9)+3*((i/3)%3)+9*(i%3)],d)];
         triple(out,value);
      }
      out << "]";
   }
   out << "],\"map_samples\":[";
   double volume=0.0, minimum_det=std::numeric_limits<double>::infinity();
   for (int e=0; e<mesh.GetNE(); ++e)
   {
      auto *tr = mesh.GetElementTransformation(e);
      for (int j=0; j<gauss3.GetNPoints(); ++j)
      {
         const auto &ip=gauss3.IntPoint(j);
         tr->SetIntPoint(&ip);
         const double det=tr->Jacobian().Det();
         if (!(det>0)) throw std::runtime_error("nonpositive sampled Jacobian");
         minimum_det=std::min(minimum_det,det);
         volume+=det*ip.weight;
      }
      for (int j=0; j<3; ++j)
      {
         IntegrationPoint ip; ip.Set3((j+1)/7.,(4-j)/9.,(3+j)/8.);
         Vector x(3); tr->Transform(ip,x); tr->SetIntPoint(&ip);
         if (e || j) out << ",";
         out << "{\"patch\":" << e << ",\"uvw\":"; triple(out,{ip.x,ip.y,ip.z});
         out << ",\"xyz\":"; triple(out,{x[0],x[1],x[2]});
         out << ",\"jacobian_columns\":[";
         for (int d=0; d<3; ++d)
         {
            if (d) out << ",";
            const auto &J=tr->Jacobian();
            triple(out,{J(0,d),J(1,d),J(2,d)});
         }
         Vector displacement(3); u.GetVectorValue(*tr,ip,displacement);
         DenseMatrix grad; u.GetVectorGradient(*tr,grad);
         // Mandel order xx, yy, zz, yz, xz, xy; strain and stress have the same metric.
         const double trace=grad(0,0)+grad(1,1)+grad(2,2);
         const double lam=E*nu/((1+nu)*(1-2*nu)), shear=E/(2*(1+nu));
         std::array<double,6> eps{grad(0,0),grad(1,1),grad(2,2),
            (grad(1,2)+grad(2,1))/std::sqrt(2.0),(grad(0,2)+grad(2,0))/std::sqrt(2.0),
            (grad(0,1)+grad(1,0))/std::sqrt(2.0)};
         std::array<double,6> stress;
         for (int d=0; d<6; ++d) stress[d]=2*shear*eps[d]+(d<3 ? lam*trace : 0);
         const double mean=(stress[0]+stress[1]+stress[2])/3;
         double dev2=0;
         for (int d=0; d<6; ++d) dev2+=std::pow(stress[d]-(d<3 ? mean : 0),2);
         out << "],\"u_mm\":"; triple(out,{displacement[0],displacement[1],displacement[2]});
         out << ",\"strain_mandel\":[";
         for (int d=0; d<6; ++d) { if (d) out << ","; out << eps[d]; }
         out << "],\"stress_mandel_mpa\":[";
         for (int d=0; d<6; ++d) { if (d) out << ","; out << stress[d]; }
         out << "],\"von_mises_mpa\":" << std::sqrt(1.5*dev2) << "}";
      }
   }
   out << "],\"volume_mm3\":" << volume << ",\"minimum_sampled_det\":" << minimum_det << "}\n";
   return 0;
}

int main(int argc, char **argv)
{
   if (argc!=4) { std::cerr << "usage: solve_nurbs geometry.mesh parameters.txt result.json\n"; return 2; }
   try { return solve(argv[1],argv[2],argv[3]); }
   catch (const std::exception &err) { std::cerr << err.what() << "\n"; return 1; }
}
