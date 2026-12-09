// Diagnostic-only OCCT bound comparison for exported STEP shapes.
// Build from the repository root with:
// c++ -std=c++17 -O2 -I/usr/include/opencascade \
//   scripts/headless_plugin/step_bbox_diagnostic.cpp -o /tmp/step_bbox_diagnostic \
//   -lTKSTEP -lTKSTEPBase -lTKSTEPAttr -lTKXSBase -lTKBRep -lTKGeomBase \
//   -lTKGeomAlgo -lTKG3d -lTKG2d -lTKTopAlgo -lTKMath -lTKernel
// Then run `/tmp/step_bbox_diagnostic FILE.step`. The reported Add box uses
// the normal surface/curve bound path; AddOptimal computes tighter bounds
// from the actual geometric image over each face's parameter limits.
#include <BRepBndLib.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <Geom_Surface.hxx>
#include <STEPControl_Reader.hxx>
#include <Standard_Version.hxx>
#include <TopAbs.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <iostream>
#include <iomanip>
#include <string>

static void dump(const char* label, const Bnd_Box& b) {
  if (b.IsVoid()) { std::cout << label << " void\n"; return; }
  double xmin,ymin,zmin,xmax,ymax,zmax; b.Get(xmin,ymin,zmin,xmax,ymax,zmax);
  std::cout << label << " [" << std::setprecision(16) << xmin << ", " << ymin << ", " << zmin << "] ["
            << xmax << ", " << ymax << ", " << zmax << "]\n";
}
int main(int argc, char** argv) {
  if (argc != 2) { std::cerr << "usage: step_bbox_occt FILE.step\n"; return 2; }
  std::cout << "OpenCASCADE=" << OCC_VERSION_COMPLETE << "\n";
  STEPControl_Reader reader;
  if (reader.ReadFile(argv[1]) != IFSelect_RetDone) { std::cerr << "STEP read failed\n"; return 1; }
  reader.TransferRoots();
  TopoDS_Shape shape = reader.OneShape();
  std::cout << "roots=" << reader.NbRootsForTransfer() << " solids=";
  int solids=0; for (TopExp_Explorer ex(shape,TopAbs_SOLID); ex.More(); ex.Next()) ++solids;
  std::cout << solids << " faces=";
  int face_count=0; for (TopExp_Explorer ex(shape,TopAbs_FACE); ex.More(); ex.Next()) ++face_count;
  std::cout << face_count << " edges=";
  int edge_count=0; for (TopExp_Explorer ex(shape,TopAbs_EDGE); ex.More(); ex.Next()) ++edge_count;
  std::cout << edge_count << "\n";
  Bnd_Box add_tri, add_no_tri, optimal, optimal_tol;
  BRepBndLib::Add(shape,add_tri,true);
  BRepBndLib::Add(shape,add_no_tri,false);
  BRepBndLib::AddOptimal(shape,optimal,false,false);
  BRepBndLib::AddOptimal(shape,optimal_tol,false,true);
  dump("Add(triangulation)",add_tri);
  dump("Add(no triangulation)",add_no_tri);
  dump("AddOptimal(no tri,no tol)",optimal);
  dump("AddOptimal(no tri,shape tol)",optimal_tol);
  int fi=0;
  for (TopExp_Explorer ex(shape,TopAbs_FACE); ex.More(); ex.Next(),++fi) {
    TopoDS_Face face=TopoDS::Face(ex.Current());
    Bnd_Box fb, fopt; BRepBndLib::Add(face,fb,false); BRepBndLib::AddOptimal(face,fopt,false,false);
    double x0,y0,z0,x1,y1,z1; fb.Get(x0,y0,z0,x1,y1,z1);
    double a0,b0,c0,a1,b1,c1; fopt.Get(a0,b0,c0,a1,b1,c1);
    if (x1>15.000001 || a1>15.000001) {
      double u0,u1,v0,v1; BRepTools::UVBounds(face,u0,u1,v0,v1);
      Handle(Geom_Surface) surf=BRep_Tool::Surface(face);
      double su0,su1,sv0,sv1; surf->Bounds(su0,su1,sv0,sv1);
      BRepAdaptor_Surface adap(face,true);
      std::cout << "FACE " << fi+1 << " type=" << (int)adap.GetType() << " orient=" << (int)face.Orientation()
                << " UV=" << u0 << "," << u1 << "," << v0 << "," << v1
                << " supportUV=" << su0 << "," << su1 << "," << sv0 << "," << sv1
                << " AddMaxX=" << x1 << " OptMaxX=" << a1 << "\n";
    }
  }
  int ei=0;
  double max_edge_x=-1e300;
  for (TopExp_Explorer ex(shape,TopAbs_EDGE); ex.More(); ex.Next(),++ei) {
    Bnd_Box eb; BRepBndLib::AddOptimal(ex.Current(),eb,false,false);
    double x0,y0,z0,x1,y1,z1; eb.Get(x0,y0,z0,x1,y1,z1);
    if (x1>max_edge_x) max_edge_x=x1;
    if (x1>15.000001) std::cout << "EDGE " << ei+1 << " OptMaxX=" << std::setprecision(16) << x1 << "\n";
  }
  std::cout << "max edge AddOptimal X=" << std::setprecision(16) << max_edge_x << "\n";
}
