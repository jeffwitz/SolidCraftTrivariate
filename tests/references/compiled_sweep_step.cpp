// Independent readback only: no shape repair or construction after STEP import.
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <STEPControl_Reader.hxx>
#include <TopExp_Explorer.hxx>
#include <cmath>
#include <iomanip>
#include <iostream>

int main(int argc, char **argv) {
    STEPControl_Reader reader;
    if (argc != 2 || reader.ReadFile(argv[1]) != IFSelect_RetDone ||
        reader.TransferRoots() != 1) return 2;
    const auto shape = reader.OneShape();
    if (shape.IsNull() || shape.ShapeType() != TopAbs_SOLID ||
        !BRepCheck_Analyzer(shape).IsValid()) return 3;
    TopExp_Explorer shells(shape, TopAbs_SHELL);
    if (!shells.More()) return 4;
    shells.Next();
    if (shells.More()) return 5;
    GProp_GProps mass;
    const auto err = BRepGProp::VolumePropertiesGK(shape, mass, 1.e-10, true, true, true);
    if (!std::isfinite(err) || err < 0 || !(mass.Mass() > 0)) return 6;
    const auto c = mass.CentreOfMass();
    std::cout << std::setprecision(17) << mass.Mass() << ' ' << c.X() << ' '
              << c.Y() << ' ' << c.Z() << '\n';
}
