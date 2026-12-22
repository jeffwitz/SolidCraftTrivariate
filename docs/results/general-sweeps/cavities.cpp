// Post-draw diagnosis of retained files. The frozen OCCT reader and its
// one-shell outcome are unchanged. Never transfer geometry back into the kernel.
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
    const auto solid = reader.OneShape();
    if (solid.IsNull() || solid.ShapeType() != TopAbs_SOLID ||
        !BRepCheck_Analyzer(solid).IsValid()) return 3;
    auto measure = [](const TopoDS_Shape &s, const char *label) {
        GProp_GProps m;
        const auto err = BRepGProp::VolumePropertiesGK(s, m, 1.e-10, true, true, true);
        if (!std::isfinite(err) || err < 0 || !std::isfinite(m.Mass())) return false;
        const auto c = m.CentreOfMass();
        std::cout << std::setprecision(17) << label << ' ' << m.Mass() << ' '
                  << c.X() << ' ' << c.Y() << ' ' << c.Z() << '\n';
        return true;
    };
    if (!measure(solid, "solid")) return 4;
    for (TopExp_Explorer it(solid, TopAbs_SHELL); it.More(); it.Next()) {
        if (!measure(it.Current(), "shell")) return 5;
    }
}
