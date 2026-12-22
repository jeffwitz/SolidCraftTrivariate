// Read-only STEP probes for the illustrations and retained observations, after the draw.
#include <BRepClass3d_SolidClassifier.hxx>
#include <STEPControl_Reader.hxx>
#include <iostream>

int main(int argc, char **argv) {
    STEPControl_Reader reader;
    if (argc != 2 || reader.ReadFile(argv[1]) != IFSelect_RetDone ||
        reader.TransferRoots() != 1) return 2;
    const auto solid = reader.OneShape();
    if (solid.IsNull() || solid.ShapeType() != TopAbs_SOLID) return 3;
    BRepClass3d_SolidClassifier classifier(solid);
    int count = 0, inside;
    double x, y, z;
    while (std::cin >> x >> y >> z >> inside) {
        classifier.Perform(gp_Pnt(x,y,z), 1.e-7);
        if (classifier.State() != (inside ? TopAbs_IN : TopAbs_OUT)) {
            std::cerr << "Disagreement at " << x << ", " << y << ", " << z
                      << ": inside expected " << inside << '\n';
            return 4;
        }
        ++count;
    }
    if (!std::cin.eof() || !count) return 5;
    std::cout << count << '\n';
}
