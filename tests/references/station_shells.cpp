// Read-only prospective STEP audit. No sewing, healing or re-export.
#include <BRepCheck_Analyzer.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <STEPControl_Reader.hxx>
#include <TopExp_Explorer.hxx>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <vector>

static double measure(const TopoDS_Shape &s, bool whole) {
    GProp_GProps m;
    const auto err = BRepGProp::VolumePropertiesGK(s, m, 1.e-10, true, true, true);
    if (!std::isfinite(err) || err < 0 || !std::isfinite(m.Mass()) || m.Mass() == 0)
        throw std::runtime_error("invalid signed volume");
    const auto c = m.CentreOfMass();
    std::cout << std::setprecision(17) << m.Mass() << ' ';
    if (whole) std::cout << c.X() << ' ' << c.Y() << ' ' << c.Z() << ' ';
    return m.Mass();
}

// tag < 0: outside the envelope, 0: material, > 0: specified sealed void.
// A different negative shell must enclose each positive tag. Classify
// its bounded side via a reversed orientation view, not a rebuilt solid.
static int probe(const TopoDS_Shape &solid, const TopoDS_Shape &outer,
                 const std::vector<TopoDS_Shape> &holes) {
    BRepClass3d_SolidClassifier body(solid), stock(outer);
    std::map<int, size_t> byTag;
    std::set<size_t> seen;
    int count = 0, tag;
    double x, y, z;
    while (std::cin >> x >> y >> z >> tag) {
        const gp_Pnt p(x, y, z);
        body.Perform(p, 1.e-7);
        if (body.State() != (tag == 0 ? TopAbs_IN : TopAbs_OUT)) return 8;
        if (!holes.empty()) {
            stock.Perform(p, 1.e-7);
            if (stock.State() != (tag < 0 ? TopAbs_OUT : TopAbs_IN)) return 9;
        }
        int hits = 0;
        for (size_t i = 0; i < holes.size(); ++i) {
            BRepClass3d_SolidClassifier voidSide(holes[i].Reversed());
            voidSide.Perform(p, 1.e-7);
            if (voidSide.State() == TopAbs_OUT) continue;
            if (voidSide.State() != TopAbs_IN || tag <= 0) return 10;
            if (byTag.emplace(tag, i).first->second != i) return 11;
            seen.insert(i);
            ++hits;
        }
        if (hits != (tag > 0)) return 12;
        ++count;
    }
    if (!std::cin.eof() || !count || seen.size() != holes.size() || byTag.size() != holes.size()) return 13;
    std::cout << count << '\n';
    return 0;
}

int main(int argc, char **argv) {
    STEPControl_Reader reader;
    if (argc != 3 || reader.ReadFile(argv[1]) != IFSelect_RetDone ||
        reader.NbRootsForTransfer() != 1 || reader.TransferRoots() != 1) return 2;
    const auto solid = reader.OneShape();
    if (solid.IsNull() || solid.ShapeType() != TopAbs_SOLID ||
        !BRepCheck_Analyzer(solid).IsValid()) return 3;
    if (!(measure(solid, true) > 0)) return 4;
    TopoDS_Shape outer;
    std::vector<TopoDS_Shape> holes;
    for (TopExp_Explorer it(solid, TopAbs_SHELL); it.More(); it.Next()) {
        if (measure(it.Current(), false) < 0) holes.push_back(it.Current());
        else if (!outer.IsNull()) return 5;
        else outer = it.Current();
    }
    if (outer.IsNull() || holes.size() + 1 != std::stoul(argv[2])) return 6;
    return probe(solid, outer, holes);
}
