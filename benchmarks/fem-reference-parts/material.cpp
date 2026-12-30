// Independent material replay of two STEP files, in mm. Both cuts must
// finish and return valid shapes. A failure is an indeterminate result.
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <STEPControl_Reader.hxx>
#include <Standard_Failure.hxx>
#include <StepShape_AdvancedFace.hxx>
#include <StepData_StepModel.hxx>
#include <TransferBRep.hxx>
#include <Transfer_TransientProcess.hxx>
#include <XSControl_WorkSession.hxx>
#include <XSControl_TransferReader.hxx>
#include <string>
#include <TopExp_Explorer.hxx>
#include <TopTools_ListOfShape.hxx>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

static TopoDS_Shape read_one(const char* path) {
    STEPControl_Reader reader;
    if (reader.ReadFile(path) != IFSelect_RetDone || reader.TransferRoots() != 1)
        throw std::runtime_error("expected one STEP root");
    auto shape = reader.OneShape();
    if (shape.IsNull() || !BRepCheck_Analyzer(shape).IsValid())
        throw std::runtime_error("invalid input");
    TopExp_Explorer solids(shape, TopAbs_SOLID);
    if (!solids.More()) throw std::runtime_error("missing solid");
    solids.Next();
    if (solids.More()) throw std::runtime_error("multiple solids");
    return shape;
}

static double volume(const TopoDS_Shape& shape) {
    GProp_GProps p;
    BRepGProp::VolumeProperties(shape, p, 1.e-11, true);
    if (!std::isfinite(p.Mass())) throw std::runtime_error("nonfinite mass");
    return p.Mass();
}

static double residual(const TopoDS_Shape& a, const TopoDS_Shape& b) {
    BRepAlgoAPI_Cut cut;
    TopTools_ListOfShape stock, tool;
    stock.Append(a);
    tool.Append(b);
    cut.SetArguments(stock);
    cut.SetTools(tool);
    cut.SetNonDestructive(true);
    cut.Build();
    if (!cut.IsDone() || cut.HasErrors() || cut.Shape().IsNull() ||
        !BRepCheck_Analyzer(cut.Shape()).IsValid())
        throw std::runtime_error("Boolean inconclusive");
    double total = 0;
    for (TopExp_Explorer pieces(cut.Shape(), TopAbs_SOLID); pieces.More(); pieces.Next())
        total += std::abs(volume(pieces.Current()));
    return total;
}

// Obtain identity from the entity that OCCT actually transferred, independently
// of shell enumeration and of the other STEP reader used for meshing.
static void export_faces(const char* path) {
    STEPControl_Reader reader;
    if (reader.ReadFile(path) != IFSelect_RetDone || reader.TransferRoots() != 1)
        throw std::runtime_error("expected one STEP root");
    auto model = reader.StepModel();
    auto transfer = reader.WS()->TransferReader();
    std::cout << std::setprecision(17);
    for (int i = 1; i <= model->NbEntities(); ++i) {
        auto entity = Handle(StepShape_AdvancedFace)::DownCast(model->Value(i));
        if (entity.IsNull()) continue;
        const auto shape = TransferBRep::ShapeResult(transfer->TransientProcess(), entity);
        if (shape.IsNull() || shape.ShapeType() != TopAbs_FACE || entity->Name().IsNull())
            throw std::runtime_error("could not transfer a STEP face");
        GProp_GProps props;
        BRepGProp::SurfaceProperties(shape, props, 1.e-11);
        const auto x = props.CentreOfMass();
        std::cout << props.Mass() << "\t" << x.X() << "\t" << x.Y() << "\t" << x.Z()
                  << "\t" << entity->Name()->ToCString() << "\n";
    }
}

int main(int argc, char **argv) {
    if (argc != 3) return 2;
    try {
        if (std::string(argv[1]) == "--faces") {
            export_faces(argv[2]);
            return 0;
        }
        const auto host = read_one(argv[1]), placed = read_one(argv[2]);
        const double a = volume(host), b = volume(placed);
        if (!(a>0 && b>0)) throw std::runtime_error("invalid orientation");
        const double u = residual(host, placed);
        const double v = residual(placed, host);
        std::cout << std::setprecision(17) << "{\"host\":" << a << ",\"native\":" << b
                  << ",\"missing\":" << u << ",\"extra\":" << v << "}\n";
        return 0;
    } catch (const Standard_Failure& e) {
        std::cerr << e.GetMessageString() << std::endl;
    } catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
    }
    return 1;
}
