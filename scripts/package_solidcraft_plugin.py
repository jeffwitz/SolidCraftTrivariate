"""Build the installable ZIP from the same manifest and component checked by the host."""
from check_native_plugin_policy import check_manifest

import argparse
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


ENGLISH = {
    "Calculer · IGA THB": "Solve · fitted THB",
    "Esquisses sécantes · sans immersion. Départ encastré, traction sur la face de fin (défaut : −1 MPa en Z). Matériau de l’étude. Les pics ne sont pas certifiés.": "Crossing sketches · no immersion. Clamp start, traction on end (default: −1 MPa in Z). Study material. Stress peaks not verified.",
    "Niveau THB local (0 à 3)": "Local THB level (0 to 3)", "Gauss (4 ou 6)": "Gauss (4 or 6)",
    "Historique": "History", "Relire l’historique": "Reload history", "Modifier": "Edit",
    "Cotes (mm)": "Dimensions (mm)", "Opération": "Operation",
    "Hauteur (mm)": "Height (mm)", "Distance 1 (mm)": "Distance 1 (mm)", "Distance 2 (mm)": "Distance 2 (mm)",
    "Modifier le congé": "Edit fillet", "Modifier le chanfrein": "Edit chamfer",
    "Modifier l’extrusion": "Edit extrusion", "Modifier la coupe": "Edit cut",
    "Modifier la poche": "Edit pocket", "Modifier le perçage": "Edit bore",
    "Modifier une opération": "Edit operation",
    "Les opérations suivantes seront rejouées sur le volume natif.": "Later operations will replay on the native volume.",
    "Chaîne tangente": "Tangent chain",
    "Étendue": "Extent", "Sélection": "Selection",
    "Tout traverser (face d’extrémité)": "Through all (end face)",
    "Permuter les distances": "Flip distances",
    "Seconde distance (mm, 0 = identique)": "Second distance (mm, 0 = equal)",
    "Normale": "One side", "Inversée": "Reverse",
    "Symétrique (longueur totale)": "Symmetric (total length)",
    "Deux côtés": "Two sides",
    "Décalage du départ (mm)": "Start offset (mm)",
    "Côté opposé (mm, deux côtés)": "Second depth (mm, two sides)",
    "Aperçu indicatif SolidCraft. La validation recalcule la géométrie trivariée.": "SolidCraft preview. Apply rebuilds the native trivariate geometry.",
    "Aperçu indicatif SolidCraft. La validation recalcule la géométrie trivariée. Direction et décalage pour Nouveau corps.": "SolidCraft preview. Apply rebuilds native geometry. Direction and offset require a new body.",
    "Construction volumique native et simulation élastique des corps NURBS.": "Native solid modelling and elastic analysis of NURBS bodies.",
    "Esquisse (0 = dernière)": "Sketch (0 = latest)",
    "Corps cible": "Target body",
    "Profondeur (mm)": "Depth (mm)",
    "Opération sur la matière": "Operation",
    "Automatique": "Automatic",
    "Ajouter de la matière": "Add material",
    "Enlever de la matière": "Remove material",
    "Nouveau corps": "New body",
    "Extrusion": "Extrude",
    "Révolution": "Revolve",
    "Direction de l’axe": "Axis direction",
    "Décalage perpendiculaire (mm)": "Axis offset (mm)",
    "Congé": "Fillet",
    "Traiter le contour entier": "Treat the entire contour",
    "Sélectionner un segment pour traiter le contour complet. Obligatoire sur une ouverture latérale.": "Select one segment to treat the complete contour. Required for a lateral opening.",
    "Arêtes": "Edges",
    "Rayon (mm)": "Radius (mm)",
    "Chanfrein": "Chamfer",
    "Sélectionnez une arête de conception. Pour chanfreiner le fond d’une poche circulaire, cliquez sur un arc à la jonction de la paroi et du fond. Le chanfrein couvre le cercle entier.": "Select a design edge. To chamfer the floor of a circular pocket, select an arc where the wall meets the floor. The chamfer covers the whole circle.",
    "Publier les cotes": "Publish dimensions",
    "Créer des paramètres favoris dans SolidCraft pour ce corps natif.": "Create favorite parameters in SolidCraft for this native body.",
    "Actualiser": "Refresh",
    "Rejouer les cotes depuis les paramètres SolidCraft et leurs expressions.": "Replay the dimensions using SolidCraft parameters and expressions.",
    "Matériau": "Material",
    "Corps natif (facultatif si unique)": "Native body (optional for a single body)",
    "Module de Young E (MPa)": "Young’s modulus E (MPa)",
    "Coefficient de Poisson ν": "Poisson ratio ν",
    "Encastrement": "Clamp",
    "Sélectionnez les faces du corps à immobiliser.": "Select the faces to fix.",
    "Faces encastrées": "Clamped faces",
    "Appuis": "Supports",
    "Sélectionnez les faces recevant une traction uniforme.": "Select the faces for uniform traction.",
    "Faces chargées": "Loaded faces",
    "Calculer": "Solve",
    "Élasticité 3D · champ polynomial Q2, interfaces C⁰. Rust utilise Gauss ou Duffy selon la cellule certifiée.": "3D elasticity with polynomial Q2 fields and C⁰ interfaces. Rust uses Gauss or Duffy integration for each certified cell.",
    "Moteur": "Solver",
    "Rust — certifié": "Rust — certified",
    "G+Smo — cartes régulières": "G+Smo — regular maps",
    "MFEM — cartes régulières": "MFEM — regular maps",
    "Quadrature (points par direction)": "Quadrature (points per direction)",
    "C¹ automatique aux interfaces compatibles (Rust)": "Automatic C¹ at compatible interfaces (Rust)",
    "Raffinement h (Rust uniquement)": "h refinement (Rust only)",
    "État du calcul": "Solution status",
    "Consultez le calcul associé à la révision actuelle.": "Inspect the solution for the current revision.",
    "État": "Status",
    "Résultats": "Results",
    "Ouvrez les champs mécaniques du calcul courant.": "Open mechanical fields from the current solution.",
    "Post-traitement": "Post-processing",
    "Étude élastique": "Elastic study",
    "Volumes IGA": "IGA volumes",
    "Construction": "Construction",
    "Fichiers": "Files",
    "Borne profil": "Profile bound",
    "Paramétrage": "Parameterization",
    "Vérification": "Verification",
    "Reconstruire les volumes depuis l’historique actif sans modifier la pièce.": "Build volumes from the active history without changing the design.",
    "Énergie (N·mm)": "Energy (N·mm)",
    "Propriétés": "Properties",
    "Conditions aux limites": "Boundary conditions"
}


def english_labels(node):
    """Translate presentation strings only, preserving command identifiers."""
    if isinstance(node, list):
        for item in node:
            english_labels(item)
    elif isinstance(node, dict):
        for key, value in node.items():
            if key in ("label", "title", "name", "description", "x-solidcraft-section") and isinstance(value, str):
                node[key] = ENGLISH.get(value, value)
            else:
                english_labels(value)


def design_ribbon(manifest):
    labels = {"extrude": "Extrusion", "revolve": "Révolution", "fillet": "Congé", "chamfer": "Chanfrein", "publish-dimensions": "Publier les cotes", "refresh-dimensions": "Actualiser"}
    fields = {"source_feature_id": "Esquisse (0 = dernière)", "target_body": "Corps cible",
              "axis": "Direction de l’axe", "offset_mm": "Décalage perpendiculaire (mm)", "angle_deg": "Angle (°)",
              "height_mm": "Profondeur (mm)", "operation": "Opération sur la matière",
              "radius_mm": "Rayon (mm)", "distance_mm": "Distance (mm)", "selection": "Arêtes"}
    choices = {"auto": "Automatique", "add": "Ajouter de la matière",
               "cut": "Enlever de la matière", "new": "Nouveau corps"}
    by_name = {e["name"]: e for e in manifest["runtime"]["entries"]}
    entries = []
    for name, label in labels.items():
        entry = by_name[name]
        entry["slots"] = [{"kind": "ribbon", "name": "Sketch", "label": label}]
        schema = entry["input_schema"]
        schema["title"] = label
        for key, prop in schema["properties"].items():
            if prop.get("x-solidcraft-section") == "Extent":
                prop["x-solidcraft-section"] = "Étendue"
            if prop.get("x-solidcraft-section") == "Selection":
                prop["x-solidcraft-section"] = "Sélection"
            if key in fields:
                prop["title"] = fields[key]
            if key == "operation":
                prop.pop("enum", None)
                prop["oneOf"] = [{"const": v, "title": t} for v, t in choices.items()]
        entries.append(entry)
    companion = by_name["snapshot-timeline"]
    review = companion["input_schema"]["properties"].get("review_contacts")
    properties = {}
    if review and review.get("type") == "boolean":
        # The compact ribbon intentionally hides both strict build flags.
        # Keep the optional review visible only for guests which support it.
        properties["review_contacts"] = {
            **review, "default": False,
            "title": "Examiner les contacts et les changements de hauteur",
            "description": (
                "Exporter un candidat séparé avec les déplacements de points. "
                "Une transition expérimentale peut être proposée si le découpage "
                "ordinaire échoue. Vérifier la matière avant le calcul."
            ),
        }
    companion["slots"] = [{"kind": "ribbon", "name": "Model", "label": "Volumes IGA"}]
    companion["input_schema"] = {
        "type": "object", "title": "Volumes IGA", "properties": properties,
        "description": "Reconstruire les volumes depuis l’historique actif sans modifier la pièce.",
        "x-solidcraft-icon": "icons/compute.svg",
    }
    entries.append(companion)
    entries.extend(entry for entry in by_name.values()
                   if entry["name"] == "design-tree" or entry["name"].startswith(("simulation-", "tree-")))
    manifest["runtime"]["entries"] = entries


def fitted_form(manifest):
    """Keep the host's 32-entry ceiling and the embedded workspace declarations."""
    entry = next(e for e in manifest["runtime"]["entries"] if e["name"] == "simulation-solve")
    form = entry["input_schema"]
    form.update(
        title="Calculer · IGA THB",
        description="Esquisses sécantes · sans immersion. Départ encastré, traction sur la face de fin (défaut : −1 MPa en Z). Matériau de l’étude. Les pics ne sont pas certifiés.",
        properties=dict(
            target_body=form["properties"]["target_body"],
            fitted_level=dict(type="integer",title="Niveau THB local (0 à 3)",minimum=0,maximum=3,default=3),
            order=dict(type="integer",title="Gauss (4 ou 6)",minimum=4,maximum=6,default=6),
        ),
    )
    entry["slots"][0]["name"] = form["title"]


def fieldcraft_ribbon(manifest):
    """Use only the existing read-only timeline export in the standard design UI."""
    rt = manifest["runtime"]
    entry = next(item for item in rt["entries"] if item["name"] == "snapshot-timeline")
    entry["slots"] = [{"kind": "ribbon", "name": "Model", "label": "FieldCraft"}]
    entry["input_schema"] = {
        "type": "object", "title": "FieldCraft",
        "properties": {"new_study": {
            "type": "boolean", "title": "Ouvrir une nouvelle étude", "default": False,
        }},
        "description": "Mettre à jour la dernière étude liée en conservant les appuis et les charges.",
        "x-solidcraft-icon": "icons/simulation-open.svg",
    }
    manifest["name"] = "SolidCraft to FieldCraft"
    manifest["description"] = "Transfer the design history to the paired FieldCraft desktop."
    rt["entries"] = [entry]
    rt["commands"] = ["plugin.preview", "timeline.export_script"]
    rt.pop("listeners", None)
    rt.pop("ui", None)
    rt["module"] = "solidcraft-fieldcraft.wasm"
    manifest["capabilities"] = ["commands@0.2"]
    manifest["id"] = "solidcraft-fieldcraft"
    rt["permissions"]["files"][0]["read"] = False


def package(staged, destination, guest_ms=None, fuel=None, design=False, fitted=False, handoff=False):
    manifest_bytes = (staged / "plugin.json").read_bytes()
    manifest = json.loads(manifest_bytes)
    check_manifest(manifest)
    if guest_ms is not None:
        if guest_ms <= 0:
            raise ValueError("the guest time ceiling must be positive")
        manifest["runtime"]["limits"]["deadline_ms"] = guest_ms
    if fuel is not None:
        if fuel <= 0:
            raise ValueError("the fuel ceiling must be positive")
        manifest["runtime"]["limits"]["fuel"] = fuel
    if design:
        design_ribbon(manifest)
    if fitted:
        fitted_form(manifest)
    if handoff:
        if design or fitted:
            raise ValueError("Use the standalone FieldCraft profile with the standard SolidCraft ribbon")
        fieldcraft_ribbon(manifest)
    if guest_ms is not None or fuel is not None or design or fitted or handoff:
        manifest_bytes = (json.dumps(manifest, indent=2) + "\n").encode()
    module = manifest["runtime"]["module"]
    if Path(module).name != module:
        raise ValueError("the release component must be at the package root")
    destination.mkdir(parents=True, exist_ok=True)
    target = destination / f"{manifest['id']}-{manifest['version']}.zip"
    files = [staged / "plugin.json", staged / module, *sorted((staged / "icons").glob("*.svg"))]
    with ZipFile(target, "w") as archive:
        for file in files:
            entry = ZipInfo(file.relative_to(staged).as_posix(), (1980, 1, 1, 0, 0, 0))
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            contents = manifest_bytes if file.name == "plugin.json" else file.read_bytes()
            archive.writestr(entry, contents, compress_type=ZIP_DEFLATED, compresslevel=9)
        root = Path(__file__).resolve().parents[1]
        for notice in (
            root / "plugins/solidcraft-trivariate/wit/SOLIDCRAFT-NOTICE.txt",
            root / "LICENSE", root / "RUST-NOTICES.txt", root / "THIRD-PARTY-NOTICES.md",
        ):
            entry = ZipInfo(notice.name, (1980, 1, 1, 0, 0, 0))
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            archive.writestr(entry, notice.read_bytes(), compress_type=ZIP_DEFLATED)
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("staged", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--guest-ms", type=int, help="override this package's requested guest budget")
    parser.add_argument("--fuel", type=int, help="override this package’s requested instruction budget")
    parser.add_argument("--design-ribbon", action="store_true", help="French native design ribbon and Simulation workspace")
    parser.add_argument("--fitted-thb", action="store_true", help="Dedicated fitted-only simulation form")
    parser.add_argument("--fieldcraft-handoff", action="store_true", help="Single design-to-FieldCraft command on the Model ribbon")
    args = parser.parse_args()
    print(package(args.staged, args.destination, args.guest_ms, args.fuel, args.design_ribbon, args.fitted_thb, args.fieldcraft_handoff))
