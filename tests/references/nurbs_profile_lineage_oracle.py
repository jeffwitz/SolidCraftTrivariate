#!/usr/bin/env python3
"""Independent exact lineage oracle for a NURBS profile extrusion.

The source profile is evaluated by exact Fraction Cox-de Boor recursion. For
each reported lateral design-face boundary, the checker compares the block's
tensor-Bezier trace directly with the original source NURBS on the recorded
oriented parameter interval. No construction code or tessellation is used.
"""
from __future__ import annotations

import argparse
import json
from fractions import Fraction as F
from pathlib import Path

import nurbs_offset_oracle as cox


RECIPE = Path(__file__).with_name("nurbs_profile_lineage_v2.recipe.json")


def _source_curve(recipe):
    if recipe.get("family") != "sketch_layers_v2":
        raise ValueError("expected sketch_layers_v2 source recipe")
    entities = recipe.get("outer", {}).get("nurbs_entities", [])
    if len(entities) != 1:
        raise ValueError("expected exactly one source NURBS entity")
    entity = entities[0]
    p = entity["degree"]
    knots = entity["knots"]
    controls = entity["controls"]
    domain = [knots[p], knots[len(controls)]]
    source_case = {
        "source_id": entity["id"], "degree": p, "knots": knots,
        "controls": controls, "domain": domain,
        "curve_class": "closed-rational-circle", "center": ["0", "0"],
        "radius": "1", "offset_mm": "1/5", "side": "left",
        "max_deviation_mm": "1/1000", "max_depth": 12,
        "closed_source": True,
    }
    if p != 2 or len(entity["knots"]) != len(entity["controls"])+p+1:
        raise ValueError("inherited profile fixture has an invalid degree or knot/control count")
    if any(int(row[2]) <= 0 for row in controls):
        raise ValueError("source profile has a nonpositive weight")
    spans = cox.extract_bezier_spans(source_case)
    if not all(cox.prove_circle_span(span["controls"], (F(0),F(0)), F(1)) for span in spans):
        raise AssertionError("source profile fails the exact unit-circle identity")
    if cox.evaluate_nurbs(source_case, domain[0])[0] != cox.evaluate_nurbs(source_case, domain[1])[0]:
        raise AssertionError("source profile is not geometrically closed")
    return source_case, spans


def validate_source(recipe):
    source, spans = _source_curve(recipe)
    p = source["degree"]
    stations = []
    for span in spans:
        lo, hi = span["interval"]
        # Projective cross-products have degree at most 2p. The inherited
        # boundary check uses 2p+2 rational stations, all strictly interior.
        for j in range(1, 2*p+3):
            local = F(j, 2*p+3)
            t = lo+(hi-lo)*local
            source_point, _ = cox.evaluate_nurbs(source, t)
            bezier_point = cox.evaluate_bezier(span["controls"], local)
            if source_point != bezier_point:
                raise AssertionError(f"source Cox-de Boor/extracted-span mismatch at {t}")
            stations.append(t)
    return {"source_id": source["source_id"], "degree": p,
            "domain": [str(F(v)) for v in source["domain"]],
            "source_spans": [{"index": s["source_span_index"],
                              "interval": [str(x) for x in s["interval"]]} for s in spans],
            "cox_de_boor_source_checks": len(stations),
            "circle_identity": "exact homogeneous Bernstein coefficient identity",
            "closed_source": True}


def exact_fraction(value):
    if isinstance(value, int):
        return F(value)
    if isinstance(value, str):
        return F(value)
    if isinstance(value, list) and len(value) == 2:
        return F(int(value[0]), int(value[1]))
    if isinstance(value, dict) and set(value) == {"numerator", "denominator"}:
        return F(int(value["numerator"]), int(value["denominator"]))
    raise ValueError(f"not an exact rational encoding: {value!r}")


def bernstein(degree, parameter):
    return [F(__import__("math").comb(degree, i)) * parameter**i * (1-parameter)**(degree-i)
            for i in range(degree+1)]


def evaluate_tensor_face_boundary(block, side, u, w):
    """Evaluate exact tensor Bernstein block controls on boundary side v0."""
    if side != "v0":
        raise ValueError(f"unsupported source boundary side {side!r}")
    pu,pv,pw = map(int, block["degrees"])
    controls = block["controls"]
    if len(controls) != (pu+1)*(pv+1)*(pw+1):
        raise ValueError(f"block {block['id']}: control count disagrees with degrees")
    if any(len(point) != 4 or int(point[3]) <= 0 for point in controls):
        raise ValueError(f"block {block['id']}: invalid/nonpositive homogeneous control")
    bu,bw = bernstein(pu,u),bernstein(pw,w)
    value = [F(0) for _ in range(4)]
    for i in range(pu+1):
        for k in range(pw+1):
            index = (i*(pv+1)+0)*(pw+1)+k
            weight = bu[i]*bw[k]
            for axis in range(4):
                value[axis] += weight*int(controls[index][axis])
    return value


def _point_ratio(h):
    if h[3] <= 0:
        raise ValueError("evaluated tensor denominator is nonpositive")
    return tuple(h[i]/h[3] for i in range(3))


def check_model(recipe, model):
    """Validate source-domain coverage and exact lateral face traces."""
    source, source_spans = _source_curve(recipe)
    if model.get("schema") != recipe.get("family"):
        raise AssertionError("model schema differs from source recipe family")
    if model.get("base_operation_id") != recipe.get("base_operation_id"):
        raise AssertionError("model base operation identity differs from source recipe")
    embedded = model.get("source_recipe_v2")
    if embedded is not None and embedded != recipe:
        raise AssertionError("model's embedded source recipe differs from independent input recipe")
    if not isinstance(model.get("blocks"), list) or not isinstance(model.get("design_faces"), list):
        raise ValueError("model must expose blocks and design_faces arrays")
    blocks = {block["id"]: block for block in model["blocks"]}
    if len(blocks) != len(model["blocks"]):
        raise AssertionError("model has duplicate block IDs")
    entity_id = source["source_id"]
    source_by_index = {span["source_span_index"]: span for span in source_spans}
    records = []
    face_ids = set()
    for face_number, face in enumerate(model["design_faces"]):
        lineage = face.get("lineage", {})
        domain = face.get("source_domain")
        if not domain or lineage.get("role") != "lateral":
            continue
        if face.get("side") != "v0":
            continue
        if lineage.get("sketch_entity_id") != entity_id or domain.get("entity_id") != entity_id:
            raise AssertionError("lateral source face lost the source sketch entity identity")
        if lineage.get("operation_id") != recipe["base_operation_id"]:
            raise AssertionError("lateral source face has the wrong source operation identity")
        face_id = face.get("id", face.get("design_face_id", f"design_faces[{face_number}]"))
        if not isinstance(face_id, str) or not face_id or face_id in face_ids:
            raise AssertionError("lateral design face identifiers must be unique strings")
        face_ids.add(face_id)
        block_id = face.get("block")
        if block_id not in blocks:
            raise AssertionError(f"face {face_id}: referenced block is absent")
        index = int(domain["source_span_index"])
        if index not in source_by_index:
            raise AssertionError(f"face {face_id}: source span index outside source curve")
        full_interval = list(map(exact_fraction, domain["source_interval"]))
        expected_interval = source_by_index[index]["interval"]
        if full_interval != expected_interval:
            raise AssertionError(f"face {face_id}: source knot interval does not match extracted source span")
        oriented = list(map(exact_fraction, domain["oriented_subinterval"]))
        if len(oriented) != 2 or oriented[0] == oriented[1]:
            raise AssertionError(f"face {face_id}: invalid oriented source subinterval")
        if not (min(full_interval) <= min(oriented) < max(oriented) <= max(full_interval)):
            raise AssertionError(f"face {face_id}: oriented subinterval escapes its source knot span")
        reversed_flag = bool(domain.get("orientation_reversed"))
        if reversed_flag != (oriented[1] < oriented[0]):
            raise AssertionError(f"face {face_id}: orientation flag disagrees with oriented interval")
        records.append((face, blocks[block_id], index, full_interval, oriented))
    if not records:
        raise AssertionError("no lateral design faces reference the source NURBS entity")

    # The oriented subintervals must cover every nonzero source knot span once,
    # independent of the face orientation or any local partition into halves.
    coverage = {}
    for face, block, index, full, oriented in records:
        face_label = face.get("id", face.get("design_face_id", ""))
        coverage.setdefault(index, []).append((min(oriented), max(oriented), face_label))
    if set(coverage) != set(source_by_index):
        raise AssertionError("lateral face lineage omits one or more source spans")
    for index, source_span in source_by_index.items():
        intervals = sorted(coverage[index])
        lo,hi = source_span["interval"]
        if intervals[0][0] != lo or intervals[-1][1] != hi:
            raise AssertionError(f"source span {index}: domain endpoints are not fully covered")
        for left,right in zip(intervals,intervals[1:]):
            if left[1] != right[0]:
                relation = "overlap" if left[1] > right[0] else "gap"
                raise AssertionError(f"source span {index}: lineage coverage has a {relation}")

    station_checks = 0
    reversed_faces = 0
    for face, block, index, full_interval, oriented in records:
        reversed_faces += int(bool(face["source_domain"].get("orientation_reversed")))
        pu,pv,pw = map(int, block["degrees"])
        if pv < 0 or pu not in (source["degree"], source["degree"]+1):
            raise AssertionError(f"block {block['id']}: unsupported profile degree elevation")
        a,b = oriented
        # For source degree p and tensor boundary degree pu, cross-products
        # have degree <= p+pu. Use (p+pu)+1 interior stations; the additional
        # axial grid exceeds the cross-product degree 2pw in the w direction.
        u_count = source["degree"] + pu + 1
        w_count = 2*pw + 2
        u_stations = [F(j,u_count+1) for j in range(1,u_count+1)]
        w_stations = [F(j,w_count+1) for j in range(1,w_count+1)]
        for u in u_stations:
            source_parameter = a+(b-a)*u
            source_h = cox.cox_homogeneous(source["degree"], source["knots"], source["controls"], source_parameter)
            for w in w_stations:
                tensor_h = evaluate_tensor_face_boundary(block, face["side"], u, w)
                tx,ty,tz = _point_ratio(tensor_h)
                if tensor_h[0]*source_h[2] != source_h[0]*tensor_h[3] or tensor_h[1]*source_h[2] != source_h[1]*tensor_h[3]:
                    raise AssertionError(f"face {face['id']}: tensor boundary differs from source NURBS at u={u}, w={w}")
                if tz != F(recipe["height_mm"])*w:
                    raise AssertionError(f"face {face['id']}: extrusion height/axial trace mismatch at w={w}")
                station_checks += 1
    return {"lateral_source_face_count": len(records),
            "source_entity_id": entity_id,
            "source_span_coverage": {str(index): [[str(a),str(b)] for a,b,_ in sorted(parts)]
                                     for index,parts in sorted(coverage.items())},
            "reversed_face_count": reversed_faces,
            "exact_fraction_tensor_vs_cox_checks": station_checks,
            "stations_per_face": "(source degree + tensor degree + 1) profile by (2*axial degree + 2) axial",
            "identity_basis": "exact rational Cox-de Boor values and tensor Bernstein evaluation"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--recipe", default=str(RECIPE))
    parser.add_argument("--model", required=True)
    parser.add_argument("--output")
    args = parser.parse_args()
    recipe = json.loads(Path(args.recipe).read_text())
    model = json.loads(Path(args.model).read_text())
    report = {"schema": "nurbs-profile-lineage-oracle-v1",
              "source": validate_source(recipe),
              "model": check_model(recipe, model)}
    rendered = json.dumps(report, indent=2) + "\n"
    if args.output:
        Path(args.output).write_text(rendered)
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
