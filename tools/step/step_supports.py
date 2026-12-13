"""Numerical support checks for analytic and NURBS-encoded STEP prisms."""

from step_inventory import Part


def plane(face, tol):
    surface = face.Surface
    if surface.TypeId == "Part::GeomPlane":
        return True
    if surface.TypeId != "Part::GeomBSplineSurface":
        return False
    candidate = face.findPlane()
    return candidate is not None and all(
        abs((p - candidate.Position).dot(candidate.Axis)) <= tol
        for row in surface.getPoles()
        for p in row
    )


def line(edge, tol):
    if edge.Curve.TypeId == "Part::GeomLine":
        return True
    if edge.Curve.TypeId != "Part::GeomBSplineCurve" or len(edge.Vertexes) != 2:
        return False
    a, b = [v.Point for v in edge.Vertexes]
    if (b - a).Length <= tol:
        return False
    axis = (b - a).normalize()
    poles = edge.Curve.getPoles()
    dots = [(p - a).dot(axis) for p in poles]
    return all((p - a).cross(axis).Length <= tol for p in poles) and (
        dots == sorted(dots) or dots == sorted(dots, reverse=True)
    )


def circular_section(curve, center, radius, axis, tol):
    # Bernstein coefficients of |w(P-C)|² - r²w² on each quadratic arc.
    # Divide the bound by min(w)² and by the lower bound r on |P-C| + r.
    if curve.Degree != 2 or radius <= tol:
        return False
    for arc in curve.toBezier():
        w = arc.getWeights()
        points = [p - center for p in arc.getPoles()]
        if min(w) <= 0 or any(abs(p.dot(axis)) > tol for p in points):
            return False
        coefficients = [0.0] * 5
        for i, p in enumerate(points):
            for j, q in enumerate(points):
                factor = (1, 2, 1)[i] * (1, 2, 1)[j] / (1, 4, 6, 4, 1)[i + j]
                coefficients[i + j] += factor * w[i] * w[j] * (p.dot(q) - radius**2)
        if max(map(abs, coefficients)) > radius * min(w) ** 2 * tol:
            return False
    return True


def circle(edge, axis, tol):
    curve = edge.Curve
    if edge.isClosed() and curve.TypeId == "Part::GeomCircle":
        return curve.Location, curve.Radius
    if (
        edge.isClosed()
        and curve.TypeId == "Part::GeomBSplineCurve"
        and curve.Degree == 2
    ):
        start, end = edge.ParameterRange
        fit = Part.Circle(
            *[edge.valueAt(start + i * (end - start) / 3) for i in range(3)]
        )
        if circular_section(curve, fit.Location, fit.Radius, axis, tol):
            return fit.Location, fit.Radius
    raise ValueError("need a complete circular edge")


def cylinder(face, center, radius, axis, tol):
    s = face.Surface
    if s.TypeId == "Part::GeomCylinder":
        return True
    if s.TypeId != "Part::GeomBSplineSurface":
        return False
    poles, weights = s.getPoles(), s.getWeights()
    u, v = s.UDegree, s.VDegree
    lo, hi, bot, top = s.bounds()
    if (u, v) == (2, 1) and s.NbVPoles == 2:
        section = s.vIso(bot)
    elif (u, v) == (1, 2) and s.NbUPoles == 2:
        section = s.uIso(lo)
        poles, weights = list(zip(*poles)), list(zip(*weights))
    else:
        return False
    shift = poles[0][1] - poles[0][0]
    origin = center + axis * ((poles[0][0] - center).dot(axis))
    return (
        shift.cross(axis).Length <= tol
        and all((q - p - shift).Length <= tol for p, q in poles)
        and all(a == b for a, b in weights)
        and circular_section(section, origin, radius, axis, tol)
    )
