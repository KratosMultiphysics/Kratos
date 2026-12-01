"""Fixed reference degree p-1 non-rational B-spline projection regions.

Group uninitialized pointwise elements using their existing quadrature samples,
NURBS basis values and derivatives.
"""
import bisect
import math
from collections import Counter


def validate_knots(degree, knots):
    if not isinstance(degree, int) or degree < 2:
        raise ValueError("Initial projection implementation requires degree p >= 2")
    knots = tuple(float(k) for k in knots)
    if len(knots) < 2*(degree+1) or any(not math.isfinite(k) for k in knots):
        raise ValueError("Invalid full open knot vector")
    if any(a > b for a, b in zip(knots, knots[1:])) or knots[0] == knots[-1]:
        raise ValueError("Knot vector must be nondecreasing over a positive domain")
    multiplicity = Counter(knots)
    if multiplicity[knots[0]] != degree+1 or multiplicity[knots[-1]] != degree+1:
        raise ValueError("Only open clamped NURBS patches are supported")
    if any(m > degree+1 for m in multiplicity.values()):
        raise ValueError("Invalid knot multiplicity")
    return knots, multiplicity


def bspline_values(degree, knots, xi):
    """Cox-de Boor values in a full standard knot vector, without NURBS weights."""
    xi = float(xi)
    if not math.isfinite(xi) or xi < knots[0] or xi > knots[-1]:
        raise ValueError("Projection sample lies outside its reference region")
    n = len(knots)-degree-1
    if xi == knots[-1]:
        return [0.]*(n-1)+[1.]
    row = [float(a <= xi < b) for a, b in zip(knots, knots[1:])]
    for order in range(1, degree+1):
        next_row = []
        for i in range(len(row)-1):
            value = 0.
            left = knots[i+order]-knots[i]
            right = knots[i+order+1]-knots[i+1]
            if left:
                value += (xi-knots[i])/left*row[i]
            if right:
                value += (knots[i+order+1]-xi)/right*row[i+1]
            next_row.append(value)
        row = next_row
    return row


def plan_regions(degree, full_knots, parameters, property_keys, cuts=()):
    """Keep interior multiplicities; split at C0/C-1 knots and property changes.

    Property changes and explicit cuts must coincide with existing knot values.
    Each original knot span must be sampled and have one uniform property key.
    This prevents silently reassigning quadrature weights at an unsampled jump.
    """
    knots, multiplicity = validate_knots(degree, full_knots)
    parameters = tuple(float(x) for x in parameters)
    if not parameters or len(parameters) != len(property_keys):
        raise ValueError("Expected one property key per original quadrature sample")
    if any(not math.isfinite(x) for x in parameters) or any(a >= b for a,b in zip(parameters,parameters[1:])):
        raise ValueError("Original samples must have distinct increasing parameters")
    breaks = sorted(multiplicity)
    if any(x <= breaks[0] or x >= breaks[-1] or x in multiplicity for x in parameters):
        raise ValueError("Original samples must be inside nonzero knot spans")
    cuts = set(float(x) for x in cuts)
    if any(x not in breaks[1:-1] for x in cuts):
        raise ValueError("Region cuts must be existing interior knots")
    bins = [[] for _ in range(len(breaks)-1)]
    for q,x in enumerate(parameters):
        bins[bisect.bisect_right(breaks,x)-1].append(q)
    for samples in bins:
        if not samples:
            raise ValueError("Every original nonzero knot span must retain its samples")
        if any(property_keys[q] != property_keys[samples[0]] for q in samples):
            raise ValueError("Property jump inside a knot span: supply a knot-aligned region and integration rule")
    boundaries = [0]
    for i in range(1,len(breaks)-1):
        if (multiplicity[breaks[i]] >= degree or breaks[i] in cuts or
                property_keys[bins[i-1][0]] != property_keys[bins[i][0]]):
            boundaries.append(i)
    boundaries.append(len(breaks)-1)
    plans = []
    for first,last in zip(boundaries,boundaries[1:]):
        left,right = breaks[first],breaks[last]
        lower_knots = [left]*degree + [k for k in knots if left < k < right] + [right]*degree
        indices = [q for span in bins[first:last] for q in span]
        basis = [bspline_values(degree-1,lower_knots,parameters[q]) for q in indices]
        if len(basis[0]) > len(indices):
            raise ValueError("Insufficient original quadrature for full-column-rank lower space")
        plans.append({"left":left,"right":right,"degree":degree-1,"knots":lower_knots,
                      "indices":indices,"property_key":property_keys[indices[0]],"basis":basis})
    if [q for plan in plans for q in plan['indices']] != list(range(len(parameters))):
        raise AssertionError("Region partition duplicated or omitted an original sample")
    return plans


def create_regions(model_part, curve, element_ids, first_id, mode="projected", cuts=()):
    """Replace the explicitly selected fresh point elements; preserve conditions.

    mode='identity' creates the same groups without projection data (P=I).
    Call once per complete smooth/material NURBS patch, before any Initialize.
    New element IDs must not collide with existing entities. All planning and
    validation finishes before original elements are removed.
    """
    import KratosMultiphysics as KM
    import KratosMultiphysics.IgaApplication as IGA
    utility = IGA.TimoshenkoBeamGroupedGeometryUtility
    # Avoid leaving the replaced point elements alive in another assembly view.
    utility.CheckProjectionModelPart(model_part)
    if mode not in ("identity","projected"):
        raise ValueError("Choose identity or projected mode")
    ids = list(element_ids)
    if not ids or len(set(ids)) != len(ids):
        raise ValueError("Select each original point element exactly once")
    sources = [model_part.GetElement(i) for i in ids]
    for source in sources:
        utility.CheckProjectionSource(source,curve)
    sources.sort(key=lambda e: utility.Inspect(e.GetGeometry())["integration_points"][0,0])
    originals = [utility.Inspect(e.GetGeometry()) for e in sources]
    parameters = [float(d["integration_points"][0,0]) for d in originals]
    degree = int(curve.PolynomialDegree(0))
    compact_knots = list(curve.Knots())  # Kratos omits one repeated end knot at each end.
    full_knots = [compact_knots[0]]+compact_knots+[compact_knots[-1]]
    # Recompute the support, basis values and derivatives on the supplied patch.
    regenerated = KM.GeometriesVector()
    quadrature = [[float(d["integration_points"][0,a]) for a in range(4)] for d in originals]
    curve.CreateQuadraturePointGeometries(regenerated,2,quadrature)
    for source,regenerated_geometry in zip(originals,regenerated):
        expected=utility.Inspect(regenerated_geometry)
        if list(source['node_ids']) != list(expected['node_ids']):
            raise ValueError("Original sample has a different NURBS support")
        for i in range(len(source['node_ids'])):
            if (source['values'][0,i] != expected['values'][0,i] or
                    source['derivatives'][0][i,0] != expected['derivatives'][0][i,0]):
                raise ValueError("Original sample is not from the supplied NURBS patch")
    representatives=[]
    keys=[]
    for source in sources:
        index=next((i for i,e in enumerate(representatives) if utility.SameProperties(source,e)),None)
        if index is None:
            index=len(representatives)
            representatives.append(source)
        keys.append(index)
    plans=plan_regions(degree,full_knots,parameters,keys,cuts)
    new_ids=list(range(first_id,first_id+len(plans)))
    if first_id <= 0 or any(model_part.HasElement(i) for i in new_ids):
        raise ValueError("New region IDs must be positive and unused")
    created=[]
    try:
        for element_id,plan in zip(new_ids,plans):
            source_ids_for_region=[sources[q].Id for q in plan['indices']]
            geometry=utility.CreateFromElementIds(model_part,source_ids_for_region)
            element=model_part.CreateNewElement("IsogeometricTimoshenkoBeamElement",element_id,geometry,
                utility.SourceProperties(sources[plan['indices'][0]]))
            created.append(element)
            if mode == "projected":
                rows,cols=len(plan['basis']),len(plan['basis'][0])
                basis=KM.Matrix(rows,cols)
                for q in range(rows):
                    for i in range(cols): basis[q,i]=plan['basis'][q][i]
                utility.ConfigureProjection(element,basis)
            model_part.Check()
    except BaseException:
        for element in created: model_part.RemoveElement(element.Id)
        raise
    for source in sources: model_part.RemoveElement(source.Id)
    return created,plans
