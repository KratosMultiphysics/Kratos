"""Catmull-Clark control polygon -> FE surface sensitivity mapping (numpy/scipy only, no Kratos dependency)."""
from .cc_limit import CatmullClarkLimit, build_mapping, map_gradient, RieszMap
from .sensitivity_workflow import SensitivityMapper, WeightingConfig, SensitivityResult, nodal_areas
from .fixed_nodes import FixedNodeConstraint
from .shape_mapper import SubdivisionShapeMapper
from .inspector import write_inspector_html, build_inspector_data
