"""
Minimal VTU (VTK XML UnstructuredGrid) writer, numpy only. Supports mixed triangles, quads and
general polygons. Binary (base64, uncompressed) or ASCII output.

export_results(...) writes two files for ParaView:
    <prefix>_fem.vtu      FE surface mesh  + nodal gradient dJ/dX (vector, normal / tangential parts)
    <prefix>_control.vtu  control polygon  + control point gradient dJ/dC = P^T dJ/dX (and Riesz gradient)
"""
import base64
import numpy as np

_VTK_TRI, _VTK_QUAD, _VTK_POLYGON, _VTK_VERTEX = 5, 9, 7, 1
_DTYPES = {"float64": "Float64", "float32": "Float32", "int32": "Int32",
           "int64": "Int64", "uint8": "UInt8"}
_LE = {"float64": "<f8", "float32": "<f4", "int32": "<i4", "int64": "<i8", "uint8": "u1"}


def _cell_type(n):
    return {3: _VTK_TRI, 4: _VTK_QUAD}.get(n, _VTK_POLYGON)


def _array_xml(name, arr, ascii_=False):
    arr = np.asarray(arr)
    if arr.dtype == bool:
        arr = arr.astype(np.uint8)
    if arr.dtype.name not in _DTYPES:
        arr = arr.astype(np.float64) if arr.dtype.kind == "f" else arr.astype(np.int64)
    ncomp = 1 if arr.ndim == 1 else arr.shape[1]
    vtk_t = _DTYPES[arr.dtype.name]
    head = f'<DataArray type="{vtk_t}" Name="{name}" NumberOfComponents="{ncomp}"'
    if ascii_:
        body = " ".join(map(repr, arr.ravel().tolist()))
        return f'{head} format="ascii">\n{body}\n</DataArray>\n'
    raw = np.ascontiguousarray(arr.astype(_LE[arr.dtype.name], copy=False)).tobytes()
    header = np.array([len(raw)], dtype="<u4").tobytes()
    enc = base64.b64encode(header).decode() + base64.b64encode(raw).decode()
    return f'{head} format="binary">\n{enc}\n</DataArray>\n'


def write_vtu(path, points, cells=None, point_data=None, cell_data=None, ascii_=False):
    """
    points     : (n,3) array
    cells      : list of vertex-index sequences (any length >= 3), or (m,k) int array.
                 None -> every point becomes a VTK_VERTEX cell (point cloud).
    point_data : dict name -> (n,) or (n,k) array
    cell_data  : dict name -> (m,) or (m,k) array
    """
    points = np.asarray(points, dtype=np.float64)
    if points.shape[1] == 2:
        points = np.hstack([points, np.zeros((len(points), 1))])
    n = len(points)
    if cells is None:
        cells = [[i] for i in range(n)]
        types = np.full(n, _VTK_VERTEX, dtype=np.uint8)
    else:
        cells = [np.asarray(c, dtype=np.int64) for c in cells]
        types = np.array([_cell_type(len(c)) for c in cells], dtype=np.uint8)
    conn = np.concatenate([np.asarray(c, dtype=np.int64) for c in cells])
    offsets = np.cumsum([len(c) for c in cells]).astype(np.int64)
    m = len(cells)
    if conn.size and (conn.min() < 0 or conn.max() >= n):
        raise ValueError("cell connectivity refers to non-existing points")

    out = ['<?xml version="1.0"?>\n',
           '<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt32">\n',
           '<UnstructuredGrid>\n',
           f'<Piece NumberOfPoints="{n}" NumberOfCells="{m}">\n']
    for tag, data, length in (("PointData", point_data, n), ("CellData", cell_data, m)):
        out.append(f"<{tag}>\n")
        for name, arr in (data or {}).items():
            arr = np.asarray(arr)
            if len(arr) != length:
                raise ValueError(f"{tag} '{name}' has length {len(arr)}, expected {length}")
            out.append(_array_xml(name, arr, ascii_))
        out.append(f"</{tag}>\n")
    out.append("<Points>\n" + _array_xml("Points", points, ascii_) + "</Points>\n")
    out.append("<Cells>\n" + _array_xml("connectivity", conn, ascii_)
               + _array_xml("offsets", offsets, ascii_)
               + _array_xml("types", types, ascii_) + "</Cells>\n")
    out.append("</Piece>\n</UnstructuredGrid>\n</VTKFile>\n")
    with open(path, "w") as fh:
        fh.write("".join(out))
    return path


def point_normals(X, cells):
    """Area-weighted vertex normals of a polygon mesh (fan triangulation of every cell)."""
    N = np.zeros_like(X)
    for c in cells:
        c = np.asarray(c)
        for k in range(1, len(c) - 1):
            a, b, d = c[0], c[k], c[k + 1]
            fn = np.cross(X[b] - X[a], X[d] - X[a])      # length = 2 * triangle area
            N[a] += fn; N[b] += fn; N[d] += fn
    nrm = np.linalg.norm(N, axis=1, keepdims=True)
    return N / np.where(nrm > 0, nrm, 1.0)


def _mag(G):
    return np.linalg.norm(G, axis=1)


def export_results(prefix, X_fe, fe_cells, C, ctrl_faces, Gx, Gc,
                   Gc_riesz=None, proj_dist=None, extra_fe=None, extra_ctrl=None, ascii_=False):
    """
    X_fe, fe_cells : FE surface nodes (n,3) and surface cells (tri / quad / polygon lists)
    C, ctrl_faces  : control points (m,3) and control polygon faces
    Gx             : nodal gradient dJ/dX (n,3)
    Gc             : control point gradient P^T Gx (m,3)
    Gc_riesz       : optional mesh-independent (Riesz) control gradient (m,3)
    proj_dist      : optional distance of FE nodes to the limit surface at the reference state
    extra_fe / extra_ctrl : optional dicts of additional point data
    Returns the two file paths.
    """
    X_fe = np.asarray(X_fe, float); C = np.asarray(C, float)
    Gx = np.asarray(Gx, float); Gc = np.asarray(Gc, float)

    n = point_normals(X_fe, fe_cells)
    gn = np.einsum("ij,ij->i", Gx, n)
    fe = {"gradient_fe": Gx,
          "gradient_fe_magnitude": _mag(Gx),
          "gradient_fe_normal": gn,
          "gradient_fe_normal_vec": gn[:, None] * n,
          "gradient_fe_tangential": Gx - gn[:, None] * n,
          "normal": n,
          "node_id": np.arange(len(X_fe), dtype=np.int64)}
    if proj_dist is not None:
        fe["distance_to_limit_surface"] = np.asarray(proj_dist, float)
    fe.update(extra_fe or {})

    ctrl = {"gradient_ctrl": Gc,
            "gradient_ctrl_magnitude": _mag(Gc),
            "control_point_id": np.arange(len(C), dtype=np.int64)}
    if Gc_riesz is not None:
        Gc_riesz = np.asarray(Gc_riesz, float)
        ctrl["gradient_ctrl_riesz"] = Gc_riesz
        ctrl["gradient_ctrl_riesz_magnitude"] = _mag(Gc_riesz)
        ctrl["descent_direction_riesz"] = -Gc_riesz
    ctrl.update(extra_ctrl or {})

    p1 = write_vtu(f"{prefix}_fem.vtu", X_fe, fe_cells, point_data=fe, ascii_=ascii_)
    p2 = write_vtu(f"{prefix}_control.vtu", C, ctrl_faces, point_data=ctrl, ascii_=ascii_)
    return p1, p2
