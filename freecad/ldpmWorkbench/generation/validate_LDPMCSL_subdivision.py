import numpy as np


_EDGE_PAIRS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
_FACE_NODES = ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2))


def _fail(mask, message):
    bad = np.flatnonzero(mask)
    if bad.size:
        raise ValueError("%s in tetrahedron %d" % (message, int(bad[0])))


def _cross_det(a, b, c):
    return np.sum(a * np.cross(b, c), axis=-1)


def _signed_volume(p, q, r, s):
    return _cross_det(q - p, r - p, s - p) / 6.0


def _edge_slice(edge_points, i, j):
    key = (i, j) if i < j else (j, i)
    index = _EDGE_PAIRS.index(key)
    return edge_points[:, 3 * index : 3 * index + 3]


def _triangle_barycentric(point, a, b, c):
    v0 = b - a
    v1 = c - a
    v2 = point - a
    d00 = np.sum(v0 * v0, axis=1)
    d01 = np.sum(v0 * v1, axis=1)
    d11 = np.sum(v1 * v1, axis=1)
    d20 = np.sum(v2 * v0, axis=1)
    d21 = np.sum(v2 * v1, axis=1)
    denom = d00 * d11 - d01 * d01
    v = (d11 * d20 - d01 * d21) / denom
    w = (d00 * d21 - d01 * d20) / denom
    u = 1.0 - v - w
    recon = u[:, None] * a + v[:, None] * b + w[:, None] * c
    return np.column_stack((u, v, w)), recon


def _tet_barycentric(point, verts):
    matrix = np.stack(
        (verts[:, 1] - verts[:, 0], verts[:, 2] - verts[:, 0], verts[:, 3] - verts[:, 0]),
        axis=-1,
    )
    weights = np.linalg.solve(matrix, (point - verts[:, 0])[..., None])[..., 0]
    bary = np.column_stack((1.0 - np.sum(weights, axis=1), weights))
    recon = np.sum(bary[:, :, None] * verts, axis=1)
    return bary, recon


def validate_LDPMCSL_subdivision(
    allNodes,
    allTets,
    allDiameters,
    edgePoints,
    face1Point,
    face2Point,
    face3Point,
    face4Point,
    tetPoints,
):
    nodes = np.asarray(allNodes, dtype=float)
    tets = np.asarray(allTets, dtype=int)
    diameters = np.asarray(allDiameters, dtype=float)
    n_nodes = nodes.shape[0]
    n_tets = tets.shape[0]

    if nodes.ndim != 2 or nodes.shape[1] != 3 or not np.isfinite(nodes).all():
        raise ValueError("Non-finite node coordinates")
    if diameters.shape[0] != n_nodes or not np.isfinite(diameters).all():
        raise ValueError("Invalid diameter assignments")
    if np.any(diameters < 0.0):
        raise ValueError("Negative particle diameter")
    if tets.ndim != 2 or tets.shape[1] != 4:
        raise ValueError("Invalid tetrahedron connectivity")
    if np.any(tets < 1) or np.any(tets > n_nodes):
        raise ValueError("Tetrahedron vertex ID out of range")

    verts = nodes[tets - 1]
    diam = diameters[tets - 1]
    faces = (face1Point, face2Point, face3Point, face4Point)
    edge_points = np.asarray(edgePoints, dtype=float)
    tet_points = np.asarray(tetPoints, dtype=float)

    if not np.isfinite(verts).all() or not np.isfinite(edge_points).all():
        raise ValueError("Non-finite subdivision coordinates")
    if not np.isfinite(tet_points).all() or not all(np.isfinite(face).all() for face in faces):
        raise ValueError("Non-finite subdivision coordinates")

    edge_lengths = []
    for i, j in _EDGE_PAIRS:
        edge_lengths.append(np.linalg.norm(verts[:, j] - verts[:, i], axis=1))
    edge_lengths = np.column_stack(edge_lengths)
    scale = np.maximum(np.max(edge_lengths, axis=1), 1.0e-15)
    length_tol = 1.0e-12 * scale
    bary_tol = 1.0e-10
    recon_tol = 1.0e-9 * scale
    vol_tol = np.maximum(1.0e-14, 1.0e-10 * scale ** 3)

    _fail(np.any(edge_lengths <= length_tol[:, None], axis=1), "Non-positive primal edge length")

    parent = _signed_volume(verts[:, 0], verts[:, 1], verts[:, 2], verts[:, 3])
    _fail(np.abs(parent) <= vol_tol, "Degenerate tetrahedron")

    for edge_id, (i, j) in enumerate(_EDGE_PAIRS):
        length = edge_lengths[:, edge_id]
        alpha = 0.5 + (diam[:, i] - diam[:, j]) / (4.0 * length)
        _fail((alpha <= bary_tol) | (alpha >= 1.0 - bary_tol), "Edge split is not strictly interior")
        expected = (1.0 - alpha)[:, None] * verts[:, i] + alpha[:, None] * verts[:, j]
        stored = _edge_slice(edge_points, i, j)
        residual = np.linalg.norm(stored - expected, axis=1)
        _fail(residual > recon_tol, "Edge point reconstruction failed")

    for face_id, local in enumerate(_FACE_NODES):
        bary, recon = _triangle_barycentric(
            faces[face_id], verts[:, local[0]], verts[:, local[1]], verts[:, local[2]]
        )
        _fail(np.any(bary < -bary_tol, axis=1), "Face point is outside its triangle")
        _fail(np.abs(np.sum(bary, axis=1) - 1.0) > bary_tol, "Face barycentric weights do not sum to 1")
        _fail(np.linalg.norm(recon - faces[face_id], axis=1) > recon_tol, "Face point reconstruction failed")

    bary, recon = _tet_barycentric(tet_points, verts)
    _fail(np.any(bary < -bary_tol, axis=1), "Tet point is outside its tetrahedron")
    _fail(np.abs(np.sum(bary, axis=1) - 1.0) > bary_tol, "Tet barycentric weights do not sum to 1")
    _fail(np.linalg.norm(recon - tet_points, axis=1) > recon_tol, "Tet point reconstruction failed")

    signed_sum = np.zeros(n_tets)
    for i in range(4):
        for j in range(4):
            if i == j:
                continue
            edge = _edge_slice(edge_points, i, j)
            for a in range(4):
                if a == i or a == j:
                    continue
                remaining = [v for v in range(4) if v not in (i, j, a)][0]
                ref = _signed_volume(verts[:, i], verts[:, j], verts[:, remaining], verts[:, a])
                det_sub = _cross_det(
                    edge - verts[:, i], faces[a] - verts[:, i], tet_points - verts[:, i]
                )
                oriented = np.sign(ref) * det_sub / 6.0
                _fail(oriented <= vol_tol, "Inverted or zero sub-tetrahedron")
                signed_sum += oriented

    _fail(np.abs(signed_sum - np.abs(parent)) > vol_tol, "Sub-volumes do not recover the parent volume")

    edge_map = {}
    face_map = {}
    for tet_id in range(n_tets):
        for i, j in _EDGE_PAIRS:
            key = tuple(sorted((int(tets[tet_id, i]), int(tets[tet_id, j]))))
            point = _edge_slice(edge_points, i, j)[tet_id]
            if key in edge_map:
                if np.linalg.norm(point - edge_map[key]) > recon_tol[tet_id]:
                    raise ValueError("Shared edge point mismatch in tetrahedron %d" % tet_id)
            else:
                edge_map[key] = point
        for face_id, local in enumerate(_FACE_NODES):
            key = tuple(sorted(int(tets[tet_id, v]) for v in local))
            point = faces[face_id][tet_id]
            if key in face_map:
                if np.linalg.norm(point - face_map[key]) > recon_tol[tet_id]:
                    raise ValueError("Shared face point mismatch in tetrahedron %d" % tet_id)
            else:
                face_map[key] = point


def validate_LDPMCSL_facets(facetAreas, facetNormals):
    areas = np.asarray(facetAreas, dtype=float)
    normals = np.asarray(facetNormals, dtype=float)
    if not np.isfinite(areas).all() or not np.isfinite(normals).all():
        raise ValueError("Non-finite facet area or normal")
    if np.any(areas <= 0.0):
        bad = int(np.flatnonzero(areas <= 0.0)[0])
        raise ValueError("Degenerate facet %d" % bad)
    normal_mag = np.linalg.norm(normals, axis=1)
    if np.any(normal_mag <= 0.0):
        bad = int(np.flatnonzero(normal_mag <= 0.0)[0])
        raise ValueError("Degenerate facet normal %d" % bad)
