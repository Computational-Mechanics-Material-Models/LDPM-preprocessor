## ===========================================================================
## LDPM WORKBENCH:github.com/Computational-Mechanics-Material-Models/LDPM-preprocessor
##
## Copyright (c) 2023 
## All rights reserved. 
##
## Use of this source code is governed by a BSD-style license that can be
## found in the LICENSE file at the top level of the distribution and at
## github.com/Computational-Mechanics-Material-Models/LDPM-preprocessor/blob/main/LICENSE
##
## ===========================================================================
## Developed by Northwestern University
## For U.S. Army ERDC Contract No. W9132T22C0015
## Primary Authors: Matthew Troemner
## ===========================================================================
##
## This file contains the function to check if a particle overlaps with 
## another particle or is too close to the surface
##
## ===========================================================================

import numpy as np

_TRIANGLE_CACHE = {}


def _surface_face_indices(surfaceFaces):
    faces = np.asarray(surfaceFaces, dtype=int)
    if faces.size == 0:
        return faces.reshape(0, 3)
    if faces.min() == 1:
        faces = faces - 1
    return faces


def _point_triangle_distances(point, triangles):
    point = np.asarray(point, dtype=float).reshape(3)
    a = triangles[:, 0, :]
    b = triangles[:, 1, :]
    c = triangles[:, 2, :]
    ab = b - a
    ac = c - a
    ap = point - a
    d1 = np.einsum("ij,ij->i", ab, ap)
    d2 = np.einsum("ij,ij->i", ac, ap)
    bp = point - b
    d3 = np.einsum("ij,ij->i", ab, bp)
    d4 = np.einsum("ij,ij->i", ac, bp)
    cp = point - c
    d5 = np.einsum("ij,ij->i", ab, cp)
    d6 = np.einsum("ij,ij->i", ac, cp)

    dist = np.empty(len(triangles), dtype=float)
    done = np.zeros(len(triangles), dtype=bool)

    mask = (d1 <= 0.0) & (d2 <= 0.0)
    dist[mask] = np.linalg.norm(point - a[mask], axis=1)
    done |= mask

    mask = (~done) & (d3 >= 0.0) & (d4 <= d3)
    dist[mask] = np.linalg.norm(point - b[mask], axis=1)
    done |= mask

    vc = d1 * d4 - d3 * d2
    mask = (~done) & (vc <= 0.0) & (d1 >= 0.0) & (d3 <= 0.0)
    denom = d1[mask] - d3[mask]
    v = np.divide(d1[mask], denom, out=np.zeros_like(denom), where=denom != 0.0)
    dist[mask] = np.linalg.norm(point - (a[mask] + v[:, None] * ab[mask]), axis=1)
    done |= mask

    mask = (~done) & (d6 >= 0.0) & (d5 <= d6)
    dist[mask] = np.linalg.norm(point - c[mask], axis=1)
    done |= mask

    vb = d5 * d2 - d1 * d6
    mask = (~done) & (vb <= 0.0) & (d2 >= 0.0) & (d6 <= 0.0)
    denom = d2[mask] - d6[mask]
    w = np.divide(d2[mask], denom, out=np.zeros_like(denom), where=denom != 0.0)
    dist[mask] = np.linalg.norm(point - (a[mask] + w[:, None] * ac[mask]), axis=1)
    done |= mask

    va = d3 * d6 - d5 * d4
    mask = (~done) & (va <= 0.0) & ((d4 - d3) >= 0.0) & ((d5 - d6) >= 0.0)
    denom = (d4[mask] - d3[mask]) + (d5[mask] - d6[mask])
    w = np.divide(d4[mask] - d3[mask], denom, out=np.zeros_like(denom), where=denom != 0.0)
    dist[mask] = np.linalg.norm(point - (b[mask] + w[:, None] * (c[mask] - b[mask])), axis=1)
    done |= mask

    mask = ~done
    denom = va[mask] + vb[mask] + vc[mask]
    inv = np.divide(1.0, denom, out=np.zeros_like(denom), where=denom != 0.0)
    v = vb[mask] * inv
    w = vc[mask] * inv
    dist[mask] = np.linalg.norm(point - (a[mask] + ab[mask] * v[:, None] + ac[mask] * w[:, None]), axis=1)
    return dist


def _cached_surface_triangles(surfaceNodes, surfaceFaces):
    key = (id(surfaceNodes), id(surfaceFaces))
    cached = _TRIANGLE_CACHE.get(key)
    if cached is not None:
        return cached
    faces = _surface_face_indices(surfaceFaces)
    if faces.shape[0] == 0:
        data = (np.zeros((0, 3, 3)), np.zeros((0, 3)), np.zeros((0, 3)))
    else:
        triangles = np.asarray(surfaceNodes, dtype=float)[faces]
        data = (triangles, triangles.min(axis=1), triangles.max(axis=1))
    if len(_TRIANGLE_CACHE) > 8:
        _TRIANGLE_CACHE.clear()
    _TRIANGLE_CACHE[key] = data
    return data


def _min_surface_triangle_distance(center, surfaceNodes, surfaceFaces, pad):
    triangles, triMin, triMax = _cached_surface_triangles(surfaceNodes, surfaceFaces)
    if triangles.shape[0] == 0:
        return np.inf
    center = np.asarray(center, dtype=float).reshape(3)
    near = np.all((triMax >= center - pad) & (triMin <= center + pad), axis=1)
    if not near.any():
        return np.inf
    return float(_point_triangle_distances(center, triangles[near]).min())


def check_LDPMCSL_particleOverlap(nodes, center, parDiameter, facePoints, binMin, binMax,
    minPar, maxEdgeLength, parOffset, parDiameterList, boundaryDiameter=None, boundaryReject=False,
    surfaceFaces=None):

    """
    Variables:
    --------------------------------------------------------------------------
    ### Inputs ###
    - nodes:           (x, y, z) coordinates of each node
    - center:          (x, y, z) position of the center of the new particle
    - parDiameter:     Diameter of the new particle
    - facePoints:      (x, y, z) coordinates of each surface point
    - binMin:          (x, y, z) minimum for the bin to be checked
    - binMax:          (x, y, z) maximum for the bin to be checked
    - minPar:          Minimum diameter of a particle
    - maxEdgeLength:   Maximum length of an edge in the mesh
    - parOffset:       Minimum offset coefficient between particles
    - parDiameterList: List of diameters of each particle
    --------------------------------------------------------------------------
    ### Outputs ###
    - A boolean value that is True if the new particle overlaps
    - A boolean value that is True if the new particle is close to the surface
    --------------------------------------------------------------------------
    """

    # Combine the conditions for all particles and store the result in an array
    binTestParticles = np.logical_and.reduce([(nodes[:,0] > binMin[0]),
        (nodes[:,0] < binMax[0]), (nodes[:,1] > binMin[1]),
        (nodes[:,1] < binMax[1]), (nodes[:,2] > binMin[2]),
        (nodes[:,2] < binMax[2])])

    # Store particle nodes that fall inside the bin
    existingNodes = nodes[binTestParticles, :]
    existingParD = parDiameterList[binTestParticles]

    # Combine the conditions for all surface points and store the result in an array
    binTestSurf = np.all([(facePoints[:,0] > binMin[0]),
        (facePoints[:,0] < binMax[0]), (facePoints[:,1] > binMin[1]),
        (facePoints[:,1] < binMax[1]), (facePoints[:,2] > binMin[2]),
        (facePoints[:,2] < binMax[2])], axis=0)

    # Store edge nodes that fall inside the bin
    existingSurf = facePoints[binTestSurf, :]
 
    # Check if the new particle overlaps with any existing particles
    if existingNodes.shape[0] > 0:
        nodalDistance = np.linalg.norm(center - existingNodes, axis=1)
        parOffsetDist = nodalDistance - parDiameter/2 - existingParD/2 - parOffset
        if (parOffsetDist < 0).any():
            return True, "NA"
    else:
        parOffsetDist = np.array([1])

    if boundaryDiameter is None:
        boundaryDiameter = 1.1 * minPar
    if not isinstance(boundaryReject, bool):
        boundaryReject = str(boundaryReject).strip().lower() in ("on", "y", "yes", "true", "1")

    criticalDistance = parDiameter/2 + 1.5 * minPar / 2
    if surfaceFaces is not None and np.asarray(surfaceFaces).size > 0:
        if boundaryReject and facePoints is not None and len(facePoints) > 0:
            nodeDist = np.linalg.norm(np.asarray(center, dtype=float).reshape(1, 3) - facePoints, axis=1)
            if (nodeDist - parDiameter/2 - float(boundaryDiameter)/2 < 0).any():
                return True, "NA"
        minSurfDist = _min_surface_triangle_distance(center, facePoints, surfaceFaces, criticalDistance)
        if minSurfDist < parDiameter/2:
            return True, "NA"
        if minSurfDist < criticalDistance:
            return False, True
    elif existingSurf.shape[0] > 0:
        surfNodalDistance = np.linalg.norm(center - existingSurf, axis=1)
        if boundaryReject:
            if (surfNodalDistance - parDiameter/2 - boundaryDiameter/2 < 0).any():
                return True, "NA"
        if (surfNodalDistance < criticalDistance).any():
            return False, True
        if (surfNodalDistance - parDiameter/2 - 1.1 * minPar / 2 < 0).any():
            return True, "NA"
    else:
        parSurfaceDist = np.array([1])

    # Particle is not overlapping and not critically close to surface
    return False, False
