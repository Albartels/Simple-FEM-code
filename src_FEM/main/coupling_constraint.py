#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Coupling constraints between a reference node (RP) and a group of coupling
# nodes, comparable to *COUPLING in Abaqus (RBE2 / RBE3 in Nastran).
#
# The reference node gets additional rotational dofs (2d: dof 6 = rotation
# about z, 3d: dofs 4,5,6 = rotations about x,y,z), which are appended to the
# global dof vector (the solid elements have no rotational dofs). Only the
# rotational dofs selected in a coupling are created.
#
# Both couplings are written as linear constraints u_s = C u_m and are
# eliminated together with the tie constraints (see tie_constraint.py):
#
#  - kinematic (RBE2): the coupling nodes follow the rigid body motion of
#    the reference node (linearized, small rotations)
#        u_i = u_R + theta_R x r_i,        r_i = X_i - X_R
#    dependent: coupling nodes, independent: reference node
#    -> the coupled surface becomes rigid
#
#  - distributing (RBE3): the motion of the reference node is the weighted
#    average of the motion of the coupling nodes
#        u_R     = sum_i w_i u_i + theta_R x (X_R - X_c)
#        theta_R = J^{-1} sum_i w_i r_i x u_i,   r_i = X_i - X_c
#        J       = sum_i w_i (|r_i|^2 I - r_i (x) r_i)
#    X_c: weighted center of the coupling nodes, w_i: normalized weights
#    dependent: reference node, independent: coupling nodes
#    -> forces and moments at the RP are distributed statically equivalent
#       onto the coupling nodes (C^T), no additional stiffness
#
# Weights (distributing): w_i = A_i * f(r_i/r0), A_i: tributary area of the
# node on an element surface (1 for node surfaces), r0: influence radius or
# distance of the farthest coupling node, f: uniform 1, linear 1-x,
# quadratic 1-x^2, cubic 1-3x^2+2x^3 (as in Abaqus).
#
# Couplings (from read_inp.py):
#   couplings=[{'name':'clamp',
#               'type':'kinematic',        # or 'distributing'
#               'ref_node':n,               # reference node (node number)
#               'nodes':[n1,n2,...],        # coupling nodes
#               'facets':[[..],..] or None, # element faces (for weights)
#               'dofs':[1,2,6],             # coupled dofs (Abaqus numbering)
#               'weighting':'uniform',      # distributing only
#               'influence_radius':None}]
#
# Not possible (error message):
#   - prescribed displacements/rotations at the reference node of a
#     distributing coupling (the RP is dependent -> Lagrange multipliers
#     would be required)
#   - boundary conditions on the coupling nodes of a kinematic coupling
#     (dependent dofs)
#   - a node which is dependent in two constraints (tie / coupling)
#   - rotational dofs without translational dofs (kinematic coupling)
#   - rotations of a distributing coupling that are undefined (e.g. all
#     coupling nodes on one line)
#
# coded by abartels
###############################################################################

import numpy as np
import sys

from src_FEM.main.help_functions import facet_area_vector, local_dof, \
    TEMPERATURE


# abaqus dof numbers of translations and rotations
def translation_dofs(ndm):
    return list(range(1, ndm+1))


def rotation_dof_numbers(ndm):
    # 2d: rotation about z is dof 6, 3d: rotations about x,y,z: dofs 4,5,6
    return [6] if ndm == 2 else [4, 5, 6]


def valid_dofs(ndm):
    return translation_dofs(ndm)+rotation_dof_numbers(ndm)


def cross_matrix(r):
    # [r]_x with [r]_x v = r x v
    return np.array([[0.0, -r[2], r[1]],
                     [r[2], 0.0, -r[0]],
                     [-r[1], r[0], 0.0]])


###############################################################################
# additional rotational dofs of the reference nodes
###############################################################################
def rotation_dofs(couplings, ndm, ndf, nnp):
    # returns {(node, abaqus dof): global dof index} and number of extra dofs
    rotdofs = {}
    if couplings is None:
        return rotdofs, 0
    rot = rotation_dof_numbers(ndm)
    needed = set()
    for c in couplings:
        for d in c['dofs']:
            if d in rot:
                needed.add((c['ref_node'], d))
    for ii, key in enumerate(sorted(needed)):
        rotdofs[key] = ndf*nnp+ii
    return rotdofs, len(rotdofs)


def global_dof(node, dof, ndm, ndf, rotdofs):
    # abaqus dof number of a node -->> global dof index
    ld = local_dof(dof, ndm, ndf)
    if ld is not None:
        return (node-1)*ndf+ld
    if rotdofs is not None and (node, dof) in rotdofs:
        return rotdofs[(node, dof)]
    sys.exit('Error: dof %i of node %i does not exist' % (dof, node))


def dof_name(gdof, ndf, nnp, rotdofs=None, ndm=None):
    # global dof index -->> readable name
    if gdof < ndf*nnp:
        if ndm is not None and gdof % ndf == ndm:
            return 'node %i, dof %i (temperature)' % (gdof//ndf+1,
                                                      TEMPERATURE)
        return 'node %i, dof %i' % (gdof//ndf+1, gdof % ndf+1)
    if rotdofs:
        for (node, dof), g in rotdofs.items():
            if g == gdof:
                return 'reference node %i, dof %i (rotation)' % (node, dof)
    return 'dof %i' % gdof


###############################################################################
# weights of the coupling nodes (distributing coupling)
###############################################################################
def tributary_areas(X1, ndm, nodes, facets):
    # tributary area (2d: length) of the nodes on the element surface,
    # A_i = int N_i dA (nodal forces of a constant pressure): equal parts,
    # triangle with 6 nodes (C3D10): corners 0, mid-side nodes 1/3
    if facets is None:
        return np.ones(len(nodes))
    idx = {n: ii for ii, n in enumerate(nodes)}
    A = np.zeros(len(nodes))
    for f in facets:
        Xf = X1[np.array(f)-1, :ndm]
        if len(f) == 2:
            area = np.linalg.norm(Xf[1]-Xf[0])
        else:
            area = np.linalg.norm(facet_area_vector(Xf))
        loaded = f[3:] if len(f) == 6 else f
        for n in loaded:
            if n in idx:
                A[idx[n]] += area/len(loaded)
    return A


def weight_function(x, method):
    if method == 'UNIFORM':
        return np.ones_like(x)
    if method == 'LINEAR':
        return 1.0-x
    if method == 'QUADRATIC':
        return 1.0-x**2
    if method == 'CUBIC':
        return 1.0-3.0*x**2+2.0*x**3
    sys.exit('Error: weighting method %s not supported (UNIFORM, LINEAR, '
             'QUADRATIC, CUBIC)' % method)


###############################################################################
# constraints of the couplings: [slave dof, [master dofs], [coeffs], info]
###############################################################################
def coupling_preprocessing(couplings, X1, ndm, ndf, rotdofs):

    constraints = []
    if couplings is None or len(couplings) == 0:
        return constraints
    if ndm == 1:
        sys.exit('Error: couplings are not available in 1d')

    print('\n'+'*'*72)
    print('*'*3+' C O U P L I N G   C O N S T R A I N T S')
    print('*'*72)

    trans = translation_dofs(ndm)
    rot = rotation_dof_numbers(ndm)

    for c in couplings:
        name = c['name']
        ctype = c['type']
        R = c['ref_node']
        dofs = sorted(set(c['dofs']))
        for d in dofs:
            if d not in valid_dofs(ndm):
                sys.exit('Error: coupling %s: dof %i does not exist in %id '
                         '(possible: %s)' % (name, d, ndm,
                                             str(valid_dofs(ndm))))
        tdofs = [d for d in dofs if d in trans]
        rdofs = [d for d in dofs if d in rot]

        nodes = [n for n in c['nodes']]
        if R in nodes:
            print('Warning: coupling %s: reference node %i is part of the '
                  'coupling surface -> removed from the coupling nodes'
                  % (name, R))
        nodes = list(dict.fromkeys(n for n in nodes if n != R))
        XR = np.zeros(3)
        XR[:ndm] = X1[R-1, :ndm]
        X = np.zeros((len(nodes), 3))
        X[:, :ndm] = X1[np.array(nodes, dtype=int)-1, :ndm]

        # influence radius: only nodes within the radius are coupled
        rinf = c.get('influence_radius', None)
        dist = np.linalg.norm(X-XR, axis=1)
        if rinf is not None:
            keep = dist <= rinf*(1.0+1.0e-12)
            nodes = [n for n, k in zip(nodes, keep) if k]
            X = X[keep]
            dist = dist[keep]
        if len(nodes) == 0:
            sys.exit('Error: coupling %s: no coupling nodes (check surface '
                     'and influence radius)' % name)

        info = {'name': name, 'kind': ctype, 'ref_node': R}

        if ctype == 'kinematic':
            constraints += kinematic(name, R, nodes, X, XR, tdofs, rdofs,
                                     ndm, ndf, rotdofs, info)
            # rotations about a line through all nodes are undefined
            if len(rdofs) > 0 and ndm == 3:
                rr = X-XR
                if np.linalg.matrix_rank(np.vstack([rr, [0, 0, 0]]),
                                         tol=1e-10*max(1.0, dist.max())) < 2:
                    print('Warning: coupling %s: reference node and coupling '
                          'nodes on one line: the rotation about this line '
                          'has to be fixed by a boundary condition' % name)
        elif ctype == 'distributing':
            method = c.get('weighting', 'UNIFORM').upper()
            A = tributary_areas(X1, ndm, nodes, c.get('facets', None))
            r0 = rinf if rinf is not None else dist.max()
            x = dist/r0 if r0 > 0.0 else np.zeros_like(dist)
            w = A*weight_function(np.clip(x, 0.0, 1.0), method)
            if np.sum(w) <= 0.0:
                sys.exit('Error: coupling %s: all weights are zero (check '
                         'weighting method and influence radius)' % name)
            w = w/np.sum(w)
            constraints += distributing(name, R, nodes, X, XR, w, tdofs,
                                        rdofs, ndm, ndf, rotdofs, info)
        else:
            sys.exit('Error: coupling %s: type %s not supported (kinematic, '
                     'distributing)' % (name, ctype))

        print('Coupling %-12s type: %-13s reference node: %5i   coupling '
              'nodes: %4i   dofs: %s' % (name, ctype, R, len(nodes),
                                         ','.join(map(str, dofs))))
    print('')
    return constraints


def kinematic(name, R, nodes, X, XR, tdofs, rdofs, ndm, ndf, rotdofs, info):
    # u_i,d = u_R,d + (theta x r_i)_d   for every selected translation d
    if len(tdofs) == 0:
        sys.exit('Error: kinematic coupling %s: rotational dofs without '
                 'translational dofs are not possible (the coupling nodes '
                 'have no rotational dofs)' % name)
    constraints = []
    for ii, n in enumerate(nodes):
        r = X[ii]-XR
        B = -cross_matrix(r)               # theta x r = B theta
        for d in tdofs:
            mdofs = [global_dof(R, d, ndm, ndf, rotdofs)]
            coeffs = [1.0]
            for k in rdofs:
                coeff = B[d-1, k-4]
                if abs(coeff) > 1.0e-14:
                    mdofs.append(global_dof(R, k, ndm, ndf, rotdofs))
                    coeffs.append(coeff)
            constraints.append([global_dof(n, d, ndm, ndf, rotdofs), mdofs,
                                coeffs, dict(info, node=n, dof=d)])
    return constraints


def distributing(name, R, nodes, X, XR, w, tdofs, rdofs, ndm, ndf, rotdofs,
                 info):
    # rows of the reference node dofs in terms of the coupling node dofs
    Xc = w.dot(X)
    r = X-Xc
    J = np.zeros((3, 3))
    for ii in range(len(nodes)):
        J += w[ii]*(np.dot(r[ii], r[ii])*np.identity(3)
                    -np.outer(r[ii], r[ii]))
    if ndm == 2:
        J[:2, :] = 0.0
        J[:, :2] = 0.0                    # only rotation about z
    Jinv = np.linalg.pinv(J, rcond=1.0e-10)
    # rotations of the rigid fit which are undefined (null space of J):
    # diagonal of the projector Jinv J onto the range of J smaller than 1
    P = Jinv.dot(J)
    undefined = [k for k in rotation_dof_numbers(ndm)
                 if P[k-4, k-4] < 1.0-1.0e-8]
    for k in rdofs:
        if k in undefined:
            sys.exit('Error: distributing coupling %s: rotation dof %i of the '
                     'reference node is undefined (coupling nodes on a line '
                     'or a single node); remove dof %i from the coupling'
                     % (name, k, k))
    # theta = sum_i G_i u_i
    G = [w[ii]*Jinv.dot(cross_matrix(r[ii])) for ii in range(len(nodes))]
    dX = XR-Xc
    if ndm == 3 and len(undefined) > 0 and np.linalg.norm(dX) > 1.0e-12:
        print('Warning: distributing coupling %s: rotation about the line of '
              'the coupling nodes is undefined and neglected for the '
              'translation of the reference node' % name)
    tdim = list(range(ndm))
    constraints = []
    # translations: u_R = sum_i (w_i I - [dX]_x G_i) u_i
    for d in tdofs:
        mdofs, coeffs = [], []
        for ii, n in enumerate(nodes):
            Ci = w[ii]*np.identity(3)-cross_matrix(dX).dot(G[ii])
            for j in tdim:
                if abs(Ci[d-1, j]) > 1.0e-14:
                    mdofs.append(global_dof(n, j+1, ndm, ndf, rotdofs))
                    coeffs.append(Ci[d-1, j])
        constraints.append([global_dof(R, d, ndm, ndf, rotdofs), mdofs, coeffs,
                            dict(info, node=R, dof=d)])
    # rotations: theta_R = sum_i G_i u_i
    for k in rdofs:
        mdofs, coeffs = [], []
        for ii, n in enumerate(nodes):
            for j in tdim:
                if abs(G[ii][k-4, j]) > 1.0e-14:
                    mdofs.append(global_dof(n, j+1, ndm, ndf, rotdofs))
                    coeffs.append(G[ii][k-4, j])
        constraints.append([global_dof(R, k, ndm, ndf, rotdofs), mdofs, coeffs,
                            dict(info, node=R, dof=k)])
    return constraints
