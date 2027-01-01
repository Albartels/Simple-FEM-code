#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tie constraints (master-slave coupling of nodes), comparable to *TIE in
# Abaqus, and the elimination of all linear constraints u_s = C u_m (ties and
# couplings, see coupling_constraint.py).
#
# The slave nodes are coupled to a master line (2-noded segments, 2d or 3d)
# or to a master surface (3d). Faces of slave and master surface: 4 nodes
# (bilinear, C3D8), 3 nodes (C3D4) or 6 nodes (quadratic triangle with
# straight edges, C3D10); different faces can be combined:
#
#       u_s = C u_m
#
# Two formulations (as in Abaqus):
#  - 'node_to_surface': every slave node is projected onto the master, the
#    coefficients are the master shape functions at the projection point
#       u_s = sum_a N_a(xi) u_a
#  - 'surface_to_surface' (mortar): the constraint is fulfilled in a weak
#    (integral) sense over the slave surface
#       D u_s = M u_m  ->  C = D^{-1} M
#    D_ij = int N^s_i N^s_j dA,  M_ik = int N^s_i N^m_k dA
#    This formulation passes the patch test for non-matching meshes.
#
# All constraints are collected in a transformation matrix T
#
#       u = T u_I        (u_I: independent dofs = all dofs without slave dofs)
#
# and the slave dofs are eliminated from the system of equations
#
#       (T^T K T) du_I = T^T rsd
#
# Usage (see FEM.py; input via *TIE in .inp files, see read_inp.py and
# examples/tie_2d.inp, examples/tie_3d.inp):
#
#   ties=[{'name':'interface',
#          'type':'line',              # 'line' (2d or 3d) or 'surface' (3d)
#          'master':[[n1,n2],...],     # master segments / faces (node numbers)
#          'slave':[[s1,s2],...],      # slave segments / faces (or nodes
#                                      # for node_to_surface)
#          'formulation':'surface_to_surface', # or 'node_to_surface'
#          'position_tolerance':None,  # optional, default: 5% of master size
#          'adjust':False,             # optional, move slave nodes onto master
#          'dofs':None}]               # optional, tied dofs e.g. [1,2]
#
#   1) tie_constr,X1=tie_preprocessing(ties,X1,ndm,ndf)  -> before input_data
#   2) tie=tie_transformation(constr,ndf,nnp,drltDofs,nall) -> after input_data
#      (constr: tie and coupling constraints)
#   3) enforce_tie(u,tie)            -> after prescribing dirichlet values
#   4) solve(...,tie=tie)            -> reduced system of equations
#   5) ftie=tie_forces(rsd,tie)      -> constraint forces after convergence
#
# coded by abartels
###############################################################################

import numpy as np
import scipy.sparse as sp
import sys

from src_FEM.element.ansatz_function import shape_function, D2N_QUAD, \
    TRI_EDGES
from src_FEM.main.help_functions import facet_area_vector


# struct for the transformation data
class tie_data():
    pass


###############################################################################
# closest point projection of point p onto master entities
###############################################################################
def project_on_line(p, Xm):
    # Xm: [2 x ndm] coordinates of the segment nodes
    d = Xm[1]-Xm[0]
    t = np.dot(p-Xm[0], d)/np.dot(d, d)
    t = min(max(t, 0.0), 1.0)          # clamp onto the segment
    xi = 2.0*t-1.0
    N, _ = shape_function(1, 2, [xi])
    xp = N.dot(Xm)
    return N, np.array([xi]), xp, np.linalg.norm(p-xp)


def project_on_quad(p, Xm, maxiter=25, tol=1.0e-12):
    # Xm: [4 x 3] coordinates of the face nodes
    # Newton iteration for minimizing 1/2 |x(xi,eta)-p|^2
    q = np.zeros(2)
    for it in range(maxiter):
        N, dN = shape_function(2, 4, q)
        x = N.dot(Xm)
        a = dN.T.dot(Xm)                # tangent vectors a_1, a_2 [2 x 3]
        r = x-p
        g = a.dot(r)                    # gradient
        # second derivative x_{,xi eta} of the bilinear map
        a12 = D2N_QUAD.dot(Xm)
        H = a.dot(a.T)
        H[0, 1] += np.dot(r, a12)
        H[1, 0] += np.dot(r, a12)
        dq = np.linalg.solve(H, -g)
        q += dq
        if np.linalg.norm(dq) < tol:
            break
    # clamp onto the face (projection outside of the face)
    q = np.clip(q, -1.0, 1.0)
    N, dN = shape_function(2, 4, q)
    xp = N.dot(Xm)
    return N, q, xp, np.linalg.norm(p-xp)


def project_on_triangle(p, Xm):
    # Xm: [3 x 3] or [6 x 3] coordinates of the face nodes (plane triangle
    # with straight edges: the corner nodes define the geometry)
    # closest point of the triangle, closed form
    a = np.array([Xm[1]-Xm[0], Xm[2]-Xm[0]])
    q = np.linalg.solve(a.dot(a.T), a.dot(p-Xm[0]))
    if min(q[0], q[1], 1.0-q[0]-q[1]) < 0.0:
        # projection outside of the face: closest point of the three edges
        corner = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
        best = None
        for i, j in TRI_EDGES:
            d = Xm[j]-Xm[i]
            t = min(max(np.dot(p-Xm[i], d)/np.dot(d, d), 0.0), 1.0)
            dist = np.linalg.norm(p-Xm[i]-t*d)
            if best is None or dist < best:
                best = dist
                q = corner[i]+t*(corner[j]-corner[i])
    N, _ = shape_function(2, len(Xm), q)
    xp = Xm[0]+q.dot(a)
    return N, q, xp, np.linalg.norm(p-xp)


def project_on_face(p, Xm):
    # 3d face with 4 nodes (quadrilateral), 3 or 6 nodes (triangle)
    return project_on_quad(p, Xm) if len(Xm) == 4 else \
        project_on_triangle(p, Xm)


def face_corners(X):
    # coordinates of the corner nodes (without mid-side nodes)
    return X[:3] if len(X) == 6 else X


def check_straight(X1, faces, name):
    # faces with 6 nodes: the mid-side nodes have to be in the middle of
    # straight edges (tolerance: 0.1% of the edge length)
    for f in faces:
        if len(f) != 6:
            continue
        X = X1[f-1]
        for k, (i, j) in enumerate(TRI_EDGES):
            d = np.linalg.norm(X[3+k]-0.5*(X[i]+X[j]))
            if d > 1.0e-3*np.linalg.norm(X[j]-X[i]):
                sys.exit('Error: tie %s: node %i is not in the middle of the '
                         'straight edge %i-%i (curved faces of C3D10 elements '
                         'are not supported)' % (name, f[3+k], f[i], f[j]))


###############################################################################
# numerical integration rules for the mortar (surface-to-surface) coupling
###############################################################################
# 3-point Gauss rule on [-1,1] (exact up to degree 5)
GP_LINE = np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)])
GW_LINE = np.array([5.0/9.0, 8.0/9.0, 5.0/9.0])

# 7-point rule on the unit triangle (exact up to degree 5), area weights
_a1 = (6.0-np.sqrt(15.0))/21.0
_a2 = (6.0+np.sqrt(15.0))/21.0
_w1 = (155.0-np.sqrt(15.0))/1200.0
_w2 = (155.0+np.sqrt(15.0))/1200.0
GP_TRI = np.array([[1.0/3.0, 1.0/3.0],
                   [_a1, _a1], [1.0-2.0*_a1, _a1], [_a1, 1.0-2.0*_a1],
                   [_a2, _a2], [1.0-2.0*_a2, _a2], [_a2, 1.0-2.0*_a2]])
GW_TRI = np.array([9.0/40.0, _w1, _w1, _w1, _w2, _w2, _w2])  # sum = 1


def polygon_area(P):
    # signed area of a 2d polygon (counter-clockwise > 0)
    x, y = P[:, 0], P[:, 1]
    return 0.5*np.sum(x*np.roll(y, -1)-np.roll(x, -1)*y)


def clip_polygon(subject, clip):
    # Sutherland-Hodgman: clip polygon 'subject' with the convex polygon
    # 'clip' (both counter-clockwise, 2d)
    out = [p for p in subject]
    nc = len(clip)
    for ii in range(nc):
        if len(out) == 0:
            break
        a, b = clip[ii], clip[(ii+1) % nc]
        inside = lambda p: ((b[0]-a[0])*(p[1]-a[1])
                            -(b[1]-a[1])*(p[0]-a[0])) >= -1.0e-14
        def intersect(p, q):
            dp, dq = p-a, q-a
            e = b-a
            cp = e[0]*dp[1]-e[1]*dp[0]
            cq = e[0]*dq[1]-e[1]*dq[0]
            return p+(q-p)*cp/(cp-cq)
        inp = out
        out = []
        for jj in range(len(inp)):
            p, q = inp[jj-1], inp[jj]
            if inside(q):
                if not inside(p):
                    out.append(intersect(p, q))
                out.append(q)
            elif inside(p):
                out.append(intersect(p, q))
    return np.array(out)


###############################################################################
# coupling coefficients: node-to-surface (point-wise projection)
###############################################################################
def coupling_node_to_surface(X1, ndm, master, slave_nodes, project, postol,
                             adjust, name):
    # returns {slave_node: (master_nodes, coefficients)}
    coupling = {}
    for s in slave_nodes:
        p = X1[s-1, :ndm]
        best = None
        for m in master:
            N, q, xp, dist = project(p, X1[m-1, :ndm])
            if best is None or dist < best[3]-1.0e-14:
                best = (m, N, xp, dist)
        m, N, xp, dist = best
        if dist > postol:
            print('Warning: tie %s: node %i not tied, distance %8.4E'
                  ' > position tolerance %8.4E' % (name, s, dist, postol))
            continue
        if adjust:
            X1[s-1, :ndm] = xp
        coupling[s] = (list(m), list(N))
    return coupling


###############################################################################
# coupling coefficients: surface-to-surface (mortar method)
#   D_ij = int_overlap N^s_i N^s_j dA,   M_ik = int_overlap N^s_i N^m_k dA
#   D u_s = M u_m   ->   u_s = D^{-1} M u_m = C u_m
# Nodes f of the slave faces which are not tied here (slave nodes of another
# tie or nodes of the master surface) keep their own displacement:
#   D_ss u_s = M u_m - D_sf u_f
# They have no equation (weight function) of their own here. Their weight is
# distributed to the tied neighbours (equal parts), W_s = N_s + sum_f c_fs N_f:
# the sum of the weights is 1 and a constant traction is transferred exactly.
# Integration over the overlap of slave and master segments/faces
# (segment-based integration), therefore constant stresses are transferred
# exactly across non-matching meshes (patch test).
###############################################################################
def mortar_line(Xs, Xm, ndm, postol):
    # contributions of one slave segment Xs and one master segment Xm
    # returns D [2x2], M [2x2] or None (no overlap)
    t = Xs[1]-Xs[0]
    Ls = np.linalg.norm(t)
    # master nodes projected onto the slave line: local coordinate xi_s
    xis = [2.0*np.dot(Xm[a]-Xs[0], t)/Ls**2-1.0 for a in range(2)]
    lo = max(-1.0, min(xis))
    hi = min(1.0, max(xis))
    if hi-lo <= 1.0e-12:
        return None
    D = np.zeros((2, 2))
    M = np.zeros((2, 2))
    for g, w in zip(GP_LINE, GW_LINE):
        xi = 0.5*(lo+hi)+0.5*(hi-lo)*g
        Ns, _ = shape_function(1, 2, [xi])
        x = Ns.dot(Xs)
        Nm, qm, xp, dist = project_on_line(x, Xm)
        if dist > postol:
            return None
        dA = w*0.5*(hi-lo)*0.5*Ls
        D += np.outer(Ns, Ns)*dA
        M += np.outer(Ns, Nm)*dA
    return D, M


def mortar_face(Xs, Xm, postol):
    # contributions of one slave face Xs and one master face Xm (3d)
    # with ns and nm nodes (3, 4 or 6)
    # returns D [ns x ns], M [ns x nm] or None (no overlap)
    # auxiliary plane of the slave face
    c = np.mean(Xs, axis=0)
    n = facet_area_vector(Xs)
    n /= np.linalg.norm(n)
    e1 = Xs[1]-Xs[0]
    e1 -= np.dot(e1, n)*n
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    to2d = lambda X: np.array([[np.dot(x-c, e1), np.dot(x-c, e2)] for x in X])
    Ps = to2d(face_corners(Xs))
    Pm = to2d(face_corners(Xm))
    if polygon_area(Ps) < 0.0:
        Ps = Ps[::-1]
    if polygon_area(Pm) < 0.0:
        Pm = Pm[::-1]
    # overlap polygon
    P = clip_polygon(Pm, Ps)
    if len(P) < 3 or polygon_area(P) <= 1.0e-14*abs(polygon_area(Ps)):
        return None
    D = np.zeros((len(Xs), len(Xs)))
    M = np.zeros((len(Xs), len(Xm)))
    # triangulation of the (convex) overlap polygon around its center
    pc = np.mean(P, axis=0)
    for ii in range(len(P)):
        T3 = np.array([pc, P[ii], P[(ii+1) % len(P)]])
        At = abs(polygon_area(T3))
        if At <= 0.0:
            continue
        for g, w in zip(GP_TRI, GW_TRI):
            p2 = T3[0]+g[0]*(T3[1]-T3[0])+g[1]*(T3[2]-T3[0])
            x = c+p2[0]*e1+p2[1]*e2
            Ns, qs, xs, ds = project_on_face(x, Xs)
            Nm, qm, xm, dm = project_on_face(x, Xm)
            if dm > postol+ds:
                return None
            dA = w*At
            D += np.outer(Ns, Ns)*dA
            M += np.outer(Ns, Nm)*dA
    return D, M


def coupling_surface_to_surface(X1, ndm, ttype, master, slave_ent,
                                slave_nodes, postol, adjust, name):
    # returns {slave_node: (master_nodes, coefficients)}
    if adjust:
        project = project_on_line if ttype == 'line' else project_on_face
        coupling_node_to_surface(X1, ndm, master, slave_nodes, project,
                                 postol, True, name)
    if ttype == 'surface':
        check_straight(X1, slave_ent, name)

    snodes = list(slave_nodes)
    mnodes = sorted({n for m in master for n in m})
    midx = {m: ii for ii, m in enumerate(mnodes)}
    # all nodes of the slave faces: first the tied, then the fixed nodes
    fixed = sorted({n for f in slave_ent for n in f}-set(snodes))
    ns = len(snodes)
    aidx = {n: ii for ii, n in enumerate(snodes+fixed)}
    D = np.zeros((len(aidx), len(aidx)))
    M = np.zeros((len(aidx), len(mnodes)))

    for se in slave_ent:
        Xs = X1[se-1, :ndm]
        for me in master:
            Xm = X1[me-1, :ndm]
            if ttype == 'line':
                res = mortar_line(Xs, Xm, ndm, postol)
            else:
                res = mortar_face(Xs, Xm, postol)
            if res is None:
                continue
            De, Me = res
            sa = [aidx[n] for n in se]
            D[np.ix_(sa, sa)] += De
            M[np.ix_(sa, [midx[n] for n in me])] += Me

    # fixed nodes: weight to the tied neighbours (with overlap), columns of D
    # to the right-hand side (additional master nodes)
    if len(fixed) > 0:
        overlap = np.diag(D) > 1.0e-10*np.max(np.abs(np.diag(D)))
        for n in fixed:
            nb = sorted({aidx[k] for f in slave_ent if n in f for k in f
                         if aidx[k] < ns and overlap[aidx[k]]})
            if len(nb) > 0:
                D[nb] += D[aidx[n]]/len(nb)
                M[nb] += M[aidx[n]]/len(nb)
        M = np.hstack([M, np.zeros((len(aidx), len(fixed)))])
        for k, n in enumerate(fixed):
            # (master nodes have a column already, the new one remains zero)
            M[:, midx.get(n, len(mnodes)+k)] -= D[:, ns+k]
        mnodes = mnodes+fixed
    D = D[:ns, :ns]
    M = M[:ns]

    # slave nodes without overlap to the master are not tied
    dmax = np.max(np.abs(np.diag(D))) if len(snodes) > 0 else 0.0
    active = [ii for ii in range(len(snodes)) if D[ii, ii] > 1.0e-10*dmax]
    for ii in range(len(snodes)):
        if ii not in active:
            print('Warning: tie %s: node %i not tied, no overlap with master'
                  % (name, snodes[ii]))
    if len(active) == 0:
        return {}

    C = np.linalg.solve(D[np.ix_(active, active)], M[active, :])

    # a translation of the master has to be reproduced: sum_k C_ik = 1
    err = np.abs(np.sum(C, axis=1)-1.0)
    wrong = [snodes[ii] for row, ii in enumerate(active) if err[row] > 1.0e-6]
    if len(wrong) > 0:
        print('Warning: tie %s: wrong coupling coefficients of %i slave nodes '
              '(e.g. node %i, maximum error %8.2E), the results at the tie are '
              'not reliable. Possible reason: very small overlap of slave and '
              'master faces at the edge of the master surface'
              % (name, len(wrong), wrong[0], np.max(err)))

    coupling = {}
    for row, ii in enumerate(active):
        cols = np.nonzero(np.abs(C[row]) > 1.0e-12)[0]
        coupling[snodes[ii]] = ([mnodes[k] for k in cols],
                                [C[row, k] for k in cols])
    return coupling


###############################################################################
# 1) preprocessing: coupling coefficients for every slave node
###############################################################################
def tie_preprocessing(ties, X1, ndm, ndf):
    # returns a list of constraints: [slave_dof, [master_dofs], [coeffs]]
    # and the (optionally adjusted) coordinates X1

    X1 = np.array(X1, dtype=float)
    constraints = []
    if ties is None or len(ties) == 0:
        return constraints, X1

    print('\n'+'*'*72)
    print('*'*3+' T I E   C O N S T R A I N T S')
    print('*'*72)

    slaved_nodes = set()

    for it, tie in enumerate(ties):
        name = tie.get('name', 'tie_'+str(it+1))
        ttype = tie.get('type', 'surface')
        formulation = tie.get('formulation', 'node_to_surface')
        # lists of faces, the number of nodes can be different
        # (node_to_surface: the slave can also be a list of nodes)
        master = [np.array(m, dtype=int) for m in tie['master']]
        slave = [np.atleast_1d(np.array(s, dtype=int)) for s in tie['slave']]
        adjust = tie.get('adjust', False)
        dofs = tie.get('dofs', None)
        if dofs is None:
            dofs = list(range(1, ndf+1))

        if ttype == 'line':
            nme = [2]
            if any(len(m) not in nme for m in master):
                sys.exit('Tie '+name+': line master needs 2-noded segments')
            project = project_on_line
            # typical size: segment length
            hsize = np.mean([np.linalg.norm(X1[m[1]-1]-X1[m[0]-1])
                             for m in master])
        elif ttype == 'surface':
            nme = [3, 4, 6]
            if ndm != 3 or any(len(m) not in nme for m in master):
                sys.exit('Tie '+name+': surface master needs faces with 3, 4'
                         ' or 6 nodes in 3d')
            check_straight(X1, master, name)
            project = project_on_face
            # typical size: face diagonal (as in Abaqus), triangle: longest
            # edge
            hsize = np.mean([np.linalg.norm(X1[m[2]-1]-X1[m[0]-1])
                             if len(m) == 4 else
                             max(np.linalg.norm(X1[m[j]-1]-X1[m[i]-1])
                                 for i, j in TRI_EDGES)
                             for m in master])
        else:
            sys.exit('Tie '+name+': unknown type '+str(ttype))

        postol = tie.get('position_tolerance', None)
        if postol is None:
            postol = 0.05*hsize

        # slave nodes: nodes of the master entity or already slaved nodes
        # are excluded
        master_nodes = {n for m in master for n in m}
        slave_nodes = []
        for s in np.unique(np.concatenate(slave)):
            if s in master_nodes:
                continue
            if s in slaved_nodes:
                print('Warning: tie %s: node %i is already a slave node'
                      ' -> ignored' % (name, s))
                continue
            slave_nodes.append(s)

        if formulation == 'node_to_surface':
            coupling = coupling_node_to_surface(X1, ndm, master, slave_nodes,
                                                project, postol, adjust, name)
        elif formulation == 'surface_to_surface':
            if any(len(s) not in nme for s in slave):
                sys.exit('Tie '+name+': surface_to_surface needs slave '
                         'segments/faces with %s nodes'
                         % ' or '.join(map(str, nme)))
            coupling = coupling_surface_to_surface(X1, ndm, ttype, master,
                                                   slave, slave_nodes,
                                                   postol, adjust, name)
        else:
            sys.exit('Tie '+name+': unknown formulation '+str(formulation))

        # coupling u_s,d = sum_a C_a u_a,d for every tied dof d
        for s, (mnodes, coeffs) in coupling.items():
            for d in dofs:
                sdof = (s-1)*ndf+d-1
                mdofs = [(a-1)*ndf+d-1 for a in mnodes]
                constraints.append([sdof, mdofs, list(coeffs),
                                    {'name': name, 'kind': 'tie',
                                     'node': s, 'dof': d}])
            slaved_nodes.add(s)

        print('Tie %-12s type: %-8s %-19s slave nodes tied: %4i / %4i'
              '   position tolerance: %8.4E'
              % (name, ttype, formulation, len(coupling), len(slave_nodes),
                 postol))
    print('')

    return constraints, X1


###############################################################################
# 2) transformation matrix T: u = T u_I
#    constraints: [slave dof, [master dofs], [coefficients] (, info)]
#    info: {'name','kind' ('tie','kinematic','distributing'),'node','dof'}
###############################################################################
def describe(info, sdof, ndf):
    if info is None:
        return 'node %i, dof %i' % (sdof//ndf+1, sdof % ndf+1)
    return '%s %s: node %i, dof %i' % (info['kind'], info['name'],
                                        info['node'], info['dof'])


def tie_transformation(constraints, ndf, nnp, drltDofs, nall=None,
                       coeff_tol=1.0e-12):

    if constraints is None or len(constraints) == 0:
        return None

    if nall is None:
        nall = ndf*nnp
    drltSet = set(drltDofs)

    # dependency matrix A: row of slave dof contains the coefficients
    # (sparse: collected as triplets, identity for the independent dofs)
    Arows, Acols, Avals = [], [], []
    slaveDofs = []
    owner = {}
    for con in constraints:
        sdof, mdofs, coeffs = con[:3]
        info = con[3] if len(con) > 3 else None
        kind = info['kind'] if info is not None else 'tie'
        if sdof in owner:
            label = lambda i: 'constraint' if i is None else \
                '%s %s' % (i['kind'], i['name'])
            sys.exit('Error: %s is dependent in two constraints (%s and %s): '
                     'a node can only be the dependent node of one '
                     'constraint' % (describe(None, sdof, ndf) if info is None
                                     else 'node %i, dof %i' % (info['node'],
                                                               info['dof']),
                                     label(owner[sdof]), label(info)))
        if sdof in drltSet:
            if kind == 'tie':
                # overconstraint: dirichlet condition wins (like Abaqus)
                print('Warning: slave dof (%s) has a dirichlet condition '
                      '-> tie removed for this dof'
                      % describe(info, sdof, ndf))
                continue
            elif kind == 'kinematic':
                sys.exit('Error: boundary condition on a coupling node of a '
                         'kinematic coupling (%s): the coupling nodes follow '
                         'the reference node, prescribe the boundary '
                         'condition at the reference node'
                         % describe(info, sdof, ndf))
            elif kind == 'distributing':
                sys.exit('Error: boundary condition at the reference node of '
                         'a distributing coupling (%s): the reference node is '
                         'the dependent node (weighted average of the '
                         'coupling nodes), prescribed displacements/rotations '
                         'would require Lagrange multipliers (not '
                         'implemented). Use a kinematic coupling or prescribe '
                         'the boundary condition on the coupling nodes'
                         % describe(info, sdof, ndf))
            else:
                sys.exit('Error: boundary condition on dependent dof (%s)'
                         % describe(info, sdof, ndf))
        owner[sdof] = info
        for mdof, c in zip(mdofs, coeffs):
            if abs(c) > coeff_tol:
                Arows.append(sdof)
                Acols.append(mdof)
                Avals.append(c)
        slaveDofs.append(sdof)

    if len(slaveDofs) == 0:
        return None

    slaveSet = set(slaveDofs)
    ident = np.array([ii for ii in range(nall) if ii not in slaveSet],
                     dtype=np.int64)
    A = sp.coo_matrix((np.concatenate([Avals, np.ones(len(ident))]),
                       (np.concatenate([Arows, ident]).astype(np.int64),
                        np.concatenate([Acols, ident]).astype(np.int64))),
                      shape=(nall, nall)).tocsr()

    # resolve chained constraints (master dof is slave of another constraint)
    T = A.copy()
    for ii in range(len(slaveDofs)+1):
        Tslave = abs(T.tocsc()[:, slaveDofs])
        if Tslave.nnz == 0 or Tslave.max() <= coeff_tol:
            break
        T = A.dot(T)
    else:
        sys.exit('Error: cyclic constraints (a dependent dof depends on '
                 'itself, e.g. two couplings/ties referring to each other)')

    T = T.tocsc()
    T.eliminate_zeros()
    indepDofs = [ii for ii in range(nall) if ii not in slaveSet]
    freeIndepDofs = [ii for ii in indepDofs if ii not in drltSet]

    tie = tie_data()
    tie.nall = nall
    tie.slaveDofs = slaveDofs
    tie.indepDofs = indepDofs
    tie.indepPos = {dof: ii for ii, dof in enumerate(indepDofs)}
    tie.freeIndepDofs = freeIndepDofs
    # (sparse matrices, scipy.sparse CSR)
    tie.T = T[:, indepDofs].tocsr()      # [nall x nindep]
    tie.TF = T[:, freeIndepDofs].tocsr() # [nall x nfree]: free increments
    tie.Ts = T[:, indepDofs].tocsr()[slaveDofs, :]
    # dofs participating in a constraint (slaves and their masters)
    masterCols = np.nonzero(
        abs(tie.Ts).max(axis=0).toarray().ravel() > coeff_tol)[0]
    tie.tieDofs = sorted(slaveSet | {indepDofs[jj] for jj in masterCols})
    tie.dof_name = None                  # optional: function for messages

    print('Constraints: %i dependent dofs eliminated, %i independent free '
          'dofs remaining\n' % (len(slaveDofs), len(freeIndepDofs)))

    return tie


def constraint_reactions(r, tie, drltDofs):
    # reaction forces at dirichlet dofs (always independent dofs):
    # equilibrium of the reduced system  freac = -(T^T r)_D
    rr = tie.T.T.dot(r)
    return -rr[[tie.indepPos[d] for d in drltDofs]]


###############################################################################
# 3) consistent displacement field: u_s = C u_m
###############################################################################
def enforce_tie(u, tie):
    if tie is None:
        return u
    u[tie.slaveDofs, 0] = tie.Ts.dot(u[tie.indepDofs, 0])
    return u


###############################################################################
# 5) constraint (tie) forces after convergence
###############################################################################
def tie_forces(rsd, tie, nall):
    # in equilibrium: rsd + f_tie = 0 at all dofs of the tie,
    # with T^T f_tie = 0 (forces on slave and master side are in balance)
    ftie = np.zeros(nall)
    if tie is None:
        return ftie
    ftie[tie.tieDofs] = -rsd[tie.tieDofs]
    return ftie
