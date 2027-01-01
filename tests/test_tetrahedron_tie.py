#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests of ties with the faces of tetrahedra (3 and 6 nodes), combined with
# the faces of hexahedra (4 nodes)
# run with:  python -m pytest tests
#
# coded by abartels
###############################################################################

import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)

from FEM import fem
from src_FEM.element.ansatz_function import shape_function
from src_FEM.main.read_inp import ELEMENT_FACES
from src_FEM.main.structured_mesh import block_3d, tet_mesh
from src_FEM.main.tie_constraint import tie_preprocessing, \
    tie_transformation, enforce_tie, \
    project_on_triangle, mortar_face

TRI = np.array([[0, 0], [1, 0], [0, 1], [.5, 0], [.5, .5], [0, .5]])
E, NU, P = 1000.0, 0.3, 10.0
ALL = ['C3D8', 'C3D4', 'C3D10']
PAIRS = [(s, m) for s in ALL for m in ALL if (s, m) != ('C3D8', 'C3D8')]


def mesh(etype, z0, z1, n, x0=0.0, x1=1.0):
    X, conn, _ = block_3d(x0, x1, 0, 1, z0, z1, *n)
    return (X, conn) if etype == 'C3D8' else tet_mesh(X, conn,
                                                      int(etype[3:]))


def faces(X, conn, etype, z):
    return [(e, s, [c[i] for i in loc]) for e, c in enumerate(conn)
            for s, loc in ELEMENT_FACES[etype].items()
            if all(abs(X[c[i]-1][2]-z) < 1e-9 for i in loc)]


def two_blocks(slave, master, ns=(3, 3, 1), nm=(2, 2, 1)):
    # slave block z<1, master block z>1
    Xs, cs = mesh(slave, 0, 1, ns)
    Xm, cm = mesh(master, 1, 2, nm)
    fs = [f for _, _, f in faces(Xs, cs, slave, 1)]
    fm = [[n+len(Xs) for n in f] for _, _, f in faces(Xm, cm, master, 1)]
    return np.vstack([Xs, Xm]), fs, fm


def rotation():
    q, _ = np.linalg.qr(np.random.default_rng(4).normal(size=(3, 3)))
    return q*np.sign(np.linalg.det(q))


def nodal_areas(X, fcs):
    # int N dA (consistent forces of a constant pressure)
    A = np.zeros(len(X))
    for f in fcs:
        Y = X[np.array(f)-1]
        area = np.linalg.norm(np.cross(Y[1]-Y[0], Y[2]-Y[0]))/2
        if len(f) == 4:
            area *= 2
        nodes = f[3:] if len(f) == 6 else f
        for n in nodes:
            A[n-1] += area/len(nodes)
    return A


# ------------------------------------------------- triangle, projection

@pytest.mark.parametrize('nen', [3, 6])
def test_shape_functions_triangle(nen):
    assert np.allclose(shape_function(2, nen, TRI[:nen])[0], np.eye(nen),
                       atol=1e-15)
    xi = np.random.default_rng(0).dirichlet(np.ones(3), 5)[:, 1:]
    N, dN = shape_function(2, nen, xi)
    assert N.shape == (5, nen) and dN.shape == (5, nen, 2)
    assert np.allclose(N.sum(axis=1), 1) and np.allclose(N @ TRI[:nen], xi)
    for i in range(2):
        z = xi.astype(complex)
        z[:, i] += 1e-30j
        assert np.allclose(shape_function(2, nen, z)[0].imag/1e-30,
                           dN[:, :, i], atol=1e-14)


@pytest.mark.parametrize('nen', [3, 6])
def test_projection_on_triangle(nen):
    # closest point compared with a fine grid of points of the triangle
    C = np.array([[0.1, 0, 0.2], [2.0, 0.3, 0], [0.4, 1.5, 0.5]])
    X = shape_function(2, 3, TRI[:nen])[0] @ C
    g = np.linspace(0, 1, 201)
    grid = np.array([[a, b] for a in g for b in g if a+b <= 1+1e-12])
    Y = shape_function(2, 3, grid)[0] @ C
    rng = np.random.default_rng(1)
    for _ in range(40):
        p = rng.uniform(-1, 2.5, 3)
        N, q, xp, dist = project_on_triangle(p, X)
        assert N @ X == pytest.approx(xp) and N.sum() == pytest.approx(1)
        assert dist == pytest.approx(np.linalg.norm(p-xp))
        assert q.min() >= -1e-14 and q.sum() <= 1+1e-14
        dmin = np.linalg.norm(Y-p, axis=1).min()
        assert dmin-0.02 < dist <= dmin+1e-12


@pytest.mark.parametrize('ns,nm', [(6, 4), (4, 6), (3, 4), (6, 6), (3, 6)])
def test_mortar_matrices(ns, nm):
    # partial overlap: sum_j D_ij = sum_k M_ik = int N^s_i dA
    Q = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], dtype=float)
    Ps = (Q if ns == 4 else TRI[:ns])
    Pm = (Q if nm == 4 else TRI[:nm])*0.8+[0.3, 0.1]
    D, M = mortar_face(np.c_[Ps, np.zeros(ns)], np.c_[Pm, np.zeros(nm)], 0.1)
    assert D.shape == (ns, ns) and M.shape == (ns, nm)
    assert D == pytest.approx(D.T)
    assert D.sum(axis=1) == pytest.approx(M.sum(axis=1), abs=1e-14)
    # linear fields are reproduced: D x_s = M x_m
    assert D @ Ps == pytest.approx(M @ Pm, abs=1e-14)


# ------------------------------------------------- coupling coefficients

@pytest.mark.parametrize('formulation', ['surface_to_surface',
                                         'node_to_surface'])
@pytest.mark.parametrize('slave,master', PAIRS)
def test_coefficients(slave, master, formulation):
    # arbitrary orientation of the interface: linear displacements are
    # reproduced; mortar: a constant pressure is transferred consistently
    X, fs, fm = two_blocks(slave, master)
    X = X @ rotation().T
    constr, Xa = tie_preprocessing([{
        'type': 'surface', 'formulation': formulation, 'master': fm,
        'slave': fs, 'adjust': False}], X, 3, 3)
    assert np.allclose(Xa, X)
    snodes = {n for f in fs for n in f}
    assert len(constr) == 3*len(snodes)
    As = nodal_areas(X, fs)
    F = np.zeros(len(X))
    for sdof, mdofs, coeffs, info in constr:
        if info['dof'] != 1:
            continue
        m = np.array(mdofs)//3
        assert np.array(coeffs) @ np.c_[np.ones(len(m)), X[m]] == \
            pytest.approx(np.r_[1, X[sdof//3]], abs=1e-10)
        F[m] += np.array(coeffs)*As[sdof//3]
    assert F.sum() == pytest.approx(1.0)
    if formulation == 'surface_to_surface':
        assert F == pytest.approx(nodal_areas(X, fm), abs=1e-10)


def test_mixed_faces_in_one_surface():
    # slave: C3D8 (x<1) and C3D10 (x>1), master: C3D10 (x<1.2), C3D4
    X, fs, fm, o = [], [], [], 0
    for z0, z1, x0, x1, etype, out in [
            (0, 1, 0, 1, 'C3D8', fs), (0, 1, 1, 2, 'C3D10', fs),
            (1, 2, 0, 1.2, 'C3D10', fm), (1, 2, 1.2, 2, 'C3D4', fm)]:
        Xb, c = mesh(etype, z0, z1, (2, 2, 1), x0, x1)
        out += [[n+o for n in f] for _, _, f in faces(Xb, c, etype, 1)]
        X.append(Xb)
        o += len(Xb)
    X = np.vstack(X)
    assert {len(f) for f in fs} == {4, 6} and {len(f) for f in fm} == {3, 6}
    constr, _ = tie_preprocessing([{
        'type': 'surface', 'formulation': 'surface_to_surface',
        'master': fm, 'slave': fs, 'adjust': False}], X, 3, 3)
    As, F = nodal_areas(X, fs), np.zeros(len(X))
    for sdof, mdofs, coeffs, info in constr:
        if info['dof'] == 1:
            m = np.array(mdofs)//3
            assert np.array(coeffs) @ X[m] == pytest.approx(X[sdof//3],
                                                            abs=1e-10)
            F[m] += np.array(coeffs)*As[sdof//3]
    assert F == pytest.approx(nodal_areas(X, fm), abs=1e-10)


def test_adjust():
    # gap of 0.01: all slave nodes (also mid-side nodes) on the master
    X, fs, fm = two_blocks('C3D10', 'C3D8')
    low = X[:, 2] < 1-1e-9
    snodes = np.array(sorted({n for f in fs for n in f}))-1
    X[snodes, 2] -= 0.01
    _, Xa = tie_preprocessing([{
        'type': 'surface', 'formulation': 'surface_to_surface',
        'master': fm, 'slave': fs, 'adjust': True}], X, 3, 3)
    assert Xa[snodes, 2] == pytest.approx(1.0)
    assert np.array_equal(Xa[low], X[low])


@pytest.mark.parametrize('side', ['slave', 'master'])
def test_curved_faces(side):
    X, fs, fm = two_blocks('C3D10', 'C3D10')
    X[(fs if side == 'slave' else fm)[0][4]-1, 2] += 0.02
    with pytest.raises(SystemExit, match='curved faces'):
        tie_preprocessing([{
            'type': 'surface', 'formulation': 'surface_to_surface',
            'master': fm, 'slave': fs, 'adjust': False}], X, 3, 3)


@pytest.mark.parametrize('width,warning', [(0.7, False), (0.668, True)])
def test_warning_small_overlap(capsys, width, warning):
    # slave surface larger than the master: a very narrow overlap of slave
    # faces (0.668 - 2/3) gives wrong coefficients -> warning
    Xs, cs = mesh('C3D10', 0, 1, (3, 3, 1))
    Xm, cm = mesh('C3D8', 1, 2, (2, 2, 1), 0, width)
    tie_preprocessing([{
        'type': 'surface', 'formulation': 'surface_to_surface',
        'slave': [f for _, _, f in faces(Xs, cs, 'C3D10', 1)],
        'master': [[n+len(Xs) for n in f]
                   for _, _, f in faces(Xm, cm, 'C3D8', 1)]}],
        np.vstack([Xs, Xm]), 3, 3)
    assert ('wrong coupling coefficients' in capsys.readouterr().out) \
        == warning


# ------------------------------------------------- complete models

def model(lower, upper, slave_low, n_low, n_up, ttype, rbe3=True):
    X1, c1 = mesh(lower, 0, 1, n_low)
    X2, c2 = mesh(upper, 1, 2, n_up)
    o = len(X1)
    num = lambda fcs, first: ''.join('%i, %s\n' % (e+first, s)
                                     for e, s, _ in fcs)
    text = '*NODE\n'+''.join('%i, %.16g, %.16g, %.16g\n' % (i+1, *x)
                             for i, x in enumerate(np.vstack([X1, X2])))
    text += '9000, 0.5, 0.5, 2.\n'
    for etype, c, first, off in [(lower, c1, 1, 0), (upper, c2, 5001, o)]:
        text += '*ELEMENT, TYPE=%s, ELSET=ALL\n' % etype
        text += ''.join('%i, %s\n' % (i+first, ', '.join(map(str, k+off)))
                        for i, k in enumerate(c))
    text += '*SURFACE, NAME=LOW, TYPE=ELEMENT\n'+num(faces(X1, c1, lower, 1),
                                                     1)
    text += '*SURFACE, NAME=UP, TYPE=ELEMENT\n'+num(faces(X2, c2, upper, 1),
                                                    5001)
    text += '*SURFACE, NAME=TOP, TYPE=ELEMENT\n'+num(faces(X2, c2, upper, 2),
                                                     5001)
    text += '*TIE, NAME=T, TYPE=%s\n%s\n' % (
        ttype, 'LOW, UP' if slave_low else 'UP, LOW')
    text += '*COUPLING, CONSTRAINT NAME=C, REF NODE=9000, SURFACE=TOP\n' \
            '*DISTRIBUTING\n*MATERIAL, NAME=M\n*ELASTIC\n%g, %g\n' % (E, NU)
    text += '*SOLID SECTION, ELSET=ALL, MATERIAL=M, FORMULATION=VOIGT\n'
    find = lambda p: [i+1 for i, x in enumerate(X1) if np.allclose(x, p)][0]
    text += '*STEP\n*STATIC\n1., 1.\n*BOUNDARY\n'
    text += ''.join('%i, 3, 3\n' % (i+1) for i, x in enumerate(X1)
                    if x[2] < 1e-9)
    text += '%i, 1, 2\n%i, 2, 2\n' % (find([0, 0, 0]), find([1, 0, 0]))
    return text+'*CLOAD\n9000, 3, %g\n*END STEP\n' % P


def check_tension(res, atol=1e-10):
    X = res['X1']
    u = res['u'][:3*len(X)].reshape(-1, 3)      # without rotational dofs
    return np.abs(u-X*[-NU*P/E, -NU*P/E, P/E]).max() < atol and all(
        np.allclose(el.statVar[:9], [0]*8+[P], atol=1e-7)
        for el in res['elements'])


@pytest.mark.parametrize('slave,master', PAIRS)
def test_patch(tmp_path, slave, master):
    # tension across non-matching meshes: homogeneous stress
    fn = tmp_path/'model.inp'
    fn.write_text(model(slave, master, True, (3, 3, 1), (2, 2, 1),
                        'SURFACE TO SURFACE'))
    assert check_tension(fem(str(fn), str(tmp_path), return_all=True))


def test_patch_fine_master(tmp_path):
    # the coarse side is the slave
    fn = tmp_path/'model.inp'
    fn.write_text(model('C3D8', 'C3D10', True, (2, 2, 1), (3, 3, 1),
                        'SURFACE TO SURFACE'))
    assert check_tension(fem(str(fn), str(tmp_path), return_all=True))


def test_node_to_surface(tmp_path):
    # non-matching: no patch test, but equilibrium and a small error
    fn = tmp_path/'model.inp'
    fn.write_text(model('C3D10', 'C3D8', True, (3, 3, 1), (2, 2, 1),
                        'NODE TO SURFACE'))
    res = fem(str(fn), str(tmp_path), return_all=True)
    assert not check_tension(res)
    X = res['X1']
    u = res['u'][:3*len(X)].reshape(-1, 3)
    assert np.abs(u-X*[-NU*P/E, -NU*P/E, P/E]).max() < 0.1*2*P/E
    assert res['freac'][2:3*len(X):3].sum() == pytest.approx(-P)


def test_example(tmp_path):
    fn = os.path.join(ROOT, 'examples', 'tie_tet10_3d.inp')
    res = fem(fn, str(tmp_path), return_all=True)
    assert {el.nen for el in res['elements']} == {8, 10}
    assert check_tension(res)


# ------------------------------------------------- shared slave nodes

@pytest.mark.parametrize('etype', ALL)
def test_two_ties_with_common_slave_nodes(etype, capsys):
    # one slave surface (x=0..2) tied to two master bodies (x<1, x>1) with
    # two ties: the slave nodes at x=1 belong to both ties. Translations
    # and linear displacements have to be reproduced
    Xs, cs = mesh(etype, 0, 1, (4, 2, 1), 0, 2)
    X, fs, ties = [Xs], faces(Xs, cs, etype, 1), []
    o = len(Xs)
    for x0 in (0, 1):
        Xm, cm = mesh('C3D8', 1, 2, (3, 3, 1), x0, x0+1)
        ties.append({
            'type': 'surface', 'formulation': 'surface_to_surface',
            'adjust': False,
            'slave': [f for _, _, f in fs
                      if x0 < np.mean(Xs[np.array(f)-1, 0]) < x0+1],
            'master': [[n+o for n in f]
                       for _, _, f in faces(Xm, cm, 'C3D8', 1)]})
        X.append(Xm)
        o += len(Xm)
    X = np.vstack(X)
    constr, _ = tie_preprocessing(ties, X, 3, 3)
    assert 'wrong coupling' not in capsys.readouterr().out
    assert len(constr) == 3*len({n for _, _, f in fs for n in f})
    tie = tie_transformation(constr, 3, len(X), [])
    u = np.zeros((3*len(X), 2))
    A = np.random.default_rng(5).normal(size=(3, 3))
    exact = (X @ A.T+[1.0, 2.0, 3.0]).ravel()
    u[tie.indepDofs, 0] = exact[tie.indepDofs]
    enforce_tie(u, tie)
    assert u[:, 0] == pytest.approx(exact, abs=1e-10)


def test_slave_node_is_master_node():
    # line tie, node 1 is slave and master node
    X = np.array([[0, 0], [1, 0], [2, 0], [1.3, 0], [2, 0]], dtype=float)
    constr, _ = tie_preprocessing([{
        'type': 'line', 'formulation': 'surface_to_surface',
        'master': [[1, 4], [4, 5]], 'slave': [[1, 2], [2, 3]]}], X, 2, 2)
    assert {c[3]['node'] for c in constr} == {2, 3}
    for sdof, mdofs, coeffs, info in constr:
        if info['dof'] == 1:
            m = np.array(mdofs)//2
            assert sum(coeffs) == pytest.approx(1.0)
            assert np.array(coeffs) @ X[m, 0] == pytest.approx(
                X[sdof//2, 0])


# ------------------------------------------------- several ties, full model

@pytest.mark.parametrize('blocks', [2, 1])
def test_example_two_ties(tmp_path, blocks):
    # two *TIE blocks or one block with two data lines: same result
    text = open(os.path.join(ROOT, 'examples', 'two_ties_3d.inp')).read()
    if blocks == 1:
        second = '*TIE, NAME=UPPER_TIE, TYPE=SURFACE TO SURFACE, ADJUST=YES\n'
        assert second in text
        text = text.replace(second, '')
    fn = tmp_path/'model.inp'
    fn.write_text(text)
    res = fem(str(fn), str(tmp_path), return_all=True)
    assert check_tension(res)
    # without one of the ties the upper blocks would not be connected
    X = res['X1']
    assert res['freac'][2:3*len(X):3].sum() == pytest.approx(-P)


@pytest.mark.parametrize('n', [(4, 3, 1), (2, 1, 1), (6, 2, 1)])
@pytest.mark.parametrize('upper', ALL)
def test_common_slave_nodes_full_model(tmp_path, capsys, upper, n):
    # one upper block [0,2] tied to two separate lower blocks [0,1], [1,2]:
    # the slave nodes at x=1 belong to both ties, homogeneous tension:
    # exact displacements and stresses
    M = [(upper, *mesh(upper, 1, 2, n, 0, 2)),
         ('C3D8', *mesh('C3D8', 0, 1, (3, 2, 1), 0, 1)),
         ('C3D8', *mesh('C3D8', 0, 1, (3, 2, 1), 1, 2))]
    nodes, els, surf, off = '*NODE\n', '', '', 0
    fixed = ''
    for b, (etype, X, c) in enumerate(M):
        nodes += ''.join('%i, %.16g, %.16g, %.16g\n' % (i+1+off, *x)
                         for i, x in enumerate(X))
        els += '*ELEMENT, TYPE=%s, ELSET=ALL\n' % etype + ''.join(
            '%i, %s\n' % (1000*b+e+1, ', '.join(str(m+off) for m in k))
            for e, k in enumerate(c))
        fs = [(1000*b+e+1, s, np.mean(X[np.array(f)-1, 0]))
              for e, s, f in faces(X, c, etype, 1)]
        if b == 0:
            sides = [('S1', 0, 1), ('S2', 1, 2)]
            top = faces(X, c, etype, 2)
            surf += '*SURFACE, NAME=TOP, TYPE=ELEMENT\n' + ''.join(
                '%i, %s\n' % (e+1, s) for e, s, _ in top)
        else:
            sides = [('M%i' % b, 0, 2)]
            fixed += ''.join('%i, 3, 3\n' % (i+1+off)
                             for i, x in enumerate(X) if x[2] < 1e-9)
            for p, d in [([0, 0, 0], '1, 2'), ([1, 0, 0], '2, 2')]:
                if b == 1:
                    i = np.argmin(np.linalg.norm(X-p, axis=1))
                    fixed += '%i, %s\n' % (i+1+off, d)
        for name, a, z in sides:
            surf += '*SURFACE, NAME=%s, TYPE=ELEMENT\n' % name + ''.join(
                '%i, %s\n' % (e, s) for e, s, x in fs if a < x < z)
        off += len(X)
    text = nodes+'9000, 1., 0.5, 2.\n'+els+surf
    text += '*TIE, NAME=T1\nS1, M1\n*TIE, NAME=T2\nS2, M2\n' \
            '*COUPLING, CONSTRAINT NAME=C, REF NODE=9000, SURFACE=TOP\n' \
            '*DISTRIBUTING\n*MATERIAL, NAME=M\n*ELASTIC\n%g, %g\n' \
            '*SOLID SECTION, ELSET=ALL, MATERIAL=M, FORMULATION=VOIGT\n' \
            '*STEP\n*STATIC\n1., 1.\n*BOUNDARY\n' % (E, NU)
    text += fixed+'*CLOAD\n9000, 3, %g\n*END STEP\n' % (2*P)
    fn = tmp_path/'model.inp'
    fn.write_text(text)
    res = fem(str(fn), str(tmp_path), return_all=True)
    out = capsys.readouterr().out
    assert 'already a slave node' in out and 'wrong coupling' not in out
    assert check_tension(res, atol=1e-9)
