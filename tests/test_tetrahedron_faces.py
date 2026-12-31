#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests of the triangular faces of tetrahedra (C3D4: 3 nodes, C3D10: 6 nodes):
# orientation, couplings (RBE2, RBE3) and pre-tension sections
# run with:  python -m pytest tests
#
# coded by abartels
###############################################################################

import os
import re
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(__file__))

from FEM import fem
from src_FEM.main.coupling_constraint import tributary_areas
from src_FEM.main.help_functions import facet_area_vector
from src_FEM.main.read_inp import read_inp, read_blocks, read_model, \
    oriented_faces, ELEMENT_FACES, InputError
from src_FEM.main.structured_mesh import block_3d, tet_mesh
from test_pretension import joint, rotation, F_V, F_A, PHI, K_S, K_P

L, B, H = 2.0, 1.0, 1.0
RP = 9000


def write(tmp_path, text):
    fn = tmp_path/'model.inp'
    fn.write_text(text)
    return str(fn)


def run(tmp_path, text):
    return fem(write(tmp_path, text), str(tmp_path/'out'), return_all=True)


def faces_at(X, conn, etype, inside, first=1):
    # data lines (element, face) of all faces with nodes in the region
    return ''.join('%i, %s\n' % (e+first, s) for e, c in enumerate(conn)
                   for s, loc in ELEMENT_FACES[etype].items()
                   if all(inside(X[c[i]-1]) for i in loc))


def block(nen, coupling, bc, load, nu=0.3):
    # block 2 x 1 x 1, surface END at x=2, reference node at (2, .5, .5)
    X, conn = tet_mesh(*block_3d(0, L, 0, B, 0, H, 3, 2, 2)[:2], nen)
    etype = 'C3D%i' % nen
    text = '*NODE\n'+''.join('%i, %.16g, %.16g, %.16g\n' % (i+1, *x)
                             for i, x in enumerate(X))
    text += '%i, 2., 0.5, 0.5\n' % RP
    text += '*ELEMENT, TYPE=%s, ELSET=ALL\n' % etype
    text += ''.join('%i, %s\n' % (i+1, ', '.join(map(str, c)))
                    for i, c in enumerate(conn))
    text += '*SURFACE, NAME=END, TYPE=ELEMENT\n'
    text += faces_at(X, conn, etype, lambda x: x[0] > L-1e-9)
    text += '*NSET, NSET=LEFT\n'+''.join(
        '%i\n' % (i+1) for i, x in enumerate(X) if x[0] < 1e-9)
    text += '*MATERIAL, NAME=M\n*ELASTIC\n1000., %g\n' % nu
    text += '*SOLID SECTION, ELSET=ALL, MATERIAL=M, FORMULATION=VOIGT\n'
    text += '*COUPLING, CONSTRAINT NAME=C, REF NODE=%i, SURFACE=END\n' % RP
    text += coupling+'*STEP\n*STATIC\n1., 1.\n'+bc+load+'*END STEP\n'
    return X, text


# ------------------------------------------------------------------- faces

@pytest.mark.parametrize('nen', [3, 6])
def test_area_vector(nen):
    X = np.array([[0, 0, 1], [2, 0, 1], [0, 3, 1],
                  [1, 0, 1], [1, 1.5, 1], [0, 1.5, 1]], dtype=float)[:nen]
    assert facet_area_vector(X) == pytest.approx([0, 0, 3.0])
    f = list(range(1, nen+1))
    A = tributary_areas(X, 3, f, [f])
    assert A == pytest.approx([1, 1, 1] if nen == 3 else [0, 0, 0, 1, 1, 1])


@pytest.mark.parametrize('nen', [4, 10])
def test_face_nodes_and_orientation(tmp_path, nen):
    # all faces: mid-side nodes on the edges of the face, normal outwards,
    # closed surface (sum of the area vectors is zero)
    X, conn = tet_mesh(*block_3d(0, 1, 0, 2, 0, 3, 1, 1, 1)[:2], nen)
    text = '*NODE\n'+''.join('%i, %g, %g, %g\n' % (i+1, *x)
                             for i, x in enumerate(X))
    text += '*ELEMENT, TYPE=C3D%i\n' % nen+''.join(
        '%i, %s\n' % (i+1, ', '.join(map(str, c)))
        for i, c in enumerate(conn))
    text += '*SURFACE, NAME=S, TYPE=ELEMENT\n'+''.join(
        '%i, S%i\n' % (e+1, s) for e in range(6) for s in range(1, 5))
    model = read_model(read_blocks(write(tmp_path, text)))
    faces = oriented_faces(model, 'S', {n: n for n in model.nodes}, tet=True)
    for e in range(6):
        Xe = X[conn[e]-1]
        total = np.zeros(3)
        for f in faces[4*e:4*e+4]:
            assert len(f) == (3 if nen == 4 else 6)
            Xf = X[np.array(f)-1]
            a = facet_area_vector(Xf)
            assert a.dot(Xf.mean(axis=0)-Xe.mean(axis=0)) > 0
            total += a
            if nen == 10:
                assert Xf[3:] == pytest.approx(
                    0.5*(Xf[:3]+Xf[[1, 2, 0]]))
        assert total == pytest.approx(np.zeros(3), abs=1e-13)


# --------------------------------------------------------------- couplings

@pytest.mark.parametrize('nen', [4, 10])
def test_rbe3_tension_patch_test(tmp_path, nen):
    # weights int N dA: consistent nodal forces -> homogeneous stress F/A
    bc = '*BOUNDARY\nLEFT, 1, 1\n1, 1, 3\n'
    X, text = block(nen, '*DISTRIBUTING\n', '', '*CLOAD\n%i, 1, 10.\n' % RP)
    top = [i+1 for i, x in enumerate(X) if np.allclose(x, [0, B, 0])][0]
    text = text.replace('*CLOAD', bc+'%i, 3, 3\n*CLOAD' % top)
    res = run(tmp_path, text)
    for el in res['elements']:
        assert np.array(el.statVar[:9]) == \
            pytest.approx([10.0]+[0.0]*8, abs=1e-8)
    assert res['u'][3*len(X)] == pytest.approx(10.0*L/1000)
    f = res['fconstraint'].reshape(-1)[0::3][:len(X)]
    if nen == 10:       # corner nodes of the tetrahedra: no force
        assert f[:36] == pytest.approx(np.zeros(36), abs=1e-10)


@pytest.mark.parametrize('nen', [4, 10])
def test_rbe3_forces_statically_equivalent(tmp_path, nen):
    F, M = np.array([3.0, -1.0, 2.0]), np.array([0.5, 0.2, -0.4])
    load = '*CLOAD\n'+''.join('%i, %i, %g\n' % (RP, d+1, v)
                              for d, v in enumerate([*F, *M]))
    X, text = block(nen, '*DISTRIBUTING\n', '*BOUNDARY\nLEFT, 1, 3\n', load)
    res = run(tmp_path, text)
    f = res['fconstraint'][:3*len(X)].reshape(-1, 3)
    assert f.sum(axis=0) == pytest.approx(F)
    assert np.cross(X-[2.0, 0.5, 0.5], f).sum(axis=0) == pytest.approx(M)
    assert res['freac'][:3*len(X)].reshape(-1, 3).sum(axis=0) == \
        pytest.approx(-F)


@pytest.mark.parametrize('nen', [4, 10])
def test_rbe2_rigid_face(tmp_path, nen):
    # all nodes of the faces (also mid-side nodes) follow the rigid motion
    bc = '*BOUNDARY\nLEFT, 1, 3\n%i, 1, 1, 0.01\n%i, 4, 4, 0.02\n' \
         '%i, 6, 6, -0.03\n' % (RP, RP, RP)
    X, text = block(nen, '*KINEMATIC\n', bc, '')
    res = run(tmp_path, text)
    u = res['u'][:3*len(X)].reshape(-1, 3)
    n = len(X)
    uR = res['u'][3*n:3*n+3]
    th = np.array([res['u'][res['rotdofs'][(n+1, d)]] for d in (4, 5, 6)])
    assert uR[0] == pytest.approx(0.01) and th[2] == pytest.approx(-0.03)
    end = X[:, 0] > L-1e-9
    assert end.sum() == (9 if nen == 4 else 25)
    assert u[end] == pytest.approx(
        uR+np.cross(th, X[end]-[2.0, 0.5, 0.5]), abs=1e-12)


# --------------------------------------------------------------- pretension

def tet_joint(nen, R=np.eye(3), change=None):
    # joint() of test_pretension.py (bolt and clamped parts, nu=0) with
    # tetrahedra, the head is coupled by an element surface
    text = joint(R)
    etype = 'C3D%i' % nen
    m = re.search(r'\*NODE\n(.*?)8001,(.*?)\n(.*?)\*ELEMENT, TYPE=C3D8, '
                  r'ELSET=ALL\n(.*?)\*SURFACE', text, re.S)
    X = np.array([[float(v) for v in line.split(',')[1:]]
                  for line in m[1].strip().split('\n')])
    conn = np.array([[int(v) for v in line.split(',')[1:]]
                     for line in m[4].strip().split('\n')])
    X, tets = tet_mesh(X, conn, nen)
    Z = X @ R                                   # coordinates before rotation
    num = lambda v: ''.join('%i\n' % i for i in v)
    new = '*NODE\n'+''.join('%i, %.15g, %.15g, %.15g\n' % (i+1, *x)
                            for i, x in enumerate(X))
    new += '8001,%s\n%s*ELEMENT, TYPE=%s, ELSET=ALL\n' % (m[2], m[3], etype)
    new += ''.join('%i, %s\n' % (i+1, ', '.join(map(str, c)))
                   for i, c in enumerate(tets))
    text = text[:m.start()]+new+text[m.end()-len('*SURFACE'):]
    top = faces_at(Z, tets, etype, lambda x: x[2] > 4-1e-9)
    text = re.sub(r'NAME=TOP, TYPE=NODE\n.*?\*NSET, NSET=BOTTOM\n.*?\*COUP',
                  'NAME=TOP, TYPE=ELEMENT\n'+top+'*NSET, NSET=BOTTOM\n'
                  + num(i+1 for i, x in enumerate(Z) if x[2] < 1e-9)
                  + '*COUP', text, flags=re.S)
    # bolt: elements 1-24, section z=2 with the faces of the lower elements
    cut = faces_at(Z, tets[:12], etype, lambda x: abs(x[2]-2) < 1e-9)
    assert cut.count('\n') == 2
    if change:
        cut = change(cut)
    text = re.sub(r'NAME=CUT0, TYPE=ELEMENT\n.*?\*PRE',
                  'NAME=CUT0, TYPE=ELEMENT\n'+cut+'*PRE', text, flags=re.S)
    return text


@pytest.mark.parametrize('R', [np.eye(3), rotation()])
@pytest.mark.parametrize('nen', [4, 10])
def test_pretension(tmp_path, nen, R):
    # analytical solution of the parallel springs, see test_pretension.py
    res = run(tmp_path, tet_joint(nen, R))
    (h1, h2, h3) = [h[0] for h in res['pretension']]
    assert not h1['locked'] and h3['locked']
    assert h1['force'] == pytest.approx(F_V, rel=1e-8)
    assert h1['adjustment'] == pytest.approx(F_V*(1/K_S+1/K_P), rel=1e-8)
    assert h2['force'] == pytest.approx(F_V+0.5*PHI*F_A, rel=1e-8)
    assert h3['force'] == pytest.approx(F_V+PHI*F_A, rel=1e-8)
    # homogeneous stress in the bolt (cross section 1)
    n = R @ [0, 0, 1]
    for el in res['elements'][:24]:
        assert np.array(el.statVar[:9]).reshape(3, 3) == pytest.approx(
            (F_V+PHI*F_A)*np.outer(n, n), abs=1e-7)


@pytest.mark.parametrize('nen', [4, 10])
def test_pretension_incomplete(tmp_path, nen):
    text = tet_joint(nen, change=lambda cut: cut.split('\n')[0]+'\n')
    with pytest.raises(InputError, match='1 element faces .* are missing'):
        read_inp(write(tmp_path, text))


def test_pretension_different_faces(tmp_path):
    # x<1: C3D8 above and below the section, x>1: C3D4 above C3D8. Only the
    # face at x<1 is given: the missing cut at x>1 (quadrilateral and two
    # triangles) has to be found by the common nodes
    X, conn, _ = block_3d(0, 2, 0, 1, 0, 2, 2, 1, 2)
    tets = tet_mesh(X, conn[3:])[1]
    text = '*NODE\n'+''.join('%i, %g, %g, %g\n' % (i+1, *x)
                             for i, x in enumerate(X))+'999, 0., 0., 9.\n'
    text += '*ELEMENT, TYPE=C3D8, ELSET=ALL\n'+''.join(
        '%i, %s\n' % (i+1, ', '.join(map(str, c)))
        for i, c in enumerate(conn[:3]))
    text += '*ELEMENT, TYPE=C3D4, ELSET=ALL\n'+''.join(
        '%i, %s\n' % (i+4, ', '.join(map(str, c)))
        for i, c in enumerate(tets))
    text += '*SURFACE, NAME=S, TYPE=ELEMENT\n1, S2\n' \
            '*PRE-TENSION SECTION, NAME=B, SURFACE=S, NODE=999\n' \
            '*MATERIAL, NAME=M\n*ELASTIC\n1., 0.\n' \
            '*SOLID SECTION, ELSET=ALL, MATERIAL=M\n*STEP\n*STATIC\n1., 1.\n' \
            '*BOUNDARY\n1, 1, 3\n*BOLT LOAD, TIGHTENING TIME=1.\nB, 1.\n' \
            '*END STEP\n'
    with pytest.raises(InputError, match='still connected'):
        read_inp(write(tmp_path, text))
