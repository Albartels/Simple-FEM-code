#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests of complete models with tetrahedra (C3D4, C3D10): input file, patch
# test, combination with C3D8, beam, .vtu output, rejected element faces
# run with:  python -m pytest tests
#
# coded by abartels
###############################################################################

import os
import sys

import numpy as np
import pytest
import vtk

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)

from FEM import fem
from src_FEM.element.ansatz_function import TET_EDGES
from src_FEM.main.read_inp import read_inp, InputError
from src_FEM.main.structured_mesh import block_3d, tet_mesh

E, NU = 1000.0, 0.3
A = 1.0e-3*np.array([[1.0, 0.4, -0.3], [0.2, -0.7, 0.5], [0.6, -0.1, 0.8]])


def stress(grad):
    eps = 0.5*(grad+grad.T)
    return E/(1+NU)*(eps+NU/(1-2*NU)*np.trace(eps)*np.eye(3))


def model(X, blocks, bc, form='TENSOR', extra=''):
    # blocks: list of (element type, connectivity)
    s = '*NODE\n'+''.join('%i, %.16g, %.16g, %.16g\n' % (i+1, *x)
                          for i, x in enumerate(X))
    n = 0
    for etype, conn in blocks:
        s += '*ELEMENT, TYPE=%s, ELSET=ALL\n' % etype
        for c in conn:
            n += 1
            s += '%i, %s\n' % (n, ', '.join(map(str, c)))
    s += '*MATERIAL, NAME=M\n*ELASTIC\n%g, %g\n' % (E, NU)
    s += '*SOLID SECTION, ELSET=ALL, MATERIAL=M, FORMULATION=%s\n' % form
    s += extra+'*STEP\n*STATIC\n1., 1.\n*SOLVER CONTROLS\n10, 1e-9\n'
    s += '*BOUNDARY\n'+''.join('%i, %i, %i, %.16g\n' % (nn, d, d, v)
                               for nn, d, v in bc)+'*END STEP\n'
    return s


def run(tmp_path, text):
    fn = tmp_path/'model.inp'
    fn.write_text(text)
    return fem(str(fn), str(tmp_path), return_all=True)


def distorted_block():
    # 2x2x2 cubes on [0,2]^3, the interior node is moved
    X, conn, node = block_3d(0, 2, 0, 2, 0, 2, 2, 2, 2)
    X[node(1, 1, 1)-1] += [0.21, -0.13, 0.17]
    return X, conn


def boundary(X):
    return [i for i, x in enumerate(X) if np.any(x < 1e-9)
            or np.any(x > 2-1e-9)]


def check_patch(res):
    X, u = res['X1'], res['u'].reshape(-1, 3)
    assert u == pytest.approx(X @ A.T, abs=1e-12)
    for el in res['elements']:
        assert np.array(el.statVar[:9]) == \
            pytest.approx(stress(A).reshape(9), abs=1e-8)
    assert sum(el.statVar[9] for el in res['elements']) == pytest.approx(8.0)


@pytest.mark.parametrize('nen', [4, 10])
def test_tet_mesh(nen):
    # positive volumes, conforming, mid-side nodes in the middle of the edges
    X0, conn = distorted_block()
    X, tets = tet_mesh(X0, conn, nen)
    assert tets.shape == (48, nen) and np.array_equal(X[:27], X0)
    V = [np.linalg.det(X[t[1:4]-1]-X[t[0]-1])/6 for t in tets]
    assert min(V) > 0 and sum(V) == pytest.approx(8.0)
    faces = {}
    for t in tets:
        for f in ([0, 1, 2], [0, 1, 3], [1, 2, 3], [0, 2, 3]):
            key = frozenset(t[f])
            faces[key] = faces.get(key, 0)+1
    assert sum(n == 1 for n in faces.values()) == 48     # 24 squares
    assert max(faces.values()) == 2
    if nen == 10:
        assert len(np.unique(X, axis=0)) == len(X)
        for t in tets:
            assert X[t[4:]-1] == pytest.approx(
                0.5*(X[t[TET_EDGES[:, 0]]-1]+X[t[TET_EDGES[:, 1]]-1]))


@pytest.mark.parametrize('form', ['TENSOR', 'VOIGT'])
@pytest.mark.parametrize('nen', [4, 10])
def test_patch(tmp_path, nen, form):
    # linear displacements at the boundary: exact in the interior
    X, tets = tet_mesh(*distorted_block(), nen)
    bc = [(i+1, d+1, X[i] @ A[d]) for i in boundary(X) for d in range(3)]
    assert len(bc) < 3*len(X)
    check_patch(run(tmp_path, model(X, [('C3D%i' % nen, tets)], bc, form)))


def test_patch_mixed_with_hexahedra(tmp_path, capsys):
    # C3D4 (x<1) and C3D8 (x>1) with common nodes
    X, conn = distorted_block()
    left = np.arange(len(conn)) % 2 == 0
    _, tets = tet_mesh(X, conn[left])
    bc = [(i+1, d+1, X[i] @ A[d]) for i in boundary(X) for d in range(3)]
    check_patch(run(tmp_path, model(X, [('C3D4', tets),
                                        ('C3D8', conn[~left])], bc)))
    assert 'Warning: C3D10' not in capsys.readouterr().out


def test_warning_not_conforming(tmp_path, capsys):
    # C3D10 and C3D8 with common nodes: gaps between the corner nodes
    X, conn = distorted_block()
    left = np.arange(len(conn)) % 2 == 0
    X, tets = tet_mesh(X, conn[left], 10)
    fn = tmp_path/'model.inp'
    fn.write_text(model(X, [('C3D10', tets), ('C3D8', conn[~left])],
                        [(1, 1, 0.0)]))
    read_inp(str(fn))
    assert 'Warning: C3D10 elements share 9 nodes' in capsys.readouterr().out


def test_uniaxial_tension_body_force(tmp_path):
    # C3D10, bar under its own weight b: u_x = b (L x - x^2/2)/E, nu=0,
    # quadratic -> exact at the nodes; reaction force = weight
    X, tets = tet_mesh(*block_3d(0, 2, 0, 1, 0, 1, 2, 1, 1)[:2], 10)
    bc = [(i+1, d, 0.0) for i, x in enumerate(X)
          for d in ([1, 2, 3] if x[0] < 1e-9 else [2, 3])]
    text = model(X, [('C3D10', tets)], bc).replace(
        '%g, %g\n*SOLID' % (E, NU), '%g, 0.\n*SOLID' % E).replace(
        '*END STEP', '*DLOAD\nALL, BX, 3.\n*END STEP')
    res = run(tmp_path, text)
    x = X[:, 0]
    assert res['u'][0::3] == pytest.approx(3.0*(2*x-x**2/2)/E, abs=1e-12)
    assert np.sum(res['freac'][0::3]) == pytest.approx(-6.0)


def test_beam_example(tmp_path):
    # values see header of the example, .vtu output
    fn = os.path.join(ROOT, 'examples', 'beam_tet10_3d.inp')
    res = fem(fn, str(tmp_path), return_all=True)
    end = res['X1'][:, 0] > 4.99
    F = -np.sum(res['freac'][1::3][end])
    assert F == pytest.approx(0.01271, abs=1e-5)
    assert F == pytest.approx(0.01240, rel=0.03)         # beam theory
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(str(tmp_path/'beam_tet10_3d_1.vtu'))
    r.Update()
    grid = r.GetOutput()
    assert grid.GetNumberOfCells() == 60
    # the shape functions of vtk have to give the same mid-side nodes
    for c in range(60):
        cell = grid.GetCell(c)
        assert grid.GetCellType(c) == vtk.VTK_QUADRATIC_TETRA
        P = np.array([cell.GetPoints().GetPoint(i) for i in range(10)])
        pc = np.array(cell.GetParametricCoords()).reshape(10, 3)
        L = np.c_[1-pc.sum(axis=1), pc]
        assert P == pytest.approx(L @ P[:4], abs=1e-6)
    vol = grid.GetCellData().GetArray('Volume_Element')
    assert sum(vol.GetValue(c) for c in range(60)) == pytest.approx(1.25)


def test_vtu_linear_tetrahedron(tmp_path):
    X, tets = tet_mesh(*distorted_block())
    run(tmp_path, model(X, [('C3D4', tets)], [
        (i+1, d+1, 0.0) for i in boundary(X) for d in range(3)]))
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(str(tmp_path/'model_1.vtu'))
    r.Update()
    assert {r.GetOutput().GetCellType(c) for c in range(48)} == \
        {vtk.VTK_TETRA}


@pytest.mark.parametrize('nen', [4, 10])
def test_rigid_contact_node_surface(tmp_path, nen):
    # contact with a rigid plane via a node surface: block pressed down
    X, tets = tet_mesh(*distorted_block(), nen)
    top = [i+1 for i, x in enumerate(X) if x[2] > 2-1e-9]
    bottom = [i+1 for i, x in enumerate(X) if x[2] < 1e-9]
    bc = [(n, d, -0.02 if d == 3 else 0.0) for n in top for d in (1, 2, 3)]
    extra = ('*NSET, NSET=BOT\n'+''.join('%i\n' % n for n in bottom)
             + '*SURFACE, NAME=SL, TYPE=NODE\nBOT\n'
             '*RIGID SURFACE, NAME=PLANE, TYPE=PLANE\n0., 0., 0.\n'
             '0., 0., 1.\n*CONTACT PAIR, PENALTY=1e6\nSL, PLANE\n')
    res = run(tmp_path, model(X, [('C3D%i' % nen, tets)], bc, extra=extra))
    fc = np.sum(res['fcont'][2::3])
    assert np.sum(res['freac'][2::3]) == pytest.approx(-fc, rel=1e-8)
    # between uniaxial stress and laterally constrained compression
    assert E*0.01*4 < fc < stress(np.diag([0, 0, 0.01]))[2, 2]*4


SURF = '*SURFACE, NAME=S, TYPE=ELEMENT\nT1, S1\n' \
       '*SURFACE, NAME=N, TYPE=NODE\n8\n'


@pytest.mark.parametrize('nen', [4, 10])
@pytest.mark.parametrize('text', [
    '*TIE, NAME=T\nN, S\n',
    '*COUPLING, CONSTRAINT NAME=C, REF NODE=999, SURFACE=S\n*KINEMATIC\n',
    '*CONTACT PAIR, PENALTY=1e3\nN, S\n',
    '*CONTACT PAIR, PENALTY=1e3, TYPE=SURFACE TO SURFACE\nS, S\n',
    '*PRE-TENSION SECTION, NAME=B, SURFACE=S, NODE=999\n'])
def test_faces_not_available(tmp_path, nen, text):
    # clear message instead of wrong results
    X, tets = tet_mesh(*distorted_block(), nen)
    extra = '*NODE\n999, 0., 0., 5.\n*ELSET, ELSET=T1\n1\n'+SURF+text
    s = model(X, [('C3D%i' % nen, tets)], [(1, 1, 0.0)], extra=extra)
    if 'PRE-TENSION' in text:
        s = s.replace('*END STEP', '*BOLT LOAD, TIGHTENING TIME=1.\nB, 1.\n*END STEP')
    fn = tmp_path/'model.inp'
    fn.write_text(s)
    with pytest.raises(InputError, match='faces of tetrahedra .*C3D%i' % nen):
        read_inp(str(fn))


def test_pretension_section_next_to_tetrahedra(tmp_path):
    # the surface consists of C3D8 faces, but the section also cuts C3D4
    X, conn = distorted_block()
    left = np.arange(len(conn)) % 2 == 0
    _, tets = tet_mesh(X, conn[left])
    extra = '*NODE\n999, 0., 0., 5.\n*SURFACE, NAME=S, TYPE=ELEMENT\n' \
            '25, S2\n26, S2\n' \
            '*PRE-TENSION SECTION, NAME=B, SURFACE=S, NODE=999\n'
    # interior node back in the plane of the section
    X = np.array(X)
    X[13] = 1.0
    s = model(X, [('C3D4', tets), ('C3D8', conn[~left])], [(1, 1, 0.0)],
              extra=extra)
    fn = tmp_path/'model.inp'
    fn.write_text(s.replace('*END STEP', '*BOLT LOAD, TIGHTENING TIME=1.\nB, 1.\n*END STEP'))
    with pytest.raises(InputError, match='C3D4.* at the section'):
        read_inp(str(fn))


def test_wrong_number_of_nodes(tmp_path):
    X, tets = tet_mesh(*distorted_block())
    fn = tmp_path/'model.inp'
    fn.write_text(model(X, [('C3D10', tets)], [(1, 1, 0.0)]))
    with pytest.raises(InputError, match='C3D10 needs 10 nodes'):
        read_inp(str(fn))
