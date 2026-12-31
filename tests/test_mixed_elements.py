#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for the truss element T3D2 and the combination of element types
# (T3D2 + C3D8) in one model
# run with:  python -m pytest tests
#
# coded by abartels
###############################################################################

import os
import sys

import numpy as np
import pytest
import vtk

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from FEM import fem
from src_FEM.element.element_truss import element_truss
from src_FEM.main.read_inp import read_inp, InputError
from src_FEM.main.structs import mat_param
from src_FEM.main.structured_mesh import block_3d

EXAMPLES = os.path.join(os.path.dirname(__file__), '..', 'examples')


def write(tmp_path, text):
    fn = tmp_path/'model.inp'
    fn.write_text(text)
    return str(fn)


def example(tmp_path, name):
    return fem(os.path.join(EXAMPLES, name), str(tmp_path), return_all=True)


def read_vtu(fn):
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(str(fn))
    r.Update()
    return r.GetOutput()


# ---------------------------------------------------------------- element

def truss(X, ue, b=(0., 0., 0.), E=1000., A=2.):
    mat = mat_param()
    mat.Parameter = [E, A]
    sv = [0]*12
    res = element_truss(0, 3, 3, 2, 1, 12, mat, np.array(b),
                        np.array(X, float).T.tolist(), ue, sv, sv)
    return res, np.array(sv, float)


def test_truss_element_arbitrary_direction():
    X = np.array([[1., 2., 3.], [2., 4., 5.]])          # L = 3
    t = (X[1]-X[0])/3.
    ue = np.random.default_rng(1).normal(size=(3, 2))*1e-3
    (fvol, fdyn, fint, K), sv = truss(X, ue, b=(1., 2., 3.))
    N = 1000.*2.*t.dot(ue[:, 1]-ue[:, 0])/3.
    assert fint == pytest.approx(np.concatenate([N*t, -N*t]), abs=1e-12)
    # tangent consistent with internal force, r = -K u
    assert K.dot(ue.reshape(-1, order='F')) == pytest.approx(-fint, abs=1e-12)
    assert np.linalg.matrix_rank(K, tol=1e-9) == 1
    # body force: half of b*A*L per node, state variables
    assert fvol == pytest.approx(np.tile([3., 6., 9.], 2))
    assert sv[:9].reshape(3, 3) == pytest.approx(N/2.*np.outer(t, t))
    assert sv[9] == pytest.approx(6.)
    assert sv[10] == pytest.approx(N)


def test_tripod(tmp_path):
    res = example(tmp_path, 'truss_3d.inp')
    EA = 210000.*100.
    assert res['u'][9:12] == pytest.approx(
        [5000.*5./(EA*0.54), 0., -20000.*5./(EA*1.92)], abs=1e-12)
    assert np.sum(res['freac'][0::3]) == pytest.approx(-5000.)
    assert np.sum(res['freac'][2::3]) == pytest.approx(20000.)


# ---------------------------------------------------------------- T3D2 + C3D8

def test_reinforced_block(tmp_path):
    res = example(tmp_path, 'reinforced_block_3d.inp')
    X, u = res['X1'], res['u'].reshape(-1, 3)
    assert u == pytest.approx(np.outer(X[:, 0]*1e-3, [1., 0., 0.]), abs=1e-12)
    for el in res['elements']:
        sig = np.zeros(9)
        sig[0] = 200. if el.nen == 2 else 30.
        assert np.array(el.statVar[:9]) == pytest.approx(sig, abs=1e-8)
        assert el.statVar[9] == pytest.approx(0.01 if el.nen == 2 else 1.)
    right = X[:, 0] > 3.9
    assert np.sum(res['freac'][0::3][right]) == pytest.approx(38.)


def test_vtu_cell_types(tmp_path):
    example(tmp_path, 'reinforced_block_3d.inp')
    grid = read_vtu(tmp_path/'reinforced_block_3d_2.vtu')
    types = [grid.GetCellType(i) for i in range(grid.GetNumberOfCells())]
    assert types == [vtk.VTK_HEXAHEDRON]*4+[vtk.VTK_LINE]*16
    ids = grid.GetCell(4).GetPointIds()
    assert [ids.GetId(i) for i in range(2)] == [0, 1]
    assert grid.GetCellData().GetArray('Sigma').GetTuple9(4)[0] == \
        pytest.approx(200.)
    assert grid.GetCellData().GetArray('Volume_Element').GetValue(4) == \
        pytest.approx(0.01)


def mixed_model(trusses_first=False, section='ONE', area='0.05', extra=''):
    # patch test: distorted block of 2x2x2 elements, linear displacement
    # field prescribed at all nodes of the surface, the inner node is free;
    # a straight diagonal bar (two trusses) passes through the inner node
    # (its forces are in equilibrium there)
    X, conn, node = block_3d(0, 2, 0, 2, 0, 2, 2, 2, 2)
    free = node(1, 1, 1)
    X[free-1] += [0.1, 0.05, -0.1]
    X[node(2, 2, 2)-1] = 2.0*X[free-1]
    H = np.array([[1., .3, .2], [-.4, -.5, .1], [.2, .6, .7]])*1e-3
    solid = '*ELEMENT, TYPE=C3D8, ELSET=SOLID\n'+''.join(
        '%d, %s\n' % (i+1, ', '.join(map(str, c)))
        for i, c in enumerate(conn))
    truss = '*ELEMENT, TYPE=T3D2, ELSET=TRUSS\n10, %d, %d\n11, %d, %d\n' % (
        node(0, 0, 0), free, free, node(2, 2, 2))
    text = '*NODE\n'+''.join('%d, %r, %r, %r\n' % (i+1, *map(float, x))
                             for i, x in enumerate(X))
    text += truss+solid if trusses_first else solid+truss
    text += '*ELSET, ELSET=ONE\nSOLID, TRUSS\n*MATERIAL, NAME=M\n*ELASTIC\n'
    text += '1000., 0.3\n'
    if section == 'ONE':
        text += '*SOLID SECTION, ELSET=ONE, MATERIAL=M\n%s\n' % area
    else:
        text += ('*SOLID SECTION, ELSET=SOLID, MATERIAL=M\n'
                 '*SOLID SECTION, ELSET=TRUSS, MATERIAL=M\n%s\n' % area)
    text += '*STEP\n*STATIC\n1., 1.\n'+extra+'*BOUNDARY\n'
    for i, x in enumerate(X):
        if i+1 != free:
            for d in range(3):
                text += '%d, %d, %d, %r\n' % (i+1, d+1, d+1,
                                              float(H[d].dot(x)))
    return text+'*END STEP\n', X, H


@pytest.mark.parametrize('first', [False, True])
@pytest.mark.parametrize('section', ['ONE', 'TWO'])
def test_linear_field_mixed_mesh(tmp_path, first, section):
    # independent of the element order and of the section definition: exact
    # displacements, strain t.H.t in every truss, constant block stress
    text, X, H = mixed_model(first, section)
    res = fem(write(tmp_path, text), str(tmp_path), return_all=True)
    assert res['u'].reshape(-1, 3) == pytest.approx(X.dot(H.T), abs=1e-14)
    eps = 0.5*(H+H.T)
    mu, la = 1000./2.6, 300./(1.3*0.4)
    sig = 2.*mu*eps+la*np.trace(eps)*np.eye(3)
    assert [el.nen for el in res['elements']] == \
        ([2]*2+[8]*8 if first else [8]*8+[2]*2)
    for el in res['elements']:
        s = np.array(el.statVar[:9]).reshape(3, 3)
        if el.nen == 8:
            assert s == pytest.approx(sig, abs=1e-10)
        else:
            d = X[el.cn[1]-1]-X[el.cn[0]-1]
            t = d/np.linalg.norm(d)
            assert s == pytest.approx(1000.*t.dot(H).dot(t)*np.outer(t, t),
                                      abs=1e-10)
        # material number of the output: number of the section
        assert el.mat.Mat_number == (1 if section == 'ONE' or el.nen == 8
                                     else 2)


# ---------------------------------------------------------------- input

def test_different_dimensions_not_possible(tmp_path):
    text = mixed_model()[0].replace('TYPE=T3D2', 'TYPE=T1D2')
    with pytest.raises(InputError, match='different dimension'):
        read_inp(write(tmp_path, text))


@pytest.mark.parametrize('area,msg', [('** none', 'cross section area'),
                                      ('0.', 'positive')])
def test_truss_needs_area(tmp_path, area, msg):
    with pytest.raises(InputError, match=msg):
        read_inp(write(tmp_path, mixed_model(area=area)[0]))


def test_dload_input(tmp_path):
    # rows of b_vec: elements 1-8 (SOLID), 10 and 11 (TRUSS); the element
    # numbers of the input file are renumbered, loads are summed up
    extra = ('*DLOAD\nTRUSS, BX, 1.\nONE, BZ, 2.\n11, BX, 4.\n'
             '*DLOAD\nSOLID, BY, 3.\n')
    b = np.array([[0., 3., 2.]]*8+[[1., 0., 2.], [5., 0., 2.]])
    text = mixed_model(extra=extra)[0]
    assert np.array_equal(read_inp(write(tmp_path, text))[18], b)
    text = mixed_model(trusses_first=True, extra=extra)[0]
    assert np.array_equal(read_inp(write(tmp_path, text))[18],
                          np.vstack([b[8:], b[:8]]))
    # an element which is twice in the element set is loaded once
    text = mixed_model(extra='*DLOAD\nTWICE, BX, 1.\n')[0].replace(
        '*MATERIAL', '*ELSET, ELSET=TWICE\n1, SOLID\n*MATERIAL')
    assert np.array_equal(read_inp(write(tmp_path, text))[18][:, 0],
                          [1.]*8+[0.]*2)


@pytest.mark.parametrize('elset,force', [('SOLID', 4.), ('BARS', 0.16),
                                         ('ALL', 4.16), ('2', 1.)])
def test_dload_only_on_elset(tmp_path, elset, force):
    # reinforced block: volume of the block 4, of the bars 4*4*0.01
    with open(os.path.join(EXAMPLES, 'reinforced_block_3d.inp')) as f:
        text = f.read()
    text = text.replace('*MATERIAL, NAME=CONCRETE',
                        '*ELSET, ELSET=SOLID\nBLOCK\n*ELSET, ELSET=ALL\n'
                        'BLOCK, BARS\n*MATERIAL, NAME=CONCRETE')
    text = text.replace('*END STEP', '*DLOAD\n%s, BZ, -10.\n*END STEP'
                        % elset)
    res = fem(write(tmp_path, text), str(tmp_path), return_all=True)
    # only the nodes of the loaded elements carry a volume force
    grid = read_vtu(tmp_path/'model_2.vtu')
    fvol = grid.GetPointData().GetArray('F_vol')
    fz = np.array([fvol.GetTuple3(i)[2] for i in range(res['nnp'])])
    assert fz.sum() == pytest.approx(-10.*force)
    if elset == '2':
        X = res['X1'][:, 0]
        assert np.array_equal(fz != 0., (X > 0.5) & (X < 2.5))


def test_warning_nearly_singular(tmp_path, capsys):
    # node 4 lies (up to round-off) in the plane of its three trusses
    text = ('*NODE\n1, 0, 0, 0\n2, 1, .3, .1\n3, .2, 1, .7\n4, %s\n'
            '*ELEMENT, TYPE=T3D2, ELSET=T\n1, 1, 4\n2, 2, 4\n3, 3, 4\n'
            '*MATERIAL, NAME=M\n*ELASTIC\n1000.\n'
            '*SOLID SECTION, ELSET=T, MATERIAL=M\n2.\n'
            '*BOUNDARY\n1, 1, 3\n2, 1, 3\n3, 1, 3\n'
            '*STEP\n*STATIC\n1., 1.\n*CLOAD\n4, 1, 1.\n*END STEP\n')
    fem(write(tmp_path, text % '.5, .5, 2.'), str(tmp_path))
    assert 'nearly singular' not in capsys.readouterr().out
    # singularity found by the solver, or warning and no convergence
    with pytest.raises(SystemExit) as e:
        fem(write(tmp_path, text % '.38, .49, .31'), str(tmp_path))
    assert 'singular' in str(e.value) or \
        'nearly singular' in capsys.readouterr().out
