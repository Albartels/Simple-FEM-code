#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for the springs: T3D2 elements with the material law *HERTZ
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
from src_FEM.element.element_spring import element_spring
from src_FEM.element.hertz_material import hertz_material
from src_FEM.main.read_inp import read_inp, InputError
from src_FEM.main.structs import mat_param
from src_FEM.main.output_vtk import spring_force

EXAMPLES = os.path.join(os.path.dirname(__file__), '..', 'examples')
K = 5.0e5


def write(tmp_path, text):
    fn = tmp_path/'model.inp'
    fn.write_text(text)
    return str(fn)


def run(tmp_path, text):
    return fem(write(tmp_path, text), str(tmp_path), return_all=True)


# ------------------------------------------------------------- material law

def test_material_law():
    assert hertz_material(0.003, 0.001, K) == pytest.approx(
        (K*0.004**1.5, 1.5*K*0.004**0.5))
    # only the sum delta+delta_0 counts, no tension
    assert hertz_material(0.005, -0.001, K) == hertz_material(0.004, 0., K)
    assert hertz_material(-0.001, 0.001, K) == (0., 0.)
    assert hertz_material(-0.002, 0.001, K) == (0., 0.)
    # n=1: linear
    assert hertz_material(0.002, 0., 100., 1.) == pytest.approx((0.2, 100.))


# ------------------------------------------------------------------ element

X = np.array([[1., 2., 3.], [2., 4., 5.]])              # L = 3
T = (X[1]-X[0])/3.


def spring(ue, delta_0):
    mat = mat_param()
    mat.Parameter = [delta_0, K, 1.5]
    sv = [0]*12
    fvol, fdyn, fint, Ke = element_spring(0, 3, 3, 2, 1, 12, mat,
                                          np.ones(3), X.T.tolist(), ue, sv,
                                          sv)
    assert not fvol.any() and not fdyn.any()
    return fint, Ke, sv


def test_element_force_and_tangent():
    ue = np.random.default_rng(2).normal(size=(3, 2))*1e-3
    delta = -T.dot(ue[:, 1]-ue[:, 0])
    fint, Ke, sv = spring(ue, 0.01)
    F = K*(delta+0.01)**1.5
    # compression pushes the nodes apart
    assert fint == pytest.approx(np.concatenate([-F*T, F*T]))
    assert sv[10] == pytest.approx(-F)
    assert sv[11] == pytest.approx(delta+0.01)
    # K = -d fint/du
    h = 1e-7
    for i in range(6):
        du = np.zeros(6)
        du[i] = h
        du = du.reshape(3, 2, order='F')
        num = -(spring(ue+du, 0.01)[0]-spring(ue-du, 0.01)[0])/(2.*h)
        assert Ke[:, i] == pytest.approx(num, abs=1e-6*np.abs(Ke).max())


def test_open_spring():
    fint, Ke, sv = spring(np.zeros((3, 2)), -0.01)
    assert not fint.any()
    assert sv[10] == 0. and sv[11] == pytest.approx(-0.01)
    # only the small numerical stiffness in the tangent
    assert 0. < np.abs(Ke).max() < 1e-2*np.abs(
        spring(np.zeros((3, 2)), 0.01)[1]).max()


# ------------------------------------------------------ systems of springs

def pair(delta_0, load, law='', steps=1, amplitude=None):
    # node 2 between two opposite springs, load in direction x
    text = ('*NODE\n1, 0, 0, 0\n2, 5, 0, 0\n3, 10, 0, 0\n'
            '*ELEMENT, TYPE=T3D2, ELSET=S\n1, 1, 2\n2, 2, 3\n'
            '*MATERIAL, NAME=B\n*HERTZ\n%r, %r%s\n'
            '*SOLID SECTION, ELSET=S, MATERIAL=B\n'
            '*BOUNDARY\n1, 1, 3\n3, 1, 3\n2, 2, 3\n' % (delta_0, K, law))
    if amplitude:
        text += '*AMPLITUDE, NAME=A\n%s\n' % amplitude
    return text+('*STEP\n*STATIC\n%r, 1.\n*SOLVER CONTROLS\n30, 1e-7\n'
                 '*CLOAD\n2, 1, %r\n*END STEP\n' % (1./steps, load))


def bisect(f, a, b):
    for _ in range(200):
        m = 0.5*(a+b)
        a, b = (m, b) if f(m) < 0. else (a, m)
    return a


@pytest.mark.parametrize('load', [50., 400., 2000., -400.])
def test_preloaded_pair(tmp_path, capsys, load):
    d0 = 0.005
    pos = lambda d: max(d, 0.)**1.5
    u = bisect(lambda s: K*(pos(d0+s)-pos(d0-s))-load, -1., 1.)
    res = run(tmp_path, pair(d0, load))
    assert res['u'][3] == pytest.approx(u, rel=1e-8)
    F = [-el.statVar[10] for el in res['elements']]
    # node 2 moves towards node 3 for load > 0
    assert F == pytest.approx([K*pos(d0-u), K*pos(d0+u)], rel=1e-7, abs=1e-6)
    assert 'no convergence' not in capsys.readouterr().out


@pytest.mark.parametrize('d0', [0., -0.02])
def test_without_preload_and_load_reversal(tmp_path, capsys, d0):
    # clearance: u = +/- (|d0| + (P/k)^(2/3)); the load changes its sign from
    # one increment to the next, node 2 is only held by the springs
    P = 500.
    u = -d0+(P/K)**(2./3.)
    res = run(tmp_path, pair(d0, P))
    assert res['u'][3] == pytest.approx(u, rel=1e-8)
    res = run(tmp_path, pair(d0, P, steps=2,
                             amplitude='0., 1., 0.5, 1., 1., -1.'))
    assert res['u'][3] == pytest.approx(-u, rel=1e-8)
    assert 'no convergence' not in capsys.readouterr().out


def test_linear_exponent(tmp_path):
    # preloaded linear springs, both closed: stiffness 2 k
    res = run(tmp_path, pair(0.005, 1000., law=', 1.'))
    assert res['u'][3] == pytest.approx(1000./(2.*K))


def test_example_ball_springs(tmp_path, capsys):
    # blocks, couplings and springs: equilibrium in the last increment
    res = fem(os.path.join(EXAMPLES, 'ball_springs_3d.inp'), str(tmp_path),
              return_all=True)
    out = capsys.readouterr().out
    assert 'no convergence' not in out and 'nearly singular' not in out
    assert 'S P R I N G S' in out
    N = [el.statVar[10] for el in res['elements'][-2:]]
    assert N == pytest.approx([0., -1000.*np.sqrt(2.)], abs=1e-4)
    r = res['freac'].reshape(-1, 3).sum(axis=0)
    assert r == pytest.approx([-1000., 0., 0.], abs=1e-4)
    # softer than with rigid blocks
    assert 0.0212 < np.max(res['u'][0::3]) < 0.03
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(tmp_path/'ball_springs_3d_4.vtu'))
    reader.Update()
    a = reader.GetOutput().GetCellData().GetArray('Axial_Force')
    assert a.GetValue(0) == 0.
    assert a.GetValue(73) == pytest.approx(N[1])
    # force vector on the second node: 1000 N in x, contact angle 45 degrees
    f = reader.GetOutput().GetCellData().GetArray('Spring_Force')
    assert f.GetNumberOfTuples() == len(res['elements'])
    assert f.GetTuple3(0) == (0., 0., 0.)
    assert f.GetTuple3(73) == pytest.approx([-1000., 0., 1000.], abs=1e-4)


def test_spring_force_vector():
    # vector from the axial force = element force on the second node
    class El:
        Xe = [[1., 3.], [2., 1.], [0., 2.]]
        statVar = [0.]*12
    class Mat:
        Parameter = [0.01, 2.0e5, 1.5]
    ue = np.array([[0.002, -0.01], [0., 0.004], [0.001, -0.003]])
    f = element_spring(0, 3, 3, 2, 1, 12, Mat, np.zeros(3), El.Xe, ue,
                       El.statVar, [0.]*12)[2]
    assert np.linalg.norm(f) > 1.
    assert spring_force(El) == pytest.approx(f[3:])
    assert spring_force(El) == pytest.approx(-f[:3])


# -------------------------------------------------------------------- input

@pytest.mark.parametrize('old,new,msg', [
    ('0.005, 500000.0', '0.005', 'delta_0, k'),
    ('0.005, 500000.0', '0.005, 0.', 'positive'),
    ('0.005, 500000.0', '0.005, 1., 0.5', '>= 1'),
    ('*HERTZ', '*ELASTIC\n1000.\n*HERTZ', 'only one of'),
    ('TYPE=T3D2', 'TYPE=T1D2', 'only possible for T3D2'),
])
def test_input_errors(tmp_path, old, new, msg):
    text = pair(0.005, 1.)
    assert old in text
    with pytest.raises(InputError, match=msg):
        read_inp(write(tmp_path, text.replace(old, new)))
