#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for the groove springs (*HERTZ, TYPE=GROOVE): contact angle follows
# the displacements
#
# coded by abartels
###############################################################################

import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

pytest.importorskip('scipy')

from FEM import fem
from src_FEM.element.element_spring_groove import element_spring_groove, \
    groove_direction
from src_FEM.main.output_vtk import spring_force
from src_FEM.main.read_inp import read_inp, InputError
from src_FEM.main.structs import mat_param

K = 335000.
A0 = 0.42
GROOVE = [0., 0., 0., 0., 0., 1., 17.]
R, D = 22.5, 10.5                     # pitch radius, ball diameter


def frame(i):
    """Ball i of a ball screw: centre, radial direction and direction b,
    which is perpendicular to the radius and to the groove."""
    phi = np.radians(26.5*i)
    gamma = np.arctan(GROOVE[6]/2/np.pi/R)
    er = np.array([np.cos(phi), np.sin(phi), 0.])
    et = np.array([-np.sin(phi), np.cos(phi), 0.])
    b = np.cos(gamma)*np.array([0., 0., 1.])-np.sin(gamma)*et
    return R*er+[0., 0., GROOVE[6]*phi/2/np.pi], er, b


def ball(i, a0=A0):
    """Centres of curvature of both grooves for a contact angle of 45 deg."""
    M, er, b = frame(i)
    h = a0/2*(er+b)/np.sqrt(2.)
    return np.array([M+h, M-h]), er, b


def spring(X, ue, delta_0=0., groove=GROOVE):
    mat = mat_param()
    mat.Parameter = [delta_0, K, 1.5]+list(groove)
    sv = [0.]*15
    r = element_spring_groove(0, 3, 3, 2, 1, 15, mat, np.zeros(3),
                              X.T.tolist(), ue, sv, sv)
    return r[2], r[3], sv


def test_groove_direction():
    for i in (0, 20, 66):
        M, er, b = frame(i)
        s = np.cross(b, er)
        assert groove_direction(M, GROOVE) == pytest.approx(s)
    # lead 0: circle around the axis
    assert groove_direction([2., 0., 7.], GROOVE[:6]+[0.]) == pytest.approx(
        [0., 1., 0.])


def test_hand_calculation():
    # piston moves 0.07 mm perpendicular to the groove, no radial motion:
    # A^2 = (A0 cos45)^2+(A0 sin45+0.07)^2
    X, er, b = ball(5)
    ue = np.column_stack([np.zeros(3), -0.07*b])
    fint, _, sv = spring(X, ue)
    c = A0/np.sqrt(2.)
    A = np.hypot(c, c+0.07)
    F = K*(A-A0)**1.5
    f2 = fint[3:]                      # force on the piston
    assert np.linalg.norm(f2) == pytest.approx(F)
    assert np.degrees(np.arctan2(f2.dot(b), f2.dot(er))) == pytest.approx(
        np.degrees(np.arctan2(c+0.07, c)))
    assert fint[:3] == pytest.approx(-f2)
    assert sv[10] == pytest.approx(-F) and sv[12:15] == pytest.approx(f2)


def test_no_force_along_the_groove():
    X, er, b = ball(12)
    s = np.cross(b, er)
    fint, _, _ = spring(X, np.column_stack([np.zeros(3), 0.3*s]))
    assert np.abs(fint).max() < 1e-6
    u = np.random.default_rng(1).normal(size=(3, 2))*0.02
    assert abs(spring(X, u, 0.05)[0][3:].dot(s)) < 1e-8


def test_tangent_is_consistent():
    X, _, _ = ball(30)
    u = np.random.default_rng(3).normal(size=(3, 2))*0.02
    _, Ke, _ = spring(X, u, 0.05)
    assert Ke == pytest.approx(Ke.T)
    h = 1e-7
    for i in range(6):
        d = np.zeros(6)
        d[i] = h
        d = d.reshape(3, 2, order='F')
        num = -(spring(X, u+d, 0.05)[0]-spring(X, u-d, 0.05)[0])/2/h
        assert Ke[:, i] == pytest.approx(num, abs=1e-5*np.abs(Ke).max())


def test_limit_of_wide_grooves():
    # large groove radius: the angle stays constant, same result as *HERTZ
    from src_FEM.element.element_spring import element_spring
    X, er, b = ball(7, a0=999.*D)
    M, t = frame(7)[0], (er+b)/np.sqrt(2.)
    Y = np.array([M-D/2*t, M+D/2*t])            # contact points
    u = np.column_stack([np.zeros(3), -0.05*b-0.02*er])
    mat = mat_param()
    mat.Parameter = [0., K, 1.5]
    sv = [0.]*15
    alt = element_spring(0, 3, 3, 2, 1, 15, mat, np.zeros(3), Y.T.tolist(),
                         u, sv, sv)[2]
    assert spring(X, u)[0] == pytest.approx(alt, rel=1e-4, abs=1.)


def model(tmp_path, groove='0, 0, 0, 0, 0, 1, 0', typ='GROOVE'):
    c = A0/np.sqrt(2.)/2.
    fn = tmp_path/'m.inp'
    fn.write_text(
        '*NODE\n1, %.12g, 0, %.12g\n2, %.12g, 0, %.12g\n'
        '*ELEMENT, TYPE=T3D2, ELSET=S\n1, 1, 2\n'
        '*MATERIAL, NAME=B\n*HERTZ, TYPE=%s\n0.001, %r\n%s\n'
        '*SOLID SECTION, ELSET=S, MATERIAL=B\n'
        '*BOUNDARY\n1, 1, 3\n2, 1, 2\n'
        '*STEP\n*STATIC\n1., 1.\n*SOLVER CONTROLS\n40, 1e-6\n'
        '*CLOAD\n2, 3, -3000.\n*END STEP\n'
        % (22.5+c, c, 22.5-c, -c, typ, K, groove))
    return str(fn)


def test_complete_calculation(tmp_path):
    # ball bearing groove, axial load 3000 N, no radial motion
    res = fem(model(tmp_path), str(tmp_path), return_all=True)
    v = -np.ravel(res['u'])[5]
    c = A0/np.sqrt(2.)
    A = np.hypot(c, c+v)
    F = K*(A-A0+0.001)**1.5
    assert F*(c+v)/A == pytest.approx(3000., rel=1e-6)
    el = res['elements'][0]
    assert el.mat.Element_type == 5
    assert spring_force(el)[2] == pytest.approx(3000., rel=1e-6)


@pytest.mark.parametrize('kw, text', [
    (dict(groove='0, 0, 0, 0, 0, 1'), '7 values'),
    (dict(groove='0, 0, 0, 0, 0, 0, 17'), '7 values'),
    (dict(typ='ARC'), 'unknown'),
    (dict(typ='FIXED'), 'one data line')])
def test_input_errors(tmp_path, kw, text):
    with pytest.raises(InputError, match=text):
        read_inp(model(tmp_path, **kw))
