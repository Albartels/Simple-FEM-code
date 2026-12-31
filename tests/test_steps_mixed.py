#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for several steps and automatic incrementation together with the 3d
# surface-to-surface (mortar) contact, springs and combined element types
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
sys.path.insert(0, os.path.dirname(__file__))

from src_FEM.contact.friction import SLIP
from test_contact_nts3d import two_blocks, run
from test_springs import pair, bisect, K

S2S = ', TYPE=SURFACE TO SURFACE'
GAP = 0.005


###############################################################################
# mortar contact with friction, displacement of the upper block prescribed
###############################################################################
def mortar_steps(steps, mu=0.3):
    # steps: list of (number of increments, (ux, uy, uz) at the end of step);
    # the upper block is smaller than the lower one, initial gap GAP
    text, gA, gB = two_blocks(
        (2, 2, 1), (1, 1, 1), penalty=1e4, load='displacement', ctype=S2S,
        x_upper=((0.2, 0.2, 1+GAP), (0.7, 0.7, 1.5+GAP)),
        friction='%g' % mu if mu else '')
    text = text[:text.index('*STEP')]
    for (inc, v) in steps:
        text += '*STEP, INC=%i\n*STATIC\n%r, 1.\n*SOLVER CONTROLS\n' \
            '20, 1e-9\n*BOUNDARY\n' % (inc, 1.0/inc)
        text += ''.join('UPPER_TOP, %i, %i, %r\n' % (d+1, d+1, float(v[d]))
                        for d in range(3))+'*END STEP\n'
    return text


def friction_force(c):
    return np.sum(c.area[:, None]*c.tforce, axis=0)[:2]


def test_mortar_two_steps_equal_one(tmp_path):
    # linear path, contact closes during the analysis
    v = np.array([0.02, 0.01, -3*GAP])
    one, _ = run(tmp_path, mortar_steps([(4, v)]), 'one.inp')
    two, _ = run(tmp_path, mortar_steps([(2, v/2), (2, v)]), 'two.inp')
    assert one['increments'] == two['increments'] == 4
    assert one['cutbacks'] == two['cutbacks'] == 0
    assert one['contacts'][0].nactive == 4
    assert np.allclose(one['u'], two['u'], rtol=0, atol=1e-10)
    assert np.allclose(one['contacts'][0].tforce, two['contacts'][0].tforce,
                       atol=1e-6)


def test_mortar_press_slide(tmp_path):
    res, _ = run(tmp_path, mortar_steps(
        [(1, (0., 0., -2*GAP)), (4, (0.06, 0.08, -2*GAP))]))
    c = res['contacts'][0]
    assert list(c.state) == [SLIP]*4
    F = friction_force(c)
    assert np.linalg.norm(F) == pytest.approx(
        0.3*np.sum(c.area*c.pressure), rel=5e-3)
    assert F/np.linalg.norm(F) == pytest.approx([-0.6, -0.8], abs=0.03) or \
        F/np.linalg.norm(F) == pytest.approx([0.6, 0.8], abs=0.03)


def test_mortar_lift_shift_press(tmp_path):
    # the contact opens, the block is moved without contact and pressed
    # again: the movement without contact gives no friction force (the
    # mortar integrals of the first contact must not be used again)
    d = -2*GAP
    res, _ = run(tmp_path, mortar_steps(
        [(1, (0., 0., d)), (1, (0., 0., 0.)), (1, (0.1, 0., 0.)),
         (1, (0.1, 0., d))]))
    c = res['contacts'][0]
    assert [np.sum(h['contacts'][0]['gap'] < 0) for h in res['steps']] == \
        [4, 0, 0, 4]
    N = np.sum(c.area*c.pressure)
    assert np.linalg.norm(friction_force(c)) < 0.1*0.3*N


def test_mortar_cutback(tmp_path):
    # frictionless: the result does not depend on the increments
    v = (0.1, 0., -4*GAP)
    text = mortar_steps([(1, v)], mu=0)
    ref, _ = run(tmp_path, text, 'ref.inp')
    assert ref['cutbacks'] == 0
    text = text.replace('INC=1', 'INC=100').replace('20, 1e-9', '3, 1e-9')
    res, out = run(tmp_path, text, 'cut.inp')
    assert res['cutbacks'] > 0 and res['time'] == 1.0
    assert np.allclose(res['u'], ref['u'], rtol=0, atol=1e-9)


###############################################################################
# springs with Hertz force law
###############################################################################
def balance(d0, P):
    pos = lambda d: max(d, 0.)**1.5
    return bisect(lambda s: K*(pos(d0+s)-pos(d0-s))-P, -1., 1.)


@pytest.mark.parametrize('d0', [0.005, -0.02])
def test_springs_several_steps(tmp_path, d0):
    # load, reversed load, load removed (elastic: independent of the path)
    text = pair(d0, 500.)
    text += '*STEP\n*STATIC\n0.5, 1.\n*CLOAD\n2, 1, -300.\n*END STEP\n'
    if d0 > 0.:
        text += '*STEP\n*STATIC\n1., 1.\n*CLOAD, OP=NEW\n*END STEP\n'
    res, _ = run(tmp_path, text)
    u = [h['u'][3] for h in res['steps']]
    assert u[:2] == pytest.approx([balance(d0, 500.) if d0 > 0. else
                                   -d0+(500./K)**(2./3.),
                                   balance(d0, -300.) if d0 > 0. else
                                   d0-(300./K)**(2./3.)], rel=1e-7)
    if d0 > 0.:
        assert u[2] == pytest.approx(0., abs=1e-10)


def test_springs_cutback(tmp_path):
    text = pair(0.005, 5000.).replace('30, 1e-7', '4, 1e-7')
    res, _ = run(tmp_path, text)
    assert res['cutbacks'] > 0
    assert res['u'][3] == pytest.approx(balance(0.005, 5000.), rel=1e-7)
    assert res['elements'][0].statVar[10] == 0.


###############################################################################
# combined element types
###############################################################################
def test_reinforced_block_two_steps(tmp_path):
    # tension, afterwards compression
    with open(os.path.join(ROOT, 'examples',
                           'reinforced_block_3d.inp')) as f:
        text = f.read()
    text += '*STEP\n*STATIC\n1., 1.\n*BOUNDARY\nRIGHT, 1, 1, -0.008\n' \
        '*END STEP\n'
    res, _ = run(tmp_path, text)
    X = res['X1'][:, 0]
    for h, eps in zip(res['steps'], [1e-3, -2e-3]):
        assert h['u'][0::3] == pytest.approx(eps*X, abs=1e-12)
        assert h['freac'][0::3][X > 3.9].sum() == pytest.approx(38.*eps/1e-3)
