#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for Coulomb friction in the penalty contact
#   - consistent tangents of the local friction routines (finite differences)
#   - block on a rigid floor which moves sideways (2d, 3d): full slip
#     (sum |F_T| = mu sum F_N) and stick
#   - mu = 0 gives the frictionless solution
#   - node-to-segment friction (examples/contact_friction_2d.inp)
#   - three bodies: friction holds body C (no lateral support necessary)
#   - input errors
# run with:  python -m pytest tests
#
# coded by abartels
###############################################################################

import contextlib
import io
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)

from FEM import fem
from src_FEM.main.read_inp import read_inp, InputError
from src_FEM.main.structured_mesh import block_2d, block_3d
from src_FEM.contact.friction import (nts_friction, rigid_friction, STICK,
                                      SLIP, OPEN)

EXAMPLES = os.path.join(ROOT, 'examples')


def run(fn, out):
    # returns the results and the terminal output
    with contextlib.redirect_stdout(io.StringIO()) as text:
        res = fem(fn, str(out), return_all=True)
    return res, text.getvalue()


def write(tmp_path, text, name='model.inp'):
    fn = tmp_path/name
    fn.write_text(text)
    return str(fn)


###############################################################################
# consistent tangents: K = -d f/d u (central differences)
###############################################################################
def fd_tangent(fun, v, h=1e-7):
    f0 = fun(v)
    K = np.zeros((len(f0), len(v)))
    for i in range(len(v)):
        e = np.zeros(len(v))
        e[i] = h
        K[:, i] = -(fun(v+e)-fun(v-e))/(2*h)
    return K


@pytest.mark.parametrize('mu,state', [(10.0, STICK), (0.2, SLIP)])
def test_nts_friction_tangent(mu, state):
    # slave slightly below a (rotated) master segment x1 -->> x2
    v = np.array([0.43, -0.02, 1.0, 0.01, 0.0, -0.03])
    r0 = nts_friction(v[:2], v[2:4], v[4:], 0.575, 1e3, 7e2, mu)
    # consistent tangent: slip in the same direction in the last iteration
    args = (0.575, 1e3, 7e2, mu, np.sign(r0[3]))
    r = nts_friction(v[:2], v[2:4], v[4:], *args)
    assert r[2] == state
    K = fd_tangent(lambda w: nts_friction(w[:2], w[2:4], w[4:], *args)[0], v)
    assert np.allclose(K, r[1], rtol=0, atol=1e-8*np.abs(r[1]).max())


@pytest.mark.parametrize('ndm', [2, 3])
@pytest.mark.parametrize('shape', ['plane', 'circle'])
@pytest.mark.parametrize('mu,state', [(10.0, STICK), (0.2, SLIP)])
def test_rigid_friction_tangent(ndm, shape, mu, state):
    x0 = np.array([0.1, 0.95, 0.05][:ndm])

    def kin(x):
        if shape == 'plane':
            n = np.eye(ndm)[1]
            return x@n-0.97, n, None
        d = np.linalg.norm(x)
        n = x/d
        return d-1.0, n, (np.eye(ndm)-np.outer(n, n))/d

    def force(x):
        g, n, C = kin(x)
        return rigid_friction(x, n, C, x0, g, 1e3, 7e2, mu)

    x = np.array([0.2, 0.96, 0.12][:ndm])
    t0 = force(x)[3]
    e_prev = t0/np.linalg.norm(t0)
    g, n, C = kin(x)
    r = rigid_friction(x, n, C, x0, g, 1e3, 7e2, mu, e_prev)
    assert r[2] == state
    K = fd_tangent(lambda y: rigid_friction(y, *kin(y)[1:], x0, kin(y)[0],
                                            1e3, 7e2, mu, e_prev)[0], x)
    assert np.allclose(K, r[1], rtol=0, atol=1e-8*np.abs(r[1]).max())


def test_stabilization_stick_tangent_without_previous_slip():
    # slip without (or against) the slip direction of the last iteration:
    # stick tangent, no step length control; with: slip tangent + control
    v = np.array([0.43, -0.02, 1.0, 0.01, 0.0, -0.03])
    a = (v[:2], v[2:4], v[4:], 0.575, 1e3, 7e2, 0.2)
    r_new = nts_friction(*a)
    s = np.sign(r_new[3])
    r_rev = nts_friction(*a, -s)
    r_slip = nts_friction(*a, s)
    assert r_new[2] == r_rev[2] == r_slip[2] == SLIP
    assert np.allclose(r_new[0], r_slip[0])          # same residual
    assert np.allclose(r_new[1], r_rev[1])
    assert not np.allclose(r_new[1], r_slip[1])
    assert r_new[5] is None and r_slip[5] is not None


def test_slip_return_mapping():
    # slip: |t| = mu p, the new anchor gives exactly eps_T g_T = t
    x = np.array([0.3, -0.01])
    n = np.array([0.0, 1.0])
    r = rigid_friction(x, n, None, np.array([0.0, 0.0]), -0.01, 1e3, 1e3, 0.5)
    assert r[2] == SLIP
    assert np.linalg.norm(r[3]) == pytest.approx(0.5*1e3*0.01)
    assert np.allclose(1e3*(x-r[4])*[1, 0], r[3])
    assert np.allclose(r[0], -r[3])


###############################################################################
# block (2d: 4x4 CPE4, 3d: 2x2x2 C3D8) on a rigid floor which moves sideways
# top: lateral displacements fixed, vertical force P; floor: overlap 1e-6
###############################################################################
P = 10.0


def block_model(ndm, mu, d, interaction=True, inc=4):
    if ndm == 2:
        X, C, node = block_2d(0, 1, 0, 1, 4, 4)
        bottom = [node(i, 0) for i in range(5)]
        top = [node(i, 4) for i in range(5)]
        etype = 'CPE4'
        w = np.array([1, 2, 2, 2, 1])/8.0
        cload = '\n'.join('%i, 2, %.15g' % (n, -P*wi) for n, wi in zip(top, w))
        fix = 'TOP, 1, 1, 0.'
        floor = '0, 1e-6\n0, 1'
        move = 'FLOOR, 1, 1, %.15g' % d[0]
    else:
        X, C, node = block_3d(0, 1, 0, 1, 0, 1, 2, 2, 2)
        bottom = [node(i, j, 0) for j in range(3) for i in range(3)]
        top = [node(i, j, 2) for j in range(3) for i in range(3)]
        etype = 'C3D8'
        w1 = np.array([1, 2, 1])/4.0
        w = np.outer(w1, w1).ravel()
        cload = '\n'.join('%i, 3, %.15g' % (n, -P*wi) for n, wi in zip(top, w))
        fix = 'TOP, 1, 2, 0.'
        floor = '0, 0, 1e-6\n0, 0, 1'
        move = 'FLOOR, 1, 1, %.15g\nFLOOR, 2, 2, %.15g' % (d[0], d[1])
    inter = ''
    param = ''
    if interaction:
        inter = '*SURFACE INTERACTION, NAME=ROUGH\n*FRICTION\n%.15g\n' % mu
        param = ', INTERACTION=ROUGH'
    nodes = '\n'.join('%i, ' % (i+1)+', '.join('%.15g' % c for c in x)
                      for i, x in enumerate(X))
    elems = '\n'.join('%i, ' % (e+1)+', '.join(map(str, c))
                      for e, c in enumerate(C))
    text = """*NODE
%s
*ELEMENT, TYPE=%s, ELSET=BLOCK
%s
*NSET, NSET=BOTTOM
%s
*NSET, NSET=TOP
%s
*MATERIAL, NAME=MAT
*ELASTIC
1000, 0.3
*SOLID SECTION, ELSET=BLOCK, MATERIAL=MAT
*SURFACE, NAME=S_BOTTOM, TYPE=NODE
BOTTOM
*RIGID SURFACE, NAME=FLOOR, TYPE=PLANE
%s
%s*CONTACT PAIR, PENALTY=1e5%s
S_BOTTOM, FLOOR
*BOUNDARY
%s
*STEP, INC=%i
*STATIC
%.15g, 1
*SOLVER CONTROLS
20, 1e-9
*BOUNDARY
%s
*CLOAD
%s
*END STEP
""" % (nodes, etype, elems, ', '.join(map(str, bottom)),
       ', '.join(map(str, top)), floor, inter, param, fix, inc, 1.0/inc,
       move, cload)
    return text, bottom, top


def contact_forces(res, nodes, ndm):
    ndf = res['ndf']
    f = res['fcont']
    return np.array([[f[(n-1)*ndf+k] for k in range(ndm)] for n in nodes])


def test_rigid_full_slip_2d(tmp_path):
    # mu*height < width/6: the friction moment does not lift the block
    mu = 0.1
    text, bottom, top = block_model(2, mu, [0.05])
    res, out = run(write(tmp_path, text), tmp_path/'out')
    assert 'no convergence' not in out
    c, = res['contacts']
    assert list(c.state) == [SLIP]*5
    f = contact_forces(res, bottom, 2)
    # every node: |F_T| = mu F_N, the floor drags the block in +x
    assert np.allclose(np.abs(f[:, 0]), mu*f[:, 1], rtol=1e-10)
    assert np.all(f[:, 0] > 0)
    assert np.sum(f[:, 1]) == pytest.approx(P, rel=1e-10)
    assert np.sum(f[:, 0]) == pytest.approx(mu*P, rel=1e-10)
    # the horizontal support at the top takes the friction force
    fr = res['freac']
    assert sum(fr[(n-1)*2] for n in top) == pytest.approx(-mu*P, rel=1e-8)


def test_rigid_stick_2d(tmp_path):
    mu, d = 0.5, 1e-4
    text, bottom, top = block_model(2, mu, [d])
    res, out = run(write(tmp_path, text), tmp_path/'out')
    assert 'no convergence' not in out
    c, = res['contacts']
    assert list(c.state) == [STICK]*5
    f = contact_forces(res, bottom, 2)
    assert np.all(np.abs(f[:, 0]) < mu*f[:, 1])
    # stick: the bottom nodes follow the floor (up to the elastic tangential
    # penalty displacement F_T/eps_T)
    u = res['u']
    for k, n in enumerate(bottom):
        assert u[(n-1)*2] == pytest.approx(d-f[k, 0]/1e5, abs=1e-12)


def test_rigid_full_slip_3d(tmp_path):
    mu = 0.1
    d = np.array([0.03, 0.04])
    text, bottom, top = block_model(3, mu, d)
    res, out = run(write(tmp_path, text), tmp_path/'out')
    assert 'no convergence' not in out
    c, = res['contacts']
    assert list(c.state) == [SLIP]*9
    f = contact_forces(res, bottom, 3)
    fT = np.linalg.norm(f[:, :2], axis=1)
    assert np.allclose(fT, mu*f[:, 2], rtol=1e-10)
    assert np.sum(f[:, 2]) == pytest.approx(P, rel=1e-10)
    # friction acts in the direction of the floor motion (0.6, 0.8); the
    # lateral expansion of the block (Poisson) changes the direction of the
    # single nodes slightly
    FT = np.sum(f[:, :2], axis=0)
    assert FT/np.linalg.norm(FT) == pytest.approx(d/np.linalg.norm(d),
                                                  abs=1e-3)
    assert np.linalg.norm(FT) == pytest.approx(mu*P, rel=1e-3)


def test_mu_zero_is_frictionless(tmp_path):
    text0, bottom, _ = block_model(2, 0.0, [0.05])
    text1, _, _ = block_model(2, 0.0, [0.05], interaction=False)
    r0, _ = run(write(tmp_path, text0, 'a.inp'), tmp_path/'a')
    r1, _ = run(write(tmp_path, text1, 'b.inp'), tmp_path/'b')
    assert np.array_equal(r0['u'], r1['u'])
    assert np.allclose(contact_forces(r0, bottom, 2)[:, 0], 0.0)


def test_full_slip_independent_of_increments(tmp_path):
    # proportional loading with full slip: same result for 2 and 8 increments
    ra, _ = run(write(tmp_path, block_model(2, 0.1, [0.05], inc=2)[0], 'a.inp'),
                tmp_path/'a')
    rb, _ = run(write(tmp_path, block_model(2, 0.1, [0.05], inc=8)[0], 'b.inp'),
                tmp_path/'b')
    assert np.allclose(ra['u'], rb['u'], rtol=0, atol=1e-10)


###############################################################################
# node-to-segment friction: examples/contact_friction_2d.inp
###############################################################################
@pytest.fixture(scope='module')
def nts(tmp_path_factory):
    out = tmp_path_factory.mktemp('nts')
    return run(os.path.join(EXAMPLES, 'contact_friction_2d.inp'), out)


def test_nts_friction_converges(nts):
    res, out = nts
    assert 'no convergence' not in out
    c, = res['contacts']
    assert c.mu == 0.3
    assert np.sum(c.state == SLIP) >= 4 and np.sum(c.state == OPEN) == 0


def test_nts_friction_coulomb_law(nts):
    res, _ = nts
    c, = res['contacts']
    p = -c.penalty*c.gap
    # slip: |t| = mu p, stick: |t| < mu p
    for st, t, pp in zip(c.state, c.tforce, p):
        if st == SLIP:
            assert abs(t) == pytest.approx(c.mu*pp, rel=1e-10)
        elif st == STICK:
            assert abs(t) < c.mu*pp
    # the friction forces act against the motion of the block (+x)
    ndf = res['ndf']
    fx = sum(res['fcont'][(n-1)*ndf] for n in c.slave_nodes)
    assert fx < 0.0
    # action = reaction
    assert np.sum(res['fcont'][0::ndf]) == pytest.approx(0.0, abs=1e-9)
    assert np.sum(res['fcont'][1::ndf]) == pytest.approx(0.0, abs=1e-9)


def test_nts_friction_reactions(nts):
    # horizontal reaction of the block top = friction force on the block
    res, _ = nts
    c, = res['contacts']
    ndf = res['ndf']
    fx = sum(res['fcont'][(n-1)*ndf] for n in c.slave_nodes)
    fr = res['freac']
    X = res['X1']
    top = [n for n in range(1, res['nnp']+1)
           if X[n-1, 1] > X[:, 1].max()-1e-9]
    assert sum(fr[(n-1)*ndf] for n in top) == pytest.approx(-fx, rel=1e-8)


###############################################################################
# three bodies: with friction body C needs no lateral support
###############################################################################
def test_three_bodies_held_by_friction(tmp_path):
    text = open(os.path.join(EXAMPLES, 'tie_contact_coupling_2d.inp')).read()
    text = text.replace('C_FIX, 1, 1, 0.\n', '')
    text = text.replace('*CONTACT PAIR, PENALTY=1e5',
                        '*SURFACE INTERACTION, NAME=ROUGH\n*FRICTION\n0.3\n'
                        '*CONTACT PAIR, PENALTY=1e5, INTERACTION=ROUGH')
    res, out = run(write(tmp_path, text), tmp_path/'out')
    assert 'no convergence' not in out
    c, = res['contacts']
    assert c.nactive == 6
    ndf = res['ndf']
    f = res['fcont']
    # no horizontal load: the friction forces on C are in equilibrium
    fx = [f[(n-1)*ndf] for n in c.slave_nodes]
    fy = [f[(n-1)*ndf+1] for n in c.slave_nodes]
    assert sum(fx) == pytest.approx(0.0, abs=1e-8)
    assert sum(fy) == pytest.approx(20.0, rel=1e-8)
    # the bottom of C sticks (no rigid body motion), only at the outer
    # nodes with small pressure the friction can be exhausted
    assert np.sum(c.state == STICK) >= 4
    assert np.all(c.state != OPEN)


###############################################################################
# input errors
###############################################################################
def friction_model(tmp_path, friction, pair_param=', INTERACTION=ROUGH'):
    text = block_model(2, 0.3, [0.05])[0]
    text = text.replace('*SURFACE INTERACTION, NAME=ROUGH\n*FRICTION\n0.3\n',
                        friction)
    text = text.replace(', INTERACTION=ROUGH', pair_param)
    return write(tmp_path, text)


def test_friction_is_read(tmp_path):
    fn = friction_model(tmp_path, '*SURFACE INTERACTION, NAME=ROUGH\n'
                        '*FRICTION, PENALTY=5e3\n0.25\n')
    contacts = read_inp(fn)[21]
    assert contacts[0][3] == {'mu': 0.25, 'penalty': 5e3}


@pytest.mark.parametrize('friction,pair,msg', [
    ('*SURFACE INTERACTION, NAME=ROUGH\n*FRICTION\n-0.1\n', None, '>= 0'),
    ('*SURFACE INTERACTION, NAME=ROUGH\n*FRICTION\n0.1, 20\n', None,
     'no tables'),
    ('*SURFACE INTERACTION, NAME=ROUGH\n*FRICTION, ROUGH\n', None,
     'ROUGH'),
    ('*SURFACE INTERACTION, NAME=ROUGH\n*FRICTION, SLIP TOLERANCE=0.005\n'
     '0.1\n', None, 'not supported'),
    ('*SURFACE INTERACTION, NAME=ROUGH\n*FRICTION, PENALTY=0\n0.1\n', None,
     'positive'),
    ('*FRICTION\n0.1\n', None, 'follow directly'),
    ('*SURFACE INTERACTION, NAME=ROUGH\n*FRICTION\n0.1\n',
     ', INTERACTION=SMOOTH', 'not defined'),
    ('*SURFACE INTERACTION, NAME=ROUGH\n*FRICTION\n0.1\n',
     ', INTERACTION=ROUGH, ADJUST=0.1', 'not supported'),
    ('*SURFACE INTERACTION, NAME=ROUGH\n*FRICTION\n0.1\n',
     ', INTERACTION=ROUGH, TYPE=SURFACE TO SURFACE', 'only implemented in 3d'),
])
def test_friction_input_errors(tmp_path, friction, pair, msg):
    fn = friction_model(tmp_path, friction,
                        pair if pair is not None else ', INTERACTION=ROUGH')
    with pytest.raises(InputError, match=msg):
        read_inp(fn)


def test_friction_not_in_1d(tmp_path):
    text = open(os.path.join(EXAMPLES, 'contact_truss_1d.inp')).read()
    i = text.index('*CONTACT PAIR')
    j = text.index('\n', i)
    text = (text[:i]+'*SURFACE INTERACTION, NAME=ROUGH\n*FRICTION\n0.3\n'
            + text[i:j]+', INTERACTION=ROUGH'+text[j:])
    with pytest.raises(InputError, match='2d and 3d'):
        read_inp(write(tmp_path, text))
