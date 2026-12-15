#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for the 3d surface-to-surface (mortar) penalty contact
#   1) mortar integrals of one pair of faces: matching faces, partition of
#      the slave face, complex step derivatives
#   2) contact forces: equilibrium, consistent tangent (finite differences)
#   3) contact patch test with non-matching meshes: mortar exact, node-to-
#      surface not; quadratic convergence; example contact_mortar_3d.inp
#   4) input errors
# run with:  python -m pytest tests
#
# coded by abartels
###############################################################################

import os
import sys
from types import SimpleNamespace

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(__file__))

from src_FEM.main.read_inp import read_inp, InputError
from src_FEM.contact.penalty_contact_mortar3d import mortar_pair, \
    mortar_pair_derivatives, contact_mortar3d
from src_FEM.contact.friction import STICK, SLIP
from test_contact_nts3d import two_blocks, run, uz, assert_quadratic, \
    friction_blocks, FN

EXAMPLES = os.path.join(ROOT, 'examples')
NDF = 3
S2S = ', TYPE=SURFACE TO SURFACE'

SQUARE = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])


###############################################################################
# 1) mortar integrals
###############################################################################
def test_matching_faces_mass_matrix():
    # identical faces (master ordered with opposite normal): D = M = mass
    # matrix of the unit square
    D, M = mortar_pair(SQUARE[None], SQUARE[[0, 3, 2, 1]][None])
    D, M = D[0], M[0]
    mass = np.array([[4, 2, 1, 2], [2, 4, 2, 1], [1, 2, 4, 2],
                     [2, 1, 2, 4]])/36.0
    assert np.allclose(D, mass, atol=1e-14)
    assert np.allclose(M[:, [0, 3, 2, 1]], mass, atol=1e-14)


def test_partition_of_slave_face():
    # master faces of a 3x3 grid (rotated) cover the slave face: the sum of
    # the master integrals equals the slave integrals (sum_l M_jl = A_j)
    rot = np.array([[np.cos(0.3), -np.sin(0.3), 0],
                    [np.sin(0.3), np.cos(0.3), 0], [0, 0, 1]])
    Msum = np.zeros(4)
    for i in range(-2, 3):
        for j in range(-2, 3):
            Xm = (0.6*SQUARE[[0, 3, 2, 1]]+[0.6*i, 0.6*j, 0.01])@rot.T
            res = mortar_pair(SQUARE[None], Xm[None])
            if res is not None:
                Msum += res[1][0].sum(axis=1)
    D, _ = mortar_pair(SQUARE[None], SQUARE[[0, 3, 2, 1]][None])
    assert np.allclose(Msum, D[0].sum(axis=1), atol=1e-13)


def test_complex_step_derivatives():
    rng = np.random.default_rng(3)
    Xs = SQUARE+0.05*rng.standard_normal((4, 3))
    Xm = 0.8*SQUARE[[0, 3, 2, 1]]+[0.3, 0.25, -0.02] + \
        0.05*rng.standard_normal((4, 3))
    (D, M, dD, dM) = mortar_pair_derivatives(Xs, Xm)
    X = np.concatenate([Xs, Xm])
    h = 1e-6
    for ii in range(24):
        Xp, Xn = X.copy(), X.copy()
        Xp[ii//3, ii % 3] += h
        Xn[ii//3, ii % 3] -= h
        Dp, Mp = mortar_pair(Xp[None, :4], Xp[None, 4:])
        Dn, Mn = mortar_pair(Xn[None, :4], Xn[None, 4:])
        assert np.allclose(dD[:, :, ii], (Dp[0]-Dn[0])/(2*h), atol=1e-7)
        assert np.allclose(dM[:, :, ii], (Mp[0]-Mn[0])/(2*h), atol=1e-7)


###############################################################################
# 2) contact forces and tangent of a small model
###############################################################################
def grid_faces(n0, nx, flip=False):
    # faces of a (nx x nx) grid of nodes n0+1 ...
    faces = []
    for j in range(nx-1):
        for i in range(nx-1):
            a = n0+1+i+nx*j
            f = [a, a+1, a+1+nx, a+nx]
            faces.append(f[::-1] if flip else f)
    return faces


def small_model(seed=0):
    # slave: 3x3 nodes (z~0, normal +z), master: 4x4 nodes (z~-0.05,
    # normal -z, rotated), randomly perturbed -> all slave nodes penetrate
    rng = np.random.default_rng(seed)
    xs = [[0.5*i, 0.5*j, 0.0] for j in range(3) for i in range(3)]
    c, s = np.cos(0.2), np.sin(0.2)
    xm = [[0.5*i*c-0.5*j*s-0.25, 0.5*i*s+0.5*j*c-0.3, -0.05]
          for j in range(4) for i in range(4)]
    X1 = np.array(xs+xm)+0.01*rng.standard_normal((25, 3))
    contact = SimpleNamespace(penalty=1e3, mu=0.0, type='mortar',
                              slave_nodes=list(range(1, 10)),
                              slave_faces=grid_faces(0, 3),
                              master_segments=grid_faces(9, 4, flip=True))
    return X1, contact


def forces(X1, contact, u):
    f = np.zeros(75)
    K = np.zeros((75, 75))
    contact_mortar3d(3, 3, 25, X1, u[:, None], contact, f, K)
    return f, K


def test_forces_equilibrium_and_tangent():
    X1, contact = small_model()
    u = np.zeros(75)
    f, K = forces(X1, contact, u)
    assert contact.nactive == 9
    fr = f.reshape(-1, 3)
    # force equilibrium (sum_k D_jk = sum_l M_jl)
    assert np.allclose(fr.sum(axis=0), 0.0, atol=1e-12*np.abs(f).max())
    # pressure pushes the slave away from the master (-z)
    assert np.all(fr[:9, 2] < 0.0)
    # tangent K = -df/du (finite differences)
    h = 1e-7
    K_fd = np.zeros((75, 75))
    for ii in range(75):
        e = np.zeros(75)
        e[ii] = h
        K_fd[:, ii] = -(forces(X1, contact, u+e)[0] -
                        forces(X1, contact, u-e)[0])/(2*h)
    assert np.allclose(K, K_fd, rtol=0, atol=1e-5*np.abs(K).max())


###############################################################################
# 3) contact patch test
###############################################################################
P, E, OVERLAP = -10.0, 1000.0, 1e-6


def patch_test(tmp_path, ctype, penalty):
    # non-matching meshes (2x2 lower, 3x3 upper), uniform pressure P,
    # small initial overlap (support of the upper block in the first
    # iteration); exact solution: homogeneous stress state sigma_zz = P
    text, gA, gB = two_blocks((2, 2, 2), (3, 3, 2),
                              x_upper=((0, 0, 1-OVERLAP), (1, 1, 2-OVERLAP)),
                              penalty=penalty, p=P, ctype=ctype)
    res, out = run(tmp_path, text)
    errA = max(abs(uz(res, n)-P/E*k/2) for k in range(gA.shape[2])
               for n in gA[:, :, k].ravel())
    # upper block: strain P/E, shifted by the penetration
    du = [uz(res, n)-P/E*k/2 for k in range(gB.shape[2])
          for n in gB[:, :, k].ravel()]
    errB = max(du)-min(du)
    return res, out, max(errA, errB)


def test_patch_test_mortar_exact(tmp_path):
    res, out, err = patch_test(tmp_path, S2S, 1e5)
    assert err < 1e-9
    c = res['contacts'][0]
    assert c.nactive == 16
    # uniform contact pressure p = -P/area (current configuration: the
    # area of the upper block grows by the lateral strain -nu P/E)
    assert np.allclose(c.pressure, -P/(1-0.3*P/E)**2, rtol=1e-6)
    assert_quadratic(out)


def test_patch_test_nts_not_exact(tmp_path):
    # the node-to-surface contact does not pass the patch test: the nodal
    # contact forces do not fit to the consistent nodal forces of a uniform
    # pressure (same penalty, converged solution, displacement error of a
    # few percent of u_max = 0.02)
    res, out, err = patch_test(tmp_path, '', 1e5)
    assert_quadratic(out)
    assert err > 5e-4


def test_example(tmp_path):
    res, out = run(tmp_path, open(os.path.join(
        EXAMPLES, 'contact_mortar_3d.inp')).read(), 'contact_mortar_3d.inp')
    c = res['contacts'][0]
    assert c.type == 'mortar' and c.nactive == 36
    f = res['fcont'].reshape(-1, NDF)
    assert np.allclose(f.sum(axis=0), 0.0, atol=1e-8)
    assert np.all(c.pressure > 0.0)
    assert_quadratic(out)


###############################################################################
# 4) input
###############################################################################
def model_file(tmp_path, **kw):
    text, gA, gB = two_blocks((1, 1, 1), (1, 1, 1), **kw)
    fn = tmp_path/'m.inp'
    fn.write_text(text)
    return str(fn)


def test_input_mortar(tmp_path):
    cp = read_inp(model_file(tmp_path, ctype=S2S))[21][0][2]
    assert cp[2] == 'mortar' and len(cp[3]) == 1 and len(cp[4]) == 1


def test_error_type(tmp_path):
    with pytest.raises(InputError, match='TYPE=EDGE TO SURFACE'):
        read_inp(model_file(tmp_path, ctype=', TYPE=EDGE TO SURFACE'))


def test_friction_is_read(tmp_path):
    cp = read_inp(model_file(tmp_path, ctype=S2S, friction='0.3'))[21][0]
    assert cp[2][2] == 'mortar' and cp[3]['mu'] == 0.3


def test_friction_example_is_read():
    cp = read_inp(os.path.join(EXAMPLES, 'contact_mortar_friction_3d.inp'))
    assert cp[21][0][2][2] == 'mortar' and cp[21][0][3]['mu'] == 0.3


def test_error_node_slave(tmp_path):
    text = open(model_file(tmp_path, ctype=S2S)).read().replace(
        '*SURFACE, NAME=SLAVE, TYPE=ELEMENT\nUPPER_BOTTOM, S1',
        '*SURFACE, NAME=SLAVE, TYPE=NODE\n9')
    fn = tmp_path/'n.inp'
    fn.write_text(text)
    with pytest.raises(InputError, match='TYPE=ELEMENT'):
        read_inp(str(fn))


###############################################################################
# 5) Coulomb friction
###############################################################################
def friction_model(mu, eps_T=1e3):
    X1, contact = small_model()
    contact.mu = mu
    contact.eps_T = eps_T
    contact.hist = [None]*9
    contact.lambda_n = 0.0
    contact.slipdir = [None]*9
    # u[:,1]: beginning of the increment, u[:,0]: the master slides
    rng = np.random.default_rng(5)
    U = np.zeros((75, 2))
    U[27:, 0] = np.tile([0.01, -0.007, 0.0], 16)+1e-3*rng.standard_normal(48)
    return X1, contact, U


def forces_fr(X1, contact, U, slipdir):
    contact.slipdir = list(slipdir)
    f = np.zeros(75)
    K = np.zeros((75, 75))
    contact_mortar3d(3, 3, 25, X1, U, contact, f, K)
    return f, K


@pytest.mark.parametrize('mu,state', [(10.0, STICK), (0.1, SLIP)])
def test_friction_tangent(mu, state):
    # consistent tangent for stick and slip (slip direction of the last
    # iteration = current direction: slip tangent)
    X1, c, U = friction_model(mu)
    forces_fr(X1, c, U, [None]*9)
    slipdir = list(c.slipdir)
    f, K = forces_fr(X1, c, U, slipdir)
    assert list(c.state) == [state]*9
    h = 1e-7
    K_fd = np.zeros((75, 75))
    for ii in range(75):
        Up, Um = U.copy(), U.copy()
        Up[ii, 0] += h
        Um[ii, 0] -= h
        K_fd[:, ii] = -(forces_fr(X1, c, Up, slipdir)[0] -
                        forces_fr(X1, c, Um, slipdir)[0])/(2*h)
    assert np.allclose(K, K_fd, rtol=0, atol=1e-6*np.abs(K).max())
    assert np.allclose(f.reshape(-1, 3).sum(axis=0), 0.0, atol=1e-12)
    # the traction t acts in the direction of the slip of the slave
    # relative to the master (the master slides in (0.01,-0.007))
    for t in c.tforce:
        assert t[:2]@np.array([-0.01, 0.007]) > 0.95*0.0122*np.linalg.norm(t)
    if state == SLIP:
        assert np.allclose(np.linalg.norm(c.tforce, axis=1),
                           mu*c.pressure, rtol=1e-12)


def test_full_slip_mortar(tmp_path):
    mu = 0.1
    shift = np.array([0.03, 0.04])
    res, out, gA, gB = friction_blocks(tmp_path, mu, shift, penalty=1e6,
                                       ctype=S2S)
    assert 'no convergence' not in out
    c = res['contacts'][0]
    assert list(c.state) == [SLIP]*16
    assert np.allclose(np.linalg.norm(c.tforce, axis=1), mu*c.pressure,
                       rtol=1e-10)
    # resultant normal and friction force (traction times nodal area)
    assert np.sum(c.area*c.pressure) == pytest.approx(FN, rel=1e-3)
    FT = np.sum(c.area[:, None]*c.tforce, axis=0)
    assert FT[:2]/np.linalg.norm(FT[:2]) == \
        pytest.approx(shift/np.linalg.norm(shift), abs=1e-2)
    assert np.linalg.norm(FT) == pytest.approx(mu*FN, rel=1e-3)
    assert np.allclose(res['fcont'].reshape(-1, NDF).sum(axis=0), 0.0,
                       atol=1e-9)


def test_stick_mortar(tmp_path):
    # the different lateral expansion of the blocks under the normal load
    # alone gives tangential tractions (with mu=0.5 the boundary nodes slip
    # already without lateral displacement): large mu for full stick
    mu = 5.0
    res, out, gA, gB = friction_blocks(tmp_path, mu, (1e-5, 0.0),
                                       penalty=1e6, ctype=S2S)
    assert 'no convergence' not in out
    c = res['contacts'][0]
    assert list(c.state) == [STICK]*16
    assert np.all(np.linalg.norm(c.tforce, axis=1) < mu*c.pressure)
    assert np.allclose(res['fcont'].reshape(-1, NDF).sum(axis=0), 0.0,
                       atol=1e-9)
