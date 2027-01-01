#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests of the 3d surface-to-surface (mortar) contact with the faces of
# tetrahedra: 3 nodes (C3D4), 6 nodes (C3D10), combined with C3D8
#   1) mortar integrals and their derivatives
#   2) forces and tangent (frictionless, stick, slip)
#   3) contact patch test for all combinations, sliding, example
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

from src_FEM.contact.friction import STICK, SLIP
from src_FEM.contact.penalty_contact_mortar3d import contact_mortar3d, \
    mortar_pair, mortar_pair_derivatives
from test_contact_nts3d import assert_quadratic
from test_tetrahedron_contact import blocks, run

S2S = ', TYPE=SURFACE TO SURFACE'
TRI = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]])
SUB = TRI @ [[0.5, 0, 0], [0, 0.5, 0], [0, 0, 1]]


# ------------------------------------------------- mortar integrals

def test_linear_triangle():
    # identical faces: D = M = mass matrix, area 1/2
    D, M = mortar_pair(TRI[None], TRI[[0, 2, 1]][None])
    mass = (np.ones((3, 3))+np.eye(3))/24.0
    assert np.allclose(D[0], mass, atol=1e-14)
    assert np.allclose(M[0][:, [0, 2, 1]], mass, atol=1e-14)


def test_quadratic_triangle():
    # first of the 4 triangles (nodes 0,3,5) of a face with 6 nodes
    D, _ = mortar_pair(SUB[None], SUB[[0, 2, 1]][None], 0, None)
    assert D.shape == (1, 3, 6)
    # partition of unity: nodal areas of the linear weights
    assert D[0].sum(axis=1) == pytest.approx(np.full(3, 1/24))
    # x = sum N_k x_k: int W_j x dA on the triangle
    X6 = np.vstack([TRI, (TRI+TRI[[1, 2, 0]])/2])
    mass = (np.ones((3, 3))+np.eye(3))/96.0
    assert np.allclose(D[0] @ X6, mass @ SUB, atol=1e-14)


@pytest.mark.parametrize('ns,nm,ss,sm', [(3, 3, None, None), (3, 3, 1, 3),
                                         (3, 4, 2, None), (4, 3, None, 0)])
def test_derivatives(ns, nm, ss, sm):
    rng = np.random.default_rng(3)
    Q = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
    Xs = (TRI if ns == 3 else Q)+0.05*rng.normal(size=(ns, 3))
    Xm = (TRI[[0, 2, 1]] if nm == 3 else Q[::-1])*0.9+[0.1, 0.15, -0.02] \
        + 0.05*rng.normal(size=(nm, 3))
    _, _, dD, dM = mortar_pair_derivatives(Xs, Xm, ss, sm)
    X = np.concatenate([Xs, Xm])
    h = 1e-6
    for i in range(X.size):
        E = np.zeros(X.size)
        E[i] = h
        E = E.reshape(-1, 3)
        p = mortar_pair((X+E)[None, :ns], (X+E)[None, ns:], ss, sm)
        m = mortar_pair((X-E)[None, :ns], (X-E)[None, ns:], ss, sm)
        for d, a, b in zip((dD, dM), p, m):
            assert np.allclose(d[:, :, i], (a[0]-b[0])/(2*h), atol=1e-7)


# ------------------------------------------------- forces and tangent

def grid(kind, n, n0, flip):
    # faces of a grid with n x n cells, kind: 3, 4 or 6 nodes
    m = 2*n+1 if kind == 6 else n+1
    h = 2 if kind == 6 else 1
    no = lambda i, j: n0+1+i+m*j
    out = []
    for j in range(0, m-1, h):
        for i in range(0, m-1, h):
            q = [(i, j), (i+h, j), (i+h, j+h), (i, j+h)]
            tri = [q] if kind == 4 else [[q[0], q[1], q[2]],
                                         [q[0], q[2], q[3]]]
            for t in tri:
                t = t[::-1] if flip else t
                f = [no(*a) for a in t]
                if kind == 6:
                    f += [no((a[0]+b[0])//2, (a[1]+b[1])//2)
                          for a, b in zip(t, t[1:]+t[:1])]
                out.append(f)
    return m, out


def small_model(ks, km, mu=0.0):
    # slave [0,1]^2, larger rotated master, both randomly perturbed
    rng = np.random.default_rng(1)
    ms, fs = grid(ks, 1, 0, False)
    mm, fm = grid(km, 2, ms**2, True)
    xs = [[i/(ms-1), j/(ms-1), 0.0] for j in range(ms) for i in range(ms)]
    c, s = np.cos(0.2), np.sin(0.2)
    g = np.linspace(0, 1.6, mm)
    xm = [[a*c-b*s-0.2, a*s+b*c-0.35, -0.05] for b in g for a in g]
    X = np.array(xs+xm)+0.01*rng.normal(size=(ms**2+mm**2, 3))
    n = ms**2
    con = SimpleNamespace(penalty=1e3, eps_T=1e3, mu=mu, type='mortar',
                          slave_nodes=list(range(1, n+1)), slave_faces=fs,
                          master_segments=fm, hist=[None]*n, lambda_n=0.0,
                          slipdir=[None]*n)
    U = np.zeros((X.size, 2))
    if mu > 0:
        U[3*n:, 0] = np.tile([0.01, -0.007, 0.0], mm**2) \
            + 1e-3*rng.normal(size=3*mm**2)
    return X, con, U


@pytest.mark.parametrize('mu,state', [(0.0, None), (10.0, STICK),
                                      (0.1, SLIP)])
@pytest.mark.parametrize('ks,km', [(3, 3), (6, 6), (6, 4), (4, 6), (3, 6)])
def test_forces_and_tangent(ks, km, mu, state):
    X, con, U = small_model(ks, km, mu)
    nd = X.size

    def call(V, sd):
        con.slipdir = list(sd)
        f, K = np.zeros(nd), np.zeros((nd, nd))
        contact_mortar3d(3, 3, len(X), X, V, con, f, K)
        return f, K
    n = len(con.slave_nodes)
    call(U, [None]*n)
    sd = list(con.slipdir)
    f, K = call(U, sd)
    assert con.nactive == n
    if mu > 0:
        assert list(con.state) == [state]*n
    fr = f.reshape(-1, 3)
    assert fr.sum(axis=0) == pytest.approx(np.zeros(3), abs=1e-12*abs(f).max())
    # random directions: K v = -df/du v
    rng = np.random.default_rng(7)
    for _ in range(6):
        v, h = rng.normal(size=nd), 1e-7
        Up, Um = U.copy(), U.copy()
        Up[:, 0] += h*v
        Um[:, 0] -= h*v
        fd = -(call(Up, sd)[0]-call(Um, sd)[0])/(2*h)
        assert np.allclose(K @ v, fd, rtol=0, atol=1e-5*abs(fd).max())


# ------------------------------------------------- two blocks

@pytest.mark.parametrize('master,slave', [
    (m, s) for m in ('C3D8', 'C3D4', 'C3D10')
    for s in ('C3D8', 'C3D4', 'C3D10') if (m, s) != ('C3D8', 'C3D8')])
def test_patch_test(tmp_path, master, slave):
    # non-matching meshes, uniform pressure 10: homogeneous stress state and
    # uniform contact pressure (area in the current configuration)
    d = 1e-6
    text, o = blocks(master, slave, (2, 2, 1), (3, 3, 1), d=d, penalty=1e5,
                     top='*BOUNDARY\n<B0>, 1, 2\n<B1>, 2, 2\n*CLOAD\n'
                         '9000, 3, -10.\n', ctype=S2S)
    res, out = run(tmp_path, text)
    assert res['cutbacks'] == 0
    for el in res['elements']:
        assert np.array(el.statVar[:9]) == pytest.approx([0]*8+[-10.0],
                                                         abs=1e-6)
    c = res['contacts'][0]
    assert c.nactive == len(c.slave_nodes)
    assert c.pressure == pytest.approx(
        np.full(c.nactive, 10.0/(1+0.3*10.0/1000)**2), rel=1e-6)


@pytest.mark.parametrize('master,slave', [('C3D8', 'C3D10'),
                                          ('C3D10', 'C3D8')])
def test_full_slip(tmp_path, master, slave):
    # block pressed on and moved sideways
    mu = 0.1
    text, o = blocks(
        master, slave, (2, 2, 1), (2, 2, 1), 0.15, 0.75, d=1e-5, h=0.2,
        friction='%g' % mu, inc=4, solver='30, 1e-8', penalty=1e5, ctype=S2S,
        top='*BOUNDARY\nTOP, 1, 1, 0.03\nTOP, 2, 2, 0.04\n'
            'TOP, 3, 3, -0.004\n')
    res, out = run(tmp_path, text)
    assert res['cutbacks'] == 0
    c = res['contacts'][0]
    on = c.pressure > 0
    assert on.sum() > len(on)/2 and np.all(c.state[on] == SLIP)
    assert np.linalg.norm(c.tforce[on], axis=1) == pytest.approx(
        mu*c.pressure[on], rel=1e-9)
    FT = np.sum(c.area[:, None]*c.tforce, axis=0)[:2]
    assert FT/np.linalg.norm(FT) == pytest.approx([0.6, 0.8], abs=0.05)
    f = res['fcont'].reshape(-1, 3)
    assert f.sum(axis=0) == pytest.approx(np.zeros(3), abs=1e-9)


@pytest.mark.parametrize('name,nactive,force', [
    ('contact_mortar_tet10_3d', 33, 32.67),
    ('contact_mortar_tet10_block_3d', 121, 32.49)])
def test_example(tmp_path, name, nactive, force):
    # block of C3D8 (3 nodes close to the corners are open) or C3D10: nearly
    # the same contact force
    fn = os.path.join(ROOT, 'examples', name+'.inp')
    res, out = run(tmp_path, open(fn).read())
    c = res['contacts'][0]
    assert res['cutbacks'] == 0 and c.type == 'mortar'
    assert c.nactive == nactive
    assert c.area @ c.pressure == pytest.approx(force, rel=1e-3)
    f = res['fcont'].reshape(-1, 3)
    assert f.sum(axis=0) == pytest.approx(np.zeros(3), abs=1e-8)
    assert_quadratic(out)
