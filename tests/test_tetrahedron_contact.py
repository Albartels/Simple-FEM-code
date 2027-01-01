#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests of the 3d node-to-surface contact with the faces of tetrahedra:
# triangles as master faces, C3D10 faces are divided into 4 triangles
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
sys.path.insert(0, os.path.dirname(__file__))

from FEM import fem
from src_FEM.contact.friction import STICK, SLIP
from src_FEM.contact.penalty_contact_nts3d import keep_triangle, \
    linear_triangles, \
    nts3d_element, nts3d_friction, nts3d_kinematics, outside_face, \
    tangential_kinematics
from src_FEM.main.read_inp import read_inp
from test_contact_nts3d import assert_quadratic
from test_tetrahedron_tie import mesh, faces

XM = np.array([[0.0, 0.0, 0.0], [1.0, 0.1, 0.05], [-0.05, 0.9, -0.1]])
XS = np.array([0.3, 0.25, -0.06])
XI0 = np.array([0.45, 0.1])


def fd(fun, q, h=1e-6):
    # -d fun/dq (central differences)
    return np.array([-(fun(q+h*e)-fun(q-h*e))/(2*h)
                     for e in np.eye(len(q))]).T


# ------------------------------------------------- contact element

def test_linear_triangles():
    X = np.array([[0, 0], [2, 0], [0, 2], [1, 0], [1, 1], [0, 1]],
                 dtype=float)
    tri = linear_triangles([[1, 2, 3, 4, 5, 6], [7, 8, 9, 10], [1, 2, 3]])
    assert len(tri) == 6 and tri[4:] == [[7, 8, 9, 10], [1, 2, 3]]
    for t in tri[:4]:           # same orientation and area
        a, b, c = X[np.array(t)-1]
        assert np.linalg.det([b-a, c-a]) == pytest.approx(1.0)


def test_outside():
    for xi, d in [((0.2, 0.3), -0.4), ((0.0, 0.5), 0.0), ((-0.01, 0.5), 0.02),
                  ((0.6, 0.5), 0.2)]:
        assert outside_face(np.array(xi), 3) == pytest.approx(d)


def test_keep_triangle():
    # edge 2-3 between two triangles: the node stays on the triangle of the
    # last iteration if it is at most 2 % outside
    X = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.01], [5, 5, 0],
                  [6, 5, 0], [5, 6, 0]], dtype=float)
    fs = [[1, 2, 3], [2, 4, 3], [5, 6, 7]]
    Xf = [X[np.array(f)-1] for f in fs]
    near, far = np.array([0.502, 0.502, -1e-3]), np.array([0.6, 0.6, -1e-3])
    assert keep_triangle(near, Xf, fs, 0, 1) is not None
    assert keep_triangle(far, Xf, fs, 0, 1) is None
    assert keep_triangle(near, Xf, fs, -1, 1) is None    # was open
    assert keep_triangle(near, Xf, fs, 0, 2) is None     # no neighbour


@pytest.mark.parametrize('xs', [XS, XS+[-0.25, 0.1, -0.1]])
def test_force_and_tangent(xs):
    # gradient of the penalty potential and consistent tangent
    eps = 1e3
    q = np.concatenate([xs, XM.ravel()])
    f, K, xi, g = nts3d_element(xs, XM, eps)
    assert g < 0 and f.shape == (12,) and K.shape == (12, 12)

    def energy(r):
        return 0.5*eps*nts3d_kinematics(r[:3], r[3:].reshape(3, 3))[1]**2

    def force(r):
        return nts3d_element(r[:3], r[3:].reshape(3, 3), eps)[0]
    assert f == pytest.approx(fd(energy, q), abs=1e-6*abs(f).max())
    assert np.allclose(K, fd(force, q), atol=1e-6*abs(K).max())
    assert f.reshape(4, 3).sum(axis=0) == pytest.approx(np.zeros(3),
                                                        abs=1e-12)


@pytest.mark.parametrize('mu,state', [(5.0, STICK), (0.1, SLIP)])
def test_friction(mu, state):
    def call(r, e=None):
        return nts3d_friction(r[:3], r[3:].reshape(3, 3), XI0, 1e3, 1e3, mu,
                              e_prev=e)
    q = np.concatenate([XS, XM.ravel()])
    t = call(q)[3]
    f, K, st, t, xi0, limit = call(q, t)
    assert st == state
    assert np.allclose(K, fd(lambda r: call(r, t)[0], q), rtol=0,
                       atol=1e-7*abs(K).max())
    assert f.reshape(4, 3).sum(axis=0) == pytest.approx(np.zeros(3),
                                                        abs=1e-12)
    if state == SLIP:
        p = -1e3*nts3d_kinematics(XS, XM)[1]
        assert np.linalg.norm(t) == pytest.approx(mu*p)
        gT = tangential_kinematics(XS, XM, xi0)[0]
        assert 1e3*gT == pytest.approx(t, abs=1e-10)


# ------------------------------------------------- two blocks

def blocks(master, slave, nm, ns, x0=0.0, x1=1.0, d=0.0, h=1.0,
           penalty=1e5, top='', friction='', inc=1, solver='15, 1e-9',
           ctype=''):
    # master block [0,1]^3, slave block [x0,x1]^2 x [1-d,1+h-d] on top,
    # bottom supported in z, reference node 9000 on the top surface
    Xa, ca = mesh(master, 0, 1, nm)
    Xb, cb = mesh(slave, 0, 1, ns)
    o = len(Xa)
    fa, fb = faces(Xa, ca, master, 1), faces(Xb, cb, slave, 0)
    ft = faces(Xb, cb, slave, 1)
    Xb = np.c_[x0+(x1-x0)*Xb[:, :2], 1-d+h*Xb[:, 2]]
    X = np.vstack([Xa, Xb])
    num = lambda f, first: ''.join('%i, %s\n' % (e+first, s)
                                   for e, s, _ in f)
    nset = lambda name, idx: '*NSET, NSET=%s\n' % name+''.join(
        '%i\n' % (i+1) for i in idx)
    t = '*NODE\n'+''.join('%i, %.16g, %.16g, %.16g\n' % (i+1, *x)
                          for i, x in enumerate(X))
    t += '9000, %g, %g, %.16g\n' % (0.5*(x0+x1), 0.5*(x0+x1), 1+h-d)
    for etype, c, first, off in [(master, ca, 1, 0), (slave, cb, 5001, o)]:
        t += '*ELEMENT, TYPE=%s, ELSET=ALL\n' % etype+''.join(
            '%i, %s\n' % (i+first, ', '.join(map(str, k+off)))
            for i, k in enumerate(c))
    t += '*SURFACE, NAME=MASTER, TYPE=ELEMENT\n'+num(fa, 1)
    t += '*SURFACE, NAME=SLAVE, TYPE=ELEMENT\n'+num(fb, 5001)
    t += '*SURFACE, NAME=TOPS, TYPE=ELEMENT\n'+num(ft, 5001)
    t += nset('BOTTOM', np.nonzero(X[:o, 2] < 1e-9)[0])
    t += nset('TOP', o+np.nonzero(Xb[:, 2] > 1+h-d-1e-9)[0])
    find = lambda Y, p, off: off+1+np.argmin(np.linalg.norm(Y-p, axis=1))
    a = [find(Xa, [0, 0, 0], 0), find(Xa, [1, 0, 0], 0)]
    b = [find(Xb, [x0, x0, 1+h-d], o), find(Xb, [x1, x0, 1+h-d], o)]
    if friction:
        t += '*SURFACE INTERACTION, NAME=F\n*FRICTION\n%s\n' % friction
    t += '*CONTACT PAIR, PENALTY=%g%s%s\nSLAVE, MASTER\n' % (
        penalty, ', INTERACTION=F' if friction else '', ctype)
    t += '*MATERIAL, NAME=M\n*ELASTIC\n1000., 0.3\n*SOLID SECTION, ' \
         'ELSET=ALL, MATERIAL=M, FORMULATION=VOIGT\n'
    t += '*BOUNDARY\nBOTTOM, 3, 3\n%i, 1, 2\n%i, 2, 2\n' % tuple(a)
    top = top.replace('<B0>', str(b[0])).replace('<B1>', str(b[1]))
    if '9000' in top:
        t += '*COUPLING, CONSTRAINT NAME=C, REF NODE=9000, SURFACE=TOPS\n' \
             '*DISTRIBUTING\n'
    else:
        t = t.replace('9000, ', '** ')
    t += '*STEP, INC=%i\n*STATIC\n%g, 1.\n*SOLVER CONTROLS\n%s\n%s' \
         '*END STEP\n' % (inc, 1.0/inc, solver, top)
    return t, o


def run(tmp_path, text):
    fn = tmp_path/'model.inp'
    fn.write_text(text)
    with contextlib.redirect_stdout(io.StringIO()) as out:
        res = fem(str(fn), str(tmp_path/'out'), return_all=True)
    return res, out.getvalue()


@pytest.mark.parametrize('etype', ['C3D4', 'C3D10'])
def test_matching_meshes_homogeneous(tmp_path, etype):
    # uniform pressure P/A = 10, large penalty: homogeneous stress state
    d = 1e-6
    text, o = blocks(etype, etype, (2, 2, 1), (2, 2, 1), d=d, penalty=1e8,
                     top='*BOUNDARY\n<B0>, 1, 2\n<B1>, 2, 2\n*CLOAD\n'
                         '9000, 3, -10.\n', solver='15, 1e-6')
    res, out = run(tmp_path, text)
    assert res['cutbacks'] == 0
    for el in res['elements']:
        assert np.array(el.statVar[:9]) == pytest.approx([0]*8+[-10.0],
                                                         abs=1e-2)
    f = res['fcont'][3*o+2:3*len(res['X1']):3]
    assert f.sum() == pytest.approx(10.0, rel=1e-6)


@pytest.mark.parametrize('master,slave', [
    ('C3D4', 'C3D8'), ('C3D10', 'C3D8'), ('C3D8', 'C3D4'), ('C3D8', 'C3D10'),
    ('C3D10', 'C3D10')])
def test_non_matching(tmp_path, master, slave):
    # equilibrium, quadratic convergence
    ns = (2, 2, 1) if slave == 'C3D10' else (3, 3, 1)
    text, o = blocks(master, slave, (2, 2, 1), ns, 0.15, 0.85, h=0.5,
                     top='*BOUNDARY\nTOP, 1, 2\nTOP, 3, 3, -0.005\n', inc=2)
    res, out = run(tmp_path, text)
    assert res['cutbacks'] == 0
    f = res['fcont'].reshape(-1, 3)
    assert f.sum(axis=0) == pytest.approx(np.zeros(3), abs=1e-10)
    assert np.all(f[o:, 2] >= 0.0) and f[o:, 2].sum() > 0.5
    assert res['freac'][2:3*o:3].sum() == pytest.approx(f[o:, 2].sum(),
                                                        rel=1e-8)
    assert_quadratic(out)


def test_same_force_as_hexahedra(tmp_path):
    # C3D8 and C3D10 master body with the same nodes
    F = []
    for master, nm in [('C3D8', (6, 6, 6)), ('C3D10', (3, 3, 3))]:
        text, o = blocks(master, 'C3D8', nm, (4, 4, 2), 0.25, 0.75, h=0.5,
                         top='*BOUNDARY\nTOP, 1, 2\nTOP, 3, 3, -0.005\n',
                         penalty=1e3, solver='30, 1e-9')
        res = run(tmp_path, text)[0]
        assert res['cutbacks'] == 0
        F.append(res['fcont'][3*o+2::3].sum())
    assert F[1] == pytest.approx(F[0], rel=0.03)


@pytest.mark.parametrize('master,slave', [('C3D10', 'C3D8'),
                                          ('C3D4', 'C3D4')])
def test_full_slip(tmp_path, master, slave):
    # block pressed on and moved sideways: |t| = mu p at all nodes. The
    # slave nodes move from one triangle to the next
    mu = 0.1
    text, o = blocks(
        master, slave, (2, 2, 1), (3, 3, 1), 0.15, 0.75, d=1e-5, h=0.2,
        friction='%g' % mu, inc=10, solver='30, 1e-9',
        top='*BOUNDARY\nTOP, 1, 1, 0.03\nTOP, 2, 2, 0.04\n'
            'TOP, 3, 3, -0.004\n')
    res, out = run(tmp_path, text)
    c = res['contacts'][0]
    assert list(c.state) == [SLIP]*16
    p = -1e5*np.array(c.gap)
    assert np.linalg.norm(c.tforce, axis=1) == pytest.approx(mu*p, rel=1e-9)
    FT = np.sum(c.tforce, axis=0)[:2]
    assert FT/np.linalg.norm(FT) == pytest.approx([0.6, 0.8], abs=0.05)
    f = res['fcont'].reshape(-1, 3)
    assert f.sum(axis=0) == pytest.approx(np.zeros(3), abs=1e-9)
    assert f[o:, :2].sum(axis=0)@[0.6, 0.8] < 0


def test_input(tmp_path):
    # C3D10 master: 4 triangles per face, normal out of the master body
    text, o = blocks('C3D10', 'C3D8', (1, 1, 1), (1, 1, 1),
                     top='*BOUNDARY\nTOP, 1, 3\n')
    fn = tmp_path/'m.inp'
    fn.write_text(text)
    inp = read_inp(str(fn))
    segs = inp[21][0][2][3]
    assert len(segs) == 8
    area = 0.0
    for s in segs:
        X = inp[10][np.array(s)-1]
        n = 0.5*np.cross(X[1]-X[0], X[2]-X[0])
        assert n[2] > 0
        area += n[2]
    assert area == pytest.approx(1.0)


def test_example(tmp_path):
    fn = os.path.join(ROOT, 'examples', 'contact_tet10_3d.inp')
    res, out = run(tmp_path, open(fn).read())
    f = res['fcont'].reshape(-1, 3)
    assert f.sum(axis=0) == pytest.approx(np.zeros(3), abs=1e-8)
    assert res['contacts'][0].nactive == 36 and res['cutbacks'] == 0
