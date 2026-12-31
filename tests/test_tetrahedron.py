#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for the tetrahedra with 4 and 10 nodes: shape functions, integration
# rules and the element routines (tensor and Voigt notation) for one element
# run with:  python -m pytest tests
#
# coded by abartels
###############################################################################

import os
import sys
from math import factorial

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)

from src_FEM.element.ansatz_function import shape_function, \
    gaussintegrationdata
from src_FEM.element.element_linear_elastic import element_linear_elastic
from src_FEM.element.element_linear_elastic_voigt import \
    element_linear_elastic_voigt

H = 1.0e-30
E, NU = 210000.0, 0.3
ROUTINES = [element_linear_elastic, element_linear_elastic_voigt]
TYPES = [(4, 1), (10, 4)]       # nen, nqp

# node coordinates, written out independently of the code (Abaqus numbering)
NODES = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1],
                  [.5, 0, 0], [.5, .5, 0], [0, .5, 0],
                  [0, 0, .5], [.5, 0, .5], [0, .5, .5]])
# distorted element with straight edges: X = X0 + F xi
F = np.array([[2.0, 0.3, 0.1], [0.1, 1.5, 0.4], [0.0, 0.2, 1.2]])
X0 = np.array([0.5, -1.0, 2.0])
VOLUME = np.linalg.det(F)/6.0


def points(n, seed=0):
    # random points inside of the tetrahedron
    return np.random.default_rng(seed).dirichlet(np.ones(4), n)[:, 1:]


def coordinates(nen):
    return (X0+NODES[:nen] @ F.T).T


def curved():
    # 10 nodes, mid-side nodes moved: curved edges
    X = coordinates(10)
    X[:, 4:] += np.random.default_rng(3).uniform(-0.05, 0.05, (3, 6))
    return X


def call(routine, nen, nqp, X, ue, b=(0.0, 0.0, 0.0)):
    class mat():
        Parameter = [E, NU]
    s = [0.0]*10
    fvol, _, fint, K = routine(0, 3, 3, nen, nqp, 10, mat, np.array(b), X,
                               ue, s, list(s))
    return fvol, fint, K, np.array(s, dtype=float)


@pytest.mark.parametrize('nen', [4, 10])
def test_shape_functions(nen):
    # N_a(xi_b) = delta_ab, sum N_a = 1, sum dN_a = 0, sum N_a xi_a = xi
    assert np.allclose(shape_function(3, nen, NODES[:nen])[0], np.eye(nen),
                       atol=1e-15)
    xi = points(5)
    N, dN = shape_function(3, nen, xi)
    assert N.shape == (5, nen) and dN.shape == (5, nen, 3)
    assert np.allclose(N.sum(axis=1), 1.0, atol=1e-14)
    assert np.allclose(dN.sum(axis=1), 0.0, atol=1e-14)
    assert np.allclose(N @ NODES[:nen], xi, atol=1e-14)
    # one point
    N1, dN1 = shape_function(3, nen, xi[2])
    assert N1.shape == (nen,) and dN1.shape == (nen, 3)
    assert np.allclose(N1, N[2]) and np.allclose(dN1, dN[2])


def test_quadratic_completeness():
    # 10 nodes: every quadratic polynomial is represented exactly
    def f(x):
        return 1+x[:, 0]-2*x[:, 1]**2+3*x[:, 0]*x[:, 2]+x[:, 1]*x[:, 2]
    xi = points(6)
    assert np.allclose(shape_function(3, 10, xi)[0] @ f(NODES), f(xi),
                       atol=1e-14)


@pytest.mark.parametrize('nen', [4, 10])
def test_derivatives_complex_step(nen):
    xi = points(6)
    _, dN = shape_function(3, nen, xi)
    for ii in range(3):
        z = xi.astype(complex)
        z[:, ii] += 1j*H
        assert np.allclose(shape_function(3, nen, z)[0].imag/H, dN[:, :, ii],
                           atol=1e-14)


@pytest.mark.parametrize('nqp,degree', [(1, 1), (4, 2)])
def test_integration_exact(nqp, degree):
    # int x^i y^j z^k dV = i! j! k!/(i+j+k+3)!
    for nen in (4, 10):
        w, q = gaussintegrationdata(3, nen, nqp)
        for i in range(degree+1):
            for j in range(degree+1-i):
                for k in range(degree+1-i-j):
                    exact = factorial(i)*factorial(j)*factorial(k) \
                        / factorial(i+j+k+3)
                    assert w @ (q[:, 0]**i*q[:, 1]**j*q[:, 2]**k) == \
                        pytest.approx(exact, abs=1e-15)


@pytest.mark.parametrize('ndm,nen,nqp,text', [
    (1, 2, 3, 'line, nqp=3'), (2, 4, 9, 'quad, nqp=9'),
    (3, 8, 4, 'hex, nqp=4'), (3, 4, 8, 'tet, nqp=8'),
    (2, 3, 1, 'ndm=2, nen=3'), (4, 4, 1, 'ndm=4, nen=4')])
def test_undefined_rule(ndm, nen, nqp, text):
    # the rule follows from the element shape, clear message otherwise
    with pytest.raises(SystemExit, match=text):
        gaussintegrationdata(ndm, nen, nqp)


@pytest.mark.parametrize('routine', ROUTINES)
@pytest.mark.parametrize('nen,nqp', TYPES)
def test_constant_strain(routine, nen, nqp):
    # linear displacement field: exact stress, volume and nodal forces
    A = np.random.default_rng(0).uniform(-1e-3, 1e-3, (3, 3))
    X = coordinates(nen)
    ue = A @ X
    _, fint, K, s = call(routine, nen, nqp, X, ue)
    eps = 0.5*(A+A.T)
    sig = E/(1+NU)*(eps+NU/(1-2*NU)*np.trace(eps)*np.eye(3))
    assert np.allclose(s[:9].reshape(3, 3), sig, rtol=1e-11, atol=1e-9)
    assert s[9] == pytest.approx(VOLUME, rel=1e-13)
    # virtual work of the internal forces: -u.fint = sig:eps V
    assert -ue.reshape(-1, order='F') @ fint == \
        pytest.approx(np.sum(sig*eps)*VOLUME, rel=1e-11)
    assert np.allclose(fint, -K @ ue.reshape(-1, order='F'), atol=1e-8)


@pytest.mark.parametrize('routine', ROUTINES)
@pytest.mark.parametrize('nen,nqp', TYPES)
def test_rigid_body_modes(routine, nen, nqp):
    # symmetric stiffness with exactly 6 zero eigenvalues, others positive
    K = call(routine, nen, nqp, coordinates(nen), np.zeros((3, nen)))[2]
    assert np.allclose(K, K.T, atol=1e-10*abs(K).max())
    ew = np.linalg.eigvalsh(K)
    assert np.all(abs(ew[:6]) < 1e-10*ew[-1]) and ew[6] > 1e-6*ew[-1]


@pytest.mark.parametrize('routine', ROUTINES)
@pytest.mark.parametrize('nen,nqp', TYPES)
def test_body_force(routine, nen, nqp):
    # 4 nodes: 1/4 each; 10 nodes: corners -1/20, mid-side nodes 1/5
    b = np.array([1.0, -2.0, 3.0])
    f = call(routine, nen, nqp, coordinates(nen), np.zeros((3, nen)), b)[0]
    part = np.full(4, 0.25) if nen == 4 else np.r_[[-0.05]*4, [0.2]*6]
    assert np.allclose(f.reshape(nen, 3), np.outer(part, b)*VOLUME,
                       atol=1e-13)


@pytest.mark.parametrize('routine', ROUTINES)
def test_linear_stress_field(routine):
    # 10 nodes, pure bending (quadratic displacements, no body force): the
    # strain energy is exact, u from sig_11 = E k y
    k = 1.0e-3
    X = coordinates(10)
    x, y, z = X
    ue = k*np.array([x*y, -0.5*(x**2+NU*(y**2-z**2)), -NU*y*z])
    K = call(routine, 10, 4, X, ue)[2]
    uv = ue.reshape(-1, order='F')
    w, q = gaussintegrationdata(3, 10, 4)       # int y^2 dV: quadratic
    yq = X0[1]+q @ F[1]
    assert uv @ K @ uv == pytest.approx(
        E*k**2*np.linalg.det(F)*(w @ yq**2), rel=1e-10)


@pytest.mark.parametrize('nen,nqp,X', [(4, 1, coordinates(4)),
                                       (10, 4, coordinates(10)),
                                       (10, 4, curved())])
def test_tensor_and_voigt(nen, nqp, X):
    ue = np.random.default_rng(2).uniform(-1e-3, 1e-3, (3, nen))
    r1, r2 = (call(r, nen, nqp, X, ue, (1.0, 2.0, 3.0)) for r in ROUTINES)
    for a, b in zip(r1, r2):
        assert np.allclose(a, b, rtol=1e-11, atol=1e-11*abs(a).max())


def test_curved_constant_strain():
    # curved edges: a linear displacement field still gives constant stress
    A = np.diag([1e-3, 0.0, 0.0])
    X = curved()
    s = call(ROUTINES[1], 10, 4, X, A @ X)[3]
    c = E/((1+NU)*(1-2*NU))*1e-3
    assert np.allclose(s[:9].reshape(3, 3), c*np.diag([1-NU, NU, NU]),
                       atol=1e-9)


@pytest.mark.parametrize('routine', ROUTINES)
def test_wrong_orientation(routine):
    # node 4 on the wrong side: detJac < 0
    X = coordinates(4)[:, [0, 2, 1, 3]]
    with pytest.raises(SystemExit, match='detJac'):
        call(routine, 4, 1, X, np.zeros((3, 4)))
