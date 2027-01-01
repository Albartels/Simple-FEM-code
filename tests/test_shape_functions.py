#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for the shape functions and the B-matrix (ansatz_function.py), which
# are used by the elements, the 3d contact and the tie constraints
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

from src_FEM.element.ansatz_function import shape_function, \
    gaussintegrationdata, b_matrix, CORNERS, D2N_QUAD
from src_FEM.element.voigt import strain_to_voigt

TYPES = [(1, 2), (2, 4), (3, 8)]
H = 1.0e-30


def points(ndm, n, seed=0):
    return np.random.default_rng(seed).uniform(-1.0, 1.0, (n, ndm))


@pytest.mark.parametrize('ndm,nen', TYPES)
def test_nodes_and_partition_of_unity(ndm, nen):
    # N_a(xi_b) = delta_ab, sum N_a = 1, sum dN_a = 0, sum N_a xi_a = xi
    assert np.array_equal(shape_function(ndm, nen, CORNERS[ndm, nen])[0],
                          np.eye(nen))
    # number of points neither 1 nor nen
    xi = points(ndm, 5)
    N, dN = shape_function(ndm, nen, xi)
    assert N.shape == (5, nen) and dN.shape == (5, nen, ndm)
    assert np.allclose(N.sum(axis=1), 1.0, atol=1e-14)
    assert np.allclose(dN.sum(axis=1), 0.0, atol=1e-14)
    assert np.allclose(N @ CORNERS[ndm, nen], xi, atol=1e-14)


def test_explicit_formula_quadrilateral():
    # node numbering: counter-clockwise, starting at (-1,-1)
    x, y = 0.3, -0.7
    N, dN = shape_function(2, 4, [x, y])
    assert np.allclose(N, 0.25*np.array([(1-x)*(1-y), (1+x)*(1-y),
                                         (1+x)*(1+y), (1-x)*(1+y)]),
                       atol=1e-15)
    assert np.allclose(dN, 0.25*np.array([[-(1-y), -(1-x)], [1-y, -(1+x)],
                                          [1+y, 1+x], [-(1+y), 1-x]]),
                       atol=1e-15)


@pytest.mark.parametrize('ndm,nen', TYPES)
def test_derivatives_complex_step(ndm, nen):
    xi = points(ndm, 6)
    N, dN = shape_function(ndm, nen, xi)
    for ii in range(ndm):
        z = xi.astype(complex)
        z[:, ii] += 1j*H
        Nz, dNz = shape_function(ndm, nen, z)
        assert np.iscomplexobj(Nz) and np.iscomplexobj(dNz)
        assert np.allclose(Nz.real, N, atol=1e-15)
        assert np.allclose(Nz.imag/H, dN[:, :, ii], atol=1e-14)
        if (ndm, nen) == (2, 4):
            # second derivatives: only the mixed one is not zero
            d2 = np.zeros((4, 2))
            d2[:, 1-ii] = D2N_QUAD
            assert np.allclose(dNz.imag/H, d2, atol=1e-14)


@pytest.mark.parametrize('ndm,nen', TYPES)
def test_one_point_and_several_points(ndm, nen):
    xi = points(ndm, 3)
    N, dN = shape_function(ndm, nen, xi)
    for q in range(3):
        Nq, dNq = shape_function(ndm, nen, xi[q])
        assert Nq.shape == (nen,) and dNq.shape == (nen, ndm)
        assert np.array_equal(Nq, N[q]) and np.array_equal(dNq, dN[q])


@pytest.mark.parametrize('ndm,nen,nqp', [(1, 2, 1), (2, 4, 1), (2, 4, 4),
                                         (3, 8, 8)])
def test_integration(ndm, nen, nqp):
    # int N_a dxi = 2^ndm/nen
    w, q = gaussintegrationdata(ndm, nen, nqp)
    assert np.allclose(w @ shape_function(ndm, nen, q)[0], 2.0**ndm/nen,
                       atol=1e-14)


def test_undefined_element():
    with pytest.raises(SystemExit, match='ndm=2, nen=5'):
        shape_function(2, 5, [0.0, 0.0])


@pytest.mark.parametrize('ndm,nen', [(2, 4), (3, 8)])
@pytest.mark.parametrize('dtype', [float, complex])
def test_b_matrix(ndm, nen, dtype):
    # B ue = strain in Voigt notation of the tensor sym(grad u)
    rng = np.random.default_rng(1)
    G = rng.standard_normal((nen, ndm)).astype(dtype)
    if dtype is complex:
        G = G+1j*rng.standard_normal((nen, ndm))
    ue = rng.standard_normal((ndm, nen))
    eps = np.zeros((3, 3), dtype=dtype)
    eps[:ndm, :ndm] = 0.5*(ue @ G+(ue @ G).T)
    B = b_matrix(G)
    assert B.shape == (6, ndm*nen) and B.dtype == G.dtype
    assert np.allclose(B @ ue.reshape(-1, order='F'), strain_to_voigt(eps),
                       atol=1e-13)
