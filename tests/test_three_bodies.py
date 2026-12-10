#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Test with three bodies (examples/tie_contact_coupling_2d.inp):
#   body A [0,1]x[0,1] and body B [1,2]x[0,1] are connected by a *TIE
#   (non matching meshes), both are clamped at y=0
#   body C [0.5,1.5]x[1,1.5] lies on A AND B (node-to-segment contact, the
#   master surface consists of the top faces of A and B) and is pressed onto
#   them by a force F2=-P at a reference node, which is coupled to the top
#   face of C by a distributing coupling (RBE3)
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

EXAMPLE = os.path.join(ROOT, 'examples', 'tie_contact_coupling_2d.inp')

P = 20.0                     # load at the reference node
NODES_A = range(1, 26)       # 5x5 nodes
NODES_B = range(26, 50)      # 4x6 nodes (x=1 ... 2)
NODES_C = range(50, 68)      # 6x3 nodes
C_BOTTOM = range(50, 56)     # slave nodes of the contact
C_TOP = range(62, 68)        # coupling nodes (RBE3)
RP = 68                      # reference node
C_FIX = 65                   # u1=0 (horizontal rigid body motion of C)
NDF = 2


def dof(node, d):
    return (node-1)*NDF+d-1


@pytest.fixture(scope='module')
def res(tmp_path_factory):
    out = str(tmp_path_factory.mktemp('three_bodies'))
    with contextlib.redirect_stdout(io.StringIO()):
        return fem(EXAMPLE, out, return_all=True)


def test_model_numbering(res):
    # guards the node numbers used in this file
    X = res['X1']
    assert res['nnp'] == RP
    assert np.allclose(X[RP-1, :2], [1.0, 1.5], atol=1e-5)
    assert np.allclose(X[[n-1 for n in C_BOTTOM], 1], 1.0, atol=1e-5)
    assert np.allclose(X[[n-1 for n in C_TOP], 1], 1.5, atol=1e-5)
    assert np.allclose(X[C_FIX-1, :2], [1.1, 1.5], atol=1e-5)
    assert X[[n-1 for n in NODES_A], 0].max() == pytest.approx(1.0)
    assert X[[n-1 for n in NODES_B], 0].min() == pytest.approx(1.0)


def test_contact_on_both_bodies(res):
    contact, = res['contacts']
    assert contact.type == 'nts'
    assert list(contact.slave_nodes) == list(C_BOTTOM)
    # all slave nodes of C are in contact (small penetration only)
    assert contact.nactive == len(C_BOTTOM)
    assert np.all(contact.gap < 0.0)
    assert np.all(contact.gap > -1e-3)
    # active segments belong to body A and to body B
    segs = [contact.master_segments[s-1] for s in contact.segment]
    on_A = [all(n in NODES_A for n in s) for s in segs]
    on_B = [all(n in NODES_B for n in s) for s in segs]
    assert all(a or b for a, b in zip(on_A, on_B))
    assert any(on_A) and any(on_B)


def test_contact_forces_carry_the_load(res):
    fc = res['fcont']
    # contact forces on C sum up to the load P (pushing C upwards)
    fy_C = sum(fc[dof(n, 2)] for n in C_BOTTOM)
    assert fy_C == pytest.approx(P, rel=1e-8)
    assert all(fc[dof(n, 2)] > 0.0 for n in C_BOTTOM)
    # action = reaction: the forces on A and B balance those on C
    fy_AB = sum(fc[dof(n, 2)] for n in list(NODES_A)+list(NODES_B))
    assert fy_AB == pytest.approx(-P, rel=1e-8)
    assert np.sum(fc[0::NDF]) == pytest.approx(0.0, abs=1e-10)
    # both bodies A and B carry a part of the load
    fy_A = sum(fc[dof(n, 2)] for n in NODES_A)
    fy_B = sum(fc[dof(n, 2)] for n in NODES_B)
    assert fy_A < -0.2*P and fy_B < -0.2*P


def test_global_equilibrium(res):
    fr = res['freac']
    nnp = res['nnp']
    # reactions at y=0 (A, B) and at C_FIX balance the load at the RP
    assert np.sum(fr[0:nnp*NDF:NDF]) == pytest.approx(0.0, abs=1e-10)
    assert np.sum(fr[1:nnp*NDF:NDF]) == pytest.approx(P, rel=1e-10)
    # the support of C in x is only needed for the rigid body mode
    assert abs(fr[dof(C_FIX, 1)]) < 0.01*P
    # no reaction in y at body C
    assert all(fr[dof(n, 2)] == 0.0 for n in NODES_C)


def test_tie_condition(res):
    tie = res['constraints']
    u = res['u']
    # u = T u_I: all dependent dofs (tie and coupling) are fulfilled
    assert np.allclose(u, tie.T @ u[tie.indepDofs], atol=1e-14)
    # interface x=1: the mortar tie (u_B = D^-1 M u_A) is a weak (L2)
    # condition, the nodes of B follow the edge of A only approximately
    X = res['X1']
    A_edge = sorted([n for n in NODES_A if abs(X[n-1, 0]-1) < 1e-12],
                    key=lambda n: X[n-1, 1])
    yA = X[[n-1 for n in A_edge], 1]
    umax = np.abs(u).max()
    for n in NODES_B:
        if abs(X[n-1, 0]-1.0) < 1e-12:
            for d in (1, 2):
                uA = [u[dof(m, d)] for m in A_edge]
                assert u[dof(n, d)] == pytest.approx(
                    np.interp(X[n-1, 1], yA, uA), abs=5e-3*umax)


def test_load_path_through_tie(res):
    # free body B: contact force from C + support + tie force from A = 0
    fc, fr, ft = res['fcont'], res['freac'], res['fconstraint']
    for d in (1, 2):
        i = [dof(n, d) for n in NODES_B]
        assert np.sum(fc[i]+fr[i]+ft[i]) == pytest.approx(0.0, abs=1e-9)
    # the tie really transfers forces between A and B
    assert abs(sum(ft[dof(n, 2)] for n in NODES_B)) > 0.05*P
    # (no such check for A: the tie force at the clamped master node 5
    #  is contained in the support reaction there)


def test_distributing_coupling(res):
    u = res['u']
    ft = res['fconstraint']
    # load P is distributed onto the top face of C (uniform weighting:
    # tributary lengths 0.1, 0.2, ..., 0.2, 0.1)
    w = np.array([1, 2, 2, 2, 2, 1])/10.0
    fy = np.array([ft[dof(n, 2)] for n in C_TOP])
    assert np.allclose(fy, -P*w, rtol=1e-10)
    # RP lies on the centroid of the coupling nodes: u_R = sum w_i u_i
    uy = np.array([u[dof(n, 2)] for n in C_TOP])
    assert u[dof(RP, 2)] == pytest.approx(w @ uy, rel=1e-10)
    # C is pressed down
    assert u[dof(RP, 2)] < 0.0
