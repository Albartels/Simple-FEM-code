#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for the couplings (kinematic = RBE2, distributing = RBE3) and for
# the error messages of constraints which are not possible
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

from FEM import fem
from src_FEM.main.read_inp import read_inp, InputError
from src_FEM.main.coupling_constraint import (coupling_preprocessing,
                                              rotation_dofs, cross_matrix)

EXAMPLES = os.path.join(ROOT, 'examples')


def run(fn, tmp_path):
    return fem(fn, str(tmp_path/'out'), return_all=True)


def write(tmp_path, text):
    fn = tmp_path/'model.inp'
    fn.write_text(text)
    return str(fn)


def gdof(res, node, dof):
    if dof <= res['ndf']:
        return (node-1)*res['ndf']+dof-1
    return res['rotdofs'][(node, dof)]


###############################################################################
# 2d block (2 x 1, 4x2 CPE4), nodes 1..15, reference node 16 at (2, 0.5)
###############################################################################
def block_2d(coupling, boundary, cload, extra=''):
    nodes = '\n'.join('%i, %g, %g' % (1+i+5*j, 0.5*i, 0.5*j)
                      for j in range(3) for i in range(5))
    elems = '\n'.join('%i, %i, %i, %i, %i' % (1+i+4*j, 1+i+5*j, 2+i+5*j,
                                              7+i+5*j, 6+i+5*j)
                      for j in range(2) for i in range(4))
    return """*NODE
%s
*NODE, NSET=RP
16, 2, 0.5
*ELEMENT, TYPE=CPE4, ELSET=ALL
%s
*ELSET, ELSET=RIGHT
4, 8
*SURFACE, NAME=RIGHT_FACE, TYPE=ELEMENT
RIGHT, S2
*NSET, NSET=LEFT
1, 6, 11
%s
*MATERIAL, NAME=MAT
*ELASTIC
1000, 0.3
*SOLID SECTION, ELSET=ALL, MATERIAL=MAT
*STEP
*STATIC
1, 1
*BOUNDARY
%s
*CLOAD
%s
*END STEP
""" % (nodes, elems, coupling+extra, boundary, cload)


RBE3 = """*COUPLING, CONSTRAINT NAME=LOAD, REF NODE=RP, SURFACE=RIGHT_FACE
*DISTRIBUTING
"""
RBE2 = """*COUPLING, CONSTRAINT NAME=PLATE, REF NODE=RP, SURFACE=RIGHT_FACE
*KINEMATIC
"""


###############################################################################
# distributing coupling (RBE3)
###############################################################################
def test_rbe3_tension_patch_test(tmp_path):
    # tension F=10 at the reference node: with area weights the nodal forces
    # are consistent -> homogeneous stress sigma_xx = F/A = 10
    fn = write(tmp_path, block_2d(RBE3, 'LEFT, 1, 1\n1, 2, 2', 'RP, 1, 10.0'))
    res = run(fn, tmp_path)
    for el in res['elements']:
        sig = np.array(el.statVar[:9]).reshape(3, 3)
        assert sig[0, 0] == pytest.approx(10.0, abs=1e-9)
        assert sig[1, 1] == pytest.approx(0.0, abs=1e-9)
    # reference node: weighted average of the coupling nodes
    exx = (1-0.3**2)/1000*10.0
    assert res['u'][gdof(res, 16, 1)] == pytest.approx(2.0*exx)


def test_rbe3_forces_statically_equivalent(tmp_path):
    fn = write(tmp_path, block_2d(RBE3, 'LEFT, 1, 2',
                                  'RP, 1, 3.0\nRP, 2, -1.0\nRP, 6, 0.5'))
    res = run(fn, tmp_path)
    fc = res['fconstraint']
    X = res['X1']
    face = [5, 10, 15]
    F = np.array([fc[gdof(res, n, 1)] for n in face]), \
        np.array([fc[gdof(res, n, 2)] for n in face])
    assert F[0].sum() == pytest.approx(3.0)
    assert F[1].sum() == pytest.approx(-1.0)
    # moment about the reference node = applied moment
    M = sum((X[n-1, 0]-2.0)*F[1][ii]-(X[n-1, 1]-0.5)*F[0][ii]
            for ii, n in enumerate(face))
    assert M == pytest.approx(0.5)
    # the face is not rigid: the nodes of the face do not stay on a line
    ux = [res['u'][gdof(res, n, 1)] for n in face]
    assert abs(ux[0]-2*ux[1]+ux[2]) > 1e-6


@pytest.mark.parametrize('method', ['UNIFORM', 'LINEAR', 'QUADRATIC',
                                    'CUBIC'])
def test_rbe3_reproduces_rigid_body_motion(method):
    # u_i = a + w x (X_i - X_R)  ->  u_R = a, theta_R = w
    rng = np.random.default_rng(1)
    X1 = np.vstack([rng.random((7, 3)), [[0.5, 0.5, 0.5]]])
    cpl = [{'name': 'C', 'type': 'distributing', 'ref_node': 8,
            'nodes': list(range(1, 8)), 'facets': None,
            'dofs': [1, 2, 3, 4, 5, 6], 'weighting': method,
            'influence_radius': None}]
    rotdofs, nrot = rotation_dofs(cpl, 3, 3, 8)
    con = coupling_preprocessing(cpl, X1, 3, 3, rotdofs)
    a = np.array([0.1, -0.2, 0.3])
    w = np.array([0.01, 0.02, -0.03])
    u = np.zeros(3*8+nrot)
    for n in range(1, 8):
        u[3*(n-1):3*n] = a+np.cross(w, X1[n-1]-X1[7])
    for sdof, mdofs, coeffs, info in con:
        value = sum(c*u[m] for m, c in zip(mdofs, coeffs))
        expected = a[info['dof']-1] if info['dof'] <= 3 else w[info['dof']-4]
        assert value == pytest.approx(expected, abs=1e-12)


###############################################################################
# kinematic coupling (RBE2)
###############################################################################
def test_rbe2_rigid_face_and_rotation(tmp_path):
    # prescribed rotation at the reference node: the face follows rigidly
    fn = write(tmp_path, block_2d(RBE2, 'LEFT, 1, 2\nRP, 6, 6, 0.01',
                                  'RP, 1, 0.0'))
    res = run(fn, tmp_path)
    u, X = res['u'], res['X1']
    uR = np.array([u[gdof(res, 16, 1)], u[gdof(res, 16, 2)]])
    th = u[gdof(res, 16, 6)]
    assert th == pytest.approx(0.01)
    for n in [5, 10, 15]:
        r = X[n-1]-X[15]
        ui = np.array([u[gdof(res, n, 1)], u[gdof(res, n, 2)]])
        assert np.allclose(ui, uR+th*np.array([-r[1], r[0]]), atol=1e-14)
    # reaction moment at the reference node balances the support moment
    M_rp = res['freac'][gdof(res, 16, 6)]
    fr = res['freac']
    M_left = sum((X[n-1, 0]-2.0)*fr[gdof(res, n, 2)]
                 -(X[n-1, 1]-0.5)*fr[gdof(res, n, 1)] for n in [1, 6, 11])
    assert M_rp > 0.0
    assert M_rp+M_left == pytest.approx(0.0, abs=1e-10)


def test_example_coupling_2d(tmp_path):
    res = run(os.path.join(EXAMPLES, 'coupling_2d.inp'), tmp_path)
    nnp = res['nnp']
    R1, R2 = nnp-1, nnp
    fr = res['freac']
    assert fr[gdof(res, R1, 2)] == pytest.approx(1.0)
    assert fr[gdof(res, R1, 6)] == pytest.approx(3.5)
    # left end face is clamped rigidly
    X = res['X1']
    left = [i+1 for i in range(nnp-2) if X[i, 0] == 0.0]
    assert np.allclose([res['u'][gdof(res, n, d)] for n in left
                        for d in (1, 2)], 0.0, atol=1e-14)


def test_example_coupling_3d_equilibrium(tmp_path):
    res = run(os.path.join(EXAMPLES, 'coupling_3d.inp'), tmp_path)
    nnp, X, u = res['nnp'], res['X1'], res['u']
    f = res['freac']+res['fsur']
    F = np.zeros(3)
    M = np.zeros(3)
    for n in range(1, nnp+1):
        fn = np.array([f[gdof(res, n, d)] for d in (1, 2, 3)])
        F += fn
        M += np.cross(X[n-1], fn)
    R = nnp-1          # reference node of the kinematic coupling
    M += np.array([f[gdof(res, R, d)] for d in (4, 5, 6)])
    assert np.allclose(F, 0.0, atol=1e-10)
    assert np.allclose(M, 0.0, atol=1e-10)
    # end plate rotates rigidly by 0.01 about the beam axis
    th = np.array([u[gdof(res, R, d)] for d in (4, 5, 6)])
    assert np.allclose(th, [0.01, 0.0, 0.0])
    for n in [i+1 for i in range(nnp-2) if abs(X[i, 0]-4.0) < 1e-12]:
        ui = np.array([u[gdof(res, n, d)] for d in (1, 2, 3)])
        assert np.allclose(ui, np.cross(th, X[n-1]-X[R-1]), atol=1e-14)


###############################################################################
# constraints which are not possible: error messages
###############################################################################
def test_error_boundary_at_rbe3_reference_node(tmp_path):
    fn = write(tmp_path, block_2d(RBE3, 'LEFT, 1, 2\nRP, 1, 1, 0.01',
                                  'RP, 2, 1.0'))
    with pytest.raises(SystemExit, match='distributing coupling'):
        run(fn, tmp_path)


def test_error_boundary_on_rbe2_coupling_node(tmp_path):
    fn = write(tmp_path, block_2d(RBE2, 'LEFT, 1, 2\n10, 1, 1',
                                  'RP, 1, 1.0'))
    with pytest.raises(SystemExit, match='kinematic coupling'):
        run(fn, tmp_path)


def test_error_node_in_two_constraints(tmp_path):
    second = RBE2.replace('PLATE', 'PLATE2').replace('REF NODE=RP',
                                                     'REF NODE=17')
    text = block_2d(RBE2, 'LEFT, 1, 2\n17, 1, 2', 'RP, 1, 1.0',
                    extra=second).replace('16, 2, 0.5',
                                          '16, 2, 0.5\n*NODE\n17, 3, 0.5')
    fn = write(tmp_path, text)
    with pytest.raises(SystemExit, match='two constraints'):
        run(fn, tmp_path)


def test_error_rotations_without_translations(tmp_path):
    fn = write(tmp_path, block_2d(RBE2+'6, 6\n', 'LEFT, 1, 2\n',
                                  'RP, 6, 1.0'))
    with pytest.raises(SystemExit, match='rotational dofs without'):
        run(fn, tmp_path)


def test_error_uncoupled_reference_dof_without_stiffness(tmp_path):
    # only dof 1 coupled: dof 2 of the reference node has no stiffness
    fn = write(tmp_path, block_2d(RBE2+'1, 1\n', 'LEFT, 1, 2',
                                  'RP, 1, 1.0'))
    with pytest.raises(SystemExit, match='no stiffness'):
        run(fn, tmp_path)


def test_error_undefined_rbe3_rotation():
    # coupling nodes on one line: rotation about this line is undefined
    X1 = np.array([[0.0, 0, 0], [1.0, 0, 0], [2.0, 0, 0], [1.0, 1, 0]])
    cpl = [{'name': 'C', 'type': 'distributing', 'ref_node': 4,
            'nodes': [1, 2, 3], 'facets': None, 'dofs': [1, 2, 3, 4],
            'weighting': 'UNIFORM', 'influence_radius': None}]
    rotdofs, nrot = rotation_dofs(cpl, 3, 3, 4)
    with pytest.raises(SystemExit, match='undefined'):
        coupling_preprocessing(cpl, X1, 3, 3, rotdofs)


@pytest.mark.parametrize('coupling, message', [
    (RBE3.replace('*DISTRIBUTING\n', ''), 'has to be followed'),
    ('*KINEMATIC\n', 'has to follow directly'),
    (RBE2+'3, 3\n', 'does not exist in 2d'),
    (RBE3.replace('*DISTRIBUTING', '*DISTRIBUTING, COUPLING=STRUCTURAL'),
     'not supported'),
    (RBE3.replace('*DISTRIBUTING', '*DISTRIBUTING, WEIGHTING METHOD=EXP'),
     'not supported'),
    (RBE2.replace('SURFACE=RIGHT_FACE', 'SURFACE=RIGHT_FACE, ORIENTATION=O'),
     'not supported'),
    (RBE2.replace('SURFACE=RIGHT_FACE', 'SURFACE=NOPE'), 'not defined'),
    (RBE2.replace('REF NODE=RP', 'REF NODE=99'), 'not defined'),
])
def test_input_errors(tmp_path, coupling, message):
    fn = write(tmp_path, block_2d(coupling, 'LEFT, 1, 2', 'RP, 1, 1.0'))
    with pytest.raises(InputError, match=message):
        read_inp(fn)


def test_error_rotation_dof_not_coupled(tmp_path):
    # rotation dof 6 is not part of the coupling -> moment not possible
    fn = write(tmp_path, block_2d(RBE3+'1, 2\n', 'LEFT, 1, 2',
                                  'RP, 6, 1.0'))
    with pytest.raises(InputError, match='does not exist'):
        read_inp(fn)


def test_error_coupling_in_1d(tmp_path):
    text = """*NODE
1, 0
2, 1
3, 2
*NSET, NSET=RP
3
*ELEMENT, TYPE=T1D2, ELSET=ALL
1, 1, 2
*SURFACE, NAME=S, TYPE=NODE
2
*COUPLING, CONSTRAINT NAME=C, REF NODE=RP, SURFACE=S
*KINEMATIC
*MATERIAL, NAME=MAT
*ELASTIC
1000
*SOLID SECTION, ELSET=ALL, MATERIAL=MAT
1.0
*STEP
*STATIC
1, 1
*BOUNDARY
1, 1
*END STEP
"""
    with pytest.raises(InputError, match='1d'):
        read_inp(write(tmp_path, text))


def test_cross_matrix():
    r = np.array([1.0, 2.0, 3.0])
    v = np.array([-0.5, 0.2, 0.7])
    assert np.allclose(cross_matrix(r).dot(v), np.cross(r, v))
