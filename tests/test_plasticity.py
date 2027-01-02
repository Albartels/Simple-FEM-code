#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests of the J2 plasticity with multilinear isotropic hardening:
#   - hardening curve: exact solution of the scalar return mapping equation
#   - consistent tangent of the material and of the elements: comparison with
#     central differences, quadratic convergence of the global Newton iteration
#   - tensor and Voigt notation give the same results
#   - history variables: unloading, reloading, cutback
#   - examples: uniaxial tension, thick-walled cylinder (Hill)
# run with:  python -m pytest tests
#
# coded by abartels
###############################################################################

import importlib.util
import os
import re
import sys
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.optimize import brentq

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)

from FEM import fem
from src_FEM.main.read_inp import read_inp, InputError
from src_FEM.main.structured_mesh import tet_mesh
from src_FEM.element.hardening_curve import plastic_increment, yield_stress
from src_FEM.element.j2_material import j2_material
from src_FEM.element.j2_material_voigt import j2_material_voigt
from src_FEM.element.element_plastic import element_plastic, NHEAD, NHIST
from src_FEM.element.element_plastic_voigt import element_plastic_voigt
from src_FEM.element.voigt import stress_to_voigt, strain_to_voigt, \
    strain_to_tensor, stiffness_to_voigt

EXAMPLES = os.path.join(ROOT, 'examples')
CURVE = np.array([[0.0, 0.01, 0.0265, 0.1], [240., 300., 350., 370.]])
E, NU = 210000.0, 0.3
GG = E/2/(1+NU)
PAR = [E, NU, CURVE]
QUAD = np.array([[0., 0], [1, 0], [1, 1], [0, 1]])
HEX = np.array([[x, y, z] for z in (0., 1.) for (x, y) in QUAD])
TET4 = np.array([[0., 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
TET10 = np.vstack([TET4, [0.5*(TET4[a]+TET4[b]) for a, b in
                          [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]]])

spec = importlib.util.spec_from_file_location(
    'generate_plasticity_examples',
    os.path.join(ROOT, 'docs', 'generate_plasticity_examples.py'))
gen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen)


def sym(rng):
    a = rng.standard_normal((3, 3))
    return 0.5*(a+a.T)


def dev(a):
    return a-np.trace(a)/3*np.eye(3)


def random_state(rng, size):
    # strain and history (isochoric plastic strain)
    epsp = dev(size*sym(rng))
    return epsp+size*sym(rng), epsp, 0.02*rng.uniform()


# ----------------------------------------------------------------------------
# hardening curve
# ----------------------------------------------------------------------------
@pytest.mark.parametrize('p_n', [0.0, 0.004, 0.01, 0.05, 0.1, 0.3])
@pytest.mark.parametrize('dp', [1e-6, 0.003, 0.02, 0.2])
def test_plastic_increment_is_exact(p_n, dp):
    # increments within one segment, over several points, behind the last one
    q_tr = 3*GG*dp+yield_stress(CURVE, p_n+dp)
    res, sig_y, H = plastic_increment(CURVE, q_tr, GG, p_n)
    assert res == pytest.approx(dp, rel=1e-9)
    assert sig_y == pytest.approx(yield_stress(CURVE, p_n+dp), rel=1e-12)
    h = 1e-9
    assert H == pytest.approx((yield_stress(CURVE, p_n+dp)
                               - yield_stress(CURVE, p_n+dp-h))/h, abs=1e-1)


def test_elastic_increment():
    assert plastic_increment(CURVE, 299.0, GG, 0.01)[0] == 0.0


# ----------------------------------------------------------------------------
# material
# ----------------------------------------------------------------------------
@pytest.mark.parametrize('size', [1e-4, 1e-3, 1e-2, 5e-2])
def test_yield_condition_and_flow_rule(size):
    rng = np.random.default_rng(3)
    for _ in range(10):
        eps, epsp_n, p_n = random_state(rng, size)
        sig, EE, epsp, p = j2_material(3, PAR, eps, epsp_n, p_n)
        q = np.sqrt(1.5*np.sum(dev(sig)**2))
        assert q <= yield_stress(CURVE, p)*(1+1e-10)
        # stress from the elastic strain with the new plastic strain
        lam = E*NU/(1+NU)/(1-2*NU)
        assert np.allclose(sig, 2*GG*(eps-epsp)+lam*np.trace(eps-epsp)
                           * np.eye(3), rtol=1e-9, atol=1e-7)
        assert abs(np.trace(epsp)) < 1e-14
        if p > p_n:
            assert q == pytest.approx(yield_stress(CURVE, p), rel=1e-10)
            # associated flow: deps_p = 3/2 dp s/q
            assert np.allclose(epsp-epsp_n, 1.5*(p-p_n)*dev(sig)/q,
                               atol=1e-13)


@pytest.mark.parametrize('size,plastic', [(1e-5, False), (1e-3, True),
                                          (1e-2, True), (5e-2, True)])
def test_consistent_tangent_material(size, plastic):
    # central differences of the stress, tensor and Voigt notation
    rng = np.random.default_rng(4)
    for _ in range(5):
        eps, epsp_n, p_n = random_state(rng, size)
        sig, EE, epsp, p = j2_material(3, PAR, eps, epsp_n, p_n)
        assert (p > p_n) == plastic
        h = 1e-7*size**0.5
        num = np.zeros((6, 6))
        for J in range(6):
            dv = np.zeros(6)
            dv[J] = h
            d = strain_to_tensor(dv)
            num[:, J] = stress_to_voigt(
                j2_material(3, PAR, eps+d, epsp_n, p_n)[0]
                - j2_material(3, PAR, eps-d, epsp_n, p_n)[0])/(2*h)
        DD = stiffness_to_voigt(EE)
        assert np.allclose(DD, DD.T, atol=1e-9*E)
        assert np.allclose(DD, num, atol=1e-5*E)

        sigv, DDv, epspv, pv = j2_material_voigt(
            PAR, strain_to_voigt(eps), strain_to_voigt(epsp_n), p_n)
        assert np.allclose(sigv, stress_to_voigt(sig), rtol=1e-10, atol=1e-9)
        assert np.allclose(DDv, DD, atol=1e-10*E)
        assert np.allclose(epspv, strain_to_voigt(epsp), atol=1e-15)
        assert pv == pytest.approx(p, rel=1e-12)


# ----------------------------------------------------------------------------
# elements
# ----------------------------------------------------------------------------
@pytest.mark.parametrize('X,nqp', [(QUAD, 4), (HEX, 8), (TET4, 1),
                                   (TET10, 4)])
def test_consistent_tangent_element(X, nqp):
    # distorted element with history, K = -d(finte)/du
    rng = np.random.default_rng(5)
    nen, ndm = X.shape
    Xe = (X+0.05*rng.uniform(-1, 1, X.shape)).T
    mat = SimpleNamespace(Parameter=PAR)
    nst = NHEAD+NHIST*nqp
    b = np.arange(1., ndm+1)

    def run(routine, ue, old):
        new = [0.0]*nst
        return routine(0, ndm, ndm, nen, nqp, nst, mat, b, Xe, ue, new,
                       old)+(new,)

    # first increment: history of the second one
    u1 = 5e-3*rng.standard_normal((ndm, nen))
    old = run(element_plastic, u1, [0.0]*nst)[4]
    u2 = u1+5e-3*rng.standard_normal((ndm, nen))
    res = run(element_plastic, u2, old)
    assert res[4][10] > old[10]             # plastic increment
    num = np.zeros_like(res[3])
    h = 1e-8
    for kk in range(ndm*nen):
        du = np.zeros(ndm*nen)
        du[kk] = h
        du = du.reshape((ndm, nen), order='F')
        num[:, kk] = -(run(element_plastic, u2+du, old)[2]
                       - run(element_plastic, u2-du, old)[2])/(2*h)
    assert np.allclose(res[3], num, atol=1e-5*np.abs(num).max())

    # Voigt notation: same forces, stiffness and state variables
    resv = run(element_plastic_voigt, u2, old)
    for a, c in zip(res, resv):
        assert np.allclose(a, c, rtol=1e-10,
                           atol=1e-10*np.abs(np.asarray(a)).max())


# ----------------------------------------------------------------------------
# complete models
# ----------------------------------------------------------------------------
def residuals(text):
    # residual norms of every increment
    incs = []
    for line in text.splitlines():
        if line.startswith('Load Time'):
            incs.append([])
        m = re.match(r'Iter\.: +\d+ # Res\. 2-norm: (\S+)', line)
        if m:
            incs[-1].append(float(m.group(1)))
    return incs


def write(tmp_path, text, name='model.inp'):
    fn = tmp_path/name
    fn.write_text(text)
    return str(fn)


def uniaxial_stress(strain):
    # monotonic stress-strain curve
    return brentq(lambda s: s-yield_stress(CURVE, strain-s/E), 0., 400.)


@pytest.mark.parametrize('formulation', ['TENSOR', 'VOIGT'])
def test_uniaxial_load_unload_reload(tmp_path, formulation):
    text = gen.uniaxial(formulation)
    times = {1.0: uniaxial_stress(0.02),
             2.0: uniaxial_stress(0.02)-0.003*E,
             3.0: uniaxial_stress(0.06)}
    for t, sig in times.items():
        fn = write(tmp_path, text.replace('0.1, 3.', '0.1, %g' % t))
        res = fem(fn, str(tmp_path/'out'), return_all=True)
        for el in res['elements']:
            expected = np.zeros(9)
            expected[0] = sig
            assert np.allclose(el.statVar[:9], expected, atol=1e-6)
        p = uniaxial_stress(0.02)
        p = 0.06-sig/E if t == 3.0 else 0.02-p/E
        assert res['elements'][0].statVar[10] == pytest.approx(p, rel=1e-9)


def test_example_cylinder_hill_and_quadratic_convergence(tmp_path, capsys):
    res = fem(os.path.join(EXAMPLES, 'plasticity_cylinder_2d.inp'),
              str(tmp_path), return_all=True)
    incs = residuals(capsys.readouterr().out)
    # analytical solution (Hill)
    k, a, b = 240/np.sqrt(3), 100., 200.
    c = brentq(lambda c: 2*k*(np.log(c/a)+0.5*(1-c**2/b**2))-180., a, b)
    ub = 2*k*(1-NU**2)*c**2/(E*b)
    X, u = res['X1'], res['u'].reshape(-1, 2)
    r = np.hypot(X[:, 0], X[:, 1])
    ur = np.sum(X*u, axis=1)/r
    assert ur[r > b-1e-6] == pytest.approx(ub, rel=3e-3)
    # plastic zone: elements inside/outside of c
    for el in res['elements']:
        rm = np.hypot(*np.mean(el.Xe, axis=1))
        if abs(rm-c) > 8.:
            assert (el.statVar[10] > 0) == (rm < c)
    # consistent tangent: quadratic convergence in the last increments
    for norms in incs[-3:]:
        assert norms[-2] < 1e-3*norms[-3]
        assert norms[-1] < 1e-3*norms[-2] or norms[-1] < 1e-8
    assert res['cutbacks'] == 0


def test_cylinder_above_limit_load_has_no_solution(tmp_path):
    # limit load 192.09: 190 is possible, 197 is not
    fn = write(tmp_path, gen.cylinder(pressure=190., nr=8, nphi=6))
    assert fem(fn, str(tmp_path/'o'), return_all=True)['time'] == 1.0
    text = gen.cylinder(pressure=197., nr=8, nphi=6)
    fn = write(tmp_path, text.replace(', 1.\n*SOLVER', ', 1., 0.01\n*SOLVER'))
    with pytest.raises(SystemExit):
        fem(fn, str(tmp_path/'o'), return_all=True)


def test_cutback_restores_history(tmp_path):
    # few iterations: increments are repeated, same result (radial loading)
    text = gen.uniaxial('VOIGT').replace('0.1, 3.', '0.5, 3.')
    ref = fem(write(tmp_path, text), str(tmp_path/'o'), return_all=True)
    text = text.replace('10, 1e-6', '6, 1e-6') \
        .replace('INC=100', 'INC=1000')
    res = fem(write(tmp_path, text), str(tmp_path/'o'), return_all=True)
    assert res['cutbacks'] > 0
    assert res['time'] == pytest.approx(3.0)
    assert np.allclose(res['u'], ref['u'], atol=1e-9)
    assert res['elements'][0].statVar[10] == \
        pytest.approx(ref['elements'][0].statVar[10], rel=1e-9)


def test_tetrahedra_equal_uniaxial_solution(tmp_path):
    from src_FEM.main.structured_mesh import block_3d
    X, conn, node = block_3d(0., 20., 0., 10., 0., 10., 2, 1, 1)
    X, conn = tet_mesh(X, conn, 10)
    text = gen.uniaxial('VOIGT')
    head, tail = text.split('*MATERIAL', 1)
    text = '*HEADING\ntet\n'+gen.mesh_lines(X, conn, 'C3D10', 'BAR')
    for name, axis, value in [('X0', 0, 0.), ('Y0', 1, 0.), ('Z0', 2, 0.),
                              ('END', 0, 20.)]:
        text += gen.nset(name, gen.nodes_at(X, axis, value))
    res = fem(write(tmp_path, text+'*MATERIAL'+tail), str(tmp_path/'o'),
              return_all=True)
    for el in res['elements']:
        assert el.statVar[0] == pytest.approx(uniaxial_stress(0.06),
                                              rel=1e-9)


def test_elastic_and_plastic_section_and_vtk_output(tmp_path):
    # only the second element is plastic
    text = gen.uniaxial()
    text = text.replace('*SOLID SECTION, ELSET=BAR, MATERIAL=STEEL,',
                        '*ELSET, ELSET=E1\n1\n*ELSET, ELSET=E2\n2\n'
                        '*MATERIAL, NAME=EL\n*ELASTIC\n210000., 0.3\n'
                        '*SOLID SECTION, ELSET=E1, MATERIAL=EL\n'
                        '*SOLID SECTION, ELSET=E2, MATERIAL=STEEL,')
    res = fem(write(tmp_path, text), str(tmp_path), return_all=True)
    e1, e2 = res['elements']
    assert len(e1.statVar) == 10 and e2.statVar[10] > 0
    out = (tmp_path/('model_%i.vtu' % res['increments'])).read_text()
    assert 'Eq_Plastic_Strain' in out


# ----------------------------------------------------------------------------
# input
# ----------------------------------------------------------------------------
def test_examples_are_up_to_date():
    for name, text in [('plasticity_uniaxial_3d', gen.uniaxial()),
                       ('plasticity_cylinder_2d', gen.cylinder())]:
        assert open(os.path.join(EXAMPLES, name+'.inp')).read() == text


@pytest.mark.parametrize('old,new,message', [
    ('240., 0.\n', '240., 0.001\n', 'first point'),
    ('300., 0.01\n', '300., 0.\n', 'has to increase'),
    ('300., 0.01\n', '200., 0.01\n', 'must not decrease'),
    ('300., 0.01\n', '300.\n', 'needs'),
    ('240., 0.\n', '-240., 0.\n', 'positive'),
    ('*PLASTIC', '*PLASTIC, HARDENING=KINEMATIC', 'not supported'),
    ('*ELASTIC\n210000., 0.3\n', '', 'needs \\*ELASTIC|not defined'),
])
def test_input_errors(tmp_path, old, new, message):
    text = gen.uniaxial()
    assert old in text
    with pytest.raises(InputError, match=message):
        read_inp(write(tmp_path, text.replace(old, new)))


def test_plastic_truss_is_an_error(tmp_path):
    text = '''*NODE
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=BAR
1, 1, 2
*MATERIAL, NAME=M
*ELASTIC
1000., 0.3
*PLASTIC
10., 0.
*SOLID SECTION, ELSET=BAR, MATERIAL=M
1.
*STEP
*STATIC
1., 1.
*END STEP
'''
    with pytest.raises(InputError, match='only possible for'):
        read_inp(write(tmp_path, text))
