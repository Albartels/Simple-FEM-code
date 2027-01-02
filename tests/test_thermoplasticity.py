#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests of the thermoplasticity (temperature dependent multilinear hardening,
# plastic dissipation with the Taylor-Quinney coefficient):
#   - consistent tangent of the material and of the elements (all four blocks),
#     tensor and Voigt notation give the same results
#   - adiabatic tension: comparison with the 1d differential equation
#   - energy balance, limit case of isothermal plasticity
#   - necking: adiabatic localization, stable with heat conduction
#   - frictional dissipation (check for the first law), input errors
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
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)

from FEM import fem
from src_FEM.main.read_inp import read_inp, InputError
from src_FEM.element.hardening_curve import curve_at_temperature
from src_FEM.element.element_plastic import element_plastic, NHEAD, NHIST
from src_FEM.element.element_thermoplastic import element_thermoplastic, \
    NHEAD_TP
from src_FEM.element.element_thermoplastic_voigt import \
    element_thermoplastic_voigt
from src_FEM.element.j2_thermo_material import j2_thermo_material
from src_FEM.element.j2_thermo_material_voigt import j2_thermo_material_voigt
from src_FEM.element.voigt import stress_to_voigt, strain_to_voigt, \
    strain_to_tensor, stiffness_to_voigt

EXAMPLES = os.path.join(ROOT, 'examples')
E, NU, ALPHA, RHOC = 210000., 0.3, 1.2e-5, 7.85e-9*4.6e8
# different eps_p points of the two temperatures
CURVES = [(20., np.array([[0., 0.02, 1.02], [900., 1000., 1100.]])),
          (520., np.array([[0., 0.01, 0.5], [450., 480., 550.]]))]
QUAD = np.array([[0., 0], [1, 0], [1, 1], [0, 1]])
HEX = np.array([[x, y, z] for z in (0., 1.) for (x, y) in QUAD])
TET4 = np.array([[0., 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
TET10 = np.vstack([TET4, [0.5*(TET4[a]+TET4[b]) for a, b in
                          [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]]])


def load(name):
    spec = importlib.util.spec_from_file_location(
        name, os.path.join(ROOT, 'docs', name+'.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


gen = load('generate_thermoplastic_examples')


def parameter(zero=None, k=50., eta=0.9):
    return [E, NU, {'alpha': ALPHA, 'k': k, 'rho_c': RHOC, 'zero': zero},
            CURVES, eta]


def run(tmp_path, text, name='model'):
    fn = tmp_path/(name+'.inp')
    fn.write_text(text)
    return fem(str(fn), str(tmp_path/'out'), return_all=True)


# ----------------------------------------------------------------------------
# material
# ----------------------------------------------------------------------------
def test_curve_at_temperature():
    p = np.linspace(0, 1.2, 50)
    for theta, w in [(20., 0.), (-50., 0.), (270., 0.5), (520., 1.),
                     (900., 1.)]:
        curve, slope = curve_at_temperature(CURVES, theta)
        s = [np.interp(p, *c) for (t, c) in CURVES]
        assert np.allclose(np.interp(p, *curve), (1-w)*s[0]+w*s[1])
        expected = (s[1]-s[0])/500. if 20. < theta < 520. else 0.*p
        assert np.allclose(np.interp(p, curve[0], slope), expected)


@pytest.mark.parametrize('theta', [-20., 21., 300., 519., 700.])
@pytest.mark.parametrize('size', [1e-4, 1e-2, 5e-2])
def test_material_derivatives(theta, size):
    rng = np.random.default_rng(7)
    par = parameter()
    for _ in range(5):
        a, b = rng.standard_normal((2, 3, 3))
        epsp = 0.5*size*(a+a.T)
        epsp -= np.trace(epsp)/3*np.eye(3)
        eps = epsp+0.5*size*(b+b.T)
        p_n = 0.015*rng.uniform()

        def mat(eps, theta):
            r = j2_thermo_material(3, par, eps, theta, 20., epsp, p_n)
            return stress_to_voigt(r[0]), r[5]

        res = j2_thermo_material(3, par, eps, theta, 20., epsp, p_n)
        assert (res[4] > p_n) == (size > 1e-3)
        num, numD = np.zeros((6, 6)), np.zeros(6)
        h = 1e-7*size**0.5
        for J in range(6):
            dv = np.zeros(6)
            dv[J] = h
            d = strain_to_tensor(dv)
            (s1, D1), (s2, D2) = mat(eps+d, theta), mat(eps-d, theta)
            num[:, J], numD[J] = (s1-s2)/(2*h), (D1-D2)/(2*h)
        assert np.allclose(stiffness_to_voigt(res[1]), num, atol=1e-5*E)
        assert np.allclose(stress_to_voigt(res[6]), numD, atol=1e-2)
        h = 1e-3
        (s1, D1), (s2, D2) = mat(eps, theta+h), mat(eps, theta-h)
        assert np.allclose(stress_to_voigt(res[2]), (s1-s2)/(2*h),
                           atol=1e-5)
        assert res[7] == pytest.approx((D1-D2)/(2*h), abs=1e-6)

        # Voigt notation
        v = j2_thermo_material_voigt(par, strain_to_voigt(eps), theta, 20.,
                                     strain_to_voigt(epsp), p_n)
        t = [stress_to_voigt(res[0]), stiffness_to_voigt(res[1]),
             stress_to_voigt(res[2]), strain_to_voigt(res[3]), res[4],
             res[5], stress_to_voigt(res[6]), res[7]]
        for x, y in zip(t, v):
            assert np.allclose(x, y, rtol=1e-9, atol=1e-7)


# ----------------------------------------------------------------------------
# elements
# ----------------------------------------------------------------------------
def element_state(X, seed=5):
    rng = np.random.default_rng(seed)
    nen, ndm = X.shape
    Xe = (X+0.05*rng.uniform(-1, 1, X.shape)).T
    th_I = 20.+rng.uniform(0, 5, nen)
    u = []
    for size in (4e-3, 8e-3):
        u.append(np.vstack([size*rng.standard_normal((ndm, nen)),
                            th_I+rng.uniform(50, 100, nen)]))
    return Xe, th_I, u


@pytest.mark.parametrize('X,nqp', [(QUAD, 4), (HEX, 8), (TET4, 1),
                                   (TET10, 4)])
@pytest.mark.parametrize('dt,zero', [(None, None), (0.1, None),
                                     (0.1, -273.15)])
def test_consistent_tangent_element(X, nqp, dt, zero):
    # K = -d(finte+fdyne)/du, every block is compared with its own scale
    nen, ndm = X.shape
    ndf = ndm+1
    Xe, th_I, (u1, u2) = element_state(X)
    mat = SimpleNamespace(Parameter=parameter(zero))
    nst = NHEAD_TP+NHIST*nqp
    b = np.arange(1., ndm+1)
    u0 = np.vstack([np.zeros((ndm, nen)), th_I])

    def call(routine, ue, un, old):
        new = [0.0]*nst
        return routine(0, ndm, ndf, nen, nqp, nst, mat, b, Xe, ue, new, old,
                       un, th_I, dt)+(new,)

    old = call(element_thermoplastic, u1, u0, [0.0]*nst)[4]
    res = call(element_thermoplastic, u2, u1, old)
    assert res[4][10] > old[10] > 0
    num = np.zeros((ndf*nen, ndf*nen))
    for kk in range(ndf*nen):
        h = 1e-3 if kk % ndf == ndm else 1e-8
        du = np.zeros(ndf*nen)
        du[kk] = h
        du = du.reshape((ndf, nen), order='F')
        p = call(element_thermoplastic, u2+du, u1, old)
        m = call(element_thermoplastic, u2-du, u1, old)
        num[:, kk] = -(p[1]+p[2]-m[1]-m[2])/(2*h)
    it = np.arange(ndm, ndf*nen, ndf)
    iu = np.setdiff1d(np.arange(ndf*nen), it)
    for r in (iu, it):
        for c in (iu, it):
            block = num[np.ix_(r, c)]
            if dt is None and r is it and c is iu:
                assert np.allclose(res[3][np.ix_(r, c)], 0.)
                continue
            assert np.allclose(res[3][np.ix_(r, c)], block,
                               atol=2e-5*np.abs(block).max())
    resv = call(element_thermoplastic_voigt, u2, u1, old)
    for a, c in zip(res, resv):
        assert np.allclose(a, c, rtol=1e-9,
                           atol=1e-9*np.abs(np.asarray(a)).max())


@pytest.mark.parametrize('X,nqp', [(QUAD, 4), (HEX, 8)])
def test_isothermal_limit_equals_plastic_element(X, nqp):
    # constant temperature 20: same forces and stiffness as element_plastic
    nen, ndm = X.shape
    Xe, th_I, (u1, u2) = element_state(X)
    for u in (u1, u2):
        u[ndm] = 20.
    th = 20.*np.ones(nen)
    m1 = SimpleNamespace(Parameter=parameter(eta=0.))
    m2 = SimpleNamespace(Parameter=[E, NU, CURVES[0][1]])
    n1, n2 = NHEAD_TP+NHIST*nqp, NHEAD+NHIST*nqp
    s1, s2 = [0.0]*n1, [0.0]*n2
    b = np.zeros(ndm)
    r1 = element_thermoplastic(0, ndm, ndm+1, nen, nqp, n1, m1, b, Xe, u2,
                               s1, [0.0]*n1, u1, th, 1.)
    r2 = element_plastic(0, ndm, ndm, nen, nqp, n2, m2, b, Xe, u2[:ndm], s2,
                         [0.0]*n2)
    iu = np.setdiff1d(np.arange(nen*(ndm+1)),
                      np.arange(ndm, nen*(ndm+1), ndm+1))
    assert np.allclose(r1[2][iu], r2[2], rtol=1e-10)
    assert np.allclose(r1[3][np.ix_(iu, iu)], r2[3],
                       atol=1e-10*np.abs(r2[3]).max())
    assert s1[10] == pytest.approx(s2[10], rel=1e-12)


# ----------------------------------------------------------------------------
# homogeneous tension
# ----------------------------------------------------------------------------
def reference(strain, eta=0.9, alpha=ALPHA):
    # rho c dtheta/dp = eta sig_y(p,theta), strain = sig/E+alpha dtheta+p
    def sy(p, th):
        return np.interp(p, [0, 0.02, 1.02], [900, 1000, 1100]) \
            * (1-0.5*(th-20)/500)
    sol = solve_ivp(lambda p, y: [eta*sy(p, y[0])/RHOC], [0, strain], [20.],
                    rtol=1e-10, atol=1e-10, max_step=1e-3,
                    dense_output=True).sol
    p = brentq(lambda p: sy(p, sol(p)[0])/E+alpha*(sol(p)[0]-20)+p-strain,
               0.5*strain, strain)
    return p, sol(p)[0], sy(p, sol(p)[0])


@pytest.mark.parametrize('formulation', ['TENSOR', 'VOIGT'])
@pytest.mark.parametrize('eta', [0.0, 0.5, 0.9])
def test_adiabatic_tension(tmp_path, eta, formulation):
    res = run(tmp_path, gen.homogeneous(eta=eta, formulation=formulation))
    p, theta, sig = reference(0.1, eta)
    u = res['u'].reshape(-1, 4)
    assert np.allclose(u[:, 3], theta, atol=0.03)
    assert np.ptp(u[:, 3]) < 1e-6
    el = res['elements'][0]
    assert el.statVar[0] == pytest.approx(sig, rel=1e-4)
    assert el.statVar[10] == pytest.approx(p, rel=1e-4)
    # first law: rho c dtheta = eta * plastic work
    assert RHOC*(u[0, 3]-20.) == pytest.approx(eta*el.statVar[14], rel=1e-8,
                                              abs=1e-8)


def test_adiabatic_tension_converges_with_dt(tmp_path):
    theta = reference(0.1)[1]
    err = [abs(run(tmp_path, gen.homogeneous(dt=dt))['u'][3]-theta)
           for dt in (0.04, 0.02, 0.01)]
    # implicit Euler: first order
    assert err[1] == pytest.approx(0.5*err[0], rel=0.1)
    assert err[2] == pytest.approx(0.5*err[1], rel=0.1)


def test_quadratic_convergence(tmp_path, capsys):
    run(tmp_path, gen.homogeneous())
    text = capsys.readouterr().out.split('Load Time')[-1]
    norms = [float(x) for x in re.findall(r'2-norm: (\S+)', text)]
    assert norms[-3] < 0.05*norms[-4]
    assert norms[-2] < 1e-3*norms[-3]
    assert norms[-1] < 1e-3*norms[-2]


# ----------------------------------------------------------------------------
# necking
# ----------------------------------------------------------------------------
def profile(res):
    # equivalent plastic strain: middle and end of the bar
    p = sorted((np.mean(el.Xe[0]), el.statVar[10]) for el in res['elements'])
    return p[0][1], p[-1][1]


def test_necking_adiabatic_and_conduction(tmp_path):
    adi = run(tmp_path, gen.necking(nx=7, ny=1, disp=1.5), 'adi')
    con = run(tmp_path, gen.necking(k=50., period=200., cooled=True, nx=7,
                                    ny=1, disp=1.5), 'con')
    assert adi['time'] == pytest.approx(1.) and \
        con['time'] == pytest.approx(200.)
    (a0, a1), (c0, c1) = profile(adi), profile(con)
    # the coarse mesh gives p(middle)/p(end) = 2.75 (adiabatic) and 1.61
    assert a0/a1 > 1.5*c0/c1
    assert a0 > 1.2*c0 and a1 < 0.8*c1
    Ta, Tc = [r['u'].reshape(-1, 4)[:, 3].max() for r in (adi, con)]
    assert Ta > 40. and Tc < 25.
    # lateral contraction in the middle larger than at the end
    X, u = adi['X1'], adi['u'].reshape(-1, 4)
    mid = u[X[:, 0] < 1e-9, 1].min()
    end = u[X[:, 0] > 24.99, 1].min()
    assert mid < 1.5*end < 0


def test_energy_balance_with_conduction(tmp_path):
    # insulated bar with an inhomogeneous deformation: the stored heat is
    # eta times the plastic work
    text = gen.necking(k=50., nx=5, ny=1, disp=0.5, dt=0.1)
    res = run(tmp_path, text)
    u = res['u'].reshape(-1, 4)
    work = sum(el.statVar[9]*el.statVar[14] for el in res['elements'])
    # int rho c (theta-20) dV with the heat capacity matrix of the elements
    from src_FEM.element.ansatz_function import gaussintegrationdata, \
        shape_function
    w, q = gaussintegrationdata(3, 8, 8)
    shp, dshp = shape_function(3, 8, q)
    heat = 0.0
    for el in res['elements']:
        th = u[np.array(el.cn)-1, 3]-20.
        for g in range(8):
            heat += RHOC*shp[g].dot(th)*w[g]*np.linalg.det(
                np.array(el.Xe).dot(dshp[g]))
    assert np.ptp(u[:, 3]) > 0.1
    assert heat == pytest.approx(0.9*work, rel=1e-7)


def test_vtk_output(tmp_path):
    res = run(tmp_path, gen.homogeneous(dt=0.5))
    out = (tmp_path/'out'/('model_%i.vtu' % res['increments'])).read_text()
    for name in ['Temperature', 'Heat_Flux', 'Eq_Plastic_Strain',
                 'Plastic_Work']:
        assert name in out


# ----------------------------------------------------------------------------
# friction: dissipation is available from the history variables
# ----------------------------------------------------------------------------
def test_frictional_dissipation_closes_energy_balance():
    work, elastic, penalty, diss = load('check_friction_heat').energies(10)
    assert diss > 0.3*work
    assert work == pytest.approx(elastic+penalty+diss, abs=5e-3*diss)


# ----------------------------------------------------------------------------
# input
# ----------------------------------------------------------------------------
def test_examples_are_up_to_date():
    for name, text in [('thermoplastic_bar_3d', gen.homogeneous()),
                       ('necking_adiabatic_3d', gen.adiabatic()),
                       ('necking_conduction_3d', gen.conduction())]:
        assert open(os.path.join(EXAMPLES, name+'.inp')).read() == text


@pytest.mark.parametrize('old,new,message', [
    (' 450., 0.,   520.\n', ' 450., 0.,   10.\n', 'temperatures have to'),
    ('1000., 0.02, 20.\n', '1000., 0.02\n', 'same number'),
    ('FRACTION\n0.9\n', 'FRACTION\n1.9\n', 'between 0 and 1'),
    ('*CONDUCTIVITY\n0\n', '', 'needs \\*CONDUCTIVITY'),
])
def test_input_errors(tmp_path, old, new, message):
    text = gen.homogeneous()
    assert old in text
    fn = tmp_path/'model.inp'
    fn.write_text(text.replace(old, new))
    with pytest.raises(InputError, match=message):
        read_inp(str(fn))


def test_heat_fraction_default(tmp_path):
    fn = tmp_path/'model.inp'
    fn.write_text(gen.homogeneous(eta=0.3).replace('FRACTION\n0.3\n',
                                                   'FRACTION\n'))
    assert read_inp(str(fn))[13][0][6] == 0.9
