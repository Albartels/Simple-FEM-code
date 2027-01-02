#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests of the thermomechanical coupling (temperature as additional dof):
#   - consistent tangent of the elements (central differences), tensor and
#     Voigt notation give the same results
#   - heat conduction: transient and steady state, energy balance
#   - thermal expansion: free expansion, constrained expansion, bimetal strip
#   - thermoelastic coupling (Gough-Joule effect)
#   - combination with ties, couplings (rotational dofs), pretension, contact
#   - input errors
# run with:  python -m pytest tests
#
# coded by abartels
###############################################################################

import importlib.util
import os
import sys
from types import SimpleNamespace

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)

from FEM import fem
from src_FEM.main.read_inp import read_inp, InputError
from src_FEM.main.structured_mesh import block_2d, block_3d
from src_FEM.element.element_thermoelastic import element_thermoelastic, \
    NST_THERMO
from src_FEM.element.element_thermoelastic_voigt import \
    element_thermoelastic_voigt

EXAMPLES = os.path.join(ROOT, 'examples')
E, NU, ALPHA, RHOC = 210000., 0.3, 1.2e-5, 7.85e-9*4.6e8
QUAD = np.array([[0., 0], [1, 0], [1, 1], [0, 1]])
HEX = np.array([[x, y, z] for z in (0., 1.) for (x, y) in QUAD])
TET4 = np.array([[0., 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
TET10 = np.vstack([TET4, [0.5*(TET4[a]+TET4[b]) for a, b in
                          [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]]])

spec = importlib.util.spec_from_file_location(
    'generate_thermo_examples',
    os.path.join(ROOT, 'docs', 'generate_thermo_examples.py'))
gen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen)


def run(tmp_path, text):
    fn = tmp_path/'model.inp'
    fn.write_text(text)
    res = fem(str(fn), str(tmp_path/'out'), return_all=True)
    nodal = res['nnp']*res['ndf']
    for key in ['u', 'freac', 'fsur']:
        res[key+'_n'] = res[key][:nodal].reshape(-1, res['ndf'])
    return res


# ----------------------------------------------------------------------------
# elements
# ----------------------------------------------------------------------------
@pytest.mark.parametrize('X,nqp', [(QUAD, 4), (HEX, 8), (TET4, 1),
                                   (TET10, 4)])
@pytest.mark.parametrize('dt,zero', [(None, None), (0.1, None),
                                     (0.1, -273.15)])
def test_consistent_tangent_element(X, nqp, dt, zero):
    # K = -d(finte+fdyne)/du, units chosen so that all blocks have a similar
    # order of magnitude
    rng = np.random.default_rng(1)
    nen, ndm = X.shape
    ndf = ndm+1
    Xe = (X+0.05*rng.uniform(-1, 1, X.shape)).T
    mat = SimpleNamespace(Parameter=[100., 0.3, {
        'alpha': 0.01, 'k': 5., 'rho_c': 3., 'zero': zero}])
    un, ue = rng.standard_normal((2, ndf, nen))
    th0 = rng.standard_normal(nen)
    b = np.arange(1., ndm+1)

    def call(routine, ue):
        state = [0.0]*NST_THERMO
        return routine(0, ndm, ndf, nen, nqp, NST_THERMO, mat, b, Xe, ue,
                       state, [0.0]*NST_THERMO, un, th0, dt)+(state,)

    res = call(element_thermoelastic, ue)
    num = np.zeros((ndf*nen, ndf*nen))
    h = 1e-5
    for kk in range(ndf*nen):
        du = np.zeros(ndf*nen)
        du[kk] = h
        du = du.reshape((ndf, nen), order='F')
        p = call(element_thermoelastic, ue+du)
        m = call(element_thermoelastic, ue-du)
        num[:, kk] = -(p[1]+p[2]-m[1]-m[2])/(2*h)
    assert np.allclose(res[3], num, atol=1e-7*np.abs(num).max())
    resv = call(element_thermoelastic_voigt, ue)
    for a, c in zip(res, resv):
        assert np.allclose(a, c, rtol=1e-11,
                           atol=1e-11*np.abs(np.asarray(a)).max())


# ----------------------------------------------------------------------------
# examples with analytical solution
# ----------------------------------------------------------------------------
@pytest.mark.parametrize('formulation', ['TENSOR', 'VOIGT'])
def test_bar_transient_and_steady(tmp_path, formulation):
    res = run(tmp_path, gen.bar(nx=25, dt=0.25, formulation=formulation))
    X = res['X1']
    a = 50/RHOC
    k = np.arange(1, 200)

    def theta(x, t):
        return 20+100*(x/50+np.sum(2*(-1.)**k/(k*np.pi)*np.sin(
            k*np.pi*x/50)*np.exp(-k**2*np.pi**2*a*t/2500)))

    hold, steady = res['steps'][1:]
    for stp, t, tol in [(hold, 15., 0.4), (steady, 1e9, 1e-8)]:
        u = stp['u'].reshape(-1, 4)
        ana = np.array([theta(x, t) for x in X[:, 0]])
        assert np.abs(u[:, 3]-ana).max() < tol
        xs = (np.arange(1000)+0.5)*0.05
        sig = -E*ALPHA*np.mean([theta(x, t)-20 for x in xs])
        force = stp['freac'].reshape(-1, 4)[X[:, 0] > 49.9, 0].sum()
        assert force/25 == pytest.approx(sig, rel=6e-3)
    # steady state: heat flow in = heat flow out = k A dtheta/L
    q = steady['freac'].reshape(-1, 4)[:, 3]
    assert q[X[:, 0] > 49.9].sum() == pytest.approx(50*25*100/50)
    assert q[X[:, 0] < 0.1].sum() == pytest.approx(-50*25*100/50)
    for el in res['elements']:
        assert el.statVar[11] == pytest.approx(-100.)


def test_example_bimetal_timoshenko(tmp_path):
    res = fem(os.path.join(EXAMPLES, 'thermo_bimetal_3d.inp'), str(tmp_path),
              return_all=True)
    u = res['u'].reshape(-1, 4)
    assert np.allclose(u[:, 3], 120., atol=1e-8)
    assert np.mean(u[res['X1'][:, 0] > 39.9, 2]) == \
        pytest.approx(-0.60923, rel=5e-3)
    out = (tmp_path/('thermo_bimetal_3d_%i.vtu' % res['increments'])
           ).read_text()
    assert 'Temperature' in out and 'Heat_Flux' in out


def test_examples_are_up_to_date():
    for name, text in [('thermo_bar_3d', gen.bar()),
                       ('thermo_bimetal_3d', gen.bimetal())]:
        assert open(os.path.join(EXAMPLES, name+'.inp')).read() == text


# ----------------------------------------------------------------------------
# small models
# ----------------------------------------------------------------------------
def block(ndm=3, n=2, formulation='VOIGT', bc='', extra='', steel=gen.STEEL,
          step='*COUPLED TEMPERATURE-DISPLACEMENT\n0.5, 1.\n', loads='',
          initial=20.):
    # unit block [0,1]^ndm with symmetry supports at x=0, y=0 (, z=0)
    if ndm == 3:
        X, conn, node = block_3d(0., 1., 0., 1., 0., 1., n, n, n)
    else:
        X, conn, node = block_2d(0., 1., 0., 1., n, n)
    text = gen.mesh_lines(X, conn, 'C3D8' if ndm == 3 else 'CPE4', 'B')
    for d, name in enumerate('XYZ'[:ndm]):
        text += gen.nset(name+'0', gen.nodes_at(X, d, 0.))
        text += gen.nset(name+'1', gen.nodes_at(X, d, 1.))
    text += '*MATERIAL, NAME=STEEL\n'+steel+extra
    text += ('*SOLID SECTION, ELSET=B, MATERIAL=STEEL, FORMULATION=%s\n'
             '*INITIAL CONDITIONS, TYPE=TEMPERATURE\nALL, %g\n'
             % (formulation, initial))
    text += '*BOUNDARY\n'+''.join('%s0, %i, %i\n' % (c, d+1, d+1)
                                  for d, c in enumerate('XYZ'[:ndm]))+bc
    return text+'*STEP\n'+step+'*SOLVER CONTROLS\n10, 1e-7\n'+loads \
        +'*END STEP\n'


@pytest.mark.parametrize('ndm', [2, 3])
def test_free_and_constrained_expansion(tmp_path, ndm):
    heat = 'ALL, 11, 11, 70.\n'
    res = run(tmp_path, block(ndm, loads='*BOUNDARY\n'+heat))
    X, u = res['X1'], res['u_n']
    # free expansion, plane strain: alpha (1+nu)
    al = ALPHA*(1+NU) if ndm == 2 else ALPHA
    assert np.allclose(u[:, :ndm], al*50*X, atol=1e-12)
    sig = np.zeros(9)
    if ndm == 2:
        sig[8] = -E*ALPHA*50
    for el in res['elements']:
        assert np.allclose(el.statVar[:9], sig, atol=1e-7)
    # all normal displacements fixed: sig = -E alpha dT/(1-2 nu) I
    bc = ''.join('%s1, %i, %i\n' % (c, d+1, d+1)
                 for d, c in enumerate('XYZ'[:ndm]))
    res = run(tmp_path, block(ndm, bc=bc, loads='*BOUNDARY\n'+heat))
    for el in res['elements']:
        assert np.allclose(el.statVar[:9], -E*ALPHA*50/(1-2*NU)
                           * np.eye(3).reshape(9), atol=1e-7)


def test_energy_balance_of_heat_flow(tmp_path):
    # insulated block, constant heat flow (*CFLUX) for 1 s: the stored heat
    # is equal to the supplied heat
    res = run(tmp_path, block(
        loads='*CFLUX, AMPLITUDE=ONE\nX1, 11, 10.\n').replace(
        '*STEP', '*AMPLITUDE, NAME=ONE\n0., 1., 1., 1.\n*STEP', 1))
    stored = sum(RHOC*el.statVar[9]*(np.mean(res['u_n'][np.array(el.cn)-1, 3])
                                     - 20.) for el in res['elements'])
    assert stored == pytest.approx(9*10., rel=1e-9)


@pytest.mark.parametrize('formulation', ['TENSOR', 'VOIGT'])
@pytest.mark.parametrize('absolute', [True, False])
def test_thermoelastic_cooling(tmp_path, absolute, formulation):
    # adiabatic uniaxial tension: dtheta = -alpha theta_0 sig/(rho c_sig),
    # rho c_sig = rho c + 9 K alpha^2 theta_0
    f = 100./8     # stress 100 on 4 elements: corner 1, edge 2, center 4
    text = block(formulation=formulation, n=1,
                 steel=gen.STEEL.replace('\n50.\n', '\n0.\n'),
                 loads='*CLOAD\nX1, 1, %g\n' % (2*f),
                 extra='*PHYSICAL CONSTANTS, ABSOLUTE ZERO=-273.15\n'
                 if absolute else '')
    res = run(tmp_path, text)
    assert res['elements'][0].statVar[0] == pytest.approx(100., rel=1e-9)
    th0 = 293.15
    K = E/3/(1-2*NU)
    expected = -ALPHA*th0*100/(RHOC+9*K*ALPHA**2*th0) if absolute else 0.0
    assert np.allclose(res['u_n'][:, 3]-20., expected, rtol=1e-3, atol=1e-10)


# ----------------------------------------------------------------------------
# constraints and contact
# ----------------------------------------------------------------------------
def two_blocks(interface, step_loads, z_gap=0.0):
    # two blocks with non-matching meshes on top of each other
    X1, c1, n1 = block_3d(0., 1., 0., 1., 0., 1., 2, 2, 2)
    X2, c2, n2 = block_3d(0., 1., 0., 1., 1.+z_gap, 2.+z_gap, 3, 3, 2,
                          node_offset=len(X1))
    X = np.vstack([X1, X2])
    text = gen.mesh_lines(X, np.vstack([c1, c2]), 'C3D8', None,
                          ['LOW']*len(c1)+['UP']*len(c2))
    if 'REF NODE' in interface:
        text += '*NODE\n1000, 0.5, 0.5, 3.\n'
    for d, name in enumerate('XYZ'):
        text += gen.nset(name+'0', gen.nodes_at(X, d, 0.))
    text += gen.nset('TOP', gen.nodes_at(X, 2, 2.+z_gap))
    text += ('*ELSET, ELSET=MASTER, GENERATE\n5, 8\n'
             '*ELSET, ELSET=SLAVE, GENERATE\n9, 17\n'
             '*ELSET, ELSET=TOPEL, GENERATE\n18, 26\n'
             '*SURFACE, NAME=M\nMASTER, S2\n*SURFACE, NAME=S\nSLAVE, S1\n'
             '*SURFACE, NAME=T\nTOPEL, S2\n')
    text += '*MATERIAL, NAME=STEEL\n'+gen.STEEL
    for s in ['LOW', 'UP']:
        text += ('*SOLID SECTION, ELSET=%s, MATERIAL=STEEL, '
                 'FORMULATION=VOIGT\n' % s)
    text += interface
    text += '*BOUNDARY\nX0, 1, 1\nY0, 2, 2\nZ0, 3, 3\n'
    return text+('*STEP\n*COUPLED TEMPERATURE-DISPLACEMENT, STEADY STATE\n'
                 '1., 1.\n*SOLVER CONTROLS\n20, 1e-6\n')+step_loads \
        + '*END STEP\n'


def test_tie_transfers_heat(tmp_path):
    # patch test: linear temperature over the tied interface
    res = run(tmp_path, two_blocks('*TIE, NAME=T1\nS, M\n',
              '*BOUNDARY\nZ0, 11, 11, 0.\nTOP, 11, 11, 100.\n'))
    X, u = res['X1'], res['u_n']
    assert np.allclose(u[:, 3], 50*X[:, 2], atol=1e-8)
    # heat flow k A dtheta/L at both ends
    q = res['freac_n'][:, 3]
    assert q[X[:, 2] > 1.99].sum() == pytest.approx(50*100/2)
    assert q[X[:, 2] < 0.01].sum() == pytest.approx(-50*100/2)


def test_coupling_with_rotation(tmp_path):
    # the rotation dof 4 of the reference node must not be mixed up with the
    # temperature (4th dof of a node); moment about x at the coupling
    M = 100.
    res = run(tmp_path, two_blocks(
        '*TIE, NAME=T1\nS, M\n'
        '*COUPLING, CONSTRAINT NAME=C, REF NODE=1000, SURFACE=T\n'
        '*DISTRIBUTING\n1, 6\n',
        '*BOUNDARY\nZ0, 1, 2\nZ0, 11, 11, 0.\n*CLOAD\n1000, 4, %g\n' % M))
    n = res['nnp']-1
    assert np.allclose(res['u_n'][:n, 3], 0., atol=1e-12)
    # equilibrium of moments about the x-axis at the clamped surface
    X, f = res['X1'], res['freac_n']
    assert np.sum(X[:, 1]*f[:, 2]-X[:, 2]*f[:, 1]) == pytest.approx(-M)
    assert abs(res['u'][res['rotdofs'][(res['nnp'], 4)]]) > 1e-5


def test_contact_closes_by_thermal_expansion(tmp_path):
    # the lower block is heated and closes the gap, the contact is insulated
    gap = 1e-4
    text = two_blocks('*CONTACT PAIR, PENALTY=1e7\nS, M\n',
                      '*BOUNDARY\nLOW, 11, 11, 100.\nTOP, 3, 3\n'
                      'TOP, 11, 11, 0.\nALLUP, 1, 2\n', z_gap=gap)
    nlow = 27
    text = text.replace('*MATERIAL', gen.nset('LOW', range(1, nlow+1))
                        + gen.nset('ALLUP', range(nlow+1, nlow+49))
                        + '*MATERIAL', 1)
    res = run(tmp_path, text)
    u = res['u_n']
    assert np.allclose(u[:nlow, 3], 100.)
    assert np.allclose(u[nlow:, 3], 0., atol=1e-8)
    # contact force (heated block: 1.2e-3 expansion, gap 1e-4)
    force = -res['fcont'][:nlow*4].reshape(-1, 4)[:, 2].sum()
    assert force > 50.
    assert res['freac_n'][:, 2].sum() == pytest.approx(0., abs=1e-5)
    assert np.allclose(res['fcont'][3::4], 0.)


def test_pretension_section_is_thermally_closed(tmp_path):
    # the temperature is continuous over the pre-tension section
    X, conn, node = block_3d(0., 1., 0., 1., 0., 4., 1, 1, 4)
    text = gen.mesh_lines(X, conn, 'C3D8', 'B')+'*NODE\n1000, 0., 0., 9.\n'
    text += gen.nset('Z0', gen.nodes_at(X, 2, 0.))
    text += gen.nset('Z4', gen.nodes_at(X, 2, 4.))
    text += '*MATERIAL, NAME=STEEL\n'+gen.STEEL+'''*SOLID SECTION, ELSET=B, MATERIAL=STEEL
*SURFACE, NAME=CUT
2, S2
*PRE-TENSION SECTION, NAME=P, SURFACE=CUT, NODE=1000
*INITIAL CONDITIONS, TYPE=TEMPERATURE
ALL, 20.
*BOUNDARY
Z0, 1, 3
Z4, 1, 3
*STEP
*COUPLED TEMPERATURE-DISPLACEMENT, STEADY STATE
0.5, 1.
*SOLVER CONTROLS
10, 1e-6
*BOUNDARY
Z0, 11, 11, 20.
Z4, 11, 11, 20.
*BOLT LOAD, TIGHTENING TIME=1.
P, 100.
*END STEP
'''
    res = run(tmp_path, text)
    assert res['pretension'][-1][0]['force'] == pytest.approx(100.)
    used = sorted({n-1 for el in res['elements'] for n in el.cn})
    assert np.allclose(res['u_n'][used, 3], 20.)


# ----------------------------------------------------------------------------
# input
# ----------------------------------------------------------------------------
@pytest.mark.parametrize('old,new,message', [
    ('*CONDUCTIVITY\n50.\n', '', 'needs \\*CONDUCTIVITY'),
    ('*DENSITY\n7.85e-9\n', '', '\\*DENSITY is missing'),
    ('*COUPLED TEMPERATURE-DISPLACEMENT', '*STATIC', 'instead of \\*STATIC'),
    ('*EXPANSION', '*EXPANSION, ZERO=20.', 'initial temperature'),
    ('*CONDUCTIVITY\n50.', '*CONDUCTIVITY\n50., 20.', 'one value'),
    ('*CONDUCTIVITY\n50.', '*CONDUCTIVITY\n-50.', '>= 0'),
    ('*END STEP', '*CLOAD\nX1, 11, 1.\n*END STEP', '\\*CFLUX'),
    ('*END STEP', '*CFLUX\nX1, 1, 1.\n*END STEP', '\\*CLOAD'),
    ('*END STEP', '*BOUNDARY\nX1, 4, 4\n*END STEP', 'dof 4'),
])
def test_input_errors(tmp_path, old, new, message):
    text = block(ndm=3)
    assert old in text
    fn = tmp_path/'model.inp'
    fn.write_text(text.replace(old, new))
    with pytest.raises(InputError, match=message):
        read_inp(str(fn))


def test_coupled_step_without_conductivity(tmp_path):
    text = open(os.path.join(EXAMPLES, 'beam_3d.inp')).read()
    fn = tmp_path/'model.inp'
    fn.write_text(text.replace('*STATIC',
                               '*COUPLED TEMPERATURE-DISPLACEMENT'))
    with pytest.raises(InputError, match='needs materials with'):
        read_inp(str(fn))
