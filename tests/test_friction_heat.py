#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests of the contact surfaces in the first law of thermodynamics: frictional
# heat and heat transfer (gap conductance)
#   - consistent tangent, conservation of the heat in the interface
#   - sliding block: one-dimensional analytical solution, energy balance, also
#     together with the plastic dissipation of the elements
#   - rigid surfaces (2d, 3d), 3d node-to-surface and surface-to-surface
#     (mortar) contact
#   - heat transfer: thermal resistances in series
#   - input errors
# run with:  python -m pytest tests
#
# coded by abartels
###############################################################################

import importlib.util
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from FEM import fem
from src_FEM.contact import friction
from src_FEM.contact import penalty_contact_mortar3d as mortar
from src_FEM.contact import penalty_contact_nts3d as nts3d
from src_FEM.contact.friction import STICK, SLIP
from src_FEM.contact.penalty_contact_nts import contact_nts
from src_FEM.contact.penalty_contact_rigid import contact_rigid
from src_FEM.element.ansatz_function import gaussintegrationdata, \
    shape_function
from src_FEM.main.get_input import input_contact
from src_FEM.main.read_inp import read_inp, InputError, ELEMENT_FACES
from src_FEM.main.structured_mesh import block_2d, block_3d, tet_mesh
from test_friction import block_model


def load(name):
    spec = importlib.util.spec_from_file_location(
        name, os.path.join(ROOT, 'docs', name+'.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


gen = load('generate_friction_heat_example')
RHOC = 7.85e-9*4.6e8
SMALL = dict(nx=4, ny=4, nf=18, slide=3., dt=0.005)
PLASTIC = ('*PLASTIC\n60., 0., 20.\n90., 0.1, 20.\n30., 0., 520.\n'
           '45., 0.1, 520.\n*INELASTIC HEAT FRACTION\n0.8\n')


def run(tmp_path, text):
    fn = tmp_path/'model.inp'
    fn.write_text(text)
    return fem(str(fn), str(tmp_path/'out'), return_all=True)


def dofs(res):
    ndf = res['ndf']
    return res['u'][:ndf*res['nnp']].reshape(-1, ndf)


def stored_heat(res, theta_I=20.):
    # int rho c (theta-theta_I) dV
    heat = 0.0
    for el in res['elements']:
        (ndm, nen) = np.shape(el.Xe)
        w, q = gaussintegrationdata(ndm, nen, el.nqp)
        shp, dshp = shape_function(ndm, nen, q)
        th = dofs(res)[np.array(el.cn)-1, ndm]-theta_I
        for g in range(el.nqp):
            heat += RHOC*shp[g].dot(th)*w[g]*np.linalg.det(
                np.array(el.Xe).dot(dshp[g]))
    return heat


def check_tangent(call, n, ndf, K, tol=1e-6):
    # call(u): force vector, every block (u, theta) with its own scale
    num = np.zeros((n, n))
    for kk in range(n):
        d = np.zeros((n, 2))
        d[kk, 0] = 1e-3 if kk % ndf == ndf-1 else 1e-7
        num[:, kk] = -(call(d)-call(-d))/(2*d[kk, 0])
    it = np.arange(ndf-1, n, ndf)
    iu = np.setdiff1d(np.arange(n), it)
    for r in (iu, it):
        for c in (iu, it):
            b = num[np.ix_(r, c)]
            assert np.allclose(K[np.ix_(r, c)], b,
                               atol=tol*np.abs(b).max()+1e-9)
    assert np.allclose(K[np.ix_(iu, it)], 0.)


# ----------------------------------------------------------------------------
# contact element
# ----------------------------------------------------------------------------
@pytest.mark.parametrize('slip,state', [(0.3, SLIP), (-0.25, SLIP),
                                        (1e-4, STICK)])
@pytest.mark.parametrize('dt', [0.1, None])
@pytest.mark.parametrize('h', [0., 40.])
def test_consistent_tangent(monkeypatch, slip, state, dt, h):
    # slave node 3 on the inclined segment 1-2, K = -d fcont/du
    monkeypatch.setattr(friction, 'TANGENT', 'consistent')
    X = np.array([[0., 0.], [2., 0.3], [1., 0.2]])
    con = input_contact(2, 3, [1e3, [3], 'nts', [[1, 2]]],
                        {'mu': 0.3, 'penalty': 800.,
                         'heat': {'eta': 0.9, 'beta': 0.3,
                                  'conductance': h, 'area': [0.7]}})
    con.hist = [(0, 0.45)]
    # master moves and rotates, slave node penetrates and slips
    u = np.zeros((9, 2))
    u[:, 0] = [0.02, -0.01, 30., 0.05, 0.03, 50., 0., 0., 90.]
    a = np.array([2.03, 0.34])/np.hypot(2.03, 0.34)
    x1 = X[0]+u[:2, 0]
    l = np.hypot(2.03, 0.34)
    u[6:8, 0] = x1+(0.45*l+slip)*a-0.05*np.array([a[1], -a[0]])-X[2]

    def call(u):
        f, K = np.zeros(9), np.zeros((9, 9))
        contact_nts(2, 3, 3, X, u, con, f, K, dt)
        return f, K

    f, K = call(u)
    assert con.state[0] == state
    D = con.work_trial[0]
    # D = mu p (|g_T| - mu p/eps_T), p = 1e3*0.05
    expected = 15.*(abs(slip)-15./800) if state == SLIP else 0.
    assert D == pytest.approx(expected, rel=1e-10)
    # no heat is lost in the interface
    assert f[2::3].sum() == pytest.approx(0. if dt is None else 0.9*D/dt)
    check_tangent(lambda d: call(u+d)[0], 9, 3, K)


# ----------------------------------------------------------------------------
# sliding block
# ----------------------------------------------------------------------------
def test_surface_temperature_analytical(tmp_path):
    # mean temperature of the block surface, heat flux from F_N, mu and v
    res = run(tmp_path, gen.sliding_block(nx=4, nf=18, slide=10., dt=0.005))
    c = res['contacts'][0]
    A = np.array(c.heat['area'])
    assert A.sum() == pytest.approx(gen.W)
    theta = dofs(res)[np.array(c.slave_nodes)-1, 2]
    mean = A.dot(theta)/A.sum()
    ref = gen.surface_temperature(t=10./gen.V)
    assert mean-20. == pytest.approx(ref-20., rel=0.02)
    # friction force * sliding distance
    assert c.friction_work.sum() == pytest.approx(
        gen.MU*gen.FN*10., rel=1e-3)


@pytest.mark.parametrize('eta,beta,h', [(1., 0.5, None), (0.7, 1., None),
                                        (1., 0.2, 20.)])
def test_energy_balance(tmp_path, eta, beta, h):
    res = run(tmp_path, gen.sliding_block(eta=eta, beta=beta, h=h, **SMALL))
    work = res['contacts'][0].friction_work.sum()
    assert work > 400.
    assert stored_heat(res) == pytest.approx(eta*work, rel=1e-6)


def test_friction_and_plastic_dissipation(tmp_path):
    # both heat sources: volume (elements) and surface (contact), needs the
    # extrapolation: sliding increments much larger than the elastic slip
    text = gen.sliding_block(h=20., nx=4, ny=4, nf=18, slide=1.,
                             dt=0.002).replace(
        '*CONDUCTIVITY', PLASTIC+'*CONDUCTIVITY')
    res = run(tmp_path, text)
    work = res['contacts'][0].friction_work.sum()
    plastic = sum(el.statVar[9]*el.statVar[14] for el in res['elements'])
    assert res['increments'] < 60
    assert plastic > 0.03 and work > 140.
    assert stored_heat(res) == pytest.approx(work+0.8*plastic, rel=1e-6)


def test_extrapolation_gives_the_same_solution(tmp_path, capsys):
    u, iterations = [], []
    for ex in ['NO', 'LINEAR']:
        res = run(tmp_path, gen.sliding_block(extrapolation=ex, **SMALL))
        u.append(res['u'])
        iterations.append(capsys.readouterr().out.count('Iter.:'))
    assert np.allclose(u[0], u[1], rtol=1e-6, atol=1e-6)
    assert iterations[1] < 0.8*iterations[0]


def test_steady_state_has_no_frictional_heat(tmp_path):
    text = gen.sliding_block(h=20., **SMALL).replace(
        'TEMPERATURE-DISPLACEMENT', 'TEMPERATURE-DISPLACEMENT, STEADY STATE')
    res = run(tmp_path, text.replace('BOTTOM, 1, 2\n',
                                     'BOTTOM, 1, 2\nBOTTOM, 11, 11, 20.\n'))
    assert res['contacts'][0].friction_work.sum() > 400.
    assert np.allclose(dofs(res)[:-1, 2], 20.)


def test_examples_are_up_to_date():
    for name, text in [('friction_heat_2d', gen.sliding_block()),
                       ('friction_heat_3d', gen.sliding_block_3d())]:
        fn = os.path.join(ROOT, 'examples', name+'.inp')
        assert open(fn).read() == text


def test_output(tmp_path, capsys):
    run(tmp_path, gen.sliding_block(nx=2, ny=2, nf=9, slide=0.5))
    out = capsys.readouterr().out
    assert 'Heat flow' in out and 'dissipated work of the friction' in out
    assert 'no frictional heat' not in out


# ----------------------------------------------------------------------------
# heat transfer without friction
# ----------------------------------------------------------------------------
def two_blocks(interaction, uy, gap=0.):
    X1, c1, n1 = block_2d(0., 3., 0., 2., 3, 2)
    X2, c2, n2 = block_2d(0., 3., 2.+gap, 5.+gap, 3, 3, node_offset=len(X1))
    X = np.vstack([X1, X2])
    text = gen.mesh_lines(X, np.vstack([c1, c2]), 'CPE4', None,
                          ['LOW']*len(c1)+['UP']*len(c2))
    text += gen.nset('BOT', gen.nodes_at(X, 1, 0.))
    text += gen.nset('TOP', gen.nodes_at(X, 1, 5.+gap))
    text += ('*ELSET, ELSET=ME\n4, 5, 6\n*ELSET, ELSET=SE\n7, 8, 9\n'
             '*SURFACE, NAME=M\nME, S3\n*SURFACE, NAME=S\nSE, S1\n'
             '*MATERIAL, NAME=A\n*ELASTIC\n210000., 0.\n*CONDUCTIVITY\n50.\n'
             '*MATERIAL, NAME=B\n*ELASTIC\n70000., 0.\n*CONDUCTIVITY\n200.\n'
             '*SOLID SECTION, ELSET=LOW, MATERIAL=A\n'
             '*SOLID SECTION, ELSET=UP, MATERIAL=B\n')
    # all displacements are prescribed: pure heat conduction problem
    text += gen.nset('NLOW', range(1, len(X1)+1))
    text += gen.nset('NUP', range(len(X1)+1, len(X)+1))
    return text+interaction+(
        '*CONTACT PAIR, PENALTY=1e7, INTERACTION=I\nS, M\n'
        '*STEP\n*COUPLED TEMPERATURE-DISPLACEMENT, STEADY STATE\n1., 1.\n'
        '*SOLVER CONTROLS\n20, 1e-6\n*BOUNDARY\nNLOW, 1, 2\nNUP, 1, 1\n'
        'BOT, 11, 11, 0.\nNUP, 2, 2, %g\nTOP, 11, 11, 100.\n*END STEP\n' % uy)


def test_gap_conductance(tmp_path):
    # thermal resistances in series: L1/k1 + 1/h + L2/k2
    h = 30.
    res = run(tmp_path, two_blocks('*SURFACE INTERACTION, NAME=I\n'
                                   '*GAP CONDUCTANCE\n%g\n' % h, -1e-3))
    q = 100./(2./50.+1./h+3./200.)
    u = dofs(res)
    f = res['freac'].reshape(-1, 3)[:, 2]
    assert f[:4].sum() == pytest.approx(-3.*q, rel=1e-6)
    assert np.allclose(u[8:12, 2], q*2./50., rtol=1e-6)
    assert np.allclose(u[12:16, 2], 100.-q*3./200., rtol=1e-6)


def test_no_heat_transfer_through_an_open_gap(tmp_path):
    res = run(tmp_path, two_blocks('*SURFACE INTERACTION, NAME=I\n'
                                   '*GAP CONDUCTANCE\n30.\n', 0., gap=0.01))
    u = dofs(res)
    assert np.allclose(u[:12, 2], 0., atol=1e-8)
    assert np.allclose(u[12:, 2], 100.)


# ----------------------------------------------------------------------------
# input
# ----------------------------------------------------------------------------
def test_defaults_and_order_of_the_keywords(tmp_path):
    fn = tmp_path/'model.inp'
    text = two_blocks('*SURFACE INTERACTION, NAME=I\n*GAP CONDUCTANCE\n5.\n'
                      '*GAP HEAT GENERATION\n*FRICTION\n0.2\n', 0.)
    fn.write_text(text)
    (slave, master, cp, fric) = read_inp(str(fn))[21][0]
    assert fric['mu'] == 0.2
    assert fric['heat'] == {'eta': 1., 'beta': 0.5, 'conductance': 5.,
                            'area': [0.5, 1., 1., 0.5]}


@pytest.mark.parametrize('inter,message', [
    ('*FRICTION\n0.2\n*GAP HEAT GENERATION\n1.2\n', 'between 0 and 1'),
    ('*GAP HEAT GENERATION\n1.\n', 'needs \\*FRICTION'),
    ('*GAP CONDUCTANCE\n-1.\n', 'h_c >= 0'),
    ('*GAP CONDUCTANCE\n1., 0.\n2., 1.\n', 'only one data line'),
])
def test_input_errors(tmp_path, inter, message):
    fn = tmp_path/'model.inp'
    fn.write_text(two_blocks('*SURFACE INTERACTION, NAME=I\n'+inter, 0.))
    with pytest.raises(InputError, match=message):
        read_inp(str(fn))


def test_extrapolation_input_error(tmp_path):
    fn = tmp_path/'model.inp'
    fn.write_text(gen.sliding_block(extrapolation='PARABOLIC'))
    with pytest.raises(InputError, match='EXTRAPOLATION=PARABOLIC'):
        read_inp(str(fn))


def test_needs_thermomechanical_model(tmp_path):
    text = two_blocks('*SURFACE INTERACTION, NAME=I\n*GAP CONDUCTANCE\n5.\n',
                      0.)
    for a, b in [('*CONDUCTIVITY\n50.\n', ''), ('*CONDUCTIVITY\n200.\n', ''),
                 ('*COUPLED TEMPERATURE-DISPLACEMENT, STEADY STATE',
                  '*STATIC'), ('BOT, 11, 11, 0.\n', ''),
                 ('TOP, 11, 11, 100.\n', '')]:
        text = text.replace(a, b)
    fn = tmp_path/'model.inp'
    fn.write_text(text)
    with pytest.raises(InputError, match='thermomechanical model'):
        read_inp(str(fn))


# ----------------------------------------------------------------------------
# rigid surfaces
# ----------------------------------------------------------------------------
@pytest.mark.parametrize('shape', ['plane', 'circle'])
@pytest.mark.parametrize('ndm', [2, 3])
@pytest.mark.parametrize('slip,state', [(0.3, SLIP), (1e-4, STICK)])
def test_consistent_tangent_rigid(monkeypatch, shape, ndm, slip, state):
    monkeypatch.setattr(friction, 'TANGENT', 'consistent')
    n = np.array([0.1, 0.2, 1.])[3-ndm:]
    n = n/np.linalg.norm(n)
    t = np.array([0.6, 0.8, 0.])[3-ndm:]
    t = t-t.dot(n)*n
    t = t/np.linalg.norm(t)
    geo = [np.zeros(ndm), n] if shape == 'plane' else [-5.*n, 5.]
    heat = {'eta': 0.9, 'beta': 0.3, 'conductance': 40., 'area': [0.7],
            'theta_R': 15.}
    con = input_contact(ndm, 1, [1e3, [1], shape]+geo+[0.1*t],
                        {'mu': 0.3, 'penalty': 800., 'heat': heat})
    con.hist = [-0.05*n]
    X = np.zeros((1, ndm))
    u = np.zeros((ndm+1, 2))
    u[:ndm, 0] = -0.05*n+(0.1+slip)*t
    if shape == 'circle':
        # same penetration on the curved surface
        r = u[:ndm, 0]+5.*n-0.1*t
        u[:ndm, 0] += (4.95-np.linalg.norm(r))*r/np.linalg.norm(r)
    u[ndm, 0] = 90.

    def call(u):
        f, K = np.zeros(ndm+1), np.zeros((ndm+1, ndm+1))
        contact_rigid(ndm, ndm+1, 1, X, u, con, 1., f, K, 0.1)
        return f, K

    f, K = call(u)
    assert con.state[0] == state
    D = con.work_trial[0]
    assert (D > 0.) == (state == SLIP)
    assert f[ndm] == pytest.approx(0.3*0.9*D/0.1-40.*0.7*(90.-15.))
    check_tangent(lambda d: call(u+d)[0], ndm+1, ndm+1, K)


def rigid_block(ndm, gap, theta_R='', steady=False, move=0.5, bc=''):
    # block of test_friction.py on a moving rigid floor, thermomechanical
    text, bottom, top = block_model(ndm, 0.3, [move, 0.], inc=10)
    text = text.replace('*NODE\n', '*NODE, NSET=ALL\n').replace(
        '*ELASTIC\n1000, 0.3\n', '*ELASTIC\n1000, 0.3\n*CONDUCTIVITY\n50.\n'
        '*DENSITY\n7.85e-9\n*SPECIFIC HEAT\n4.6e8\n')
    text = text.replace('*CONTACT PAIR', gap+'*CONTACT PAIR')
    text = text.replace('TYPE=PLANE', 'TYPE=PLANE'+theta_R)
    text = text.replace('*STATIC', '*COUPLED TEMPERATURE-DISPLACEMENT'
                        + (', STEADY STATE' if steady else ''))
    text = text.replace('20, 1e-9', '20, 1e-7')
    return text.replace('*STEP', '*INITIAL CONDITIONS, TYPE=TEMPERATURE\n'
                        'ALL, 20.\n*STEP', 1).replace('*CLOAD', bc+'*CLOAD')


@pytest.mark.parametrize('ndm', [2, 3])
def test_rigid_surface_energy_balance(tmp_path, ndm):
    # the part beta of the heat flows into the block, the rest leaves
    res = run(tmp_path, rigid_block(ndm, '*GAP HEAT GENERATION\n0.9, 0.4\n'))
    work = res['contacts'][0].friction_work.sum()
    # mu P(t) times the movement of the floor, P is ramped in 10 increments
    # (force at the end of the increment): 0.3*10*0.5*0.55 = 0.825 minus the
    # elastic deformation of the block, exact integral: 0.75
    assert 0.75 < work < 0.825
    assert stored_heat(res) == pytest.approx(0.4*0.9*work, rel=1e-6)


@pytest.mark.parametrize('ndm', [2, 3])
def test_rigid_surface_conductance(tmp_path, ndm):
    # resistances in series: 1/h + L/k, L = 1
    h = 30.
    res = run(tmp_path, rigid_block(
        ndm, '*GAP CONDUCTANCE\n%g\n' % h, ', TEMPERATURE=5.', True, 0.,
        'TOP, 11, 11, 100.\n'))
    q = 95./(1./h+1./50.)
    X, u = res['X1'], dofs(res)
    assert np.allclose(u[:, ndm], 5.+q/h+q/50.*X[:, ndm-1], rtol=1e-6)


def test_rigid_surface_needs_temperature(tmp_path):
    fn = tmp_path/'model.inp'
    fn.write_text(rigid_block(2, '*GAP CONDUCTANCE\n5.\n'))
    with pytest.raises(InputError, match='parameter TEMPERATURE'):
        read_inp(str(fn))


# ----------------------------------------------------------------------------
# 3d contact between deformable bodies
# ----------------------------------------------------------------------------
QUAD = np.array([[0., 0., 0.], [1., 0.1, 0.], [1.1, 1., 0.1], [0., 1., 0.]])


@pytest.mark.parametrize('nf', [3, 4])
@pytest.mark.parametrize('slip,state', [(0.15, SLIP), (1e-4, STICK)])
@pytest.mark.parametrize('h', [0., 40.])
def test_consistent_tangent_3d(monkeypatch, nf, slip, state, h):
    monkeypatch.setattr(nts3d, 'TANGENT', 'consistent')
    X = np.vstack([QUAD[:nf], [0., 0., 0.]])
    n = nf+1
    con = input_contact(3, n, [1e3, [n], 'nts', [list(range(1, n))]],
                        {'mu': 0.3, 'penalty': 800.,
                         'heat': {'eta': 0.9, 'beta': 0.3,
                                  'conductance': h, 'area': [0.7]}})
    xi0 = np.array([0.3, 0.3]) if nf == 3 else np.array([-0.2, 0.1])
    con.hist = [(0, xi0)]
    N0, _ = nts3d.shape_function(2, nf, xi0)
    kin = nts3d.nts3d_kinematics(N0@X[:nf], X[:nf])
    t = kin[3][0]/np.linalg.norm(kin[3][0])
    X[nf] = N0@X[:nf]+slip*t-0.03*kin[2]
    u = np.zeros((4*n, 2))
    u[3::4, 0] = [30., 50., 20., 10., 90.][5-n:]

    def call(u):
        f, K = np.zeros(4*n), np.zeros((4*n, 4*n))
        contact_nts(3, 4, n, X, u, con, f, K, 0.1)
        return f, K

    f, K = call(u)
    assert con.state[0] == state
    D = con.work_trial[0]
    assert (D > 0.) == (state == SLIP)
    assert f[3::4].sum() == pytest.approx(0.9*D/0.1)
    check_tangent(lambda d: call(u+d)[0], 4*n, 4, K)


def sliding_block_3d(contact, alpha=1.2e-5, steady=False, uz=-2e-3, ux=0.3,
                     etype='C3D8', bc=''):
    # small block on a larger one, non-matching meshes: pressed by uz, moved
    # by ux, both blocks E = 1000 (no slave node on an edge between two master
    # faces: it can jump between them in every iteration)
    X1, c1, _ = block_3d(0., 2., 0., 1., 0., 1., 3, 2, 1)
    X2, c2, _ = block_3d(.3, 1.3, .07, .83, 1., 2., 2, 2, 1,
                         node_offset=len(X1))
    X, conn = np.vstack([X1, X2]), np.vstack([c1, c2])
    nlow = len(c1)
    (low, top, bot) = ('S2', 'S2', 'S1')
    if etype != 'C3D8':
        X, conn = tet_mesh(X, conn, int(etype[3:]))
        nlow *= 6
    sets = ['LOW']*nlow+['UP']*(len(conn)-nlow)
    text = gen.mesh_lines(X, conn, etype, None, sets)
    text += gen.nset('BOT', gen.nodes_at(X, 2, 0.))
    text += gen.nset('TOP', gen.nodes_at(X, 2, 2.))
    for name, part, z in [('M', range(nlow), 1.),
                          ('S', range(nlow, len(conn)), 1.)]:
        text += '*SURFACE, NAME=%s\n' % name
        for e in part:
            for face, loc in ELEMENT_FACES[etype].items():
                if np.allclose(X[conn[e][list(loc)]-1, 2], z):
                    text += '%i, %s\n' % (e+1, face)
    text += ('*MATERIAL, NAME=A\n*ELASTIC\n1000., 0.3\n*CONDUCTIVITY\n5.\n'
             '*EXPANSION\n%g\n*DENSITY\n7.85e-9\n*SPECIFIC HEAT\n4.6e8\n'
             '*SOLID SECTION, ELSET=LOW, MATERIAL=A, FORMULATION=VOIGT\n'
             '*SOLID SECTION, ELSET=UP, MATERIAL=A, FORMULATION=VOIGT\n'
             % alpha)
    step = '*COUPLED TEMPERATURE-DISPLACEMENT'+(', STEADY STATE' if steady
                                                else '')
    return text+contact+(
        '*INITIAL CONDITIONS, TYPE=TEMPERATURE\nALL, 20.\n'
        '*BOUNDARY\nBOT, 1, 3\nTOP, 1, 2\n%s'
        '*STEP\n%s\n1., 1.\n*SOLVER CONTROLS\n20, 1e-7\n'
        '*BOUNDARY\nTOP, 3, 3, %g\n*END STEP\n'
        '*STEP, EXTRAPOLATION=LINEAR\n%s\n0.2, 1.\n*BOUNDARY\n'
        'TOP, 1, 1, %g\n*END STEP\n' % (bc, step, uz, step, ux))


CONTACT_3D = ('*SURFACE INTERACTION, NAME=I\n*FRICTION\n0.3\n%s'
              '*CONTACT PAIR, PENALTY=%g, INTERACTION=I, TYPE=%s\nS, M\n')


@pytest.mark.parametrize('etype', ['C3D8', 'C3D4', 'C3D10'])
def test_energy_balance_3d_node_to_surface(tmp_path, etype):
    res = run(tmp_path, sliding_block_3d(CONTACT_3D % (
        '*GAP HEAT GENERATION\n0.9, 0.3\n*GAP CONDUCTANCE\n20.\n', 1e4,
        'NODE TO SURFACE'), etype=etype))
    work = res['contacts'][0].friction_work.sum()
    assert work > 0.01
    assert sum(res['contacts'][0].heat['area']) == pytest.approx(0.76)
    assert stored_heat(res) == pytest.approx(0.9*work, rel=1e-5)


@pytest.mark.parametrize('etype', ['C3D8', 'C3D4', 'C3D10'])
@pytest.mark.parametrize('slip,state', [(0.1, SLIP), (1e-5, STICK)])
def test_consistent_tangent_mortar(monkeypatch, etype, slip, state):
    monkeypatch.setattr(mortar, 'TANGENT', 'consistent')
    # one element on top of another one with a shifted, rotated surface
    X1, c1, _ = block_3d(0., 1., 0., 1., 0., 1., 1, 1, 1)
    X2, c2, _ = block_3d(.23, 1.11, .14, .93, 1., 2., 1, 1, 1, node_offset=8)
    X, conn, low = np.vstack([X1, X2]), np.vstack([c1, c2]), 1
    if etype != 'C3D8':
        X, conn = tet_mesh(X, conn, int(etype[3:]))
        low = 6
    faces = [[], []]
    for e, c in enumerate(conn):
        for loc in ELEMENT_FACES[etype].values():
            f = [int(n) for n in c[list(loc)]]
            if np.allclose(X[np.array(f)-1, 2], 1.):
                # outward normal: master +z, slave -z
                n = np.cross(X[f[1]-1]-X[f[0]-1], X[f[2]-1]-X[f[0]-1])[2]
                if (n > 0.) != (e < low):
                    f = f[:3][::-1] if len(f) == 3 else (
                        f[::-1] if len(f) == 4 else
                        [f[i] for i in (0, 2, 1, 5, 4, 3)])
                faces[e >= low].append(f)
    used = sorted({n for fs in faces for f in fs for n in f})
    num = {n: i+1 for i, n in enumerate(used)}
    faces = [[[num[n] for n in f] for f in fs] for fs in faces]
    X = X[np.array(used)-1]
    snodes = sorted({n for f in faces[1] for n in f})
    con = input_contact(3, len(X), [1e3, snodes, 'mortar']+faces,
                        {'mu': 0.3, 'penalty': 800.,
                         'heat': {'eta': 0.9, 'beta': 0.3,
                                  'conductance': 40.}})
    rng = np.random.default_rng(3)
    u = np.zeros((4*len(X), 2))
    U = u[:, 0].reshape(-1, 4)
    U[:, :3] = 1e-3*rng.uniform(-1, 1, (len(X), 3))
    U[np.array(snodes)-1, 2] -= 0.02
    u[:, 1] = u[:, 0]
    U[np.array(snodes)-1, 0] += slip
    U[:, 3] = rng.uniform(20, 90, len(X))
    n = len(u)

    def call(u):
        f, K = np.zeros(n), np.zeros((n, n))
        con.slipdir = [np.array([-1., 0., 0.])]*len(snodes)
        mortar.contact_mortar3d(3, 4, len(X), X, u, con, f, K, 0.1)
        return f, K

    f, K = call(u)
    act = [s for s in con.state if s != friction.OPEN]
    assert len(act) >= 3 and set(act) == {state}
    D = con.work_trial.sum()
    assert (D > 0.) == (state == SLIP)
    assert f[3::4].sum() == pytest.approx(0.9*D/0.1, abs=1e-10)
    check_tangent(lambda d: call(u+d)[0], n, 4, K, tol=1e-5)


@pytest.mark.parametrize('etype', ['C3D8', 'C3D4', 'C3D10'])
def test_energy_balance_mortar(tmp_path, etype):
    res = run(tmp_path, sliding_block_3d(CONTACT_3D % (
        '*GAP HEAT GENERATION\n0.9, 0.3\n*GAP CONDUCTANCE\n20.\n', 1e4,
        'SURFACE TO SURFACE'), etype=etype, ux=0.1))
    work = res['contacts'][0].friction_work.sum()
    assert work > 0.01
    assert stored_heat(res) == pytest.approx(0.9*work, rel=1e-5)


@pytest.mark.parametrize('ctype,pen', [('NODE TO SURFACE', 1e4),
                                       ('SURFACE TO SURFACE', 1e4)])
def test_gap_conductance_3d(tmp_path, ctype, pen):
    # matching blocks, all displacements prescribed: resistances in series
    h = 30.
    X1, c1, _ = block_3d(0., 1., 0., 1., 0., 2., 2, 2, 2)
    X2, c2, _ = block_3d(0., 1., 0., 1., 2., 5., 2, 2, 2, node_offset=len(X1))
    X = np.vstack([X1, X2])
    text = gen.mesh_lines(X, np.vstack([c1, c2]), 'C3D8', None,
                          ['LOW']*8+['UP']*8)
    text += gen.nset('BOT', gen.nodes_at(X, 2, 0.))
    text += gen.nset('TOP', gen.nodes_at(X, 2, 5.))
    text += gen.nset('NLOW', range(1, 28))+gen.nset('NUP', range(28, 55))
    text += ('*ELSET, ELSET=ME\n5, 6, 7, 8\n*ELSET, ELSET=SE\n9, 10, 11, 12\n'
             '*SURFACE, NAME=M\nME, S2\n*SURFACE, NAME=S\nSE, S1\n'
             '*MATERIAL, NAME=A\n*ELASTIC\n1000., 0.\n*CONDUCTIVITY\n50.\n'
             '*MATERIAL, NAME=B\n*ELASTIC\n1000., 0.\n*CONDUCTIVITY\n200.\n'
             '*SOLID SECTION, ELSET=LOW, MATERIAL=A\n'
             '*SOLID SECTION, ELSET=UP, MATERIAL=B\n'
             '*SURFACE INTERACTION, NAME=I\n*GAP CONDUCTANCE\n%g\n'
             '*CONTACT PAIR, PENALTY=%g, INTERACTION=I, TYPE=%s\nS, M\n'
             '*STEP\n*COUPLED TEMPERATURE-DISPLACEMENT, STEADY STATE\n'
             '1., 1.\n*BOUNDARY\nNLOW, 1, 3\nNUP, 1, 2\nNUP, 3, 3, -1e-3\n'
             'BOT, 11, 11, 0.\nTOP, 11, 11, 100.\n*END STEP\n'
             % (h, pen, ctype))
    u = dofs(run(tmp_path, text))
    q = 100./(2./50.+1./h+3./200.)
    low, up = X[:27, 2], X[27:, 2]
    assert np.allclose(u[:27, 3], q*low/50., atol=1e-5)
    assert np.allclose(u[27:, 3], 100.-q*(5.-up)/200., atol=1e-5)
