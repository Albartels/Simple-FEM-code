#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for the 3d node-to-surface (NTS) penalty contact
#   1) projection and kinematics on a bilinear (warped) master face
#   2) contact element: force = gradient of the penalty potential, consistent
#      tangent (finite differences), 2d limit
#   3) two stacked blocks (C3D8):
#      - matching meshes, uniform pressure: homogeneous solution
#      - non-matching meshes: equilibrium of the contact forces, quadratic
#        convergence of the Newton iteration
#      - example contact_nts_3d.inp
#   4) input: face orientation, friction error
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
from src_FEM.main.read_inp import read_inp, InputError
from src_FEM.contact.penalty_contact_nts import nts_element
from src_FEM.contact.friction import STICK, SLIP
from src_FEM.contact.penalty_contact_nts3d import tangential_kinematics, \
    nts3d_friction
from src_FEM.contact.penalty_contact_nts3d import nts3d_kinematics, \
    nts3d_element, shape_quad

EXAMPLES = os.path.join(ROOT, 'examples')
NDF = 3

# warped master face (normal approx. +z) and a penetrating slave node
XM = np.array([[0.0, 0.0, 0.0], [1.0, 0.1, 0.05], [1.1, 1.0, 0.25],
               [-0.05, 0.9, -0.1]])
XS = np.array([0.4, 0.55, -0.06])


###############################################################################
# 1) + 2) kinematics and contact element
###############################################################################
def test_projection():
    (xi, g, n, a, m, h, N, dN) = nts3d_kinematics(XS, XM)
    xm = N@XM
    # closest point: x_s - x_m is normal to the face
    assert np.allclose(a@(XS-xm), 0.0, atol=1e-12)
    assert np.allclose(XS-xm, g*n, atol=1e-12)
    assert g < 0.0 and n[2] > 0.0
    assert h[0, 1] != 0.0     # warped face: curvature term is tested


def penalty_energy(q, eps):
    kin = nts3d_kinematics(q[:3], q[3:].reshape(4, 3))
    return 0.5*eps*min(kin[1], 0.0)**2


@pytest.mark.parametrize('xs', [XS, np.array([-0.3, 0.2, -0.2]) + XS])
def test_force_and_tangent(xs):
    # f_c = -dPi_c/du and K_c = -df_c/du (finite differences)
    eps = 1e3
    q = np.concatenate([xs, XM.ravel()])
    (fc, Kc, xi, g) = nts3d_element(xs, XM, eps)
    assert g < 0.0
    hh = 1e-6
    f_fd = np.zeros(15)
    K_fd = np.zeros((15, 15))
    for i in range(15):
        e = np.zeros(15)
        e[i] = hh
        f_fd[i] = -(penalty_energy(q+e, eps)-penalty_energy(q-e, eps))/(2*hh)
        fp = nts3d_element((q+e)[:3], (q+e)[3:].reshape(4, 3), eps)[0]
        fm = nts3d_element((q-e)[:3], (q-e)[3:].reshape(4, 3), eps)[0]
        K_fd[:, i] = -(fp-fm)/(2*hh)
    assert np.allclose(fc, f_fd, rtol=0, atol=1e-6*np.abs(fc).max())
    assert np.allclose(Kc, K_fd, rtol=0, atol=1e-6*np.abs(Kc).max())
    assert np.allclose(Kc, Kc.T, atol=1e-12)
    # equilibrium of the contact element: sum of forces = 0
    assert np.allclose(fc.reshape(5, 3).sum(axis=0), 0.0, atol=1e-12)


def test_2d_limit():
    # flat face, slave node sliding in x: the 3d element reduces to the 2d
    # node-to-segment element (dofs x,z of the 3d element <-> x,y in 2d)
    Xm = np.array([[0.0, -1, 0], [2, -1, 0], [2, 1, 0], [0, 1, 0]])
    xs = np.array([0.7, 0.0, -0.05])
    eps = 1e3
    (fc3, Kc3, xi, g3) = nts3d_element(xs, Xm, eps)
    (fc2, Kc2, xi2, g2) = nts_element(np.array([0.7, -0.05]),
                                      np.array([2.0, 0.0]),
                                      np.array([0.0, 0.0]), eps)
    assert g3 == pytest.approx(g2)
    # 2d segment x1=(2,0), x2=(0,0) (outward normal +y); 3d face: the
    # edges 2-3 (x=2) and 1-4 (x=0) take the role of the 2d nodes
    # reduce 3d to 2d: u_1=u_4=u_(x=0), u_2=u_3=u_(x=2), dofs x and z
    R = np.zeros((15, 6))
    for (node, col) in [(0, 0), (1, 2), (2, 1), (3, 1), (4, 2)]:
        R[3*node, 2*col] = 1.0
        R[3*node+2, 2*col+1] = 1.0
    assert np.allclose(R.T@fc3, fc2)
    assert np.allclose(R.T@Kc3@R, Kc2)


###############################################################################
# 3) two stacked blocks
###############################################################################
def block(x0, x1, nel, nid0, eid0):
    # hexahedral block [x0,x1] with nel=(nx,ny,nz) elements
    # returns nodes {label: xyz}, elements {label: conn}, node grid
    (nx, ny, nz) = nel
    grid = np.zeros((nx+1, ny+1, nz+1), dtype=int)
    nodes = {}
    lab = nid0
    for k in range(nz+1):
        for j in range(ny+1):
            for i in range(nx+1):
                lab += 1
                grid[i, j, k] = lab
                nodes[lab] = [x0[d]+(x1[d]-x0[d])*[i/nx, j/ny, k/nz][d]
                              for d in range(3)]
    elements = {}
    lab = eid0
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                lab += 1
                g = grid
                elements[lab] = [g[i, j, k], g[i+1, j, k], g[i+1, j+1, k],
                                 g[i, j+1, k], g[i, j, k+1], g[i+1, j, k+1],
                                 g[i+1, j+1, k+1], g[i, j+1, k+1]]
    return nodes, elements, grid


def lines(labels, per_line=10):
    labels = list(labels)
    return '\n'.join(', '.join(str(v) for v in labels[i:i+per_line])
                     for i in range(0, len(labels), per_line))


def consistent_forces(grid, size, p):
    # consistent nodal forces of the pressure p on the top face (bilinear)
    (nx, ny) = (grid.shape[0]-1, grid.shape[1]-1)
    w = np.zeros((nx+1, ny+1))
    w[:-1, :-1] += 1
    w[1:, :-1] += 1
    w[1:, 1:] += 1
    w[:-1, 1:] += 1
    w *= 0.25*size[0]*size[1]/(nx*ny)*p
    return [(grid[i, j, -1], w[i, j]) for i in range(nx+1)
            for j in range(ny+1)]


def two_blocks(nel_lower, nel_upper, x_upper=((0, 0, 1), (1, 1, 2)),
               penalty=1e6, load='pressure', p=-10.0, uz=-0.01, inc=1,
               friction='', ctype='', shift=None):
    # lower block [0,1]^3 (master: top face S2), upper block (slave: bottom
    # face S1, element surface), lower block bottom supported in z,
    # rigid body motions in x, y suppressed at the bottom corners
    nA, eA, gA = block((0, 0, 0), (1, 1, 1), nel_lower, 0, 0)
    nB, eB, gB = block(x_upper[0], x_upper[1], nel_upper, len(nA), len(eA))
    nodes = {**nA, **nB}
    txt = ['*HEADING', 'two blocks, 3d node-to-surface contact', '*NODE']
    txt += ['%i, %.15g, %.15g, %.15g' % (k, *v) for k, v in nodes.items()]
    txt += ['*ELEMENT, TYPE=C3D8, ELSET=LOWER']
    txt += ['%i, ' % k + ', '.join(map(str, v)) for k, v in eA.items()]
    txt += ['*ELEMENT, TYPE=C3D8, ELSET=UPPER']
    txt += ['%i, ' % k + ', '.join(map(str, v)) for k, v in eB.items()]
    nxA, nyA, nzA = nel_lower
    nxB, nyB, nzB = nel_upper
    topA = [k for k in eA if k > len(eA)-nxA*nyA]
    botB = [k for k in eB if k <= len(eA)+nxB*nyB]
    txt += ['*ELSET, ELSET=LOWER_TOP', lines(topA),
            '*ELSET, ELSET=UPPER_BOTTOM', lines(botB),
            '*ELSET, ELSET=ALL', 'LOWER, UPPER',
            '*SURFACE, NAME=MASTER, TYPE=ELEMENT', 'LOWER_TOP, S2',
            '*SURFACE, NAME=SLAVE, TYPE=ELEMENT', 'UPPER_BOTTOM, S1',
            '*NSET, NSET=LOWER_BOTTOM', lines(gA[:, :, 0].ravel()),
            '*NSET, NSET=UPPER_TOP', lines(gB[:, :, -1].ravel())]
    if friction:
        txt += ['*SURFACE INTERACTION, NAME=FRIC', '*FRICTION', friction,
                '*CONTACT PAIR, PENALTY=%g, INTERACTION=FRIC%s'
                % (penalty, ctype)]
    else:
        txt += ['*CONTACT PAIR, PENALTY=%g%s' % (penalty, ctype)]
    txt += ['SLAVE, MASTER',
            '*MATERIAL, NAME=MAT', '*ELASTIC', '1000, 0.3',
            '*SOLID SECTION, ELSET=ALL, MATERIAL=MAT',
            '*BOUNDARY', 'LOWER_BOTTOM, 3, 3, 0.',
            '%i, 1, 2, 0.' % gA[0, 0, 0], '%i, 2, 2, 0.' % gA[-1, 0, 0],
            '*STEP, INC=%i' % inc, '*STATIC', '%g, 1.0' % (1.0/inc),
            '*SOLVER CONTROLS', '15, 1e-9']
    size = np.subtract(x_upper[1], x_upper[0])
    if load == 'pressure' and shift is not None:
        # the top of the upper block is moved by shift=(dx,dy)
        txt += ['*BOUNDARY', 'UPPER_TOP, 1, 1, %.15g' % shift[0],
                'UPPER_TOP, 2, 2, %.15g' % shift[1], '*CLOAD']
        txt += ['%i, 3, %.15g' % nf
                for nf in consistent_forces(gB, size, p)]
    elif load == 'pressure':
        # the upper block is held in x, y at two top corners
        txt += ['*BOUNDARY', '%i, 1, 2, 0.' % gB[0, 0, -1],
                '%i, 2, 2, 0.' % gB[-1, 0, -1], '*CLOAD']
        txt += ['%i, 3, %.15g' % nf
                for nf in consistent_forces(gB, size, p)]
    else:
        txt += ['*BOUNDARY', 'UPPER_TOP, 1, 2, 0.',
                'UPPER_TOP, 3, 3, %g' % uz]
    txt += ['*END STEP']
    return '\n'.join(txt)+'\n', gA, gB


def run(tmp_path, text, name='model.inp'):
    fn = tmp_path/name
    fn.write_text(text)
    with contextlib.redirect_stdout(io.StringIO()) as out:
        res = fem(str(fn), str(tmp_path/'out'), return_all=True)
    return res, out.getvalue()


def uz(res, node):
    return res['u'][(node-1)*NDF+2]


def test_matching_meshes_homogeneous(tmp_path):
    # matching meshes (slave nodes = master nodes), uniform pressure p:
    # with a large penalty the solution is the homogeneous stress state
    # sigma_zz = p, u_z = p/E z (lower block); the upper block is shifted by
    # the initial overlap d (without overlap the upper block would not be
    # supported in the first iteration) and the penetration f_node/eps
    p, E, d = -10.0, 1000.0, 1e-6
    text, gA, gB = two_blocks((2, 2, 2), (2, 2, 2),
                              x_upper=((0, 0, 1-d), (1, 1, 2-d)),
                              penalty=1e8, p=p)
    # round-off of the residual with this penalty: about 1e-7
    text = text.replace('15, 1e-9', '15, 1e-6')
    res, out = run(tmp_path, text)
    assert res['cutbacks'] == 0
    for k in range(gA.shape[2]):
        for node in gA[:, :, k].ravel():
            assert uz(res, node) == pytest.approx(p/E*k/2, abs=1e-8)
    for k in range(gB.shape[2]):
        for node in gB[:, :, k].ravel():
            assert uz(res, node) == pytest.approx(p/E*(1+k/2)+d, abs=1e-7)
    c = res['contacts'][0]
    assert c.nactive == 9
    # sum of contact forces on the slave = applied load
    fz = sum(res['fcont'][(n-1)*NDF+2] for n in gB[:, :, 0].ravel())
    assert fz == pytest.approx(-p*1.0, rel=1e-7)


def test_non_matching_equilibrium_and_convergence(tmp_path):
    # non-matching meshes and a smaller upper block (contact boundary
    # inside the master faces); prescribed displacement of the top
    text, gA, gB = two_blocks((2, 2, 2), (3, 3, 2),
                              x_upper=((0.15, 0.2, 1), (0.85, 0.9, 1.5)),
                              penalty=1e5, load='displacement', uz=-0.005,
                              inc=2)
    res, out = run(tmp_path, text)
    c = res['contacts'][0]
    assert c.nactive == 16
    # contact forces: slave and master forces are in equilibrium, the slave
    # forces act in the direction of the master normal (frictionless; the
    # master surface is only slightly tilted by the deformation)
    f = res['fcont'].reshape(-1, NDF)
    assert np.allclose(f.sum(axis=0), 0.0, atol=1e-10)
    slave = gB[:, :, 0].ravel()
    assert np.all(f[slave-1, 2] > 0.0)
    assert np.all(np.linalg.norm(f[slave-1, 0:2], axis=1) <
                  1e-2*f[slave-1, 2])
    # slave contact force = reaction of the support of the lower block
    bottom = gA[:, :, 0].ravel()
    assert f[slave-1, 2].sum() == \
        pytest.approx(res['freac'][(bottom-1)*NDF+2].sum(), rel=1e-8)
    # quadratic convergence of the Newton iteration
    assert_quadratic(out)


def assert_quadratic(out):
    # residual norms of the last increment (lines 'Res. 2-norm: ...')
    import re
    incs = [[float(v) for v in re.findall(r'Res\. 2-norm:\s+([0-9.Ee+-]+)',
                                          s)]
            for s in out.split('Load Time')[1:]]
    r = incs[-1]
    assert len(r) >= 3
    # rate log(r_k+1)/log(r_k) in the asymptotic range (the last step can
    # be limited by round-off)
    rates = [np.log(r[k+1])/np.log(r[k]) for k in range(len(r)-1)
             if r[k] < 1e-1 and r[k+1] > 1e-13]
    assert any(q > 1.7 for q in rates), r


def test_example(tmp_path):
    res, out = run(tmp_path, open(os.path.join(EXAMPLES,
                                               'contact_nts_3d.inp')).read(),
                   'contact_nts_3d.inp')
    c = res['contacts'][0]
    assert c.nactive > 0
    assert np.nanmin(c.gap) < 0.0
    f = res['fcont'].reshape(-1, NDF)
    assert np.allclose(f.sum(axis=0), 0.0, atol=1e-8)


###############################################################################
# 4) input
###############################################################################
def test_face_orientation(tmp_path):
    # the master faces are reordered such that the normal points out of the
    # master body (C3D8 face S2 is ordered inwards)
    text, gA, gB = two_blocks((2, 2, 2), (2, 2, 2))
    fn = tmp_path/'m.inp'
    fn.write_text(text)
    model = read_inp(str(fn))
    X1 = model[10]
    segs = model[21][0][2][3]
    assert len(segs) == 4
    for seg in segs:
        X = X1[np.array(seg)-1]
        assert np.cross(X[2]-X[0], X[3]-X[1])[2] > 0.0


def test_friction_is_read_3d(tmp_path):
    text, gA, gB = two_blocks((1, 1, 1), (1, 1, 1), friction='0.3')
    fn = tmp_path/'m.inp'
    fn.write_text(text)
    assert read_inp(str(fn))[21][0][3]['mu'] == 0.3


###############################################################################
# 5) Coulomb friction
###############################################################################
XS_F = np.array([0.4, 0.55, -0.06])
XI0 = np.array([-0.15, 0.05])


def fd_matrix(fun, q, h=1e-6):
    # -d fun/dq (central differences)
    return np.array([-(fun(q+h*e)-fun(q-h*e))/(2*h)
                     for e in np.eye(len(q))]).T


def test_tangential_gap_gradient():
    # g_T is perpendicular to the normal, G = dg_T/du (finite differences)
    q = np.concatenate([XS_F, XM.ravel()])
    gT, G, gN, Nv, xi = tangential_kinematics(XS_F, XM, XI0)
    n = nts3d_kinematics(XS_F, XM)[2]
    assert abs(gT@n) < 1e-14 and np.linalg.norm(gT) > 0.05
    G_fd = -fd_matrix(lambda r: tangential_kinematics(
        r[:3], r[3:].reshape(4, 3), XI0)[0], q)
    assert np.allclose(G, G_fd, atol=1e-8)


@pytest.mark.parametrize('mu,state', [(5.0, STICK), (0.1, SLIP)])
def test_friction_force_and_tangent(mu, state):
    # consistent tangent for stick and slip (slip direction of the last
    # iteration = current direction: slip tangent)
    q = np.concatenate([XS_F, XM.ravel()])
    out = nts3d_friction(XS_F, XM, XI0, 1e3, 1e3, mu)
    t = out[3]
    (f, K, st, t, xi0_new, limit) = nts3d_friction(XS_F, XM, XI0, 1e3, 1e3,
                                                  mu, e_prev=t)
    assert st == state
    K_fd = fd_matrix(lambda r: nts3d_friction(
        r[:3], r[3:].reshape(4, 3), XI0, 1e3, 1e3, mu, e_prev=t)[0], q)
    assert np.allclose(K, K_fd, rtol=0, atol=1e-7*np.abs(K).max())
    # equilibrium of the friction forces
    assert np.allclose(f.reshape(5, 3).sum(axis=0), 0.0, atol=1e-12)
    if state == SLIP:
        # |t| = mu p, the new anchor point gives eps_T g_T = t
        p = -1e3*nts3d_kinematics(XS_F, XM)[1]
        assert np.linalg.norm(t) == pytest.approx(mu*p, rel=1e-12)
        gT = tangential_kinematics(XS_F, XM, xi0_new)[0]
        assert np.allclose(1e3*gT, t, atol=1e-10)
    else:
        assert np.array_equal(xi0_new, XI0)


# flat upper block 0.6 x 0.6 x 0.2 inside of the lower block (the slave
# surface stays on the master surface when it slides, small friction moment:
# no lift-off), total normal force
FN = 10.0*0.36


def friction_blocks(tmp_path, mu, shift, inc=10, name='model.inp',
                    penalty=1e5, ctype=''):
    # upper block (3x3) pressed onto the lower block (2x2) with P=-10 and
    # moved sideways at the top (non-matching meshes, small initial overlap)
    # load increments: with large increments the stick predictor shears the
    # flat block so much that it lifts off and the Newton iteration fails
    d = 1e-5
    text, gA, gB = two_blocks((2, 2, 1), (3, 3, 1),
                              x_upper=((0.15, 0.2, 1-d), (0.75, 0.8, 1.2-d)),
                              penalty=penalty, p=-10.0, inc=inc,
                              friction='%g' % mu, shift=shift, ctype=ctype)
    # first increment: nodes with a small contact force switch between open
    # and closed a few times
    text = text.replace('15, 1e-9', '30, 1e-9')
    res, out = run(tmp_path, text, name)
    return res, out, gA, gB


def test_full_slip_3d(tmp_path):
    mu = 0.1
    shift = np.array([0.03, 0.04])
    res, out, gA, gB = friction_blocks(tmp_path, mu, shift)
    assert 'no convergence' not in out
    c = res['contacts'][0]
    assert list(c.state) == [SLIP]*16
    # every slave node: |t| = mu p, p = -eps g_N (normal force), t in the
    # tangent plane of the master face (which is only slightly tilted)
    assert np.allclose(np.linalg.norm(c.tforce, axis=1), -mu*1e5*c.gap,
                       rtol=1e-10)
    assert np.all(np.abs(c.tforce[:, 2]) < 1e-2*np.linalg.norm(c.tforce,
                                                               axis=1))
    f = res['fcont'].reshape(-1, NDF)[gB[:, :, 0].ravel()-1]
    assert np.sum(f[:, 2]) == pytest.approx(FN, rel=1e-6)
    # friction force t (on the master; -t on the slave) in the direction of
    # the motion of the upper block (0.6, 0.8); the slip directions of the
    # single nodes deviate by about 1 degree (the master surface is dragged
    # along, lateral expansion). The resultant of fcont also contains the
    # normal forces on the slightly tilted master surface.
    FT = np.sum(c.tforce, axis=0)
    assert FT[:2]/np.linalg.norm(FT[:2]) == \
        pytest.approx(shift/np.linalg.norm(shift), abs=1e-2)
    assert np.sum(np.linalg.norm(c.tforce, axis=1)) == \
        pytest.approx(mu*FN, rel=1e-3)
    assert np.linalg.norm(FT) == pytest.approx(mu*FN, rel=1e-3)
    FTs = np.sum(f[:, :2], axis=0)
    assert FTs@shift < 0.0
    # equilibrium: slave and master contact forces
    assert np.allclose(res['fcont'].reshape(-1, NDF).sum(axis=0), 0.0,
                       atol=1e-9)


def test_stick_3d(tmp_path):
    res, out, gA, gB = friction_blocks(tmp_path, 0.5, (1e-5, 0.0))
    assert 'no convergence' not in out
    c = res['contacts'][0]
    assert list(c.state) == [STICK]*16
    f = res['fcont'].reshape(-1, NDF)[gB[:, :, 0].ravel()-1]
    assert np.all(np.linalg.norm(f[:, :2], axis=1) < 0.5*f[:, 2])


def test_friction_example(tmp_path):
    # examples/contact_friction_3d.inp: block pressed and pushed sideways,
    # at the end all contact nodes slip with |t| = mu p
    res, out = run(tmp_path, open(os.path.join(
        EXAMPLES, 'contact_friction_3d.inp')).read(),
        'contact_friction_3d.inp')
    assert 'no convergence' not in out
    c = res['contacts'][0]
    assert c.mu == 0.3 and c.nactive == 36
    assert list(c.state) == [SLIP]*36
    assert np.allclose(np.linalg.norm(c.tforce, axis=1), -0.3*1e5*c.gap,
                       rtol=1e-10)
    f = res['fcont'].reshape(-1, NDF)
    assert np.allclose(f.sum(axis=0), 0.0, atol=1e-8)
    # the block is pushed in (0.8, 0.6): friction on the block acts against
    slave = np.array(c.slave_nodes)
    FT = f[slave-1, :2].sum(axis=0)
    assert FT@np.array([0.8, 0.6]) < 0.0
