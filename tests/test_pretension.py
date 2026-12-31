#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for the bolt pretension (*PRE-TENSION SECTION, *BOLT LOAD):
# comparison with the analytical solution of two parallel springs (bolt and
# clamped parts), locking, orientation, equilibrium and error messages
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

E, L = 1000.0, 4.0
A_S, A_P = 1.0, 3.0                  # cross sections: bolt, clamped parts
K_S, K_P = E*A_S/L, E*A_P/L
PHI = K_S/(K_S+K_P)                  # load factor (VDI 2230, n = 1)
F_V, F_A = 10.0, 8.0


def write(tmp_path, text):
    fn = tmp_path/'model.inp'
    fn.write_text(text)
    return str(fn)


def run(tmp_path, text):
    return fem(write(tmp_path, text), str(tmp_path/'out'), return_all=True)


###############################################################################
# bolt (column 1 x 1 x 4) and clamped parts (column 3 x 1 x 4) with nu=0,
# connected by rigid heads (kinematic couplings without rotations)
###############################################################################
def joint(R=np.eye(3), bc='', section='BOLT_CUT, S2', force=F_V, t_v=1.0,
          dt=1.0, extra='', nbolt=1, loads=None):
    nodes, elems, sets = [], [], ''
    nn = 0
    for c in range(nbolt+1):
        # column c: bolts first, then the clamped parts
        x0, w = (2.0*c, 1.0) if c < nbolt else (-5.0, 3.0)
        for k in range(5):
            for (x, y) in [(0, 0), (w, 0), (w, 1), (0, 1)]:
                nn += 1
                X = R.dot([x0+x, y, k*L/4])
                nodes.append('%i, %.15g, %.15g, %.15g' % (nn, *X))
        n0 = nn-20
        for k in range(4):
            cn = [n0+4*k+i for i in range(1, 9)]
            elems.append(', '.join(map(str, [4*c+k+1]+cn)))
    n = R.dot([0.0, 0.0, 1.0])
    bottom = [20*c+i for c in range(nbolt+1) for i in range(1, 5)]
    top = [i+16 for i in bottom]
    lines = lambda v: '\n'.join(', '.join(map(str, v[i:i+8]))
                                for i in range(0, len(v), 8))
    sec = '\n'.join("""*ELSET, ELSET=BOLT_CUT%s
%i
*SURFACE, NAME=CUT%i, TYPE=ELEMENT
%s
*PRE-TENSION SECTION, NAME=BOLT%i, SURFACE=CUT%i, NODE=%i""" % (
        c or '', 4*c+2, c,
        section.replace('BOLT_CUT', 'BOLT_CUT%s' % (c or '')),
        c, c, 9000+c) for c in range(nbolt))
    if loads is None:
        loads = '*BOLT LOAD, TIGHTENING TIME=%g\nBOLT0, %g' % (t_v, force)
    return """*NODE
%s
8001, %.15g, %.15g, %.15g
%s
*ELEMENT, TYPE=C3D8, ELSET=ALL
%s
*SURFACE, NAME=TOP, TYPE=NODE
%s
*NSET, NSET=BOTTOM
%s
*COUPLING, CONSTRAINT NAME=HEAD, REF NODE=8001, SURFACE=TOP
*KINEMATIC
1, 3
%s
%s
*MATERIAL, NAME=MAT
*ELASTIC
%g, 0.
*SOLID SECTION, ELSET=ALL, MATERIAL=MAT
*AMPLITUDE, NAME=OPERATION
0., 0., 1., 0., 3., 1.
*STEP
*STATIC
%g, 3.
*BOUNDARY
BOTTOM, 1, 3
%s
*CLOAD
8001, 1, %.15g
8001, 2, %.15g
8001, 3, %.15g
%s
*END STEP
""" % ('\n'.join(nodes), *R.dot([0, 0, L]),
       '\n'.join('%i, 0, 0, 0' % (9000+c) for c in range(nbolt)),
       '\n'.join(elems), lines(top), lines(bottom), sec, extra, E, dt, bc,
       *(F_A*n), loads)


def rotation():
    # arbitrary orientation of the bolt axis
    a, b = 0.7, -0.4
    Rx = np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)],
                   [0, np.sin(a), np.cos(a)]])
    Rz = np.array([[np.cos(b), -np.sin(b), 0], [np.sin(b), np.cos(b), 0],
                   [0, 0, 1]])
    return Rx.dot(Rz)


@pytest.mark.parametrize('R', [np.eye(3), rotation()])
@pytest.mark.parametrize('section', ['BOLT_CUT, S2', '3, S1'])
def test_parallel_springs(tmp_path, R, section):
    # section defined from below (S2 of element 2) or above (S1 of element 3)
    res = run(tmp_path, joint(R, section=section))
    (h1, h2, h3) = [h[0] for h in res['pretension']]

    # tightening: bolt force = F_V, adjustment = F_V (1/k_S + 1/k_P)
    delta = F_V*(1/K_S+1/K_P)
    assert not h1['locked']
    assert h1['force'] == pytest.approx(F_V, rel=1e-8)
    assert h1['adjustment'] == pytest.approx(delta, rel=1e-8)

    # operation: section locked, F_S = F_V + Phi F_A
    for h, lam in [(h2, 0.5), (h3, 1.0)]:
        assert h['locked']
        assert h['adjustment'] == pytest.approx(delta, rel=1e-8)
        assert h['force'] == pytest.approx(F_V+PHI*lam*F_A, rel=1e-8)

    # stresses in the bolt and in the clamped parts, F_K = F_V - (1-Phi) F_A
    n = R.dot([0.0, 0.0, 1.0])
    for ii, el in enumerate(res['elements']):
        sig = n.dot(np.reshape(el.statVar[:9], (3, 3))).dot(n)
        exact = (F_V+PHI*F_A)/A_S if ii < 4 else -(F_V-(1-PHI)*F_A)/A_P
        assert sig == pytest.approx(exact, rel=1e-8)


def test_pretension_only_is_self_equilibrated(tmp_path):
    # without operating load the supports have no resultant force and the
    # bolt force stays constant after locking
    text = joint().replace('0., 0., 1., 0., 3., 1.', '0., 0., 3., 0.')
    res = run(tmp_path, text)
    assert [h[0]['force'] for h in res['pretension']] == \
        pytest.approx([F_V]*3, rel=1e-8)
    reac = res['freac'][:40*3].reshape(-1, 3).sum(axis=0)
    assert np.allclose(reac, 0.0, atol=1e-8)


def test_tightening_in_increments(tmp_path):
    res = run(tmp_path, joint(dt=0.25))
    forces = [h[0]['force'] for h in res['pretension']]
    ramp = [0.25*F_V, 0.5*F_V, 0.75*F_V, F_V]
    assert forces[:4] == pytest.approx(ramp, rel=1e-8)
    assert forces[-1] == pytest.approx(F_V+PHI*F_A, rel=1e-8)


def test_boundary_condition_at_section_nodes(tmp_path):
    # symmetry condition at section nodes (y=0): valid for both sides
    res = run(tmp_path, joint(bc='9, 2\n10, 2'))
    h = res['pretension'][-1][0]
    assert h['force'] == pytest.approx(F_V+PHI*F_A, rel=1e-8)


def test_two_bolts_tightened_one_after_the_other(tmp_path):
    # bolt 0: F_V at t=1, bolt 1: F_V at t=2. Tightening of bolt 1
    # compresses the parts and unloads bolt 0 (locked) by F_V k/(2k + k_P)
    text = joint(nbolt=2, loads='*BOLT LOAD, TIGHTENING TIME=1\nBOLT0, %g\n'
                 '*BOLT LOAD, TIGHTENING TIME=2\nBOLT1, %g' % (F_V, F_V))
    text = text.replace('0., 0., 1., 0., 3., 1.', '0., 0., 3., 0.')
    res = run(tmp_path, text)
    (b0, b1) = res['pretension'][1]
    # stage 1: bolt 1 has already F_V/2; increment of bolt 1 in stage 2: F_V/2
    # the parts and bolt 0 (parallel) take the increment
    assert b0['locked'] and not b1['locked']
    assert b1['force'] == pytest.approx(F_V, rel=1e-8)
    assert b0['force'] == pytest.approx(F_V-0.5*F_V*K_S/(K_S+K_P), rel=1e-8)
    # nothing changes after both bolts are locked
    assert [b['force'] for b in res['pretension'][2]] == \
        pytest.approx([b0['force'], b1['force']], rel=1e-8)


def test_plane_strain(tmp_path):
    # 2d: bolt column (width 1) and clamped parts (width 3), nu=0
    text = """*NODE
1, 0, 0
2, 1, 0
3, 0, 2
4, 1, 2
5, 0, 4
6, 1, 4
11, 2, 0
12, 5, 0
13, 2, 4
14, 5, 4
80, 0, 4
90, 0, 0
*ELEMENT, TYPE=CPE4, ELSET=ALL
1, 1, 2, 4, 3
2, 3, 4, 6, 5
3, 11, 12, 14, 13
*SURFACE, NAME=CUT, TYPE=ELEMENT
1, S3
*SURFACE, NAME=TOP, TYPE=NODE
5, 6, 13, 14
*COUPLING, CONSTRAINT NAME=HEAD, REF NODE=80, SURFACE=TOP
*KINEMATIC
1, 2
*PRE-TENSION SECTION, NAME=B, SURFACE=CUT, NODE=90
*MATERIAL, NAME=MAT
*ELASTIC
1000, 0
*SOLID SECTION, ELSET=ALL, MATERIAL=MAT
*AMPLITUDE, NAME=A
0, 0, 1, 0, 2, 1
*STEP
*STATIC
1, 2
*BOUNDARY
1, 1, 2
2, 1, 2
11, 1, 2
12, 1, 2
*CLOAD
80, 2, %g
*BOLT LOAD, TIGHTENING TIME=1
B, %g
*END STEP
""" % (F_A, F_V)
    res = run(tmp_path, text)
    assert [h[0]['force'] for h in res['pretension']] == \
        pytest.approx([F_V, F_V+PHI*F_A], rel=1e-8)


###############################################################################
# several steps, cutback, combined element types
###############################################################################
def tighten_then_load(op='', nbolt=1, second='', **kw):
    # step 1: tightening, step 2: operating load (no amplitude)
    text = joint(nbolt=nbolt, **kw)
    text = text.replace('*AMPLITUDE, NAME=OPERATION\n'
                        '0., 0., 1., 0., 3., 1.\n', '')
    i, j = text.index('*CLOAD'), text.index('*BOLT LOAD')
    cload, bolt = text[i:j], text[j:]
    return text[:i].replace(', 3.\n*BOUNDARY', ', 1.\n*BOUNDARY')+bolt + \
        '*STEP\n*STATIC\n0.5, 1.\n'+op+second+cload+'*END STEP\n'


@pytest.mark.parametrize('op', ['', '*BOUNDARY, OP=NEW\nBOTTOM, 1, 3\n'])
def test_two_steps(tmp_path, op):
    # same result as one step with amplitude; the set of boundary conditions
    # can be changed while the section is locked
    res = run(tmp_path, tighten_then_load(op))
    assert [h[0]['locked'] for h in res['pretension']] == [False, True, True]
    assert [h[0]['time'] for h in res['pretension']] == [1.0, 1.5, 2.0]
    assert [h[0]['force'] for h in res['pretension']] == \
        pytest.approx([F_V, F_V+0.5*PHI*F_A, F_V+PHI*F_A], rel=1e-8)
    one = run(tmp_path, joint())
    assert np.allclose(res['u'], one['u'], rtol=0, atol=1e-10)
    assert [s['pretension'][0]['force'] for s in res['steps']] == \
        pytest.approx([F_V, F_V+PHI*F_A], rel=1e-8)


def test_changed_supports_with_locked_bolt(tmp_path):
    # step 2 without load: dofs of the supports are removed, the locked
    # section must stay locked (constraints are built up again)
    text = tighten_then_load('*BOUNDARY, OP=NEW\nBOTTOM, 3\n1, 1, 2\n'
                             '2, 2\n21, 1, 2\n22, 2\n')
    res = run(tmp_path, text)
    h = res['pretension'][-1][0]
    assert h['locked']
    assert h['adjustment'] == pytest.approx(F_V*(1/K_S+1/K_P), rel=1e-8)
    assert h['force'] == pytest.approx(F_V+PHI*F_A, rel=1e-8)


def test_bolts_tightened_in_different_steps(tmp_path):
    # bolt 1 without force in step 1, bolt 0 is unloaded in step 2
    text = tighten_then_load(
        nbolt=2, second='*BOLT LOAD, TIGHTENING TIME=1\nBOLT1, %g\n' % F_V)
    text = text[:text.rindex('*CLOAD')]+'*END STEP\n'
    res = run(tmp_path, text)
    (b0, b1) = res['pretension'][0]
    assert b0['force'] == pytest.approx(F_V, rel=1e-8)
    assert b1['force'] == 0.0 and not b1['locked']
    (b0, b1) = res['pretension'][-1]
    assert b0['locked'] and not b1['locked']
    assert b1['force'] == pytest.approx(F_V, rel=1e-8)
    assert b0['force'] == pytest.approx(F_V*(1-PHI), rel=1e-8)


def test_cutback_ends_at_tightening_time(tmp_path, monkeypatch):
    # two artificial cutbacks at the beginning: the increments are 0.25,
    # 0.25, 0.375, 0.125 (instead of 0.375: tightening time), ...
    import FEM
    calls = []

    def solve(*args):
        (rsn, u) = original(*args)
        calls.append(1)
        return (np.nan if len(calls) <= 2 else rsn), u
    original = FEM.solve
    monkeypatch.setattr(FEM, 'solve', solve)
    res = run(tmp_path, joint())
    assert res['cutbacks'] == 2
    h = [r[0] for r in res['pretension']]
    assert [r['time'] for r in h[:4]] == pytest.approx([.25, .5, .875, 1.])
    assert [r['locked'] for r in h[:5]] == [False]*4+[True]
    assert h[3]['force'] == pytest.approx(F_V, rel=1e-8)
    assert h[-1]['time'] == 3.0
    assert h[-1]['force'] == pytest.approx(F_V+PHI*F_A, rel=1e-8)


def test_with_truss_elements(tmp_path):
    # a bar parallel to the clamped parts: larger stiffness of the parts
    text = joint()
    text = text.replace('*SURFACE, NAME=TOP', '*ELEMENT, TYPE=T3D2, '
                        'ELSET=BAR\n99, 21, 37\n*SURFACE, NAME=TOP')
    text = text.replace('*AMPLITUDE', '*SOLID SECTION, ELSET=BAR, '
                        'MATERIAL=MAT\n0.5\n*AMPLITUDE')
    res = run(tmp_path, text)
    k_p = E*(A_P+0.5)/L
    h = res['pretension']
    assert h[0][0]['adjustment'] == pytest.approx(F_V*(1/K_S+1/k_p), rel=1e-8)
    assert h[-1][0]['force'] == pytest.approx(F_V+K_S/(K_S+k_p)*F_A, rel=1e-8)


def test_truss_at_section_node(tmp_path):
    # bar attached to a node of the section (side B by its position)
    text = joint().replace('*SURFACE, NAME=TOP', '*ELEMENT, TYPE=T3D2, '
                           'ELSET=BAR\n99, 9, 17\n*SURFACE, NAME=TOP')
    text = text.replace('*AMPLITUDE', '*SOLID SECTION, ELSET=BAR, '
                        'MATERIAL=MAT\n1e-9\n*AMPLITUDE')
    h = run(tmp_path, text)['pretension'][-1][0]
    assert h['force'] == pytest.approx(F_V+PHI*F_A, rel=1e-6)


###############################################################################
# bolt, two plates and mortar contact: coarse mesh of the 3d example
###############################################################################
def test_bolted_joint_with_contact(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(os.path.join(ROOT, 'docs'))
    import generate_bolt_pretension_3d as gen
    from evaluate_vdi2230 import resiliences
    monkeypatch.setattr(gen, 'N', 1)
    monkeypatch.setattr(gen, 'ANGLES', np.linspace(0.0, 0.5*np.pi, 3))
    monkeypatch.setattr(gen, 'Z_SHANK', np.linspace(-gen.T_P, gen.T_P, 5))
    monkeypatch.setattr(gen, 'NZ_HEAD', 1)
    monkeypatch.setattr(gen, 'NZ_PLATE', 2)
    fn = str(tmp_path/'bolt.inp')
    gen.write(fn)
    res = fem(fn, str(tmp_path/'out'), return_all=True)
    F = [h[0]['force'] for h in res['pretension']]
    f_v, f_a = gen.F_V/4, gen.F_A/4
    assert F[:2] == pytest.approx([0.5*f_v, f_v], rel=1e-6)

    # equilibrium of the head and of a plate: F_S = F_K + F_A
    nz = 2+3*(np.array(res['contacts'][2].slave_nodes)-1)
    f_k = res['contacts'][2].fcont[nz].sum()
    assert F[-1] == pytest.approx(f_k+f_a, rel=1e-6)
    # axial support without reaction force
    assert np.abs(res['freac'][2:-9:3]).max() < 1e-3
    # load factor: comparable to VDI 2230 (coarse mesh)
    dS, dP = resiliences()
    assert (F[-1]-f_v)/f_a == pytest.approx(dP/(dS+dP), rel=0.15)


###############################################################################
# error messages
###############################################################################
@pytest.mark.parametrize('kwargs, match', [
    (dict(section='BOLT_CUT, S3'), 'inside of the body'),
    (dict(section='BOLT_CUT, S2\n3, S2'), 'plane'),
    (dict(section='5, S2'), None),
    (dict(dt=0.3), 'multiple of the time increment'),
    (dict(bc='9000, 1'), 'BOLT LOAD'),
    (dict(loads=''), 'no .BOLT LOAD'),
    (dict(loads='*BOLT LOAD\nBOLT0, 1'), 'TIGHTENING TIME'),
    (dict(loads='*BOLT LOAD, TIGHTENING TIME=1\nX, 1'), 'not defined'),
    (dict(force=-1.0), '>= 0'),
    (dict(extra='*BOLT LOAD, TIGHTENING TIME=1\nBOLT0, 1'), 'STEP'),
])
def test_input_errors(tmp_path, kwargs, match):
    fn = write(tmp_path, joint(**kwargs))
    if match is None:
        read_inp(fn)         # section in the clamped parts: allowed
        return
    with pytest.raises(InputError, match=match):
        read_inp(fn)


def test_load_at_pretension_node_in_second_step(tmp_path):
    text = tighten_then_load()+'*STEP\n*STATIC\n1, 1\n*CLOAD\n9000, 1, 1\n' \
        '*END STEP\n'
    with pytest.raises(InputError, match='BOLT LOAD'):
        read_inp(write(tmp_path, text))


def test_incomplete_section(tmp_path):
    # the section has to cut the whole body: here one of two elements
    text = joint()
    nodes = '\n'.join('%i, %g, 1, %g' % (100+i+2*k, i, k*L/4)
                      for k in range(5) for i in range(2))
    # second row of elements glued to the bolt (y = 1..2)
    nodes = nodes.replace(', 1, ', ', 2, ')
    elems = '\n'.join(', '.join(map(str, [50+k, 4*k+4, 4*k+3, 101+2*k,
                                         100+2*k, 4*k+8, 4*k+7, 103+2*k,
                                         102+2*k])) for k in range(4))
    text = text.replace('8001, 0, 0, 4', nodes+'\n8001, 0, 0, 4')
    text = text.replace('*SURFACE, NAME=TOP', elems+'\n*SURFACE, NAME=TOP')
    with pytest.raises(InputError, match='completely'):
        read_inp(write(tmp_path, text))
