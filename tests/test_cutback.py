#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for the automatic incrementation (*STATIC: cutback of the time
# increment without convergence, increase after fast convergence,
# *STATIC, DIRECT, INC limit, input errors)
# run with:  python -m pytest tests
#
# coded by abartels
###############################################################################

import contextlib
import io
import os
import re
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)

from FEM import fem
from src_FEM.main.read_inp import read_inp, InputError

EXAMPLES = os.path.join(ROOT, 'examples')
CUTBACK = open(os.path.join(EXAMPLES, 'contact_cutback_2d.inp')).read()


def run(text, tmp_path, name='model'):
    # returns the results and the terminal output
    fn = tmp_path/(name+'.inp')
    fn.write_text(text)
    with contextlib.redirect_stdout(io.StringIO()) as out:
        res = fem(str(fn), str(tmp_path/name), return_all=True)
    return res, out.getvalue()


def variant(text, inc=None, static=None, controls=None):
    # change *STEP, INC=, *STATIC (keyword line and data line) and
    # *SOLVER CONTROLS of an input file
    if inc is not None:
        text = re.sub(r'\*STEP, INC=\d+', '*STEP, INC=%i' % inc, text)
    if static is not None:
        text = re.sub(r'\*STATIC[^\n]*\n[^\n]*\n', static+'\n', text)
    if controls is not None:
        text = re.sub(r'\*SOLVER CONTROLS\n[^\n]*\n',
                      '*SOLVER CONTROLS\n'+controls+'\n', text)
    return text


###############################################################################
# frictionless block pushed sideways (examples/contact_cutback_2d.inp)
###############################################################################
@pytest.fixture(scope='module')
def cutback(tmp_path_factory):
    return run(CUTBACK, tmp_path_factory.mktemp('cutback'))


def test_cutback_completes_step(cutback):
    res, out = cutback
    assert res['cutbacks'] == 1
    assert res['time'] == 1.0
    assert 'Cutback: no convergence within 20 iterations, time increment ' \
        '0.1 -->> 0.05' in out
    assert 'Warning' not in out


def test_cutback_same_result_as_small_increments(cutback, tmp_path):
    # frictionless elastic contact: the final state does not depend on the
    # increments -> same result as 40 increments without cutback
    res, _ = cutback
    fine, _ = run(variant(CUTBACK, inc=40, static='*STATIC\n0.025, 1'),
                  tmp_path)
    assert fine['cutbacks'] == 0 and fine['increments'] == 40
    assert np.allclose(res['u'], fine['u'], rtol=0, atol=1e-10)


def test_increment_increase_after_cutback(cutback):
    res, out = cutback
    dts = [float(v) for v in re.findall(r'increased to ([0-9.e+-]+)', out)]
    assert dts == [0.075, 0.1]          # 1.5*0.05, min(1.5*0.075, dt_max)
    times = [float(v) for v in re.findall(r'Load Time: +([0-9.]+)', out)]
    assert times == [0.1, 0.2, 0.3, 0.25, 0.3, 0.375, 0.45, 0.55, 0.65,
                     0.75, 0.85, 0.95, 1.0]
    assert res['increments'] == 12


def test_inc_limit_after_cutback(tmp_path):
    res, out = run(variant(CUTBACK, inc=10), tmp_path)
    assert res['increments'] == 10
    assert res['time'] == pytest.approx(0.85)
    assert 'Warning: maximum number of increments (10) reached' in out
    assert 'not completed after 1 cutbacks' in out


def test_minimum_time_increment(tmp_path):
    # dt_min = dt: no cutback possible
    with pytest.raises(SystemExit, match='smaller than the minimum time '
                                         'increment 0.1'):
        run(variant(CUTBACK, static='*STATIC\n0.1, 1, 0.1'), tmp_path)


def test_direct_no_cutback(tmp_path):
    with pytest.raises(SystemExit, match='DIRECT'):
        run(variant(CUTBACK, static='*STATIC, DIRECT\n0.1, 1'), tmp_path)


def test_direct_same_as_automatic_without_cutback(tmp_path):
    text = open(os.path.join(EXAMPLES, 'contact_nts_2d.inp')).read()
    a, _ = run(text, tmp_path, 'a')
    b, _ = run(variant(text, static='*STATIC, DIRECT\n0.1, 1'), tmp_path,
               'b')
    assert a['cutbacks'] == 0
    assert np.array_equal(a['u'], b['u'])


###############################################################################
# larger time increments (dt_max > dt), linear problem
###############################################################################
def test_increment_increase_up_to_dt_max(tmp_path):
    text = open(os.path.join(EXAMPLES, 'coupling_2d.inp')).read()
    ref, _ = run(text, tmp_path, 'ref')
    res, out = run(variant(text, static='*STATIC\n0.1, 1.0, 1e-5, 0.5'),
                   tmp_path, 'grow')
    times = [float(v) for v in re.findall(r'Load Time: +([0-9.]+)', out)]
    assert times == pytest.approx([0.1, 0.2, 0.35, 0.5, 0.725, 0.95, 1.0])
    assert res['cutbacks'] == 0 and res['time'] == 1.0
    # linear: same final state
    assert np.allclose(res['u'], ref['u'], rtol=0, atol=1e-12)


###############################################################################
# error of the linear solver (singular system): with contact a cutback
# (the active set can be wrong, e.g. contact not yet closed), without
# contact an error of the model -> stop immediately
###############################################################################
def failing_solver(monkeypatch):
    import FEM
    calls = {'n': 0}
    solve = FEM.solve

    def first_call_singular(*args, **kwargs):
        calls['n'] += 1
        if calls['n'] == 1:
            raise SystemExit('Error: singular stiffness matrix (test)')
        return solve(*args, **kwargs)
    monkeypatch.setattr(FEM, 'solve', first_call_singular)


def test_solver_error_with_contact_cutback(tmp_path, monkeypatch):
    failing_solver(monkeypatch)
    text = open(os.path.join(EXAMPLES, 'contact_nts_2d.inp')).read()
    res, out = run(variant(text, inc=100), tmp_path)
    assert 'Cutback: Error: singular stiffness matrix (test), time ' \
        'increment 0.1 -->> 0.05' in out
    assert res['cutbacks'] == 1 and res['time'] == 1.0


def test_solver_error_without_contact_stops(tmp_path, monkeypatch):
    failing_solver(monkeypatch)
    text = open(os.path.join(EXAMPLES, 'coupling_2d.inp')).read()
    with pytest.raises(SystemExit, match='singular stiffness matrix '
                                         r'\(test\)$'):
        run(text, tmp_path)


###############################################################################
# friction: path dependent -> the failed attempt must not change the state
# (displacements, anchor points). examples/contact_friction_2d.inp with
# dt=0.5: increment 1 is cut back, times 0.25, 0.5, 0.875, 1.0; the same
# times without cutback: dt=0.25, increased to dt_max=0.375
###############################################################################
def test_friction_cutback_leaves_no_trace(tmp_path):
    base = open(os.path.join(EXAMPLES, 'contact_friction_2d.inp')).read()
    a, out_a = run(variant(base, inc=100, static='*STATIC\n0.5, 1'),
                   tmp_path, 'a')
    b, out_b = run(variant(base, inc=100,
                           static='*STATIC\n0.25, 1, 1e-5, 0.375'),
                   tmp_path, 'b')
    times = lambda out: [float(v) for v in
                         re.findall(r'Load Time: +([0-9.]+)', out)]
    assert a['cutbacks'] == 1 and b['cutbacks'] == 0
    assert times(out_a) == [0.5, 0.25, 0.5, 0.875, 1.0]
    assert times(out_b) == [0.25, 0.5, 0.875, 1.0]
    assert np.array_equal(a['u'], b['u'])
    assert a['contacts'][0].hist == b['contacts'][0].hist


###############################################################################
# input
###############################################################################
def test_static_defaults(tmp_path):
    fn = tmp_path/'m.inp'
    fn.write_text(variant(CUTBACK, static='*STATIC\n0.1, 2'))
    sp = read_inp(str(fn))[20]
    # dt, period, maxiter, maxstep, tol, dt_min, dt_max, direct
    assert sp[0] == 0.1 and sp[1] == 2
    assert sp[5] == pytest.approx(2e-5) and sp[6] == 0.1 and sp[7] is False


@pytest.mark.parametrize('static,msg', [
    ('*STATIC\n0.1', 'needs'),
    ('*STATIC\n0.1, 1, 0.01, 0.2, 5', 'needs'),
    ('*STATIC\n0, 1', 'positive'),
    ('*STATIC\n2, 1', 'larger than the time period'),
    ('*STATIC\n0.1, 1, 0.2', 'minimum time increment'),
    ('*STATIC\n0.1, 1, 0.01, 0.05', 'maximum time increment'),
    ('*STATIC, NLGEOM\n0.1, 1', 'not supported'),
])
def test_static_input_errors(tmp_path, static, msg):
    fn = tmp_path/'m.inp'
    fn.write_text(variant(CUTBACK, static=static))
    with pytest.raises(InputError, match=msg):
        read_inp(str(fn))
