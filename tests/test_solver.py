#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests of the sparse solvers SuperLU and PARDISO (optional module pypardiso,
# the PARDISO tests are skipped without it)
# run with:  python -m pytest tests
# all tests with one solver:  FEM_SOLVER=superlu python -m pytest tests
#
# coded by abartels
###############################################################################

import importlib.util
import os
import sys

import numpy as np
import pytest
import scipy.sparse as sp

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)

import FEM
from FEM import fem
from src_FEM.main import solve as so

HAS_PARDISO = importlib.util.find_spec('pypardiso') is not None
pardiso = pytest.mark.skipif(not HAS_PARDISO, reason='pypardiso is missing')
SOLVERS = ['superlu', pytest.param('pardiso', marks=pardiso)]
NAME = 'dof {}'.format


@pytest.fixture(autouse=True)
def reset_solver():
    yield
    so.configure_solver('superlu')


def example(name):
    return os.path.join(ROOT, 'examples', name+'.inp')


def laplace(n, free=False):
    # chain of springs, free: no support (one rigid body motion)
    d = np.full(n, 2.0)
    d[-1] = 1.0
    if free:
        d[0] = 1.0
    return sp.diags([d, -np.ones(n-1), -np.ones(n-1)], [0, 1, -1],
                    format='csr')


@pytest.mark.parametrize('solver', SOLVERS)
def test_nonsymmetric_system(solver):
    so.configure_solver(solver)
    rng = np.random.default_rng(1)
    K = (sp.random(200, 200, 0.03, random_state=1)+5*sp.eye(200)).tocsr()
    x = rng.normal(size=200)
    assert so.check_and_solve(K, K @ x, range(200), NAME) == \
        pytest.approx(x, rel=1e-10)


@pytest.mark.parametrize('solver', SOLVERS)
def test_unsupported_system(solver, capsys):
    # the rigid body motion has to be found: error or warning
    so.configure_solver(solver)
    try:
        so.check_and_solve(laplace(50, True), np.ones(50), range(50), NAME)
    except SystemExit as err:
        assert 'singular' in str(err)
    else:
        assert 'nearly singular' in capsys.readouterr().out
    # with support: no message
    capsys.readouterr()
    so.check_and_solve(laplace(50), np.ones(50), range(50), NAME)
    assert capsys.readouterr().out == ''


@pytest.mark.parametrize('solver', SOLVERS)
def test_unsupported_model(tmp_path, solver, capsys):
    # block without supports in y and z
    text = '*NODE\n'+''.join('%i, %i, %i, %i\n' % (i+1, *x) for i, x in
                             enumerate([(0, 0, 0), (1, 0, 0), (1, 1, 0),
                                        (0, 1, 0), (0, 0, 1), (1, 0, 1),
                                        (1, 1, 1), (0, 1, 1)]))
    text += '*ELEMENT, TYPE=C3D8, ELSET=A\n1, 1, 2, 3, 4, 5, 6, 7, 8\n' \
            '*MATERIAL, NAME=M\n*ELASTIC\n1000., 0.3\n' \
            '*SOLID SECTION, ELSET=A, MATERIAL=M\n*STEP\n*STATIC\n1., 1.\n' \
            '*BOUNDARY\n1, 1, 1\n4, 1, 1\n5, 1, 1\n8, 1, 1\n' \
            '*CLOAD\n2, 1, 1.\n*END STEP\n'
    fn = tmp_path/'m.inp'
    fn.write_text(text)
    try:
        fem(str(fn), str(tmp_path), solver=solver)
    except SystemExit as err:
        assert 'singular' in str(err)
    else:
        assert 'nearly singular' in capsys.readouterr().out


@pardiso
def test_fallback(monkeypatch, capsys):
    # failure of PARDISO: solution with SuperLU
    so.configure_solver('pardiso')

    class Broken:
        def solve(self, K, b):
            raise RuntimeError('test')

        def free_memory(self):
            pass
    monkeypatch.setitem(so.SOLVER, 'pardiso', Broken())
    K, x = laplace(20), np.arange(20.0)
    assert so.check_and_solve(K, K @ x, range(20), NAME) == pytest.approx(x)
    assert 'PARDISO failed (test)' in capsys.readouterr().out


@pardiso
@pytest.mark.parametrize('name', ['beam_tet10_3d', 'two_ties_3d',
                                  'contact_friction_2d'])
def test_same_results(tmp_path, name, capsys):
    res = [fem(example(name), str(tmp_path), return_all=True, solver=s,
               cores=c) for s, c in [('superlu', None), ('pardiso', 2)]]
    out = capsys.readouterr().out
    assert 'Linear solver: SuperLU (1 core)' in out
    assert 'Linear solver: PARDISO (' in out and 'PARDISO failed' not in out
    scale = np.abs(res[0]['u']).max()
    assert res[1]['u'] == pytest.approx(res[0]['u'], abs=1e-9*scale)
    assert res[1]['increments'] == res[0]['increments']


@pardiso
def test_cores():
    default = so.configure_solver('pardiso')
    assert so.configure_solver('pardiso', 1) == 'PARDISO (1 core)'
    assert so.configure_solver('auto') == default


def test_without_pypardiso(monkeypatch, capsys):
    monkeypatch.setitem(sys.modules, 'pypardiso', None)
    monkeypatch.setitem(so.SOLVER, 'pardiso', None)
    assert so.configure_solver('auto', 4) == 'SuperLU (1 core)'
    assert 'only one core' in capsys.readouterr().out
    with pytest.raises(SystemExit, match='pip install pypardiso'):
        so.configure_solver('pardiso')


def test_settings(monkeypatch):
    monkeypatch.setenv('FEM_SOLVER', 'superlu')
    assert so.configure_solver() == 'SuperLU (1 core)'
    monkeypatch.setenv('FEM_SOLVER', 'abc')
    with pytest.raises(SystemExit, match='abc not available'):
        so.configure_solver()
    with pytest.raises(SystemExit, match='at least 1'):
        so.configure_solver('superlu', 0)


def test_command_line(monkeypatch):
    monkeypatch.setattr(sys, 'argv', [
        'FEM.py', example('beam_3d'), '--solver', 'superlu', '--cores', '2'])
    assert FEM.parse_arguments()[1:] == ('results', 'superlu', 2)
    monkeypatch.setattr(sys, 'argv', ['FEM.py', example('beam_3d')])
    assert FEM.parse_arguments()[2:] == (None, None)
