#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Tests of the sparse stiffness matrix (sparse_matrix.py, solve.py)

import os
import sys

import numpy as np
import pytest
import scipy.sparse as sp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from src_FEM.main.solve import check_and_solve, solve, solve_tie
from src_FEM.main.sparse_matrix import SparseAssembler, add_to_matrix
from src_FEM.main.tie_constraint import tie_transformation


def system(n=30, seed=1):
    # random blocks of different size (as for combined element types),
    # nonsymmetric (as for friction), regular
    rng = np.random.default_rng(seed)
    D, S = np.zeros((n, n)), SparseAssembler(n)
    blocks = [([i], 5.0*np.eye(1)) for i in range(n)]
    for m in (2, 6, 8, 3, 6, 8, 2):
        blocks.append((list(rng.choice(n, m, replace=False)),
                       rng.normal(0, 0.3, (m, m))))
    for dofs, Ke in blocks:
        add_to_matrix(D, dofs, Ke)
        add_to_matrix(S, dofs, Ke)
    return D, S.tocsr(), rng.normal(size=n)


def test_assembly_sparse_equals_dense():
    D, S, _ = system()
    assert sp.issparse(S)
    assert np.allclose(S.toarray(), D, atol=1e-14)
    assert SparseAssembler(4).tocsr().shape == (4, 4)


def test_solve_sparse_equals_dense():
    D, S, r = system()
    free = [i for i in range(30) if i not in (0, 7, 12)]
    u = [solve(3, 10, 0, len(free), free, 1e-12, r, K, np.zeros((30, 2)))[1]
         for K in (D, S)]
    assert np.abs(u[0]).max() > 0.0
    assert np.allclose(u[0], u[1], atol=1e-12)


def test_solve_with_chained_constraints():
    # dof 3 depends on 4 and 5, dof 5 depends on 9
    D, S, r = system()
    tie = tie_transformation([[3, [4, 5], [0.25, 0.75]], [5, [9], [1.0]]],
                             3, 10, [0, 7])
    assert sp.issparse(tie.TF)
    u = [solve_tie(1e-12, r, K, np.zeros((30, 2)), tie)[1][:, 0]
         for K in (D, S)]
    assert np.allclose(u[0], u[1], atol=1e-12)
    assert u[1][3] == pytest.approx(0.25*u[1][4]+0.75*u[1][9])
    assert u[1][5] == pytest.approx(u[1][9])


def test_singular_matrix():
    # free bar: error message or warning, as for the dense matrix
    K = sp.csr_matrix(np.array([[1., -1.], [-1., 1.]]))
    with pytest.raises(SystemExit, match='singular stiffness'):
        check_and_solve(K, np.array([1., 0.]), [0, 1], str)


def test_nearly_singular_matrix(capsys):
    K = sp.csr_matrix(np.array([[1., -1.], [-1., 1.+1e-14]]))
    check_and_solve(K, np.array([1., 0.]), [0, 1], str)
    assert 'nearly singular' in capsys.readouterr().out


def test_benchmark_runs():
    # benchmarks/bench_2d.py: dense/sparse and tensor/Voigt, same results
    import subprocess
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
    r = subprocess.run([sys.executable,
                        os.path.join(root, 'benchmarks', 'bench_2d.py'),
                        '2', '--dense'], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    rows = [line.split() for line in r.stdout.splitlines()[1:]]
    assert [z[3] for z in rows] == ['dense', 'tensor', 'voigt']
    assert all(float(z[-1]) < 1e-10 for z in rows)
