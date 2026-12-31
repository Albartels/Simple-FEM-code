#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for several contact pairs in one model
#   1) examples/tie_contact_coupling_2pairs_2d.inp: body C lies on A and B,
#      two node-to-segment pairs (C on A, C on B) instead of one pair with a
#      combined master surface -> identical results, forces per pair
#   2) block squeezed between two rigid planes (two rigid contact pairs)
#   3) error messages and warnings of the contact pair input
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

EXAMPLES = os.path.join(ROOT, 'examples')
P = 20.0
NODES_A = range(1, 26)
NODES_B = range(26, 50)
C_BOTTOM = range(50, 56)
NDF = 2


def dof(node, d):
    return (node-1)*NDF+d-1


def run(fn, out):
    with contextlib.redirect_stdout(io.StringIO()):
        return fem(fn, str(out), return_all=True)


def write(tmp_path, text):
    fn = tmp_path/'model.inp'
    fn.write_text(text)
    return str(fn)


###############################################################################
# 1) three bodies with two node-to-segment contact pairs
###############################################################################
@pytest.fixture(scope='module')
def three_bodies(tmp_path_factory):
    out = tmp_path_factory.mktemp('pairs')
    one = run(os.path.join(EXAMPLES, 'tie_contact_coupling_2d.inp'), out)
    two = run(os.path.join(EXAMPLES, 'tie_contact_coupling_2pairs_2d.inp'),
              out)
    return one, two


def test_two_pairs_same_result_as_one_pair(three_bodies):
    # the master surface "top of A and B" split into two pairs gives
    # exactly the same solution
    one, two = three_bodies
    assert len(one['contacts']) == 1 and len(two['contacts']) == 2
    for key in ('u', 'fcont', 'freac', 'fconstraint'):
        assert np.allclose(one[key], two[key], rtol=0, atol=1e-12), key


def test_forces_per_pair(three_bodies):
    _, res = three_bodies
    cA, cB = res['contacts']
    assert cA.name == 'C_BOTTOM_S, A_TOP_S'
    assert cB.name == 'C_BOTTOM_S, B_TOP_S'
    # the same slave nodes in both pairs, every node is active in one pair
    assert list(cA.slave_nodes) == list(C_BOTTOM) == list(cB.slave_nodes)
    assert cA.nactive+cB.nactive == len(C_BOTTOM)
    assert cA.nactive > 0 and cB.nactive > 0
    activeA = ~np.isnan(cA.gap) & (cA.gap < 0)
    activeB = ~np.isnan(cB.gap) & (cB.gap < 0)
    assert not np.any(activeA & activeB)
    # pair A only acts on A (and C), pair B only on B (and C)
    for d in (1, 2):
        assert all(cA.fcont[dof(n, d)] == 0.0 for n in NODES_B)
        assert all(cB.fcont[dof(n, d)] == 0.0 for n in NODES_A)
    # action = reaction within every pair
    for c in (cA, cB):
        for d in (1, 2):
            assert np.sum(c.fcont[d-1::NDF]) == pytest.approx(0.0, abs=1e-10)
    # total force of the pairs: sum of both = fcont, C carries the load P
    assert np.allclose(cA.fcont+cB.fcont, res['fcont'])
    fyA = sum(cA.fcont[dof(n, 2)] for n in C_BOTTOM)
    fyB = sum(cB.fcont[dof(n, 2)] for n in C_BOTTOM)
    assert fyA > 0.2*P and fyB > 0.2*P
    assert fyA+fyB == pytest.approx(P, rel=1e-8)


###############################################################################
# 2) block between two rigid planes: two rigid contact pairs
###############################################################################
SQUEEZE = """*NODE
%s
*ELEMENT, TYPE=CPE4, ELSET=BLOCK
%s
*NSET, NSET=BOTTOM
1, 2, 3
*NSET, NSET=TOP
7, 8, 9
*NSET, NSET=MID
2
*MATERIAL, NAME=MAT
*ELASTIC
1000, 0.3
*SOLID SECTION, ELSET=BLOCK, MATERIAL=MAT
*SURFACE, NAME=S_BOTTOM, TYPE=NODE
BOTTOM
*SURFACE, NAME=S_TOP, TYPE=NODE
TOP
** fixed plane below the block (overlap 1e-6: active from the beginning)
*RIGID SURFACE, NAME=FLOOR, TYPE=PLANE
0, 1e-6
0, 1
** plane above the block, moves down by 0.01
*RIGID SURFACE, NAME=PUNCH, TYPE=PLANE
0, 1
0, -1
*CONTACT PAIR, PENALTY=1e6
S_BOTTOM, FLOOR
*CONTACT PAIR, PENALTY=1e6
S_TOP, PUNCH
*BOUNDARY
MID, 1, 1, 0.
*STEP, INC=2
*STATIC
0.5, 1
*SOLVER CONTROLS
20, 1e-9
*BOUNDARY
PUNCH, 2, 2, -0.01
*END STEP
""" % ('\n'.join('%i, %g, %g' % (1+i+3*j, 0.5*i, 0.5*j)
                 for j in range(3) for i in range(3)),
       '\n'.join('%i, %i, %i, %i, %i' % (1+i+2*j, 1+i+3*j, 2+i+3*j,
                                         5+i+3*j, 4+i+3*j)
                 for j in range(2) for i in range(2)))


def test_two_rigid_pairs(tmp_path):
    res = run(write(tmp_path, SQUEEZE), tmp_path/'out')
    floor, punch = res['contacts']
    assert floor.type == punch.type == 'plane'
    assert floor.nactive == 3 and punch.nactive == 3
    fy_floor = np.sum(floor.fcont[1::NDF])
    fy_punch = np.sum(punch.fcont[1::NDF])
    # the block is only held by the two planes: forces balance
    assert fy_floor == pytest.approx(-fy_punch, rel=1e-10)
    # plane strain, laterally free: F = E/(1-nu^2) * eps * A (A=1) with
    # eps = 0.01 + 1e-6 (initial overlap); the penalty penetration makes
    # the response slightly softer (penetration ~ F/eps_penalty ~ 1e-5)
    F_ideal = 1000/(1-0.3**2)*(0.01+1e-6)
    assert fy_floor < F_ideal
    assert fy_floor == pytest.approx(F_ideal, rel=1e-3)
    # one .vtp file per rigid surface
    files = os.listdir(tmp_path/'out')
    assert 'model_rigid_floor_2.vtp' in files
    assert 'model_rigid_punch_2.vtp' in files


###############################################################################
# 3) input errors and warnings
###############################################################################
# two separate single element blocks, block 2 lies on top of block 1
TWO_BLOCKS = """*NODE
1, 0, 0
2, 1, 0
3, 1, 1
4, 0, 1
5, 0, 1
6, 1, 1
7, 1, 2
8, 0, 2
*ELEMENT, TYPE=CPE4, ELSET=ALL
1, 1, 2, 3, 4
2, 5, 6, 7, 8
*ELSET, ELSET=E1
1
*ELSET, ELSET=E2
2
*SURFACE, NAME=B1_TOP, TYPE=ELEMENT
E1, S3
*SURFACE, NAME=B2_BOTTOM, TYPE=ELEMENT
E2, S1
*SURFACE, NAME=N1_TOP, TYPE=NODE
3, 4
*SURFACE, NAME=N2_BOTTOM, TYPE=NODE
5, 6
%s
*MATERIAL, NAME=MAT
*ELASTIC
1000, 0.3
*SOLID SECTION, ELSET=ALL, MATERIAL=MAT
*BOUNDARY
1, ENCASTRE
2, ENCASTRE
*STEP
*STATIC
1, 1
*BOUNDARY
7, 2, 2, -0.01
8, 2, 2, -0.01
7, 1, 1, 0.
8, 1, 1, 0.
*END STEP
"""


def test_several_pairs_are_read(tmp_path):
    fn = write(tmp_path, TWO_BLOCKS % """*CONTACT PAIR, PENALTY=1e4
N2_BOTTOM, B1_TOP
*CONTACT PAIR, PENALTY=1e5
N1_TOP, B2_BOTTOM""")
    with contextlib.redirect_stdout(io.StringIO()) as out:
        contacts = read_inp(fn)[21]
    assert [(c[0], c[1], c[2][0], c[2][2]) for c in contacts] == \
        [('N2_BOTTOM', 'B1_TOP', 1e4, 'nts'),
         ('N1_TOP', 'B2_BOTTOM', 1e5, 'nts')]
    # two-sided contact: warning
    assert 'two-sided' in out.getvalue()


def test_no_contact_pair_gives_empty_list(tmp_path):
    assert read_inp(write(tmp_path, TWO_BLOCKS % ''))[21] == []


def test_error_pair_defined_twice(tmp_path):
    fn = write(tmp_path, TWO_BLOCKS % """*CONTACT PAIR, PENALTY=1e4
N2_BOTTOM, B1_TOP
*CONTACT PAIR, PENALTY=1e5
N2_BOTTOM, B1_TOP""")
    with pytest.raises(InputError, match='defined twice'):
        read_inp(fn)


def test_error_self_contact(tmp_path):
    fn = write(tmp_path, TWO_BLOCKS % """*CONTACT PAIR, PENALTY=1e4
N1_TOP, B1_TOP""")
    with pytest.raises(InputError, match='self contact'):
        read_inp(fn)


def test_slave_element_surface(tmp_path):
    # an element surface as slave surface: its nodes are the slave nodes
    fn = write(tmp_path, TWO_BLOCKS % """*CONTACT PAIR, PENALTY=1e4
N2_BOTTOM, B1_TOP
B2_BOTTOM, B1_TOP""")
    contacts = read_inp(fn)[21]
    assert contacts[0][2][1] == contacts[1][2][1] == [5, 6]


def test_error_slave_surface_undefined(tmp_path):
    fn = write(tmp_path, TWO_BLOCKS % """*CONTACT PAIR, PENALTY=1e4
NOT_DEFINED, B1_TOP""")
    with pytest.raises(InputError, match='slave surface NOT_DEFINED'):
        read_inp(fn)
