#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tests for the element and material routines in Voigt notation: same results
# as the routines in tensor notation
# run with:  python -m pytest tests
#
# coded by abartels
###############################################################################

import os
import re
import sys
from types import SimpleNamespace

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)

from FEM import fem
from src_FEM.main.read_inp import read_inp, InputError
from src_FEM.element.voigt import stress_to_voigt, stress_to_tensor, \
    strain_to_voigt, strain_to_tensor, stiffness_to_voigt
from src_FEM.element.hook_material import hook_material
from src_FEM.element.hook_material_voigt import hook_material_voigt
from src_FEM.element.element_linear_elastic import element_linear_elastic
from src_FEM.element.element_linear_elastic_voigt import \
    element_linear_elastic_voigt

EXAMPLES = os.path.join(ROOT, 'examples')
PAR = [210000.0, 0.3]
QUAD = np.array([[0., 0], [1, 0], [1, 1], [0, 1]])
HEX = np.array([[x, y, z] for z in (0., 1.) for (x, y) in QUAD])


def sym(rng):
    a = rng.standard_normal((3, 3))
    return 0.5*(a+a.T)


def test_conversion():
    rng = np.random.default_rng(0)
    s, e = sym(rng), sym(rng)
    assert np.array_equal(stress_to_tensor(stress_to_voigt(s)), s)
    assert np.allclose(strain_to_tensor(strain_to_voigt(e)), e, atol=1e-15)
    # work conjugate: sig:eps = sig_v . eps_v
    assert np.sum(s*e) == pytest.approx(stress_to_voigt(s)@strain_to_voigt(e))


def test_material_equals_tensor_version():
    eps = 1e-3*sym(np.random.default_rng(1))
    sig, EE = hook_material(3, PAR, eps)
    sigv, DD = hook_material_voigt(PAR, strain_to_voigt(eps))
    assert np.allclose(sigv, stress_to_voigt(sig), rtol=1e-13)
    assert np.allclose(DD, stiffness_to_voigt(EE), rtol=1e-13)


@pytest.mark.parametrize('X', [QUAD, HEX])
def test_element_equals_tensor_version(X):
    # distorted element, arbitrary displacements and body force
    rng = np.random.default_rng(2)
    nen, ndm = X.shape
    Xe = (X+0.1*rng.uniform(-1, 1, X.shape)).T
    ue = 1e-3*rng.standard_normal((ndm, nen))
    res = []
    for routine in (element_linear_elastic, element_linear_elastic_voigt):
        state = [0.0]*10
        r = routine(0, ndm, ndm, nen, nen, 10, SimpleNamespace(Parameter=PAR),
                    np.arange(1., ndm+1), Xe, ue, state,
                    [0.0]*10)
        res.append(r+(np.array(state),))
    for a, b in zip(*res):
        assert np.allclose(a, b, rtol=0, atol=1e-12*max(np.abs(a).max(), 1.))
    Ke = res[1][3]
    assert np.allclose(Ke, Ke.T, rtol=0, atol=1e-10*np.abs(Ke).max())


@pytest.mark.parametrize('name', ['contact_cutback_2d', 'tie_3d',
                                  'reinforced_block_3d'])
def test_model_with_both_formulations(tmp_path, name):
    with open(os.path.join(EXAMPLES, name+'.inp')) as f:
        text = f.read()
    # only sections with continuum elements
    pattern = r'(\*SOLID SECTION[^\n]*)(?=\n\s*[*])'
    voigt, n = re.subn(pattern, r'\1, FORMULATION=VOIGT', text)
    assert n > 0
    res = []
    for k, t in enumerate((text, voigt)):
        fn = tmp_path/('m%i.inp' % k)
        fn.write_text(t)
        res.append(fem(str(fn), str(tmp_path/('out%i' % k)), return_all=True))
    a, b = res
    assert {el.mat.Element_type for el in b['elements']} & {6}
    assert np.allclose(a['u'], b['u'], rtol=0, atol=1e-9*np.abs(a['u']).max())
    for ea, eb in zip(a['elements'], b['elements']):
        s = np.array(ea.statVar[:10], dtype=float)
        assert np.allclose(s, np.array(eb.statVar[:10], dtype=float),
                           rtol=0, atol=1e-7*max(np.abs(s).max(), 1.))


@pytest.mark.parametrize('name, form, match', [
    ('tie_3d', 'MATRIX', 'not supported'),
    ('truss_3d', 'VOIGT', 'only possible for CPE4 and C3D8')])
def test_input_errors(tmp_path, name, form, match):
    with open(os.path.join(EXAMPLES, name+'.inp')) as f:
        text = re.sub(r'(\*SOLID SECTION[^\n]*)', r'\1, FORMULATION='+form,
                      f.read())
    fn = tmp_path/'m.inp'
    fn.write_text(text)
    with pytest.raises(InputError, match=match):
        read_inp(str(fn))
