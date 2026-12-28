#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Tests des KGT-Modells (kgt/kgt_modell.py, kgt/kgt_kontrolle.py)

import os
import sys

import numpy as np
import pytest

HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HIER))
sys.path.insert(0, os.path.join(os.path.dirname(HIER), 'kgt'))

from kgt_modell import (Parameter, baue, pruefe, hex_steifigkeit, werte_aus,
                        balkenmodell, schreibe_inp)
from src_FEM.main.read_inp import read_inp
from src_FEM.main.coupling_constraint import coupling_preprocessing
from src_FEM.element.element_linear_elastic import element_linear_elastic


def test_geometrie():
    m = baue(Parameter())
    info = pruefe(m)
    assert info['kugeln'] == 67
    assert info['federn'] == 134
    assert info['kopplungen'] == 268
    assert info['knoten_je_kopplung'][0] >= 4


def test_volumen_der_netze():
    from kgt_modell import _gradient, _S
    p = Parameter(n_umfang=64, n_umfang_spindel=64, n_ring=3)
    m = baue(p)
    def V(E):
        return sum(_gradient(m['X'][E], g)[1].sum() for g in _S/np.sqrt(3))
    # Vieleck statt Kreis: Flaechenfaktor sin(x)/x
    k = np.sin(2*np.pi/64)/(2*np.pi/64)
    assert V(m['Es']) == pytest.approx(
        k*np.pi/4*p.kern_d**2*2*p.lagermitte, rel=1e-6)
    assert V(m['Ek']) == pytest.approx(
        k*np.pi/4*(p.kolben_d**2-p.bohrung_d**2)*p.kolben_l, rel=1e-6)


def test_inp_passt_zum_code(tmp_path):
    # gleiche Kopplungsgewichte und Elementsteifigkeit wie im Code
    pytest.importorskip('scipy')
    from kgt_kontrolle import rbe3
    m = baue(Parameter())
    datei = str(tmp_path/'kgt.inp')
    schreibe_inp(m, datei)
    r = read_inp(datei)
    X1, con, couplings = r[10], r[11], r[23]
    X1 = np.array(X1, dtype=float)
    assert np.allclose(X1, m['X'], atol=1e-6)
    c = coupling_preprocessing(couplings[:1], X1, 3, 3, {})
    ref, fl = m['ref'][0], m['flecke'][0]
    C = np.hstack(rbe3(m['X'], m['X'][ref], fl))
    for sdof, mdofs, co, _ in c:
        z = np.zeros(3*len(X1))
        z[mdofs] = co
        soll = np.zeros(3*len(X1))
        soll[(3*fl[:, None]+np.arange(3)).ravel()] = C[sdof-3*ref]
        assert np.allclose(z, soll, atol=1e-6)

    class Mat:
        Parameter = [206000.0, 0.3]
    E = m['Ek'][0]
    Ke = element_linear_elastic(0, 3, 3, 8, 8, 10, Mat, np.zeros(3),
                                m['X'][E].T.tolist(), np.zeros((3, 8)),
                                [0]*10, [0]*10)[3]
    K = hex_steifigkeit(m['X'][E][None], 206000.0, 0.3)[0]
    assert np.allclose(Ke, K, rtol=1e-8, atol=1e-6*np.abs(K).max())


@pytest.mark.parametrize('lastfall, spiel', [('axial', 0.0), ('zahn', 0.0),
                                             ('zahn', 0.1)])
def test_gleichgewicht_und_energie(lastfall, spiel):
    pytest.importorskip('scipy')
    from kgt_kontrolle import loese
    p = Parameter(lastfall=lastfall, fuehrung_spiel=spiel)
    m = baue(p)
    e = werte_aus(m, loese(m), m['freac'])
    assert e['axialkraft_kN'] == pytest.approx(166.0, rel=1e-8)
    assert e['spindelmoment_Nm'] == pytest.approx(e['soll_moment_Nm'], rel=1e-8)
    assert e['kraft_mal_weg_J'] == pytest.approx(e['energiebilanz_J'], rel=1e-7)


def test_balkenmodell():
    p = Parameter()
    Q = balkenmodell(p)
    g = np.arctan(p.steigung/np.pi/p.d_pw)
    assert Q.sum()*np.sin(np.pi/4)*np.cos(g) == pytest.approx(p.kraft, rel=1e-6)
    assert Q.max()/Q.mean() == pytest.approx(1.20, abs=0.03)
