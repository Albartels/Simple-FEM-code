#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Tests des Mehrkoerpermodells (kgt/kgt_mbs.py)

import os
import sys
from dataclasses import replace

import numpy as np
import pytest

HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HIER), 'kgt'))

pytest.importorskip('scipy')

from kgt_mbs import balken, hertz_konstante, simuliere
from kgt_modell import Parameter


def test_hertz_konstante():
    # beide Kontakte in Reihe ergeben die Konstante der FE-Federn
    p = Parameter()
    C = (hertz_konstante(p, False)**(-2/3)+hertz_konstante(p, True)**(-2/3))
    assert C**-1.5 == pytest.approx(p.hertz_k, rel=2e-3)


def test_balken():
    # Kragbalken: Biegung mit Schub, Zug und Torsion analytisch
    E, nu, d, L = 206000., 0.3, 34.5, 200.
    K, M = balken(np.linspace(0, L, 9), d, E, nu)
    A, I, G = np.pi*d*d/4, np.pi*d**4/64, E/2/(1+nu)
    f = np.zeros(48)
    f[-6:] = [1000., 0, 1000., 0, 0, 1000.]
    u = np.linalg.solve(K[6:, 6:], f)[-6:]
    assert u[0] == pytest.approx(1000*L**3/3/E/I+1000*L/0.9/G/A)
    assert u[2] == pytest.approx(1000*L/E/A)
    assert u[5] == pytest.approx(1000*L/G/2/I)


def test_kugelkraefte_wie_fe():
    # gleicher Druckwinkel wie im FE-Modell: gleiche Kugelkraefte
    from kgt_kontrolle import loese
    from kgt_modell import baue, werte_aus
    p = replace(Parameter(), lastfall='zahn', stellung=0.0)
    m = baue(p)
    q = np.array(werte_aus(m, loese(m), m['freac'])['Q1'])/1e3
    e = simuliere(p, 0.0, 'fest', t_ende=0.02)
    assert e['axialkraft_kN'] == pytest.approx(166.0, rel=1e-4)
    assert e['spindelmoment_Nm'] == pytest.approx(449.135, rel=1e-4)
    assert e['Q'].max() == pytest.approx(q.max(), rel=0.03)
    assert np.corrcoef(e['Q'], q)[0, 1] > 0.94
