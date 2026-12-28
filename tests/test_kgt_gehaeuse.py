#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Tests zu Axiallagerfedern und elastischem Gehaeuse (Verzahnungsmodell)

import os
import sys

import numpy as np
import pytest

HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HIER)
sys.path.insert(0, os.path.dirname(HIER))
sys.path.insert(0, os.path.join(os.path.dirname(HIER), 'kgt'))

pytest.importorskip('scipy')

from kgt_verzahnung import Verzahnung, baue, pruefe, schreibe_inp, rechne, \
    werte_aus
from test_kgt_verzahnung import KLEIN

GEH = dict(el_gehaeuse=25., w_gehaeuse=18., n_wand=1)


def loese(ordner, **kw):
    p = Verzahnung(**KLEIN, **kw)
    m = baue(p)
    pruefe(m)
    inp = str(ordner/'k.inp')
    schreibe_inp(m, inp)
    u, erg = rechne(m, inp, str(ordner), True)
    return p, werte_aus(m, u, erg)


def test_axiallager_sind_federn_in_reihe(tmp_path):
    starr = loese(tmp_path)[1]
    p, e = loese(tmp_path, axiallager_c=2500.)
    F = np.abs(e['axiallager_kN'])
    assert F.sum() == pytest.approx(e['axialkraft_kugeln_kN'], rel=1e-3)
    # Energie der Lagerfedern: Summe F^2/2c, c in N/um = kN/mm
    assert e['energie_J']['axiallager'] == pytest.approx(
        (F**2).sum()/2/p.axiallager_c, rel=1e-3)
    # Zusatzweg = mittlerer Federweg der beiden Lager
    dazu = abs(e['kolben_axial_mm'])-abs(starr['kolben_axial_mm'])
    assert dazu == pytest.approx(F.mean()/p.axiallager_c, rel=0.05)


def test_kolben_im_elastischen_gehaeuse(tmp_path):
    p, e = loese(tmp_path, axiallager_c=2500., fuehrung='bohrung', **GEH)
    assert e['kraft_mal_weg_J'] == pytest.approx(e['energiebilanz_J'],
                                                 rel=1e-5)
    N = np.array(e['bohrung']['N'])
    assert N.min() >= 0 and (N > 0).any()
    assert e['energie_J']['gehaeuse'] > 0
    assert e['bohrung_u_max'] <= e['gehaeuse_u_max']
