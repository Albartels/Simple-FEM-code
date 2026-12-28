#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Tests des Gesamtmodells mit Verzahnung (kgt/kgt_verzahnung.py)

import os
import sys

import numpy as np
import pytest

HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HIER))
sys.path.insert(0, os.path.join(os.path.dirname(HIER), 'kgt'))

pytest.importorskip('scipy')

from kgt_verzahnung import (Verzahnung, baue, pruefe, schreibe_inp, rechne,
                            werte_aus)
from verzahnung_netz import (GRAD, segmentflanke, waelzradius, kolbenweg,
                             d_waelzradius)
from src_FEM.main.read_inp import read_inp

KLEIN = dict(n_flanke=3, n_zahn=2, n_kranz=1, n_ring_welle=1, n_breite=4,
             el_welle=40., el_schulter=25., w_rohr=30., n_radial=2,
             y_kolben=(0, 15, 34, 57.5), n_umfang_spindel=16, el_axial=12.)


def test_verzahnungsgesetz():
    p = Verzahnung()
    f = np.linspace(-0.8, 0.8, 9)
    h = 1e-5
    assert (kolbenweg(p, f+h)-kolbenweg(p, f-h))/2/h == pytest.approx(
        waelzradius(p, f), rel=1e-8)
    assert (waelzradius(p, f+h)-waelzradius(p, f-h))/2/h == pytest.approx(
        d_waelzradius(p, f), abs=1e-6)
    assert waelzradius(p, 0.)*2*np.pi/17. == pytest.approx(22.8)
    assert waelzradius(p, np.pi/4)*2*np.pi/17. == pytest.approx(23.5)


@pytest.mark.parametrize('grad', [-45., -10., 0., 20., 45.])
def test_flanken_durchdringen_sich_nicht(grad):
    # Segmentflanke bleibt beim Abwaelzen ausserhalb des Kolbenzahns und
    # beruehrt die ebene Kolbenflanke, falls der Kontaktpunkt auf ihr liegt
    p = Verzahnung()
    f, a = grad*GRAD, p.alpha*GRAD
    T = np.pi*p.modul
    bezug = waelzradius(p, 0.)+p.x_profil*p.modul
    for zahn in (-1, 0, 1):
        _, fl, w, _ = segmentflanke(p, zahn, -1)
        x = fl[:, 0]*np.cos(f)+fl[:, 1]*np.sin(f)
        v = -fl[:, 0]*np.sin(f)+fl[:, 1]*np.cos(f)
        wand = zahn*T+kolbenweg(p, f)-T/4+(v-bezug)*np.tan(a)
        im_eingriff = v > bezug-p.modul
        spalt = (x-wand)[im_eingriff]*np.cos(a)
        if len(spalt):
            assert spalt.min() > -1e-3
        if w.min() < f < w.max():
            assert spalt.min() < 1e-3


@pytest.mark.parametrize('grad', [0., 45., -30.])
def test_netz(grad):
    m = baue(Verzahnung(lenkwinkel=grad))
    pruefe(m)
    assert sum(q['kontakt'] is not None for q in m['paare']) >= 1


def test_gesamtmodell(tmp_path):
    # Rechnung mit FEM.py: Zahnkraft, Spindelmoment, Lager und Energie
    p = Verzahnung(**KLEIN)
    m = baue(p)
    pruefe(m)
    inp = str(tmp_path/'verzahnung.inp')
    schreibe_inp(m, inp)
    assert np.allclose(np.array(read_inp(inp)[10], dtype=float), m['X'],
                       atol=1e-8)
    u, erg = rechne(m, inp, str(tmp_path), schnell=True)
    e = werte_aus(m, u, erg)
    assert e['zahnkraft_kN'] == pytest.approx([-57.16, 0., -166.], abs=0.8)
    assert e['axialkraft_kugeln_kN'] == pytest.approx(-e['zahnkraft_kN'][2],
                                                      rel=1e-6)
    assert e['spindelmoment_Nm'] == pytest.approx(e['soll_moment_Nm'], rel=1e-6)
    lager = np.array(e['lager_A_kN'])+np.array(e['lager_B_kN'])
    assert lager[1]+e['hebelkraft_kN'] == pytest.approx(e['zahnkraft_kN'][2],
                                                        rel=1e-5)
    assert e['kraft_mal_weg_J'] == pytest.approx(e['energiebilanz_J'], rel=1e-4)


def test_schnelle_assemblierung(tmp_path):
    # Steifigkeit, innere Kraefte und Spannungen wie src_FEM/main/assembly.py
    from kgt_verzahnung import schnelle_assemblierung
    from src_FEM.main.assembly import assembly
    from src_FEM.main.get_input import input_data
    from src_FEM.main.coupling_constraint import rotation_dofs
    from src_FEM.main.sparse_matrix import SparseAssembler
    m = baue(Verzahnung(**KLEIN))
    inp = str(tmp_path/'v.inp')
    schreibe_inp(m, inp)
    r = read_inp(inp)
    d = dict(zip('name nparts nmat ndf ndm nst nnp nel nen nqp X1 con matnr '
                 'mat drlt drltLoad neum neumLoad b_vec'.split(), r))
    rot, nrot = rotation_dofs(r[23], 3, 3, d['nnp'])
    n = 3*d['nnp']+nrot
    u = np.random.default_rng(0).normal(0, 1e-2, (n, 2))
    erg = []
    for f in (assembly, schnelle_assemblierung(m)):
        el = input_data(d['nmat'], d['nel'], d['nen'], 3, 3, d['nst'],
                        d['nqp'], d['nnp'], d['mat'], d['matnr'], d['con'],
                        d['X1'], d['drlt'], d['neum'], r[20], rot)[0]
        v = [np.zeros(n) for _ in range(3)]
        K = SparseAssembler(n)
        f(3, 3, d['nnp'], d['nel'], el, d['b_vec'], u, *v, K)
        erg.append((v[2], K.tocsr(), np.array([np.array(e.statVar[:9],
                                                        dtype=float)
                                               for e in el])))
    a, b = erg
    assert np.allclose(a[0], b[0], rtol=0, atol=1e-9*np.abs(a[0]).max())
    assert abs(a[1]-b[1]).max() < 1e-9*abs(a[1]).max()
    assert np.allclose(a[2], b[2], rtol=0, atol=1e-9*np.abs(a[2]).max())


def test_hertz_und_kontaktlinie():
    pytest.importorskip('matplotlib')
    from kgt_tragbild import hertz, kontaktlinie
    p = Verzahnung()
    p0, a = hertz(1.5, 20.0, p)
    # Kraftgleichgewicht der Hertzschen Halbellipse
    assert np.pi/2*p0*a == pytest.approx(1500.0)
    # Mittenstellung: rho = r sin(alpha) + Abstand der Flanke
    R, t, rho = kontaktlinie(p, 0, 0.0)
    assert (R, t, rho) == pytest.approx((66.4, 7.3, 31.8), abs=0.1)
    assert kontaktlinie(p, 1, 45*GRAD) is None
