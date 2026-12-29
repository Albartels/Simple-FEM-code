#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Tests zum schnellen Auslegungsmodell und zur Optimierung

import os
import sys
from dataclasses import replace

import numpy as np
import pytest

HIER = os.path.dirname(os.path.abspath(__file__))
WURZEL = os.path.dirname(HIER)
sys.path.insert(0, WURZEL)
sys.path.insert(0, os.path.join(WURZEL, 'kgt'))

pytest.importorskip('scipy')

import optimierung as O
from auslegung_modell import (Auslegung, Ungueltig, bewerte, eingriff,
                              fe_parameter, kraefte, kugelkraefte, scheibe)
from kgt_verzahnung import Verzahnung
from verzahnung_netz import GRAD, kolbenweg


def test_grundentwurf_ist_die_17mm_variante():
    p, d = fe_parameter(Auslegung()), Verzahnung()
    for k in ('modul', 'kopfkreis_r', 'fusskreis_r', 'fussradius',
              'luecke_tiefe', 'luecke_radius', 'freiraum_x', 'x_schnitt',
              'bohrung_d', 'kern_d', 'hertz_k', 'gehaeuse_l', 'lagermitte',
              'fuehrung_l', 'kammer_x', 'bock_z'):
        assert getattr(p, k) == pytest.approx(getattr(d, k)), k
    assert p.achsabstand == pytest.approx(d.achsabstand, abs=0.01)
    k = kraefte(Auslegung())
    assert k['F'] == pytest.approx(2*np.pi*0.9*500e3/17)


# FE-Gesamtmodell: Kugelkraft, Kippen, Kolbenweg (kgt/README.md, Teil 5)
@pytest.mark.parametrize('winkel, spiel, Q, kipp, weg', [
    (0, 0.062, 6.127, 0.724, 0.195), (0, 0.022, 5.455, 0.412, 0.194),
    (45, 0.040, 4.666, 0.879, 0.193), (45, 0.007, 4.302, 0.527, 0.192)])
def test_kugelkraefte_gegen_fe(winkel, spiel, Q, kipp, weg):
    a = Auslegung(bohrung_spiel=spiel)
    f = winkel*GRAD
    p = replace(fe_parameter(a, float(winkel)), stellung=float(kolbenweg(
        fe_parameter(a), f)))
    c = eingriff(p, [0.9999*f])[0][0]
    r = kugelkraefte(p, (c['x'], c['z']))
    e = kugelkraefte(p, (c['x'], c['z']), zahn=c['zahn'])
    # elastischer Kolben ohne Korrekturfaktor, starrer Kolben zu guenstig
    assert e['Q_max'] == pytest.approx(Q, rel=0.05)
    assert r['Q_max'] < e['Q_max']
    assert r['kippen_mrad'] == pytest.approx(kipp, rel=0.08)
    assert r['axial_mm'] == pytest.approx(weg, rel=0.07)
    assert sum(r['lager_kN']) == pytest.approx(p.kraft/1e3, rel=1e-4)


def test_scheibe_biegebalken():
    # Kragbalken: sigma = 6 F L/h^2 in halber Laenge
    L, h, nx, ny = 100.0, 10.0, 40, 4
    x, y = np.meshgrid(np.linspace(0, L, nx+1), np.linspace(0, h, ny+1))
    P = np.column_stack([x.ravel(), y.ravel()])
    n = lambda j, i: j*(nx+1)+i
    V = np.array([[n(j, i), n(j, i+1), n(j+1, i+1), n(j+1, i)]
                  for j in range(ny) for i in range(nx)])
    s = scheibe(P, V, np.where(P[:, 0] == 0)[0], n(ny//2, nx),
                np.array([0.0, -10.0]), 206000.0, 0.3)
    assert s[n(ny, nx//2)] == pytest.approx(6*10*50/h**2, rel=0.01)


def test_nachweise_und_ungueltige_varianten():
    e = bewerte(Auslegung())
    assert e['flanke_MPa'] == pytest.approx(2540, rel=0.03)      # FE
    assert e['fuss_segment_MPa'] == pytest.approx(379, rel=0.10)  # Auslegung
    assert e['fuss_kolben_MPa'] == pytest.approx(381, rel=0.15)
    assert e['auslastung']['Kugeln'] == pytest.approx(1.5/e['s0'])
    for kw in (dict(breite=150.), dict(kolben_l=150.), dict(x_profil=0.1),
               dict(welle_d=130.)):
        with pytest.raises(Ungueltig):
            bewerte(Auslegung(**kw))


def test_vorgaben_lesen(tmp_path):
    f = tmp_path/'v.ini'
    f.write_text('[parameter]\nsteigung = 16\nmodul = 10 .. 12 / 0.5\n'
                 '[grenzen]\nfuss_zul = 450\n[ziel]\nziel = bauraum\n')
    a, frei, ziel = O.lies(str(f))
    assert (a.steigung, a.fuss_zul, ziel) == (16.0, 450.0, 'bauraum')
    assert frei == {'modul': (10.0, 12.0, 0.5)}
    assert O.raster([0.0], frei)['modul'] == 10.0
    assert O.raster([0.6], frei)['modul'] == 11.0
    assert O.raster([1.0], frei)['modul'] == 12.0
    for t in ('[parameter]\nmodull = 3\n', '[parameter]\nmodul = 12 .. 10\n',
              '[parameter]\nmodul = zwoelf\n', '[ziel]\nziel = billig\n'):
        f.write_text(t)
        with pytest.raises(SystemExit):
            O.lies(str(f))


def test_optimierer_findet_minimum(monkeypatch):
    # einfache Testfunktion statt des Rechenmodells
    def falsch(a):
        if a.modul > 13:
            return None, 'zu gross'
        w = 0.5+(a.modul-11.5)**2+(a.alpha-22)**2/10
        return dict(auslastung={'x': w}, achsabstand=1., kolben_l=1.), ''
    monkeypatch.setattr(O, 'rechne', falsch)

    class Reihe:
        map = staticmethod(lambda f, x, chunksize=1: [f(q) for q in x])
    frei = dict(modul=(10., 14., 0.25), alpha=(17., 25., 0.5))
    w, liste = O.optimiere(Auslegung(), frei, 'festigkeit', Reihe,
                           generationen=25, ausgabe=lambda s: None)
    assert w == {'modul': 11.5, 'alpha': 22.0}
    assert len({tuple(q[0].values()) for q in liste}) == len(liste)


def test_kugelfaktor():
    frei = dict(modul=(10., 14., 0.25), d_pw=(45., 55., 1.))
    k = O.Kugelfaktor(frei)
    f = lambda w: [1.2+0.02*(w['d_pw']-50), 1.05]
    for m in (10., 12., 14.):
        for d in (45., 50., 55.):
            k.dazu(dict(modul=m, d_pw=d), dict(k_kugel=f(dict(d_pw=d))))
    assert k.passe_an() < 0.01
    w = k(dict(modul=11., d_pw=52.))
    assert w['k_kugel_mitte'] == pytest.approx(1.24, abs=0.01)
    assert w['k_kugel_ende'] == pytest.approx(1.05, abs=1e-6)


@pytest.mark.parametrize('modul', [12.0, 12.5, 13.0])
def test_blockkern_der_welle(modul):
    # der Kern darf auch bei groesserer Teilung nicht umklappen
    from kgt_modell import hex_volumen
    from verzahnung_netz import segmentwelle
    a = Auslegung(modul=modul, steigung=20.0 if modul > 12 else 17.0,
                  alpha=20.0 if modul > 12 else 19.0, x_profil=0.71)
    w = segmentwelle(fe_parameter(a), 0.0)
    assert hex_volumen(w['X'][w['E']]).min() > 0
