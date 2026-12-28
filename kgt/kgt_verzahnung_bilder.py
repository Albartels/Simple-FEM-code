#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Bilder zum Gesamtmodell mit Verzahnung (kgt_verzahnung.py).
# Aufruf:  python kgt/kgt_verzahnung_bilder.py [Ergebnisordner]
# Noetig sind die Ergebnisse (.json, _u.npy) fuer 0 und 45 Grad, Netz grob und
# fein, sowie grob mit --fuehrung_spiel 0.1.
###############################################################################

import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from kgt_bilder import BLAU, ORANGE, TUERKIS, TEXT, NEBEN, gitter
from kgt_modell import HIER, Parameter, werte_aus
from kgt_modell import baue as baue_glatt
from kgt_kontrolle import loese
from kgt_verzahnung import (Verzahnung, NETZE, SEITEN, baue, spannung)

KOMMA = lambda v, _: ('%g' % v).replace('.', ',')


def lade(o, w, netz, spiel=''):
    n = os.path.join(o, 'verzahnung_%d_%s%s' % (w, netz, spiel))
    return json.load(open(n+'.json')), np.load(n+'_u.npy')


def oberflaeche(E):
    f = np.vstack([E[:, k] for k in SEITEN.values()])
    _, i, n = np.unique(np.sort(f, axis=1), axis=0, return_index=True,
                        return_counts=True)
    return f[i[n == 1]]


def bild_3d(datei):
    p = Verzahnung(lenkwinkel=0.0)
    m = baue(p)
    X = m['X']
    f = plt.figure(figsize=(9, 7.4))
    a = f.add_axes([0, 0, 1, 0.94], projection='3d')
    licht = np.array([0.35, -0.55, 0.75])
    T = lambda q: np.stack([q[..., 2], q[..., 1], q[..., 0]], -1)
    P, C = [], []
    for E, c in ((m['Es'], BLAU), (m['Ek'], ORANGE), (m['Ew'], TUERKIS)):
        q = T(X[oberflaeche(E)])
        n = np.cross(q[:, 2]-q[:, 0], q[:, 3]-q[:, 1])
        n /= np.linalg.norm(n, axis=1)[:, None]
        h = 0.55+0.45*np.abs(n@licht)
        rgb = np.array(matplotlib.colors.to_rgb(c))
        P += list(q)
        C += list(np.clip(rgb*h[:, None], 0, 1))
    a.add_collection3d(Poly3DCollection(P, facecolors=C, edgecolors='#00000030',
                                        linewidths=0.25))
    a.set(xlim=(-190, 190), ylim=(-190, 190), zlim=(-120, 260))
    a.set_box_aspect((1, 1, 1), zoom=1.5)
    a.view_init(24, -58)
    a.set_axis_off()
    for t, x, y in (('Segmentwelle', 0.67, 0.81), ('Kolben', 0.30, 0.10),
                    ('Spindel', 0.88, 0.27), ('Hebelseite', 0.10, 0.62)):
        f.text(x, y, t, fontsize=13, fontweight='bold')
    f.text(0.04, 0.95, 'Schritt 1: Gesamtmodell aus Hexaedern '
           '(Mittenstellung, grobes Netz)', fontsize=13)
    f.savefig(datei)
    plt.close(f)


def bild_spannung(o, datei):
    f, b = plt.subplots(2, 1, figsize=(8.5, 10.6), layout='constrained')
    for a, w in zip(b, (0, 45)):
        p = Verzahnung(**NETZE['fein'], lenkwinkel=float(w))
        m = baue(p)
        X = m['X']
        u = lade(o, w, 'fein')[1]
        for k in ('Ek', 'Ew'):
            E = m[k]
            s = spannung(X, E, u, p.e_modul, p.nu)
            S = np.zeros((len(X), 6))
            n = np.zeros(len(X))
            np.add.at(S, E, s)
            np.add.at(n, E, 1)
            S /= np.maximum(n, 1)[:, None]
            M = np.zeros((len(X), 3, 3))
            for i, (g, h) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (1, 2),
                                        (0, 2))):
                M[:, g, h] = M[:, h, g] = S[:, i]
            s1 = np.linalg.eigvalsh(M)[:, 2]
            nah = np.abs(X[:, 1]) < 1e-6
            poly, wert = [], []
            for e in E[nah[E].sum(1) == 4]:
                i = e[nah[e]]
                q = X[i][:, [2, 0]]
                poly.append(q[np.argsort(np.arctan2(*(q-q.mean(0)).T))])
                wert.append(s1[i].mean())
            c = PolyCollection(poly, array=np.array(wert), cmap='YlOrRd',
                               clim=(0, 300), ec='#00000030', lw=0.3)
            a.add_collection(c)
        a.set(xlim=(-62, 112) if w else (-87, 87), ylim=(25, 125),
              xlabel='z [mm]', ylabel='x [mm]')
        a.set_aspect('equal')
        a.set_title('Lenkwinkel %d°, Kolben bei z = %.0f mm'
                    % (w, p.stellung), loc='left', fontsize=12)
    f.colorbar(c, ax=b, shrink=0.6, extend='max',
               label='Größte Hauptspannung [MPa], Schnitt y = 0')
    f.savefig(datei)
    plt.close(f)


def bild_kugeln(o, datei):
    f, b = plt.subplots(2, 1, figsize=(8.5, 8.4), sharex=True, sharey=True,
                        layout='constrained')
    for a, w in zip(b, (0, 45)):
        e = lade(o, w, 'grob')[0]
        es = lade(o, w, 'grob', '_spiel0.1')[0]
        m = baue_glatt(Parameter(lastfall='zahn',
                                 stellung=e['parameter']['stellung']))
        gl = werte_aus(m, loese(m), m['freac'])
        x = np.arange(1, len(e['Q1'])+1)
        a.plot(x, np.array(gl['Q1'])/1e3, color=NEBEN, lw=1.6, ls='--',
               label='glattes Rohr (vorher)')
        a.plot(x, np.array(e['Q1'])/1e3, color=BLAU, lw=2,
               label='mit Verzahnung')
        a.plot(x, np.array(es['Q1'])/1e3, color=ORANGE, lw=2,
               label='mit Verzahnung, Führungsspiel 0,1 mm')
        gitter(a)
        a.set(ylabel='Kugelkraft [kN]', ylim=(0, 8), xlim=(0, len(x)+1))
        a.legend(frameon=False, loc='upper left', ncol=2, fontsize=10)
        a.set_title('Lenkwinkel %d°' % w, loc='left', fontsize=12)
    b[1].set_xlabel('Kugel Nr. (1 = Seite −z, 67 = Seite +z)')
    f.savefig(datei)
    plt.close(f)


def bild_breite(o, datei):
    f, (a, b) = plt.subplots(2, 1, figsize=(8.5, 8.2), layout='constrained')
    for w, c in ((0, BLAU), (45, ORANGE)):
        for netz, ls in (('grob', ':'), ('fein', '-')):
            e = lade(o, w, netz)[0]
            z = max(e['zaehne'], key=lambda q: q['knoten'])
            a.plot(z['y'], z['linienlast_kN_mm'], ls=ls, color=c, lw=2,
                   label='%d°, Netz %s' % (w, netz))
    mittel = np.linalg.norm(e['soll_zahnkraft_kN'])/115
    a.axhline(mittel, color=NEBEN, lw=1, ls='--', label='gleichmäßig')
    gitter(a)
    a.set(xlabel='Zahnbreite y [mm], − = Hebelseite',
          ylabel='Linienlast [kN/mm]', ylim=(0, 4.2))
    a.legend(frameon=False, ncol=3, fontsize=10, loc='upper right')
    a.set_title('Last am Zahn über der Breite', loc='left', fontsize=12)
    teile = (('spindel', 'Spindel', BLAU), ('kolben', 'Kolben', ORANGE),
             ('kugeln', 'Kugeln', TUERKIS),
             ('segmentwelle', 'Segmentwelle', '#f2a600'))
    for y, w in enumerate((45, 0)):
        U = lade(o, w, 'grob')[0]['energie_J']
        x0 = 0
        for k, name, c in teile:
            b.barh(y, U[k], left=x0, color=c, height=0.5, ec='white', lw=2,
                   label=name if y == 0 else None)
            b.text(x0+U[k]/2, y+0.3, ('%.1f' % U[k]).replace('.', ','),
                   ha='center', fontsize=10)
            x0 += U[k]
        b.text(x0+0.4, y, ('Σ %.1f J' % x0).replace('.', ','), va='center')
    b.set_yticks([0, 1], ['45°', '0°'])
    b.set(xlabel='Elastische Energie [J]', ylim=(-0.5, 2.0), xlim=(0, 47))
    b.legend(frameon=False, ncol=4, loc='upper left', fontsize=10)
    b.set_title('Wo die elastische Energie steckt', loc='left', fontsize=12)
    a.yaxis.set_major_formatter(KOMMA)
    f.savefig(datei)
    plt.close(f)


def main():
    o = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HIER, 'ergebnisse')
    z = os.path.join(HIER, 'bilder')
    os.makedirs(z, exist_ok=True)
    bild_3d(os.path.join(z, 'bild4_gesamtmodell.png'))
    bild_spannung(o, os.path.join(z, 'bild5_spannung.png'))
    bild_kugeln(o, os.path.join(z, 'bild6_kugeln_verzahnung.png'))
    bild_breite(o, os.path.join(z, 'bild7_breite_energie.png'))


if __name__ == '__main__':
    main()
