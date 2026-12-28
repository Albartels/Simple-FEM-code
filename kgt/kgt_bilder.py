#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Bilder zum KGT-Modell. Nimmt die Ergebnisse der FEM.py-Rechnungen
# (kgt_axial_grob.json, kgt_zahn_grob.json) aus dem Ergebnisordner; die
# Spielstudie wird mit kgt_kontrolle.py neu gerechnet (einige Sekunden).
#
# Aufruf:  python kgt/kgt_bilder.py [Ergebnisordner]
###############################################################################

import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from kgt_modell import Parameter, baue, kugeln, werte_aus, HIER
from kgt_kontrolle import loese

BLAU, ORANGE, TUERKIS = '#257de0', '#f47230', '#00b894'
TEXT, NEBEN, LINIE = '#0b0b0b', '#52514e', '#e1e0d9'
plt.rcParams.update({'font.size': 11, 'axes.edgecolor': '#c3c2b7',
                     'axes.labelcolor': NEBEN, 'xtick.color': NEBEN,
                     'ytick.color': NEBEN, 'text.color': TEXT,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'figure.facecolor': 'white', 'savefig.dpi': 140})


def bild_modell(datei):
    # Laengsschnitt y=0 des groben Netzes mit den Federn (Winkel aufgeklappt)
    p = Parameter(lastfall='zahn')
    m = baue(p)
    X = m['X']
    f, a = plt.subplots(figsize=(8.5, 5.0), layout='constrained')
    for E, c in ((m['Es'], BLAU), (m['Ek'], ORANGE)):
        poly = []
        for e in E:
            # Elementflaechen in der Ebene y=0
            k = [i for i in e if abs(X[i, 1]) < 1e-6]
            if len(k) == 4:
                q = X[k][:, [2, 0]]
                w = np.arctan2(*(q-q.mean(0)).T)
                poly.append(q[np.argsort(w)])
        poly = {tuple(np.round(q, 4).ravel()): q for q in poly}.values()
        a.add_collection(PolyCollection(list(poly), fc=c, ec=c, alpha=0.25))
        a.add_collection(PolyCollection(list(poly), fc='none', ec=c, lw=0.7))
    n = m['kg']['n']
    for i in range(n):
        s = np.sign(np.cos(m['kg']['phi'][i]))
        for fe, ls, lw in ((m['federn'][i], '-', 1.6),
                           (m['federn'][n+i], ':', 0.8)):
            q = X[fe]
            a.plot(q[:, 2], s*np.hypot(q[:, 0], q[:, 1]), ls, color=TEXT, lw=lw)
    P = X[-1]
    pf = dict(arrowstyle='-|>', color=TEXT, lw=2.4,
              mutation_scale=18, shrinkA=0, shrinkB=0)
    a.annotate('', (P[2]-62, P[0]), (P[2], P[0]), arrowprops=pf)
    a.annotate('', (P[2], P[0]-24), (P[2], P[0]), arrowprops=pf)
    a.plot(P[2], P[0], 'o', color=TEXT, ms=8)
    a.text(P[2]-64, P[0]+5, '166 kN', ha='left', fontweight='bold',
           bbox=dict(fc='white', ec='none', pad=1.5))
    a.text(P[2]-5, P[0]-19, '57 kN', ha='right', fontweight='bold',
           bbox=dict(fc='white', ec='none', pad=1.5))
    for z in (-1, 1):
        a.plot([z*p.lagermitte]*2, [-24, 24], color=TEXT, lw=5)
        for r in (-1, 1):
            zb = p.stellung+z*p.fuehrung_l/2
            a.plot([zb-12.5, zb+12.5], [r*88]*2, color=TEXT, lw=5)
    a.text(-p.lagermitte, 29, 'Axiallager', ha='left', va='bottom')
    a.text(p.lagermitte+4, 29, 'Axiallager', ha='right', va='bottom')
    a.text(p.stellung, -103, 'Führungsbänder: x, y gehalten, axial frei',
           ha='center')
    a.text(-150, -30, 'Spindel', color=TEXT, ha='center')
    a.text(p.stellung, 94, 'Kolben (glattes Rohr)', ha='center')
    a.set(xlim=(-228, 228), ylim=(-112, 108), xlabel='z [mm]',
          ylabel='x [mm], + = Segmentwelle')
    a.set_aspect('equal')
    a.set_title('Schritt 1–3: Netz, Federn und Lasten (Schnitt y = 0, '
                'Stellung +49 mm)', loc='left', fontsize=12)
    f.savefig(datei)
    plt.close(f)


def gitter(a):
    a.grid(axis='y', color=LINIE, lw=0.8)
    a.set_axisbelow(True)


def bild_last(axial, zahn, spiel, datei):
    n = len(axial['Q1'])
    x = np.arange(1, n+1)
    f, b = plt.subplots(2, 1, figsize=(8.5, 8.4), sharex=True, sharey=True,
                        layout='constrained')
    a = b[0]
    a.plot(x, np.array(axial['Q1'])/1e3, color=BLAU, lw=2,
           label='FE-Modell, Kraft mittig')
    a.plot(x, np.array(axial['Q_balken'])/1e3, color=TEXT, lw=1.6, ls='--',
           label='Balkenmodell')
    a.set_title('Kraft mittig: FE-Modell gegen Balkenmodell', loc='left',
                fontsize=12)
    a = b[1]
    a.plot(x, np.array(zahn['Q1'])/1e3, color=BLAU, lw=2,
           label='Zahnkraft, Führung ohne Spiel')
    a.plot(x, np.array(spiel['Q1'])/1e3, color=ORANGE, lw=2,
           label='Zahnkraft, Führungsspiel 0,1 mm radial')
    a.set_title('Zahnkraft mit Kippmoment: Einfluss des Führungsspiels',
                loc='left', fontsize=12)
    a.set_xlabel('Kugel Nr. (1 = Seite −z, %d = Seite +z)' % n)
    for a in b:
        gitter(a)
        a.axhline(axial['Q_mittel_kN'], color=NEBEN, lw=1, ls=':',
                  label=('Mittelwert %.2f kN' % axial['Q_mittel_kN'])
                  .replace('.', ','))
        a.set(ylabel='Kugelkraft [kN]', ylim=(0, 7.4), xlim=(0, n+1))
        a.legend(frameon=False, loc='upper left', ncol=2, fontsize=10)
        for g in range(1, 5):
            a.axvline(g*n/5+0.5, color=LINIE, lw=0.8)
        for g in range(5):
            a.text((g+0.5)*n/5+0.5, 0.15, 'Gang %d' % (g+1), ha='center',
                   color=NEBEN, fontsize=10)
    f.savefig(datei)
    plt.close(f)


def bild_spiel_energie(s, q, axial, zahn, datei):
    f, (a, b) = plt.subplots(2, 1, figsize=(8.5, 7.4), layout='constrained')
    a.plot(s, q, '-o', color=BLAU, lw=2, ms=8)
    for i in (0, 4, 6):
        a.annotate(('%.1f kN' % q[i]).replace('.', ','), (s[i], q[i]),
                   (0, 9), textcoords='offset points', ha='center')
    gitter(a)
    a.set(ylim=(0, 7.4), xlabel='Führungsspiel, radial [mm]',
          ylabel='Höchste Kugelkraft [kN]')
    a.set_title('Höchste Kugelkraft über dem Führungsspiel', loc='left',
                fontsize=12)
    teile = (('spindel', 'Spindel', BLAU), ('kolben', 'Kolben', ORANGE),
             ('kugeln', 'Kugeln (Hertz)', TUERKIS))
    for y, (e, t) in enumerate(((zahn, 'Zahnkraft'), (axial, 'Kraft mittig'))):
        x0 = 0
        for k, name, c in teile:
            w = e['energie_J'][k]
            b.barh(y, w, left=x0, color=c, height=0.5, ec='white', lw=2,
                   label=name if y == 0 else None)
            b.text(x0+w/2, y+0.33, ('%.1f' % w).replace('.', ','),
                   ha='center', fontsize=10)
            x0 += w
        b.text(x0+0.2, y, ('Σ %.1f J' % x0).replace('.', ','), va='center')
    b.set_yticks([0, 1], ['Zahnkraft', 'Kraft mittig'])
    b.set(xlabel='Elastische Energie [J]', ylim=(-0.5, 2.1), xlim=(0, 16.5))
    b.legend(frameon=False, ncol=3, loc='upper left', fontsize=10)
    b.set_title('Wo die elastische Energie steckt', loc='left', fontsize=12)
    a.xaxis.set_major_formatter(lambda v, _: ('%.2f' % v).replace('.', ','))
    f.savefig(datei)
    plt.close(f)


def main():
    o = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HIER, 'ergebnisse')
    ziel = os.path.join(HIER, 'bilder')
    os.makedirs(ziel, exist_ok=True)
    axial, zahn = (json.load(open(os.path.join(o, 'kgt_%s_grob.json' % l)))
                   for l in ('axial', 'zahn'))
    bild_modell(os.path.join(ziel, 'bild1_modell.png'))
    s = [0.0, 0.025, 0.05, 0.075, 0.1, 0.125, 0.15]
    erg = []
    for w in s:
        m = baue(Parameter(lastfall='zahn', fuehrung_spiel=w))
        u = loese(m)
        erg.append(werte_aus(m, u, m['freac']))
        print('Spiel %.3f mm: Q_max %.3f kN' % (w, erg[-1]['Q_max_kN']))
    bild_last(axial, zahn, erg[4], os.path.join(ziel, 'bild2_last.png'))
    bild_spiel_energie(s, [e['Q_max_kN'] for e in erg], axial, zahn,
                       os.path.join(ziel, 'bild3_spiel_energie.png'))


if __name__ == '__main__':
    main()
