#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Kontaktdruck des Kolbens auf der Innenwand der Gehaeusebohrung
#
# p = N/A: Kraft N der Spaltfeder durch die Flaeche A, die zu ihrem Knoten am
# Kolbenmantel gehoert (je ein Viertel der angrenzenden Vierecke).
#
# Aufruf: python kgt/kgt_bohrung_druck.py [Ergebnisordner]
# Noetig sind die Ergebnisse fuer 0 und 45 Grad mit --fuehrung bohrung
# --axiallager_c 2500 --rille bogen
###############################################################################

import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from kgt_bilder import gitter
from kgt_fe_bilder import Szene, haut, speichere
from kgt_modell import HIER
from kgt_verzahnung import Verzahnung, baue

GRENZE = 60.0
KARTE = matplotlib.colors.LinearSegmentedColormap.from_list(
    'druck', ['#e4e4e4', '#ffe08a', '#fb9a3c', '#d7301f', '#67000d'])


def druck(m, N):
    # Flaechen des Kolbenmantels und Druck an allen Knoten
    p, X = m['p'], m['X']
    F = haut(m['Ek'])
    F = F[(np.abs(np.hypot(X[F, 0], X[F, 1])-p.kolben_d/2) < 1e-5).all(1)]
    P = X[F]
    a = 0.5*np.linalg.norm(np.cross(P[:, 2]-P[:, 0], P[:, 3]-P[:, 1]), axis=1)
    A = np.zeros(len(X))
    np.add.at(A, F, a[:, None]/4)
    q = np.zeros(len(X))
    kn = m['spalt'][:, 1]
    q[kn] = np.asarray(N)/A[kn]
    return F, q, A


def kennwerte(m, N, q, A):
    kn = m['spalt'][:, 1]
    X, N = m['X'], np.asarray(N)
    z = X[kn, 2]-m['p'].stellung
    phi = np.degrees(np.arctan2(X[kn, 1], X[kn, 0])) % 360
    aus = {}
    for name, w in (('minus z', z < 0), ('plus z', z > 0)):
        i = np.where(w)[0][q[kn[w]].argmax()]
        rand = w & (np.abs(z) > m['p'].kolben_l/2-20)
        tr = w & (q[kn] > 1.0)
        aus[name] = dict(
            p_max=q[kn[i]], phi=phi[i], z=X[kn[i], 2], kraft_kN=N[w].sum()/1e3,
            p_ende=q[kn[rand]].max(),
            p_20mm=max(N[rand & (np.abs(phi-v) < 1e-3)].sum()
                       / A[kn[rand & (np.abs(phi-v) < 1e-3)]].sum()
                       for v in phi[rand]),
            anteil_20mm=N[rand].sum()/N[w].sum(),
            p_mittel=N[tr].sum()/A[kn[tr]].sum(), flaeche_cm2=A[kn[tr]].sum()/100)
    return aus


def main():
    o = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HIER, 'ergebnisse')
    ziel = os.path.join(HIER, 'bilder')
    f, ax = plt.subplots(2, 1, figsize=(9, 10), layout='constrained')
    for a, w in zip(ax, (0, 45)):
        p = Verzahnung(lenkwinkel=float(w), fuehrung='bohrung',
                       axiallager_c=2500.0, rille='bogen')
        m = baue(p)
        X = m['X']
        e = json.load(open(os.path.join(
            o, 'verzahnung_%d_grob_gehaeuse0.062_lager2500_bogen0.52.json'
            % w)))
        N = e['bohrung']['N']
        F, q, A = druck(m, N)
        k = kennwerte(m, N, q, A)
        for name, v in k.items():
            print(w, name, {i: round(float(j), 2) for i, j in v.items()})

        # Abwicklung, Umfangswinkel -90 bis 270 Grad
        phi = np.degrees(np.arctan2(X[:, 1], X[:, 0]))
        ph = phi[F]
        ph = np.where(ph-ph[:, :1] > 180, ph-360, ph)
        ph = np.where(ph-ph[:, :1] < -180, ph+360, ph)
        ph += np.where(ph.mean(1) < -90, 360, 0)[:, None]
        T = np.arange(4*len(F)).reshape(-1, 4)
        T = np.concatenate([T[:, [0, 1, 2]], T[:, [2, 3, 0]]])
        b = a.tripcolor(X[F, 2].ravel(), ph.ravel(), T, q[F].ravel(),
                        shading='gouraud', cmap=KARTE, vmin=0, vmax=GRENZE)
        g = np.degrees(np.arcsin(p.fenster_y/(p.kolben_d/2)))
        a.add_patch(Rectangle((-p.fenster_z, -g), 2*p.fenster_z, 2*g,
                              fc='white', ec='#444444', lw=1.2, hatch='//',
                              alpha=0.9))
        a.text(0, 0, 'Öffnung zum Segment', ha='center', va='center',
               fontsize=11, bbox=dict(fc='white', ec='none', pad=3))
        for name, v in k.items():
            yb = v['phi']-360 if v['phi'] > 270 else v['phi']
            links = v['z'] > 0
            a.annotate('%.0f MPa' % v['p_max'], (v['z'], yb),
                       (-48 if links else 60, 26), fontsize=12,
                       textcoords='offset points', ha='center',
                       arrowprops=dict(arrowstyle='-', color='#333333'))
        a.set(xlim=(-196, 196), ylim=(-90, 270), yticks=range(-90, 271, 45),
              xlabel='Lage im Gehäuse z [mm]', ylabel='Umfang [°]')
        a.set_yticks(range(-90, 271, 90),
                     ['−90°\nHebelseite', '0°\nSegment', '90°\nRahmen',
                      '180°\ngegenüber\nSegment', '270°\nHebelseite'])
        a.set_title('Kontaktdruck auf der Bohrung, abgewickelt, '
                    'Lenkwinkel %d° (weiß: keine Kolbenfläche)' % w, loc='left', fontsize=13)
        f.colorbar(b, ax=a, extend='max', label='Kontaktdruck [MPa]')

        # raeumlich: Gehaeuse aufgeschnitten
        ge = m['Eg']
        ri = p.kolben_d/2+p.bohrung_spiel
        Y = X.copy()
        ma = np.unique(F)
        Y[ma, :2] *= (ri-0.4)/(p.kolben_d/2)
        grau = np.full((len(X), 3), 0.89)
        fa = KARTE(np.clip(q/GRENZE, 0, 1))[:, :3]
        for teil, vz, blick, oben, t in (
                ('unten', -1, (-1, 0.45, 0.45), (0, 1, 0),
                 'Bohrungshälfte gegenüber dem Segment'),
                ('oben', 1, (1, 0.45, -0.45), (0, 1, 0),
                 'Bohrungshälfte auf der Segmentseite')):
            s = Szene(blick, oben=oben)
            s.netz(X, haut(ge[vz*X[ge].mean(1)[:, 0] > 0]), grau)
            G = F[vz*X[F].mean(1)[:, 0] > 0]
            # ueber der Oeffnung liegt keine Bohrung
            c = X[G].mean(1)
            G = G[~((vz > 0) & (np.abs(c[:, 1]) < p.fenster_y)
                    & (np.abs(c[:, 2]) < p.fenster_z))]
            s.netz(Y, G, fa, kanten=False)
            speichere(s, os.path.join(ziel, 'druck_%d_%s.png' % (w, teil)),
                      'Kontaktdruck: %s' % t, KARTE, (0, GRENZE),
                      'Kontaktdruck [MPa]', 'Lenkwinkel %d°, 166 kN, Spiel '
                      '0,062 mm, unverformt gezeichnet' % w, 'max')
    f.savefig(os.path.join(ziel, 'druck_abwicklung.png'), dpi=130)


if __name__ == '__main__':
    main()
