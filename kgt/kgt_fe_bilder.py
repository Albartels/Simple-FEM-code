#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# FE-Bilder (Vergleichsspannung, Verschiebung, Kugelkraefte) auf dem
# verformten Netz. Eigener kleiner Renderer mit Tiefenpuffer, ohne vtk.
#
# Aufruf: python kgt/kgt_fe_bilder.py [Ergebnisordner] [Lenkwinkel]
###############################################################################

import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from kgt_modell import HIER, kugelkraefte
from kgt_verzahnung import SEITEN, Verzahnung, baue, spannung

FAKTOR = 50.0


class Szene:
    def __init__(s, blick, oben=(1, 0, 0), breite=1500, hoehe=1050):
        f = np.array(blick, float)
        f /= np.linalg.norm(f)
        r = np.cross(f, oben)
        r /= np.linalg.norm(r)
        s.R = np.array([r, np.cross(r, f), f])       # rechts, oben, Tiefe
        s.b, s.h, s.teile = breite, hoehe, []

    def dreiecke(s, P, farbe, kante=None):
        # P [n,3,3], farbe [n,3,3]; kante [n,3]: Seite i-(i+1) zeichnen
        s.teile.append((P@s.R.T, farbe, np.zeros((len(P), 3), bool)
                        if kante is None else kante))

    def netz(s, X, F, farbe, kanten=True):
        # Vierecke mit Knotenfarben, je zwei Dreiecke
        T = np.concatenate([F[:, [0, 1, 2]], F[:, [2, 3, 0]]])
        k = np.tile([kanten, kanten, False], (len(T), 1))
        s.dreiecke(X[T], farbe[T], k)

    def kugel(s, m, r, farbe):
        a, b = np.meshgrid(np.linspace(0, 2*np.pi, 25), np.linspace(0, np.pi, 13))
        G = np.stack([np.cos(a)*np.sin(b), np.sin(a)*np.sin(b), np.cos(b)], -1)
        q = np.stack([G[:-1, :-1], G[1:, :-1], G[1:, 1:], G[:-1, 1:]], 2)
        q = q.reshape(-1, 4, 3)
        P = m+r*np.concatenate([q[:, [0, 1, 2]], q[:, [2, 3, 0]]])
        s.dreiecke(P, np.broadcast_to(farbe, P.shape))

    def bild(s, rand=0.03):
        A = np.concatenate([t[0].reshape(-1, 3) for t in s.teile])
        lo, hi = A.min(0), A.max(0)
        m = (1-2*rand)*min(s.b/(hi[0]-lo[0]), s.h/(hi[1]-lo[1]))
        s.massstab = m
        mi = (lo+hi)/2
        Z = np.full((s.h, s.b), np.inf)
        C = np.ones((s.h, s.b, 3))
        licht = np.array([-0.35, 0.55, -0.76])
        licht /= np.linalg.norm(licht)
        for P, F, K in s.teile:
            x = s.b/2+(P[..., 0]-mi[0])*m
            y = s.h/2-(P[..., 1]-mi[1])*m
            n = np.cross(P[:, 1]-P[:, 0], P[:, 2]-P[:, 0])
            n /= np.maximum(np.linalg.norm(n, axis=1), 1e-30)[:, None]
            hell = 0.62+0.38*np.abs(n@licht)
            for i in range(len(P)):
                xa, ya = x[i], y[i]
                D = (xa[1]-xa[0])*(ya[2]-ya[0])-(xa[2]-xa[0])*(ya[1]-ya[0])
                if abs(D) < 1e-9:
                    continue
                i0, i1 = max(int(xa.min()), 0), min(int(xa.max())+2, s.b)
                j0, j1 = max(int(ya.min()), 0), min(int(ya.max())+2, s.h)
                gx, gy = np.meshgrid(np.arange(i0, i1), np.arange(j0, j1))
                w1 = ((gx-xa[0])*(ya[2]-ya[0])-(xa[2]-xa[0])*(gy-ya[0]))/D
                w2 = ((xa[1]-xa[0])*(gy-ya[0])-(gx-xa[0])*(ya[1]-ya[0]))/D
                w = np.stack([1-w1-w2, w1, w2], -1)
                z = w@P[i, :, 2]
                ok = (w >= -1e-6).all(-1) & (z < Z[j0:j1, i0:i1])
                if not ok.any():
                    continue
                c = (w@F[i])*hell[i]
                for k in range(3):
                    if K[i, k]:
                        l = np.hypot(xa[k]-xa[(k+1) % 3], ya[k]-ya[(k+1) % 3])
                        c[w[..., (k+2) % 3]*abs(D)/max(l, 1e-9) < 0.8] *= 0.62
                Z[j0:j1, i0:i1][ok] = z[ok]
                C[j0:j1, i0:i1][ok] = np.clip(c[ok], 0, 1)
        return C


def haut(E):
    # Aussenflaechen: Seiten, die nur zu einem Element gehoeren
    F = np.concatenate([E[:, k] for k in SEITEN.values()])
    _, i, n = np.unique(np.sort(F, 1), axis=0, return_index=True,
                        return_counts=True)
    return F[i[n == 1]]


def mises(X, E, u, e_modul, nu):
    # Vergleichsspannung, an den Knoten gemittelt
    s = spannung(X, E, u, e_modul, nu)
    S, n = np.zeros((len(X), 6)), np.zeros(len(X))
    np.add.at(S, E, s)
    np.add.at(n, E, 1)
    S /= np.maximum(n, 1)[:, None]
    a, b, c, d, e, f = S.T
    return np.sqrt(0.5*((a-b)**2+(b-c)**2+(c-a)**2)+3*(d*d+e*e+f*f))


def speichere(sz, datei, titel, cmap, grenze, einheit, fuss, ueber='neither'):
    C = sz.bild()
    f = plt.figure(figsize=(10, 7.4))
    a = f.add_axes([0.01, 0.06, 0.86, 0.86])
    a.imshow(C, interpolation='antialiased')
    a.set_axis_off()
    sm = plt.cm.ScalarMappable(matplotlib.colors.Normalize(*grenze), cmap)
    f.colorbar(sm, cax=f.add_axes([0.89, 0.2, 0.02, 0.58]), label=einheit,
               extend=ueber)
    f.text(0.02, 0.945, titel, fontsize=14)
    f.text(0.02, 0.025, fuss, fontsize=10, color='#555555')
    f.savefig(datei, dpi=150)
    plt.close(f)


def main():
    o = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HIER, 'ergebnisse')
    w = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
    p = Verzahnung(lenkwinkel=w, fuehrung='bohrung', axiallager_c=2500.0,
                   rille='bogen')
    m = baue(p)
    name = 'verzahnung_%g_grob_gehaeuse0.062_lager2500_bogen0.52' % w
    u = np.load(os.path.join(o, name+'_u.npy'))
    X = m['X']
    V = X+FAKTOR*u
    ziel = os.path.join(HIER, 'bilder', 'fe_%g_' % w)
    fuss = 'Lenkwinkel %g°, 166 kN, Verformung %g-fach überhöht' % (w, FAKTOR)
    teile = {k: m[k] for k in ('Es', 'Ek', 'Ew', 'Eg')}
    sig = {k: mises(X, E, u, *((p.gehaeuse_e, p.gehaeuse_nu) if k == 'Eg'
                               else (p.e_modul, p.nu)))
           for k, E in teile.items()}
    for k in sig:
        print(k, 'Mises max %.0f, 99 %%-Wert %.0f MPa' % (
            sig[k].max(), np.percentile(sig[k][np.unique(teile[k])], 99)))
    halb = {k: E[X[E].mean(1)[:, 1] > 0] for k, E in teile.items()}
    # ohne das sehr dunkle Ende der Farbtafel, damit das Netz sichtbar bleibt
    turbo = matplotlib.colors.ListedColormap(
        plt.cm.turbo(np.linspace(0.09, 0.97, 256)))
    farbe = lambda v, c, a, b: np.asarray(
        c(np.clip((v-a)/(b-a), 0, 1)))[..., :3]
    schnitt = (0.25, 1, -0.18)

    # 1) Schnitt durch das Gesamtmodell, Vergleichsspannung
    s = Szene(schnitt)
    for k in halb:
        s.netz(V, haut(halb[k]), farbe(sig[k], turbo, 0, 300))
    speichere(s, ziel+'1_schnitt_mises.png', 'Schnitt durch das Gesamtmodell: '
              'Vergleichsspannung', turbo, (0, 300), 'von Mises [MPa]', fuss,
              'max')
    # 2) Schnitt, axiale Verschiebung
    s = Szene(schnitt)
    uz = 1e3*u[:, 2]
    g = np.ceil(np.percentile(np.abs(uz[np.unique(np.concatenate(
        [E.ravel() for E in halb.values()]))]), 99.5)/50)*50
    for k in halb:
        s.netz(V, haut(halb[k]), farbe(uz, plt.cm.RdBu_r, -g, g))
    speichere(s, ziel+'2_schnitt_uz.png', 'Schnitt durch das Gesamtmodell: '
              'Verschiebung in Spindelrichtung', plt.cm.RdBu_r, (-g, g),
              'u_z [µm]', fuss, 'both')
    # 3) Kolben und Segmentwelle einzeln
    s = Szene((-0.75, 0.45, -0.5))
    s.netz(V, haut(m['Ek']), farbe(sig['Ek'], turbo, 0, 300))
    speichere(s, ziel+'3_kolben.png', 'Kolben: Vergleichsspannung', turbo,
              (0, 300), 'von Mises [MPa]', fuss, 'max')
    s = Szene((0.75, 0.5, 0.45))
    s.netz(V, haut(m['Ew']), farbe(sig['Ew'], turbo, 0, 300))
    speichere(s, ziel+'4_segmentwelle.png', 'Segmentwelle von der Zahnseite: '
              'Vergleichsspannung', turbo, (0, 300), 'von Mises [MPa]', fuss,
              'max')
    # 5) Spindel mit Kugeln, Farbe der Kugeln = Kugelkraft
    k = kugelkraefte(m, u)
    n = m['kg']['n']
    Q = k['Q'][:n]/1e3
    s = Szene((-0.25, 1, -0.3), hoehe=700)
    mitte = p.stellung
    E = m['Es'][np.abs(X[m['Es']].mean(1)[:, 2]-mitte) < 75]
    s.netz(V, haut(E), np.full((len(X), 3), 0.82))
    for i in range(n):
        ab = m['federn'][i]
        s.kugel(m['kg']['M'][i]+FAKTOR*u[ab].mean(0), p.kugel_d/2,
                farbe(Q[i], turbo, 1, 6.5))
    speichere(s, ziel+'5_kugeln.png', 'Spindel mit 67 Kugeln: Kugelkraft',
              turbo, (1, 6.5), 'Kugelkraft [kN]', fuss)
    # 6) Gehaeuse
    s = Szene((-0.5, 0.75, -0.45))
    ge = 1e3*np.linalg.norm(u, axis=1)
    g = np.ceil(ge[np.unique(m['Eg'])].max()/20)*20
    s.netz(V, haut(m['Eg']), farbe(ge, turbo, 0, g))
    speichere(s, ziel+'6_gehaeuse.png', 'Vereinfachtes Gehäuse: Verschiebung',
              turbo, (0, g), 'Betrag [µm]', fuss)


if __name__ == '__main__':
    main()
