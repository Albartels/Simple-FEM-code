#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Vereinfachtes Gehaeuse als Steifigkeitslager fuer den Kolben, nur Hexaeder.
#
# Alles liegt auf einem Zylinderraster (r, phi, z) um die Spindelachse:
#   - Rohr mit Wand t, Bohrung = Kolben + Spiel, Fenster fuer das Segment
#   - Segmentkammer: Waende der Dicke t um das Fenster und Dach
#   - zwei Boecke zum Rahmen auf der Seite +y, Anschraubebene y = y_rahmen
# Ohne Rippen, Deckel, Schrauben und Lagerbohrungen der Segmentwelle.
#
# Koordinaten wie kgt_verzahnung.py: x zur Segmentwelle, z = Spindelachse
###############################################################################

import numpy as np

from verzahnung_netz import GRAD, ausrichten, verschmelze


def linien(fest, d):
    # Rasterlinien: feste Stellen und dazwischen hoechstens Abstand d
    z = [fest[0]]
    for a, b in zip(fest[:-1], fest[1:]):
        n = max(1, int(np.ceil((b-a)/d-1e-9)))
        z += list(a+(b-a)*np.arange(1, n+1)/n)
    return np.array(z)


def gehaeuse(p):
    ri = p.kolben_d/2+p.bohrung_spiel
    t, ra = p.wand, p.kolben_d/2+p.wand
    zf, yf = p.fenster_z, p.fenster_y
    b0, b1 = p.bock_z
    L = p.gehaeuse_l/2
    halb = [0.0, zf, zf+t, b0, b1, L]
    z = linien([-q for q in halb[:0:-1]]+halb, p.el_gehaeuse)
    f0 = np.arcsin(yf/ra)/GRAD
    f1 = np.arcsin((yf+t)/ra)/GRAD
    # Boecke: Sektor um +y
    w = linien([-180.0, -f1, -f0, 0.0, f0, f1, 90.0, 150.0, 180.0],
               p.w_gehaeuse)
    phi = w[:-1]*GRAD                                 # -180 = 180
    mz, mf = 0.5*(z[1:]+z[:-1]), 0.5*(w[1:]+w[:-1])
    nf = len(phi)
    X, E = [], []

    def zellen(P, maske):
        # P[k, i, j]: Lagen k, Winkel i, z j; maske[i, j]
        o = sum(len(q) for q in X)
        nk, ni, nj = P.shape[:3]
        X.append(P.reshape(-1, 3))
        nr = lambda k, i, j: o+(k*ni+i % ni)*nj+j
        for k in range(nk-1):
            for i, j in zip(*np.where(maske)):
                E.append([nr(k, i, j), nr(k, i+1, j), nr(k, i+1, j+1),
                          nr(k, i, j+1), nr(k+1, i, j), nr(k+1, i+1, j),
                          nr(k+1, i+1, j+1), nr(k+1, i, j+1)])

    F, Z = np.meshgrid(phi, z, indexing='ij')
    zyl = lambda r: np.stack([r*np.cos(F), r*np.sin(F), Z], -1)
    # Rohr mit Fenster
    fenster = (np.abs(mf)[:, None] < f0) & (np.abs(mz)[None] < zf)
    k = p.n_wand
    zellen(np.array([zyl(ri+(ra-ri)*i/k) for i in range(k+1)]), ~fenster)
    # Kammerwaende: vom Rohr senkrecht nach oben (y, z fest)
    rand = (np.abs(mf)[:, None] < f1) & (np.abs(mz)[None] < zf+t)
    A = zyl(ra)
    oben = A.copy()
    oben[..., 0] = p.kammer_x-t
    m = p.n_kammer
    zellen(np.array([A+(oben-A)*i/m for i in range(m+1)]), rand & ~fenster)
    dach = oben.copy()
    dach[..., 0] = p.kammer_x
    zellen(np.array([oben, dach]), rand)
    # Boecke zur Anschraubebene
    sek = (mf > 30) & (mf < 150)
    B = A.copy()
    B[..., 0] = 120.0*np.clip((90-F/GRAD)/60, -1, 1)
    B[..., 1] = p.y_rahmen
    m = p.n_bock
    zellen(np.array([A+(B-A)*i/m for i in range(m+1)]), sek[:, None]
           & (np.abs(mz)[None] > b0) & (np.abs(mz)[None] < b1))

    X, E = verschmelze(np.vstack(X), np.array(E))
    frei, inv = np.unique(E, return_inverse=True)     # unbenutzte Knoten weg
    X, E = X[frei], inv.reshape(E.shape)
    E = ausrichten(X, E)
    r = np.hypot(X[:, 0], X[:, 1])
    bohrung = np.where((np.abs(r-ri) < 1e-6))[0]
    rahmen = np.where(np.abs(X[:, 1]-p.y_rahmen) < 1e-6)[0]
    return dict(X=X, E=E, bohrung=bohrung, rahmen=rahmen, ri=ri)
