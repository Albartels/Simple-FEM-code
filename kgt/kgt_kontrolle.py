#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Unabhaengige Kontrollrechnung zum KGT-Modell mit duenn besetzten Matrizen.
# Verwendet das Netz aus kgt_modell.py, aber weder Elemente, Kopplungen noch
# Loeser des Simple-FEM-code. Gedacht fuer Kontrolle und Netzstudien.
#
# Struktur linear, nur die Federn sind nichtlinear: K0 (mit konstanten
# Hilfsfedern D0) wird einmal faktorisiert, Newton laeuft nur ueber die
# Einfederungen d:   d = d_f - S (Q(d) - D0 d),   S = B K0^-1 B^T
#
# Aufruf:  python kgt/kgt_kontrolle.py --lastfall zahn --netz mittel
###############################################################################

import argparse
import json
import os
import time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from kgt_modell import (Parameter, NETZE, HIER, baue, pruefe, werte_aus,
                        hex_steifigkeit, drucke)


def kreuz(r):
    return np.array([[0, -r[2], r[1]], [r[2], 0, -r[0]], [-r[1], r[0], 0.]])


def rbe3(X, XR, fl):
    # Gewichte der Koppelknoten: u_R = sum_i C_i u_i (3x3-Bloecke)
    n = len(fl)
    c = X[fl].mean(0)
    r = X[fl]-c
    J = sum(np.dot(q, q)*np.eye(3)-np.outer(q, q) for q in r)
    Ji = np.linalg.pinv(J, rcond=1e-10)
    return [np.eye(3)/n-kreuz(XR-c)@Ji@kreuz(q) for q in r]


def loese(m, D0=1.0e5):
    p, X = m['p'], m['X']
    if p.rille != 'fest':
        raise ValueError('Kontrollrechnung nur fuer rille = fest')
    nref = len(m['ref'])
    N = 3*(len(X)-nref)                     # Referenzknoten stehen am Ende
    I, J, V = [], [], []
    for E in (m['Es'], m['Ek']):
        K = hex_steifigkeit(X[E], p.e_modul, p.nu)
        g = (3*E[:, :, None]+np.arange(3)).reshape(len(E), 24)
        I.append(np.repeat(g, 24, axis=1).ravel())
        J.append(np.tile(g, (1, 24)).ravel())
        V.append(K.ravel())
    K = sp.csc_matrix((np.concatenate(V), (np.concatenate(I),
                                           np.concatenate(J))), shape=(N, N))
    # Referenzknoten durch Koppelknoten ausdruecken
    zeile = {}
    for r, fl in zip(m['ref'], m['flecke']):
        zeile[r] = (np.concatenate([3*k+np.arange(3) for k in fl]),
                    np.hstack(rbe3(X, X[r], fl)))
    f = np.zeros(N)
    for k, a, w in m['lasten']:
        if k in zeile:
            f[zeile[k][0]] += w*zeile[k][1][a-1]
        else:
            f[3*k+a-1] += w
    u0 = np.zeros(N)                        # vorgegebene Verschiebungen
    u0[3*m['band']] = m['band_ux']
    fr = K@u0                               # Lastanteil daraus
    f -= fr
    nf = len(m['federn'])
    B = sp.lil_matrix((nf, N))              # d = B u (Druck positiv)
    for i, (a, b) in enumerate(m['federn']):
        t = (X[b]-X[a])/np.linalg.norm(X[b]-X[a])
        B[i, zeile[a][0]] = t@zeile[a][1]
        B[i, zeile[b][0]] = -t@zeile[b][1]
    B = B.tocsr()
    fest = np.r_[(3*m['enden'][:, None]+np.arange(3)).ravel(),
                 (3*m['band'][:, None]+np.arange(2)).ravel()]
    frei = np.setdiff1d(np.arange(N), fest)
    Bf = B[:, frei].tocsc()
    K0 = (K[frei][:, frei]+D0*(Bf.T@Bf)).tocsc()
    lu = splu(K0, permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.0,
              options=dict(SymmetricMode=True))
    uf = lu.solve(f[frei])
    W = lu.solve(Bf.T.toarray())
    d0 = B@u0
    S, df = Bf@W, Bf@uf+d0
    # Hilfsfedern wirken nur auf den Anteil der freien Knoten
    df = df+S@(D0*(-d0))
    d = np.full(nf, 0.03)
    for it in range(200):
        x = np.maximum(d+p.delta_0, 0)
        g = d-df+S@(p.hertz_k*x**1.5-D0*d)
        if np.abs(g).max() < 1e-12:
            break
        dd = -np.linalg.solve(np.eye(nf)+S*(1.5*p.hertz_k*np.sqrt(x)-D0), g)
        s = 1.0                              # Schrittweite halbieren
        while s > 1e-4:
            y = np.maximum(d+s*dd+p.delta_0, 0)
            gn = d+s*dd-df+S@(p.hertz_k*y**1.5-D0*(d+s*dd))
            if np.linalg.norm(gn) < np.linalg.norm(g):
                break
            s /= 2
        d = d+s*dd
    else:
        raise RuntimeError('keine Konvergenz der Federkraefte')
    q = p.hertz_k*np.maximum(d+p.delta_0, 0)**1.5
    u = np.zeros(N)
    u[frei] = uf-W@(q-D0*(d-d0))
    u += u0
    # Fuehrungskraefte je Band (Kraft auf den Kolben)
    R = K@u+B.T@q-(f+fr)
    m['freac'] = R
    U = np.zeros((len(X), 3))
    U[:N//3] = u.reshape(-1, 3)
    for r, (gd, C) in zeile.items():
        U[r] = C@u[gd]
    return U


def main():
    a = argparse.ArgumentParser(description='Kontrollrechnung, duenn besetzt')
    a.add_argument('--netz', choices=list(NETZE), default='mittel')
    a.add_argument('--lastfall', default='axial')
    a.add_argument('--stellung', type=float, default=49.0)
    a.add_argument('--einflussradius', type=float, default=8.0)
    a.add_argument('--fuehrung_spiel', type=float, default=0.0)
    a.add_argument('--ordner', default=os.path.join(HIER, 'ergebnisse'))
    a = a.parse_args()
    p = Parameter(**NETZE[a.netz], lastfall=a.lastfall, stellung=a.stellung,
                  einflussradius=a.einflussradius,
                  fuehrung_spiel=a.fuehrung_spiel)
    m = baue(p)
    info = pruefe(m)
    print(info)
    t = time.time()
    u = loese(m)
    e = werte_aus(m, u, m['freac'])
    print('Rechenzeit %.0f s' % (time.time()-t))
    drucke(e)
    e['modell'] = info
    os.makedirs(a.ordner, exist_ok=True)
    name = 'kontrolle_%s_%s_r%g_s%g.json' % (
        a.lastfall, a.netz, a.einflussradius, a.fuehrung_spiel)
    with open(os.path.join(a.ordner, name), 'w') as f:
        json.dump(e, f, indent=1)


if __name__ == '__main__':
    main()
