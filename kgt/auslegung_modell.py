#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Schnelles Rechenmodell des Lenkgetriebes fuer Auslegung und Optimierung
# (rund 1 s je Variante statt 10 min im FE-Gesamtmodell).
#
#  1 kraefte        Spindelmoment -> Kolbenkraft, Trennkraft, Segmentmoment
#  2 eingriff       tragende Zaehne, Kontaktpunkt, Kruemmung ueber dem Winkel
#  3 kugelkraefte   Gleichgewicht: Kolben starr, Spindel als Balken, Kugeln mit
#                   freiem Druckwinkel, Bohrung mit Spiel und der
#                   Nachgiebigkeit des FE-Gehaeusenetzes
#  4 zahnfuss       ebenes FE-Modell (8-Knoten-Elemente) der Zahnfuesse
#  5 bewerte        alle Nachweise als Auslastung vorhanden/zulaessig
#
# Abgleich mit dem FE-Gesamtmodell: kgt/README.md, Teil 6
###############################################################################

from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

import kgt_mbs
from gehaeuse_netz import gehaeuse
from kgt_modell import flecken, hex_steifigkeit, kugeln
from kgt_verzahnung import Verzahnung
from scipy.spatial import cKDTree
from verzahnung_netz import (GRAD, kolben, kolben_profil, kolbenweg, segment_profil,
                             segmentflanke, waelzradius)


@dataclass
class Auslegung:
    # --- Belastung
    spindelmoment: float = 500.0      # Nm
    eta_kgt: float = 0.9
    # --- Uebersetzung und Kugelgewinde
    i_mitte: float = 22.8
    i_ende: float = 23.5
    winkel_max: float = 45.0          # Grad
    steigung: float = 17.0
    gaenge: float = 5.0
    kugel_d: float = 10.5
    d_pw: float = 45.0
    schmiegung: float = 0.52
    # --- Verzahnung
    modul: float = 12.0
    alpha: float = 19.0
    x_profil: float = 0.71
    breite: float = 115.0
    wand_rille: float = 8.28          # Zahngrund Kolben bis Kugelbohrung
    # --- Kolben, Gehaeuse, Lager
    kolben_d: float = 170.0
    kolben_l: float = 274.0
    bohrung_spiel: float = 0.040      # radial
    wand: float = 11.0
    axiallager_c: float = 2500.0      # N/um je Lager
    # --- Segmentwelle
    welle_d: float = 85.0
    hals_d: float = 77.0              # an der Hebelseite
    hebel_l: float = 220.0
    # --- Annahmen des schnellen Modells
    k_breite: float = 1.9             # Linienlast Spitze/Mittel, aus FE
    # Grad: so viel frueher traegt der Nachbarzahn durch die Verformung mit
    voreilung: float = 2.6
    k_fuehrung: float = 0.82          # Pressung Kolbenende FE/schnell
    k_fuss: float = 1.1               # Lastueberhoehung Zahnfuss
    # Kugelkraft mit elastischem/starrem Kolben, nur fuer die schnelle Suche;
    # die Optimierung passt beide Werte laufend an
    k_kugel_mitte: float = 1.20
    k_kugel_ende: float = 1.03
    k_modell: float = 1.03            # mittlerer Abstand zum FE-Gesamtmodell
    # --- Grenzwerte
    kugel_s0: float = 1.5             # geforderte statische Sicherheit
    kugel_grenze: float = 6.88        # kN bei S0 = 1 und Kugel 10,5 mm
    flanke_zul: float = 2400.0        # MPa
    fuss_zul: float = 500.0           # MPa Zug
    welle_zul: float = 425.0          # MPa Vergleichsspannung am Hals
    fuehrung_zul: float = 40.0        # MPa, Mittel ueber 25 mm am Kolbenende


# -------------------------------------------------------------- 1) Kraefte
def kraefte(a):
    F = 2*np.pi*a.eta_kgt*a.spindelmoment*1e3/a.steigung
    r = a.i_mitte*a.steigung/2/np.pi
    return dict(F=F, Fr=F*np.tan(a.alpha*GRAD), Fn=F/np.cos(a.alpha*GRAD),
                moment=F*waelzradius(a, a.winkel_max*GRAD), r=r)


def fe_parameter(a, lenkwinkel=0.0):
    """Abhaengige Masse und Uebergabe an das FE-Gesamtmodell. Die Zahnmasse
    wachsen mit dem Modul und treffen bei m = 12 die 17-mm-Variante."""
    m, r = a.modul, a.i_mitte*a.steigung/2/np.pi
    bohrung = a.d_pw+a.kugel_d
    tiefe = 0.93*m
    xb = bohrung/2+a.wand_rille+tiefe             # Bezugslinie im Kolben
    achse = round(xb+a.x_profil*m+r, 3)
    bezug = r+a.x_profil*m
    dl = (a.kolben_l-274.0)/2
    k = [(1/kgt_mbs.hertz_konstante(p, s))**(2/3) for p in
         (a_als_p(a), a_als_p(Auslegung())) for s in (False, True)]
    return Verzahnung(
        lenkwinkel=lenkwinkel, kraft=round(kraefte(a)['F'], -1),
        steigung=a.steigung, gaenge=a.gaenge, kugel_d=a.kugel_d, d_pw=a.d_pw,
        schmiegung=a.schmiegung, rille='bogen',
        hertz_k=round(335000.0*((k[0]+k[1])/(k[2]+k[3]))**-1.5, -2),
        kern_d=a.d_pw-a.kugel_d, bohrung_d=bohrung, i_mitte=a.i_mitte,
        i_ende=a.i_ende, alpha=a.alpha, modul=m, x_profil=a.x_profil,
        breite=a.breite, achsabstand=achse,
        kopfkreis_r=round(bezug+0.73*m, 2), fusskreis_r=round(bezug-1.26*m, 2),
        fussradius=round(0.4533*m, 2), luecke_tiefe=round(tiefe, 2),
        luecke_radius=round(0.375*m, 2), freiraum_x=round(xb+0.5675*m, 2),
        x_schnitt=round(bohrung/2+4.25, 2), kolben_d=a.kolben_d,
        kolben_l=a.kolben_l, lagermitte=218.2+dl, gehaeuse_l=392.0+2*dl,
        bock_z=(122.5+dl, 183.5+dl), kammer_x=round(achse+94.6, 1),
        wand=a.wand, bohrung_spiel=a.bohrung_spiel, fuehrung='bohrung',
        fuehrung_l=a.kolben_l-39.0, axiallager_c=a.axiallager_c,
        welle_d=a.welle_d, hals_d=a.hals_d, hebel_l=a.hebel_l)


def a_als_p(a):
    return Verzahnung(kugel_d=a.kugel_d, d_pw=a.d_pw)


# ------------------------------------------------------------- 2) Eingriff
def eingriff(p, winkel):
    """Tragende Zaehne je Winkel [rad]: Kontaktpunkt im Raum und Kruemmung."""
    aus = [[] for _ in winkel]
    for zahn in (-1, 0, 1):
        _, fl, w, rho = segmentflanke(p, zahn, -1)
        o = np.argsort(w)
        s = np.r_[0, np.cumsum(np.hypot(*np.diff(fl, axis=0).T))]
        for i, f in enumerate(winkel):
            if not w.min() < f < w.max():
                continue
            t = np.interp(f, w[o], s[o]/s[-1])
            if not 0.03 < t < 0.97:
                continue
            q = np.array([np.interp(f, w[o], fl[o, j]) for j in (0, 1)])
            v = -q[0]*np.sin(f)+q[1]*np.cos(f)
            aus[i].append(dict(zahn=zahn, rho=np.interp(f, w[o], rho[o]),
                               x=p.achsabstand-v, radius=np.hypot(*q),
                               z=q[0]*np.cos(f)+q[1]*np.sin(f)))
    return aus


# --------------------------------------------------------- 3) Kugelkraefte
@lru_cache(maxsize=64)
def gehaeuse_nachgiebigkeit(schluessel):
    """Radiale Nachgiebigkeit der Bohrung: Verschiebung an jedem Knoten je
    Einheitskraft, Rahmenflaeche fest. Raster (z, phi)."""
    p = Verzahnung(**dict(schluessel))
    g = gehaeuse(p)
    X, E = g['X'], g['E']
    Ke = hex_steifigkeit(X[E], p.gehaeuse_e, p.gehaeuse_nu)
    d = (3*E[:, :, None]+np.arange(3)).reshape(len(E), 24)
    K = sp.coo_matrix((Ke.ravel(), (np.repeat(d, 24, 1).ravel(),
                                    np.tile(d, (1, 24)).ravel())),
                      shape=(3*len(X),)*2).tocsc()
    frei = np.setdiff1d(np.arange(3*len(X)),
                        (3*g['rahmen'][:, None]+np.arange(3)).ravel())
    b = g['bohrung']
    n = X[b, :2]/np.hypot(X[b, 0], X[b, 1])[:, None]
    m = len(b)
    B = sp.coo_matrix((n.ravel(), ((3*b[:, None]+np.arange(2)).ravel(),
                                   np.repeat(np.arange(m), 2))),
                      shape=(3*len(X), m)).tocsr()[frei]
    lu = splu(K[frei][:, frei], permc_spec='COLAMD')
    C = B.T@lu.solve(B.toarray())
    phi = np.round(np.degrees(np.arctan2(X[b, 1], X[b, 0])), 6)
    phi[phi <= -180+1e-6] = 180.0
    return X[b, 2], phi, 0.5*(C+C.T)


def fuehrungspunkte(p):
    # Punkte am Kolbenmantel mit den Winkeln des Gehaeusenetzes; die
    # Nachgiebigkeit wird in z linear zwischen den Bohrungsknoten interpoliert
    key = tuple((k, getattr(p, k)) for k in (
        'kolben_d', 'wand', 'gehaeuse_l', 'bock_z'))
    # die Hoehe der Segmentkammer ist fuer die Bohrung unwichtig
    key += (('kammer_x', 10.0*round(p.kammer_x/10)),)
    zb, fb, C = gehaeuse_nachgiebigkeit(key)
    L = p.kolben_l/2
    r = np.array([0, 7, 19, 33, 48, 64, 82, 100])
    zr = np.r_[-L+r, 0.0, (L-r)[::-1]]
    W, z, f, breite = [], [], [], []
    lang = np.gradient(zr)
    lang[[0, -1]] = (zr[1]-zr[0])/2
    for w in np.unique(fb):
        i = np.where(fb == w)[0]
        i = i[np.argsort(zb[i])]
        for q, l in zip(zr, lang):
            grenze = 52.0 if abs(q) < 105 else \
                np.degrees(np.arccos(p.x_flach/(p.kolben_d/2)))
            zw = q+p.stellung
            if abs(w) < grenze or not zb[i[0]] <= zw <= zb[i[-1]]:
                continue
            k = int(np.clip(np.searchsorted(zb[i], zw), 1, len(i)-1))
            if zb[i[k]]-zb[i[k-1]] > 1.5*p.el_gehaeuse:      # im Fenster
                continue
            t = (zw-zb[i[k-1]])/(zb[i[k]]-zb[i[k-1]])
            zeile = np.zeros(len(zb))
            zeile[i[k-1]], zeile[i[k]] = 1-t, t
            W.append(zeile)
            z.append(q)
            f.append(w*GRAD)
            breite.append(l)
    W = np.array(W)
    return np.array(z), np.array(f), np.array(breite), W@C@W.T


@lru_cache(maxsize=4)
def kolben_zerlegt(schluessel):
    # Steifigkeit des 3D-Kolbennetzes, statisch bestimmt gehalten
    p = Verzahnung(**dict(schluessel))
    k = kolben(p, 0.0)
    X, E = k['X'], k['E']
    Ke = hex_steifigkeit(X[E], p.e_modul, p.nu)
    d = (3*E[:, :, None]+np.arange(3)).reshape(len(E), 24)
    K = sp.coo_matrix((Ke.ravel(), (np.repeat(d, 24, 1).ravel(),
                                    np.tile(d, (1, 24)).ravel())),
                      shape=(3*len(X),)*2).tocsc()
    # drei Knoten halten die sechs Starrkoerperbewegungen; im Gleichgewicht
    # sind die Auflagerkraefte null
    i = [np.argmin(np.linalg.norm(X-q, axis=1)) for q in
         ([-85.0, 0, 0], [0, 85.0, 0], [-85.0, 0, p.kolben_l/2])]
    halt = [3*i[0], 3*i[0]+1, 3*i[0]+2, 3*i[1], 3*i[1]+2, 3*i[2]+1]
    frei = np.setdiff1d(np.arange(3*len(X)), halt)
    return k, frei, splu(K[frei][:, frei], permc_spec='COLAMD')


def kolben_elastisch(p, zahn, x_kontakt, zf, ff):
    """Nachgiebigkeit des Kolbens zwischen Kugelpunkten (er, b je Flanke),
    Fuehrungspunkten (radial) und der Zahnkraft."""
    key = tuple((n, getattr(p, n)) for n in (
        'steigung', 'modul', 'alpha', 'x_profil', 'achsabstand',
        'luecke_tiefe', 'luecke_radius', 'freiraum_x', 'x_schnitt',
        'bohrung_d', 'kolben_d', 'kolben_l', 'fuehrung_l', 'i_mitte',
        'i_ende'))
    k, frei, lu = kolben_zerlegt(key)
    X = k['X']
    r = np.hypot(X[:, 0], X[:, 1])
    nr = np.arange(len(X))
    bohrung = nr[np.abs(r-p.bohrung_d/2) < 1e-6]
    mantel = nr[np.abs(r-p.kolben_d/2) < 1e-5]
    kg = kugeln(p)
    z0 = np.array([0, 0, p.stellung])
    zeile, wert, spalte, m = [], [], [], 0

    def spalten(kn, richtung):
        nonlocal m
        g = 1.0/len(kn)
        for j in range(3):
            if abs(richtung[j]) > 1e-12:
                zeile.extend(3*np.asarray(kn)+j)
                wert.extend([g*richtung[j]]*len(kn))
                spalte.extend([m]*len(kn))
        m += 1
    for (_, kb) in kg['federn']:
        for i, f in enumerate(flecken(X, bohrung, kb-z0, p.einflussradius)):
            spalten(f, kg['er'][i])
            spalten(f, kg['b'][i])
    P = np.column_stack([p.kolben_d/2*np.cos(ff), p.kolben_d/2*np.sin(ff), zf])
    baum = cKDTree(X[mantel])
    for q, f in zip(P, ff):
        # naechster Knoten; der Kraftangriff liegt genau am Punkt
        spalten([mantel[baum.query(q)[1]]], [np.cos(f), np.sin(f), 0.0])
    # Zahnkraft auf der Kontaktlinie, zu den Zahnenden hin hoeher (FE)
    fl = k['flanke'][zahn]
    fl = fl[np.abs(fl[:, 0]-x_kontakt) < np.abs(fl[:, 0]-x_kontakt).min()+1e-6]
    fl = fl[np.argsort(fl[:, 1])]
    kn = cKDTree(X).query(fl)[1]
    y = (np.arange(400)+0.5)/400*p.breite-p.breite/2
    w = 1+0.9*(2*np.abs(y)/p.breite)**2
    g = np.zeros(len(fl))                 # Linienlast auf die Netzknoten
    for j in range(len(fl)):
        g[j] = (w*np.interp(y, fl[:, 1], np.eye(len(fl))[j])).sum()
    g /= g.sum()
    B = sp.coo_matrix((wert, (zeile, spalte)), shape=(3*len(X), m)).tocsr()
    F = np.array([-p.kraft*np.tan(p.alpha*GRAD), 0, -p.kraft])
    last = np.zeros((3*len(X), 1))
    for j in range(3):
        last[3*kn+j, 0] = g*F[j]
    Bf, C = sp.hstack([B, sp.csr_matrix(last)]).tocsc()[frei], []
    for i in range(0, m+1, 150):                 # blockweise, spart Speicher
        C.append(Bf[:, :m].T@lu.solve(Bf[:, i:i+150].toarray()))
    C = np.hstack(C)
    nb = 4*kg['n']
    return dict(Cbb=C[:nb, :nb], Cbg=C[:nb, nb:-1], Cgg=C[nb:, nb:-1],
                cb=C[:nb, -1], cg=C[nb:, -1])


def kugelkraefte(p, last_punkt, starr=False, iterationen=60, zahn=None):
    """Gleichgewicht fuer eine Stellung. last_punkt: Zahneingriff (x, z) im
    Raum. starr: Bohrung ohne Nachgiebigkeit und ohne Spiel an zwei Ringen.
    zahn: Nummer des tragenden Zahns, dann ist der Kolben elastisch (3D-Netz).
    """
    kg = kugeln(p)
    M0, er, b, n = kg['M'], kg['er'], kg['b'], kg['n']
    A0 = (2*p.schmiegung-1)*p.kugel_d
    al = p.druckwinkel*GRAD
    zk = p.stellung
    # Spindel
    zs = np.linspace(-p.lagermitte, p.lagermitte, 40)
    Ks, _ = kgt_mbs.balken(zs, p.kern_d, p.e_modul, p.nu)
    ns = len(zs)
    c = p.axiallager_c*1e3 if p.axiallager_c > 0 else 1e12
    Ks[2, 2] += c
    Ks[-4, -4] += c
    e = np.clip(np.searchsorted(zs, M0[:, 2])-1, 0, ns-2)
    w = (M0[:, 2]-zs[e])/(zs[e+1]-zs[e])
    nd = 6+6*ns
    fest = np.r_[6+np.array([0, 1, 3, 4, 5]), nd-6+np.array([0, 1, 3, 4, 5])]
    frei = np.setdiff1d(np.arange(nd), fest)

    def hebel(r):
        # Verschiebung = u + theta x r
        H = np.zeros((len(r), 3, 6))
        H[:, [0, 1, 2], [0, 1, 2]] = 1
        H[:, 0, 4], H[:, 0, 5] = r[:, 2], -r[:, 1]
        H[:, 1, 3], H[:, 1, 5] = -r[:, 2], r[:, 0]
        H[:, 2, 3], H[:, 2, 4] = r[:, 1], -r[:, 0]
        return H
    # Relativverschiebung Kolben - Spindel in (er, b)
    G = np.zeros((n, 3, nd))
    G[:, :, :6] = hebel(M0-[0, 0, zk])
    Hs = hebel(M0*[1, 1, 0])
    for i in range(n):
        G[i, :, 6+6*e[i]:12+6*e[i]] -= Hs[i]*(1-w[i])
        G[i, :, 12+6*e[i]:18+6*e[i]] -= Hs[i]*w[i]
    R = np.stack([er, b], 1)
    G = np.einsum('nij,njk->nik', R, G)
    # Fuehrung
    if starr:
        zf = np.array([-1, 1])*p.fuehrung_l/2
        zf, ff = np.repeat(zf, 24), np.tile(np.arange(24)*15*GRAD, 2)
        Cf, br, spiel = np.zeros((48, 48)), np.ones(48), 0.0
    else:
        zf, ff, br, Cf = fuehrungspunkte(p)
        spiel = p.bohrung_spiel
    Cf = Cf+np.eye(len(zf))/p.k_bohrung
    el = None
    versatz_b, versatz_g = np.zeros((2, n, 2)), np.zeros(len(zf))
    if zahn is not None:
        el = kolben_elastisch(p, zahn, last_punkt[0], zf, ff)
        Cf = Cf+0.5*(el['Cgg']+el['Cgg'].T)
    rf = np.column_stack([p.kolben_d/2*np.cos(ff), p.kolben_d/2*np.sin(ff), zf])
    Nf = np.einsum('i,ij->ij', np.cos(ff), hebel(rf)[:, 0]) \
        + np.einsum('i,ij->ij', np.sin(ff), hebel(rf)[:, 1])
    # Passfeder gegenueber dem Segment haelt y
    Hk = hebel(np.array([[-p.kolben_d/2, 0, -50.0], [-p.kolben_d/2, 0, 50.0]]))
    Kk = 2.0e6*np.einsum('ni,nj->ij', Hk[:, 1], Hk[:, 1])
    last = np.zeros(nd)
    F = np.array([-p.kraft*np.tan(p.alpha*GRAD), 0, -p.kraft])
    last[:3] = F
    last[3:6] = np.cross([last_punkt[0], 0, last_punkt[1]-zk], F)

    def fuehrung(q):
        d = Nf@q+versatz_g-spiel
        akt = d > 0
        N = np.zeros(len(d))
        for _ in range(60):
            if not akt.any():
                return np.zeros(len(d)), np.zeros((len(d), 6))
            N[:] = 0
            N[akt] = np.linalg.solve(Cf[np.ix_(akt, akt)], d[akt])
            neu = (akt & (N > 0)) | (~akt & (d-Cf@N > 1e-9))
            if (neu == akt).all():
                break
            akt = neu
        N = np.maximum(N, 0)
        T = np.zeros((len(d), 6))
        T[akt] = np.linalg.solve(Cf[np.ix_(akt, akt)], Nf[akt])
        return N, T

    def kraft(u):
        r = -last.copy()
        r[6:] += Ks@u[6:]
        r[:6] += Kk@u[:6]
        K = np.zeros((nd, nd))
        K[6:, 6:] = Ks
        K[:6, :6] = Kk
        rel = np.einsum('nik,k->ni', G, u)
        Q = np.zeros((2, n))
        fb = np.zeros((2, n, 2))
        wi = np.zeros(n)
        for s, vz in enumerate((1, -1)):
            t0 = np.array([np.cos(al), vz*np.sin(al)])
            a = -A0*t0+rel+versatz_b[s]
            L = np.linalg.norm(a, axis=1)
            t = a/L[:, None]
            d = np.maximum(L-A0+p.delta_0, 0)
            Q[s] = p.hertz_k*d**1.5
            f = Q[s][:, None]*t
            fb[s] = -f                      # Kraft auf den Kolben
            r += np.einsum('nik,ni->k', G, f)
            tt = np.einsum('ni,nj->nij', t, t)
            k = (1.5*p.hertz_k*np.sqrt(np.maximum(d, 1e-6)))[:, None, None]*tt \
                + (Q[s]/L)[:, None, None]*(np.eye(2)-tt)
            kG = np.einsum('nij,njk->nik', k, G)
            K += np.einsum('nij,nik->jk', G, kG)
            if s == 0 or Q[s].max() > Q[0].max():
                wi = np.degrees(np.arctan2(np.abs(t[:, 1]), np.abs(t[:, 0])))
        N, T = fuehrung(u[:6])
        r[:6] += Nf.T@N
        K[:6, :6] += Nf.T@T
        return r, K, Q, N, wi, fb

    u = np.zeros(nd)
    fb_alt = None
    skala = np.ones(nd)
    skala[3:6] = 0.01
    skala[6:] = np.tile([1, 1, 1, .05, .05, .05], ns)
    norm = lambda r: np.abs((r*skala)[frei]).max()
    for aussen in range(40):
        r, K, Q, N, wi, fb = kraft(u)
        for _ in range(iterationen):
            if norm(r) < 0.5:
                break
            du = np.zeros(nd)
            du[frei] = np.linalg.solve(K[np.ix_(frei, frei)], -r[frei])
            schritt = min(1.0, 0.12/max(np.abs(np.einsum(
                'nik,k->ni', G, du)).max(), 1e-12))
            n0 = norm(r)
            for _ in range(8):
                v = kraft(u+schritt*du)
                if norm(v[0]) < n0 or schritt < 0.02:
                    break
                schritt *= 0.5
            u = u+schritt*du
            r, K, Q, N, wi, fb = v
        else:
            raise ArithmeticError('Kugelkraefte: kein Gleichgewicht')
        if el is None:
            break
        # Verformung des Kolbens aus den aktuellen Kraeften. Die Fuehrungs-
        # kraefte wirken nach innen, versatz_g ist nach aussen positiv
        f = fb.reshape(-1)
        neu_b = (el['Cbb']@f-el['Cbg']@N+el['cb']).reshape(2, n, 2)
        neu_g = el['Cbg'].T@f+el['cg']
        w_ = 1.0 if aussen == 0 else 0.6
        aend = np.abs(neu_b-versatz_b).max()
        versatz_b = versatz_b+w_*(neu_b-versatz_b)
        versatz_g = versatz_g+w_*(neu_g-versatz_g)
        if aend < 5e-5:
            break
    else:
        raise ArithmeticError('Kolbenverformung konvergiert nicht')
    # Pressung am Kolbenende: Mittel ueber 25 mm je Mantellinie
    bogen = p.kolben_d/2*p.w_gehaeuse*GRAD
    druck = 0.0
    for vz in (-1, 1):
        ende = vz*zf > p.kolben_l/2-20
        for f in np.unique(ff[ende]):
            i = ende & (ff == f)
            druck = max(druck, N[i].sum()/(bogen*max(br[i].sum(), 1e-9)))
    return dict(schritte=aussen, Q=Q.max(0)/1e3, Q_max=float(Q.max())/1e3, winkel=wi,
                axial_mm=-float(u[2]), kippen_mrad=1e3*float(np.hypot(*u[3:5])),
                fuehrung_kN=[float(N[zf < 0].sum())/1e3,
                             float(N[zf > 0].sum())/1e3],
                druck=float(druck), lager_kN=[abs(c*u[8])/1e3,
                                              abs(c*u[-4])/1e3])


# ------------------------------------------------------------- 4) Zahnfuss
def scheibe(P, V, fest, knoten, kraft, E, nu):
    """Ebener Dehnungszustand, 8-Knoten-Vierecke. Rueckgabe: groesste
    Hauptspannung an den Eckknoten (gemittelt)."""
    K4 = V[:, [0, 1, 1, 2, 2, 3, 3, 0]].reshape(-1, 2)
    kanten, inv = np.unique(np.sort(K4, 1), axis=0, return_inverse=True)
    inv = inv.reshape(-1, 4)+len(P)
    X = np.vstack([P, P[kanten].mean(1)])
    E8 = np.hstack([V, inv])
    xc = X[E8]
    g = np.array([-1, 1])/np.sqrt(3)
    D = E/(1+nu)/(1-2*nu)*np.array([[1-nu, nu, 0], [nu, 1-nu, 0],
                                    [0, 0, (1-2*nu)/2]])
    ex, ey = np.array([-1, 1, 1, -1]), np.array([-1, -1, 1, 1])

    def B_matrix(a, b):
        dN = np.zeros((2, 8))
        dN[0, :4] = ex*(1+ey*b)*(2*ex*a+ey*b)/4
        dN[1, :4] = ey*(1+ex*a)*(2*ey*b+ex*a)/4
        dN[:, 4] = -a*(1-b), -(1-a*a)/2
        dN[:, 5] = (1-b*b)/2, -b*(1+a)
        dN[:, 6] = -a*(1+b), (1-a*a)/2
        dN[:, 7] = -(1-b*b)/2, -b*(1-a)
        J = np.einsum('ai,eij->eaj', dN, xc)
        det = J[:, 0, 0]*J[:, 1, 1]-J[:, 0, 1]*J[:, 1, 0]
        d = np.linalg.solve(J, np.broadcast_to(dN, (len(xc), 2, 8)))
        B = np.zeros((len(xc), 3, 16))
        B[:, 0, ::2], B[:, 1, 1::2] = d[:, 0], d[:, 1]
        B[:, 2, ::2], B[:, 2, 1::2] = d[:, 1], d[:, 0]
        return B, det
    Ke = 0
    gp = [(a, b) for a, b in ((g[0], g[0]), (g[1], g[0]), (g[1], g[1]),
                              (g[0], g[1]))]
    Bs = []
    for a, b in gp:
        B, det = B_matrix(a, b)
        Bs.append(B)
        Ke = Ke+np.einsum('eji,jk,ekl,e->eil', B, D, B, np.abs(det))
    d = (2*E8[:, :, None]+np.arange(2)).reshape(len(E8), 16)
    nd = 2*len(X)
    K = sp.coo_matrix((Ke.ravel(), (np.repeat(d, 16, 1).ravel(),
                                    np.tile(d, (1, 16)).ravel())),
                      shape=(nd, nd)).tocsc()
    f = np.zeros(nd)
    f[2*knoten], f[2*knoten+1] = kraft
    mf = np.zeros(len(P), bool)
    mf[fest] = True
    beide = np.r_[mf, mf[kanten].all(1)]
    fr = np.where(~np.repeat(beide, 2))[0]
    u = np.zeros(nd)
    u[fr] = splu(K[fr][:, fr]).solve(f[fr])
    # Spannung an den Gausspunkten, auf die Ecken extrapoliert
    S = np.array([np.einsum('ij,ejk,ek->ei', D, B, u[d]) for B in Bs])
    r3 = np.sqrt(3)
    A = np.array([[(1+r3*ex[i]*ex[j])*(1+r3*ey[i]*ey[j])/4 for j in range(4)]
                  for i in range(4)])
    S = np.einsum('ig,gek->eik', A, S)
    s, z = np.zeros((len(P), 3)), np.zeros(len(P))
    np.add.at(s, V, S)
    np.add.at(z, V, 1)
    s /= z[:, None]
    m, q = (s[:, 0]+s[:, 1])/2, np.hypot((s[:, 0]-s[:, 1])/2, s[:, 2])
    return m+q


FEIN = dict(n_fuss=8, n_flanke=9, n_zahn=8, n_grund=6, n_kranz=5,
            n_grundschicht=4, el_schulter=8.0)


def zahnfuss(a, p, winkel, kontakte):
    """Groesste Zugspannung im Zahnfuss von Segment und Kolben [MPa]."""
    k = kraefte(a)
    linie = a.k_fuss*k['Fn']/a.breite                     # N/mm
    q = replace(p, welle_d=60.0, **FEIN)
    al = p.alpha*GRAD
    # Segment: je Zahn die Stellung mit dem groessten Hebelarm, wenn der Zahn
    # allein traegt
    seg = 0.0
    for zahn in (-1, 0, 1):
        i = [(c[0]['radius'], f) for f, c in zip(winkel, kontakte)
             if len(c) == 1 and c[0]['zahn'] == zahn]
        if not i:
            continue
        f = max(i)[1]
        g = segment_profil(q, f)
        P = g['P']
        # Kraftrichtung im Raum: auf das Segment (z, v) = (+cos, -sin)
        kz, kv = np.cos(al), -np.sin(al)
        F = linie*np.array([kz*np.cos(f)-kv*np.sin(f),
                            kz*np.sin(f)+kv*np.cos(f)])
        fl = g['flanken'][zahn]
        s = g['kontakt'][zahn]['anteil']
        l = np.r_[0, np.cumsum(np.hypot(*np.diff(fl, axis=0).T))]
        ort = fl[np.argmin(np.abs(l/l[-1]-s))]
        kn = np.argmin(np.hypot(*(P-ort).T))
        r = np.hypot(*P.T)
        s1 = scheibe(P, g['V'], np.where(r < g['rn']+1e-6)[0], kn, F,
                     p.e_modul, p.nu)
        # Fuss: Randpunkte zwischen Fusskreis und Flankenbeginn
        rand = [np.argmin(np.hypot(*(P-c).T)) for c in g['g'][1:-1]]
        w = np.arctan2(*g['g'][1:-1].T)
        nah = np.abs(w-np.arctan2(*fl[0])) < 0.35
        fl_hoch = [np.argmin(np.hypot(*(P-c).T)) for c in fl[:1]]
        rand = [j for j, m in zip(rand, nah) if m]+fl_hoch
        rand = [j for j in rand if r[j] < np.hypot(*fl[0])+1e-6]
        seg = max(seg, float(s1[rand].max()))
    # Kolben: hoechster Punkt, an dem ein Zahn allein traegt
    g = kolben_profil(q)
    P = g['P']
    x = max(c[0]['x'] for c in kontakte if len(c) == 1)
    fl = g['flanken'][0]                                  # Wand auf Seite -z
    kn = np.argmin(np.hypot(*(P-fl[np.argmin(np.abs(fl[:, 1]-x))]).T))
    F = linie*np.array([-np.cos(al), -np.sin(al)])        # (z, x)
    unten = np.where(np.abs(P[:, 1]-q.x_schnitt) < 1e-6)[0]
    s1 = scheibe(P, g['V'], unten, kn, F, p.e_modul, p.nu)
    fuss = np.vstack([g['halb'], g['oben']])
    rand = [np.argmin(np.hypot(*(P-c*[vz, 1]).T)) for c in fuss
            for vz in (-1, 1)]
    return seg, float(s1[rand].max())


# ------------------------------------------------------------- 5) Bewertung
class Ungueltig(ValueError):
    pass


def bewerte(a, fuss=True, elastisch=False):
    """Alle Nachweise. Auslastung = vorhanden/zulaessig, Soll <= 1.
    elastisch: Kolben als 3D-Netz (rund 10 s), sonst starr mit den Faktoren
    k_kugel_mitte und k_kugel_ende (rund 1 s)."""
    p = fe_parameter(a)
    k = kraefte(a)
    if p.freiraum_x > p.x_flach-6 or p.achsabstand-p.kopfkreis_r \
            < p.bohrung_d/2+a.wand_rille:
        raise Ungueltig('Verzahnung passt nicht in den Kolben')
    if np.pi*a.modul*1.5+30 > a.kolben_l/2-32:
        raise Ungueltig('Kolben zu kurz fuer die Verzahnung')
    halb = a.steigung*a.gaenge/2+a.kugel_d
    if halb+10 > a.kolben_l/2:
        raise Ungueltig('Kolben zu kurz fuer das Kugelgewinde')
    xk = p.achsabstand-waelzradius(p, 0)-a.x_profil*a.modul+a.modul
    if 2*np.sqrt((a.kolben_d/2)**2-xk**2) < a.breite+1:
        raise Ungueltig('Zahnbreite groesser als die Kolbensehne')
    if p.welle_d/2 > p.fusskreis_r-5:
        raise Ungueltig('Segmentwelle dicker als der Fusskreis zulaesst')
    winkel = np.linspace(-a.winkel_max, a.winkel_max, 73)*GRAD
    try:
        kon = eingriff(p, winkel)
    except (ValueError, IndexError):
        raise Ungueltig('Unterschnitt, keine durchgehende Zahnflanke')
    if min(len(c) for c in kon) == 0:
        raise Ungueltig('Eingriff reisst ab')
    E = p.e_modul/2/(1-p.nu**2)
    w = k['Fn']/a.breite*a.k_breite
    zahl = [len({q['zahn'] for g, d in zip(winkel, kon) for q in d
                 if abs(g-f) <= a.voreilung*GRAD}) for f in winkel]
    zahl = [2 if n > 1 else 1 for n in zahl]
    p0 = [max(np.sqrt(w/n*E/np.pi/q['rho']) for q in c)
          for c, n in zip(kon, zahl)]
    flanke = max(p0)
    erg = dict(kraft_kN=k['F']/1e3, trennkraft_kN=k['Fr']/1e3,
               segmentmoment_kNm=k['moment']/1e6, achsabstand=p.achsabstand,
               flanke_MPa=float(flanke),
               flanke_winkel=float(winkel[int(np.argmax(p0))]/GRAD), hub=float(kolbenweg(p, winkel[-1])))
    erg['fuss_segment_MPa'] = erg['fuss_kolben_MPa'] = np.nan
    if fuss:
        try:
            s = zahnfuss(a, p, winkel, kon)
        except (AssertionError, ValueError, IndexError):
            raise Ungueltig('Zahnfuss: Kontur nicht moeglich')
        erg['fuss_segment_MPa'], erg['fuss_kolben_MPa'] = s
    # Segmentwelle am Hals: Biegung aus der Hebelkraft und Torsion
    FH = k['moment']/a.hebel_l
    mb, mt = FH*(118.0-80.5+7.0), k['moment']
    W = np.pi*a.hals_d**3/32
    erg['welle_MPa'] = float(np.sqrt((mb/W)**2+3*(mt/W/2)**2))
    # Kugelkraefte in Mitte und am Anschlag (Einlenken)
    q, d, kipp, axial, faktor = [], [], [], [], []
    for g in (0.0, a.winkel_max):
        f = g*GRAD
        pp = replace(p, lenkwinkel=g, stellung=float(kolbenweg(p, f)))
        c = kon[np.argmin(np.abs(winkel-f))]
        ort = np.mean([[t['x'], t['z']] for t in c], axis=0)
        try:
            r = kugelkraefte(pp, ort)
            k_ = a.k_kugel_ende if g else a.k_kugel_mitte
            if elastisch:
                t = kugelkraefte(pp, ort, zahn=c[0]['zahn'])
                k_ = t['Q_max']/r['Q_max']
        except (ArithmeticError, np.linalg.LinAlgError, AssertionError) as f:
            raise Ungueltig(str(f) or 'Kolbennetz')
        q.append(r['Q_max']*k_*a.k_modell)
        faktor.append(k_)
        d.append(r['druck'])
        kipp.append(r['kippen_mrad'])
        axial.append(r['axial_mm'])
    grenze = a.kugel_grenze*(a.kugel_d/10.5)**2
    erg.update(kugel_mitte_kN=q[0], kugel_ende_kN=q[1], s0=grenze/max(q),
               fuehrung_MPa=max(d)*a.k_fuehrung, kippen_mrad=max(kipp), axial_mm=axial[0],
               k_kugel=faktor)
    erg['auslastung'] = {
        'Kugeln': a.kugel_s0/erg['s0'],
        'Flanke': float(flanke)/a.flanke_zul,
        'Zahnfuß Segment': erg['fuss_segment_MPa']/a.fuss_zul,
        'Zahnfuß Kolben': erg['fuss_kolben_MPa']/a.fuss_zul,
        'Segmentwelle': erg['welle_MPa']/a.welle_zul,
        'Führung': erg['fuehrung_MPa']/a.fuehrung_zul}
    return erg
