#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# FE-Modell eines Kugelgewindetriebs (KGT) mit einer Hertz-Feder je Kontakt-
# diagonale (T3D2 + *HERTZ) fuer den Simple-FEM-code.
#
# Das Skript vernetzt Spindel und Kolben (C3D8), setzt die Federn auf die
# Kugelpositionen, bindet sie mit verteilten Kopplungen (RBE3) an, prueft das
# Modell, schreibt die .inp-Datei und wertet die Rechnung aus.
#
# Aufruf aus dem Hauptordner des Codes:
#   python kgt/kgt_modell.py --lastfall axial              # nur .inp
#   python kgt/kgt_modell.py --lastfall axial --rechnen    # .inp + FEM.py
#   python kgt/kgt_modell.py --lastfall zahn --rechnen
#   python kgt/kgt_modell.py -h
#
# Koordinaten: z = Spindelachse (0 = Mitte zwischen den Axiallagern),
#              x = Richtung Segmentwelle. Einheiten: mm, N, MPa
# Annahmen und Grenzen: siehe kgt/README.md
###############################################################################

import argparse
import json
import os
import sys
from dataclasses import dataclass, asdict

import numpy as np

HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HIER))


@dataclass
class Parameter:
    # Kugelgewinde (17-mm-Variante der Auslegung)
    steigung: float = 17.0
    gaenge: float = 5.0
    d_pw: float = 45.0            # Kugelmittenkreis
    kugel_d: float = 10.5
    druckwinkel: float = 45.0     # Grad
    hertz_k: float = 335000.0     # N/mm^1.5, beide Kontakte einer Kugel
    delta_0: float = 0.0          # >0 Vorspannung, <0 Spiel (Drucklinie)
    # Federmodell der Kugel: 'fest'  Druckwinkel bleibt konstant (*HERTZ),
    #                        'bogen' Rillen als Kreisboegen, der Druckwinkel
    #                                stellt sich ein (*HERTZ, TYPE=GROOVE)
    rille: str = 'fest'
    schmiegung: float = 0.52      # Rillenradius/Kugeldurchmesser, Annahme
    # Spindel
    kern_d: float = 34.5
    lagermitte: float = 218.2     # Axiallager bei z = +/- lagermitte
    # Kolben (glattes Rohr, noch ohne Verzahnung)
    bohrung_d: float = 55.5
    kolben_d: float = 170.0
    kolben_l: float = 274.0
    fuehrung_l: float = 235.0     # Abstand der Fuehrungsbaender
    fuehrung_b: float = 25.0
    fuehrung_spiel: float = 0.0   # radial; Kolben liegt schraeg an (s. README)
    # Belastung
    kraft: float = 166000.0       # Axialkraft am Kolben
    alpha: float = 19.0           # Eingriffswinkel, Trennkraft = F tan(alpha)
    achsabstand: float = 117.4
    i_mitte: float = 22.8
    i_ende: float = 23.5
    hub: float = 49.0
    stellung: float = 49.0        # Lage der Kolbenmitte z
    lastfall: str = 'axial'       # 'axial' oder 'zahn'
    # Werkstoff
    e_modul: float = 206000.0
    nu: float = 0.3
    # Netz
    n_umfang: int = 24            # Kolben (durch 4 teilbar)
    n_umfang_spindel: int = 16    # durch 4 teilbar
    n_radial: int = 2             # Kolbenwand
    n_ring: int = 1               # Ringe der Spindel um den Blockkern
    el_axial: float = 8.0         # Elementlaenge im Kugelbereich
    el_axial_aussen: float = 40.0
    einflussradius: float = 8.0

    def hebelarm(self):
        # Zahneingriff bis Spindelachse. Annahme: Uebersetzung quadratisch
        # ueber dem Hub, nur Mitte und Ende sind aus der Auslegung bekannt
        i = self.i_mitte+(self.i_ende-self.i_mitte)*(self.stellung/self.hub)**2
        return self.achsabstand-i*self.steigung/2/np.pi


NETZE = {
    'grob': {},
    'mittel': dict(n_umfang=40, n_umfang_spindel=32, n_radial=5, n_ring=3,
                   el_axial=4.0, el_axial_aussen=15.0),
}


###############################################################################
# 1) Netz
###############################################################################
def ebenen(stuetz, laengen):
    # axiale Netzebenen: Stuetzstellen mit Ziel-Elementlaenge dazwischen
    z = [stuetz[0]]
    for a, b, l in zip(stuetz[:-1], stuetz[1:], laengen):
        n = max(1, int(round((b-a)/l)))
        z += list(a+(b-a)*np.arange(1, n+1)/n)
    return np.array(z)


def extrudiere(punkte, vierecke, z):
    n = len(punkte)
    X = np.vstack([np.column_stack([punkte, np.full(n, zi)]) for zi in z])
    V = np.array(vierecke)
    el = np.vstack([np.hstack([V+n*k, V+n*(k+1)]) for k in range(len(z)-1)])
    return X, el


def rohr(ri, ra, nu, nr, z):
    # Netz radial zur Bohrung hin verfeinert
    r = ri*(ra/ri)**(np.arange(nr+1)/nr)
    phi = 2*np.pi*np.arange(nu)/nu
    P = np.array([[ri_*np.cos(p), ri_*np.sin(p)] for ri_ in r for p in phi])
    V = [[k*nu+i, (k+1)*nu+i, (k+1)*nu+(i+1) % nu, k*nu+(i+1) % nu]
         for k in range(nr) for i in range(nu)]
    return extrudiere(P, V, z)


def vollwelle(ra, nu, nring, z):
    # Blockkern (n x n) mit Ringen (O-Netz), nur Hexaeder
    n = nu//4
    a = 0.5*ra                                     # halbe Kantenlaenge Kern
    t = np.linspace(-1, 1, n+1)
    idx = -np.ones((n+1, n+1), dtype=int)
    P = []
    for j in range(n+1):
        for i in range(n+1):
            x, y = t[i], t[j]
            # Kanten leicht ausgewoelbt: bessere Winkel an den Ecken
            idx[j, i] = len(P)
            P.append([a*x*(1+0.18*(1-y*y)), a*y*(1+0.18*(1-x*x))])
    V = [[idx[j, i], idx[j, i+1], idx[j+1, i+1], idx[j+1, i]]
         for j in range(n) for i in range(n)]
    rand = [idx[0, i] for i in range(n)]+[idx[j, n] for j in range(n)] \
        + [idx[n, i] for i in range(n, 0, -1)]+[idx[j, 0] for j in range(n, 0, -1)]
    innen = np.array([P[k] for k in rand])
    phi = -0.75*np.pi+2*np.pi*np.arange(nu)/nu
    aussen = ra*np.column_stack([np.cos(phi), np.sin(phi)])
    vor = rand
    for k in range(1, nring+1):
        neu = list(range(len(P), len(P)+nu))
        P += list(innen+(aussen-innen)*k/nring)
        V += [[vor[i], neu[i], neu[(i+1) % nu], vor[(i+1) % nu]]
              for i in range(nu)]
        vor = neu
    return extrudiere(np.array(P, dtype=float), V, z)


###############################################################################
# 2) Kugeln und Federn
###############################################################################
def kugeln(p):
    # Positionen auf der Schraubenlinie (rechtsgaengig), mittig im Kolben
    R = p.d_pw/2
    gamma = np.arctan(p.steigung/(np.pi*p.d_pw))
    dphi = p.kugel_d*np.cos(gamma)/R
    n = int(p.gaenge*2*np.pi/dphi)
    phi = (np.arange(n)-(n-1)/2)*dphi
    c, s = np.cos(phi), np.sin(phi)
    er = np.column_stack([c, s, 0*c])
    et = np.column_stack([-s, c, 0*c])
    ez = np.array([0.0, 0.0, 1.0])
    M = R*er+np.outer(p.steigung*phi/2/np.pi+p.stellung, ez)
    # Normale auf Schraubenlinie und Radius
    b = np.cos(gamma)*ez-np.sin(gamma)*et
    a = np.radians(p.druckwinkel)
    h = (p.schmiegung-0.5)*p.kugel_d           # Kugelmitte -> Rillenmitte
    federn, mitten = [], []
    for sinn in (1, -1):         # 1: Spindel drueckt Kolben nach +z
        t = np.cos(a)*er+sinn*np.sin(a)*b
        federn.append((M-t*p.kugel_d/2, M+t*p.kugel_d/2))
        # die Mitte jeder Rille liegt auf der anderen Seite der Kugel
        mitten.append((M+t*h, M-t*h))
    return dict(M=M, phi=phi, gamma=gamma, n=n, federn=federn, mitten=mitten,
                er=er, b=b)


def federknoten(p, kg):
    # Paare (Kontaktpunkte, Federknoten) je Kontaktdiagonale. Angebunden wird
    # immer der Laufbahnbereich um den Kontaktpunkt.
    if p.rille not in ('fest', 'bogen'):
        sys.exit('Fehler: rille muss fest oder bogen sein')
    if p.rille == 'bogen' and p.schmiegung <= 0.5:
        sys.exit('Fehler: schmiegung muss groesser als 0.5 sein')
    return zip(kg['federn'], kg['federn'] if p.rille == 'fest'
               else kg['mitten'])


def kugelmaterial(p):
    # Zeilen der .inp-Datei fuer das Kraftgesetz der Kugeln
    if p.rille == 'fest':
        return ['*HERTZ', '%g, %g' % (p.delta_0, p.hertz_k)]
    # zweite Zeile: Punkt und Richtung der Gewindeachse, Steigung
    return ['*HERTZ, TYPE=GROOVE', '%g, %g, 1.5' % (p.delta_0, p.hertz_k),
            '0, 0, 0, 0, 0, 1, %.12g' % p.steigung]


def kugelkraefte(m, u):
    # Einfederung, Kugelkraft, Kraftvektor auf den Kolben und Druckwinkel
    # aller Federn aus den Verschiebungen
    p, X, kg = m['p'], m['X'], m['kg']
    A, B = m['federn'].T
    du = u[B]-u[A]
    if p.rille == 'fest':
        t = (X[B]-X[A])/p.kugel_d
        delta = -np.sum(t*du, axis=1)
    else:
        a0 = X[B]-X[A]
        s = np.tile(np.cross(kg['b'], kg['er']), (2, 1))     # laengs der Rille
        a = a0+du
        a = a-np.sum(a*s, axis=1)[:, None]*s
        L = np.linalg.norm(a, axis=1)
        t = -a/L[:, None]
        delta = L-np.linalg.norm(a0, axis=1)
    d = np.maximum(delta+p.delta_0, 0.0)
    Q = p.hertz_k*d**1.5
    er, b = np.tile(kg['er'], (2, 1)), np.tile(kg['b'], (2, 1))
    winkel = np.degrees(np.arctan2(np.abs(np.sum(t*b, axis=1)),
                                   np.sum(t*er, axis=1)))
    Fk = Q[:, None]*t
    # Moment auf die Spindel, Kraft wirkt durch die Kugelmitte
    M = np.tile(kg['M'], (2, 1))
    mz = -(M[:, 0]*Fk[:, 1]-M[:, 1]*Fk[:, 0]).sum()
    return dict(d=d, Q=Q, Fk=Fk, winkel=winkel, mz=mz,
                arbeit=-float(np.sum(Fk*du)))


def flecken(X, knoten, punkte, radius):
    # Koppelknoten je Federende: alle Oberflaechenknoten im Einflussradius,
    # mindestens 4 Knoten, die nicht auf einer Linie liegen
    Y = X[knoten]
    aus = []
    for q in punkte:
        d = np.linalg.norm(Y-q, axis=1)
        o = np.argsort(d)
        m = max(4, int(np.sum(d <= radius)))
        while True:
            Z = Y[o[:m]]-Y[o[:m]].mean(0)
            if np.linalg.svd(Z, compute_uv=False)[1] > 1e-3*radius:
                break
            m += 1
        aus.append(np.sort(knoten[o[:m]]))
    return aus


###############################################################################
# 3) Modell
###############################################################################
def baue(p):
    kg = kugeln(p)
    halb = np.ceil(np.abs(kg['M'][:, 2]-p.stellung).max()+5.0)
    L, A, B = p.kolben_l/2, p.fuehrung_l/2, p.fuehrung_b/2
    if p.fuehrung_spiel != 0 and p.lastfall != 'zahn':
        sys.exit('Fehler: fuehrung_spiel nur mit --lastfall zahn sinnvoll')
    if halb > A-B or p.stellung+halb > p.lagermitte:
        sys.exit('Fehler: Kugelbereich passt nicht in Kolben oder Spindel')
    # gerade Elementzahl im Kugelbereich, damit eine Ebene in Kolbenmitte liegt
    ea = 2*halb/(2*max(1, round(halb/p.el_axial)))
    eu = p.el_axial_aussen
    zk = ebenen([-L, -A-B, -A+B, -halb, halb, A-B, A+B, L],
                [eu, min(eu, p.fuehrung_b), eu*0.75, ea, eu*0.75,
                 min(eu, p.fuehrung_b), eu])+p.stellung
    zs = ebenen([-p.lagermitte, p.stellung-halb, p.stellung+halb,
                 p.lagermitte], [eu, ea, eu])
    Xs, Es = vollwelle(p.kern_d/2, p.n_umfang_spindel, p.n_ring, zs)
    Xk, Ek = rohr(p.bohrung_d/2, p.kolben_d/2, p.n_umfang, p.n_radial, zk)
    ns = len(Xs)
    X = np.vstack([Xs, Xk])
    r = np.hypot(X[:, 0], X[:, 1])
    nr = np.arange(len(X))
    tol = 1e-6
    spindel, kolben = nr[:ns], nr[ns:]
    mantel = spindel[np.abs(r[:ns]-p.kern_d/2) < tol]
    bohrung = kolben[np.abs(r[ns:]-p.bohrung_d/2) < tol]
    aussen = kolben[np.abs(r[ns:]-p.kolben_d/2) < tol]
    za = X[aussen, 2]-p.stellung
    band = aussen[np.abs(np.abs(za)-A) <= B+tol]
    # Spiel: das Zahnkraftmoment kippt den Kolben, bis das Band auf der Seite
    # +z in Richtung +x und das andere in Richtung -x anliegt
    # (linear ueber z: die Baender stellen sich mit dem Kolben schraeg)
    band_ux = p.fuehrung_spiel*(X[band, 2]-p.stellung)/A
    enden = spindel[np.abs(np.abs(X[:ns, 2])-p.lagermitte) < tol]

    # Federknoten (Referenzknoten der Kopplungen)
    fe, flecke, Xf = [], [], []
    k0 = len(X)
    for (ka, kb), (a, b) in federknoten(p, kg):
        fa = flecken(X, mantel, ka, p.einflussradius)
        fb = flecken(X, bohrung, kb, p.einflussradius)
        for i in range(kg['n']):
            fe.append([k0+len(Xf), k0+len(Xf)+1])
            Xf += [a[i], b[i]]
            flecke += [fa[i], fb[i]]
    X = np.vstack([X, Xf])
    ref = [k0+i for i in range(len(Xf))]

    # Last: Kraft auf den Kolben nach -z, der Kolben wird nach +z geschoben
    lasten = []
    if p.lastfall == 'axial':
        ring = aussen[np.abs(za) < tol]
        lasten = [(int(k), 3, -p.kraft/len(ring)) for k in ring]
    elif p.lastfall == 'zahn':
        # Zahneingriff steht am Gehaeuse (z=0), Trennkraft zeigt nach -x
        P = np.array([p.hebelarm(), 0.0, 0.0])
        phi = np.abs(np.arctan2(X[aussen, 1], X[aussen, 0]))
        dz = np.abs(X[aussen, 2])
        b = max(25.0, 1.01*np.sort(np.unique(np.round(dz, 6)))[1])
        fl = aussen[(phi < np.radians(46)) & (dz <= b)]
        X = np.vstack([X, P])
        ref.append(len(X)-1)
        flecke.append(fl)
        lasten = [(len(X)-1, 3, -p.kraft),
                  (len(X)-1, 1, -p.kraft*np.tan(np.radians(p.alpha)))]
    else:
        sys.exit('Fehler: Lastfall %s unbekannt' % p.lastfall)

    return dict(p=p, X=X, Es=Es, Ek=Ek+ns, federn=np.array(fe), ref=ref,
                flecke=flecke, enden=enden, band=band,
                band_ux=band_ux, lasten=lasten, kg=kg)


def pruefe(m):
    # geometrische Pruefungen vor der Rechnung
    p, X = m['p'], m['X']
    t = X[m['federn'][:, 1]]-X[m['federn'][:, 0]]
    L = np.linalg.norm(t, axis=1)
    n = m['kg']['n']
    soll = p.kugel_d if p.rille == 'fest' else (2*p.schmiegung-1)*p.kugel_d
    assert np.allclose(L, soll), 'Stablaenge'
    # Moment je Axialkraft jeder Feder: muss exakt p/(2 pi) sein
    e = t/L[:, None]
    A = X[m['federn']].mean(1)                   # Kugelmitte
    mz = A[:, 0]*e[:, 1]-A[:, 1]*e[:, 0]
    assert np.allclose(np.abs(mz/e[:, 2]), p.steigung/2/np.pi), 'Federrichtung'
    for E in (m['Es'], m['Ek']):
        assert hex_volumen(X[E]).min() > 0, 'Element mit negativem Volumen'
    nk = [len(f) for f in m['flecke'][:4*n]]
    ndof = 3*len(X)
    return dict(kugeln=n, federn=2*n, kopplungen=len(m['ref']),
                knoten=len(X), hexaeder=len(m['Es'])+len(m['Ek']), ndof=ndof,
                knoten_je_kopplung=(min(nk), max(nk)))


###############################################################################
# 4) Elementmatrizen C3D8 (2x2x2) fuer Energie und Kontrollrechnung
###############################################################################
_S = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
               [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], dtype=float)


def _gradient(Xe, g):
    f = 1+_S*g
    dN = 0.125*np.column_stack([_S[:, 0]*f[:, 1]*f[:, 2],
                                _S[:, 1]*f[:, 0]*f[:, 2],
                                _S[:, 2]*f[:, 0]*f[:, 1]])
    J = np.einsum('eai,aj->eij', Xe, dN)
    return np.einsum('aj,eji->eai', dN, np.linalg.inv(J)), np.linalg.det(J)


def hex_volumen(Xe):
    return np.min([_gradient(Xe, g)[1] for g in _S/np.sqrt(3)], axis=0)


def hex_steifigkeit(Xe, E, nu):
    mu, la = E/2/(1+nu), E*nu/(1+nu)/(1-2*nu)
    D = np.diag([2*mu]*3+[mu]*3)
    D[:3, :3] += la
    K = np.zeros((len(Xe), 24, 24))
    for g in _S/np.sqrt(3):
        G, dV = _gradient(Xe, g)
        B = np.zeros((len(Xe), 6, 24))
        for i in range(3):
            B[:, i, i::3] = G[:, :, i]
        for z, (i, j) in enumerate(((0, 1), (1, 2), (0, 2))):
            B[:, 3+z, i::3] = G[:, :, j]
            B[:, 3+z, j::3] = G[:, :, i]
        K += np.einsum('eki,kl,elj,e->eij', B, D, B, dV, optimize=True)
    return K


###############################################################################
# 5) .inp schreiben
###############################################################################
def schreibe_inp(m, datei):
    p, X = m['p'], m['X']
    n = m['kg']['n']
    z = []

    def liste(k):
        k = [str(int(i)+1) for i in k]
        z.extend(', '.join(k[i:i+12]) for i in range(0, len(k), 12))

    z += ['*HEADING',
          'KGT mit Hertz-Federn, Lastfall %s, erzeugt mit kgt_modell.py (mm, N)'
          % p.lastfall]
    z += ['** %s = %s' % kv for kv in asdict(p).items()]
    z.append('*NODE')
    z += ['%i, %.12g, %.12g, %.12g' % (i+1, *x) for i, x in enumerate(X)]
    nr = 1
    for name, E, typ in (('SPINDEL', m['Es'], 'C3D8'),
                         ('KOLBEN', m['Ek'], 'C3D8'),
                         ('KUGELN_1', m['federn'][:n], 'T3D2'),
                         ('KUGELN_2', m['federn'][n:], 'T3D2')):
        z.append('*ELEMENT, TYPE=%s, ELSET=%s' % (typ, name))
        for e in E:
            z.append(', '.join(map(str, [nr]+[int(k)+1 for k in e])))
            nr += 1
    for i, (r, f) in enumerate(zip(m['ref'], m['flecke'])):
        z.append('*SURFACE, NAME=F%i, TYPE=NODE' % (i+1))
        liste(f)
        z.append('*COUPLING, CONSTRAINT NAME=K%i, REF NODE=%i, SURFACE=F%i'
                 % (i+1, r+1, i+1))
        z += ['*DISTRIBUTING', '1, 3']
    z.append('*NSET, NSET=LAGER')
    liste(m['enden'])
    z.append('*NSET, NSET=FUEHRUNG')
    liste(m['band'])
    z += ['*MATERIAL, NAME=STAHL', '*ELASTIC',
          '%g, %g' % (p.e_modul, p.nu), '*MATERIAL, NAME=KUGEL']
    z += kugelmaterial(p)
    z += ['*SOLID SECTION, ELSET=%s, MATERIAL=%s' % s for s in
          (('SPINDEL', 'STAHL'), ('KOLBEN', 'STAHL'),
           ('KUGELN_1', 'KUGEL'), ('KUGELN_2', 'KUGEL'))]
    z += ['*BOUNDARY', 'LAGER, 1, 3', 'FUEHRUNG, 2, 2']
    if p.fuehrung_spiel == 0:
        z.append('FUEHRUNG, 1, 1')
    else:
        z += ['%i, 1, 1, %.9g' % (k+1, w)
              for k, w in zip(m['band'], m['band_ux'])]
    z += ['*STEP, INC=1', '*STATIC', '1.0, 1.0',
          '*SOLVER CONTROLS', '40, 1e-3', '*CLOAD']
    z += ['%i, %i, %.10g' % (k+1, d, f) for k, d, f in m['lasten']]
    z.append('*END STEP')
    os.makedirs(os.path.dirname(os.path.abspath(datei)), exist_ok=True)
    with open(datei, 'w') as f:
        f.write('\n'.join(z)+'\n')


###############################################################################
# 6) Auswertung
###############################################################################
def werte_aus(m, u, freac):
    # u: Verschiebungen [nnp, 3], freac: Auflagerkraefte (alle Freiheitsgrade)
    p, X = m['p'], m['X']
    n = m['kg']['n']
    k = kugelkraefte(m, u)
    d, Q, Fk, mz = k['d'], k['Q'], k['Fk'], k['mz']
    U = {}
    for name, E in (('spindel', m['Es']), ('kolben', m['Ek'])):
        ue = u[E].reshape(len(E), 24)
        K = hex_steifigkeit(X[E], p.e_modul, p.nu)
        U[name] = float(0.5*np.einsum('ei,eij,ej->', ue, K, ue))/1e3
    U['kugeln'] = float(0.4*p.hertz_k*np.sum(d**2.5))/1e3   # Integral Q d(delta)
    arbeit = sum(f*u[k, a-1] for k, a, f in m['lasten'])/1e3
    # Fuehrungsbaender (-z, +z): Kraft auf den Kolben in x, Arbeit bei Spiel
    Rx = np.asarray(freac)[3*m['band']]
    zb = X[m['band'], 2]-p.stellung
    fuehrung = [float(Rx[s*zb > 0].sum())/1e3 for s in (-1, 1)]
    arbeit += float(Rx@m['band_ux'])/1e3
    innen = 2*(U['spindel']+U['kolben'])+k['arbeit']/1e3
    Fz = Fk[:, 2].sum()
    return dict(
        Q1=Q[:n].tolist(), Q2=Q[n:].tolist(),
        druckwinkel_1=k['winkel'][:n].tolist(),
        axialkraft_kN=Fz/1e3, soll_axialkraft_kN=p.kraft/1e3,
        spindelmoment_Nm=mz/1e3,
        soll_moment_Nm=p.kraft*p.steigung/2/np.pi/1e3,
        querkraft_kugeln_kN=float(np.hypot(*Fk[:, :2].sum(0)))/1e3,
        Q_mittel_kN=p.kraft/(n*np.sin(np.radians(p.druckwinkel))
                             * np.cos(m['kg']['gamma']))/1e3,
        Q_max_kN=Q.max()/1e3, Q_max_gegenflanke_kN=Q[n:].max()/1e3,
        kugeln_tragend=int(np.sum((Q[:n] > 1) | (Q[n:] > 1))),
        kugeln_gegenflanke=int(np.sum(Q[n:] > 1)),
        fuehrung_kN=fuehrung, energie_J=U, kraft_mal_weg_J=arbeit, energiebilanz_J=innen)


def balkenmodell(p):
    # Vergleich: Spindel und Kolben als Zugstaebe, Kugeln als Axialfedern,
    # Spindel an beiden Enden gehalten, Kraft in Kolbenmitte
    kg = kugeln(p)
    z = kg['M'][:, 2]
    n = len(z)
    ck = np.sin(np.radians(p.druckwinkel))*np.cos(kg['gamma'])
    EAs = p.e_modul*np.pi/4*p.kern_d**2
    EAk = p.e_modul*np.pi/4*(p.kolben_d**2-p.bohrung_d**2)
    zs = np.r_[-p.lagermitte, z, p.lagermitte]
    im = n//2                                        # Kugel in Kolbenmitte
    N = 2*n
    K0 = np.zeros((N, N))
    for i in range(n+1):
        k = EAs/(zs[i+1]-zs[i])
        for a, b, s in ((i-1, i-1, 1), (i, i, 1), (i-1, i, -1), (i, i-1, -1)):
            if 0 <= a < n and 0 <= b < n:
                K0[a, b] += s*k
    for i in range(n-1):
        k = EAk/(z[i+1]-z[i])
        a, b = n+i, n+i+1
        K0[a, a] += k; K0[b, b] += k; K0[a, b] -= k; K0[b, a] -= k
    f = np.zeros(N)
    f[n+im] = -p.kraft
    u = np.r_[np.zeros(n), np.full(n, -0.07)]
    for _ in range(100):
        d = np.maximum((u[:n]-u[n:])*ck+p.delta_0, 0)
        Q, k = p.hertz_k*d**1.5, 1.5*p.hertz_k*np.sqrt(d)+1.0
        r = f-K0@u
        r[:n] -= Q*ck; r[n:] += Q*ck
        if np.linalg.norm(r) < 1e-6*p.kraft:
            break
        K = K0.copy()
        i = np.arange(n)
        K[i, i] += k*ck*ck; K[n+i, n+i] += k*ck*ck
        K[i, n+i] -= k*ck*ck; K[n+i, i] -= k*ck*ck
        u += np.linalg.solve(K, r)
    else:
        sys.exit('Balkenmodell konvergiert nicht')
    return Q


def rechne(m, inp, ordner):
    # Rechnung mit dem Simple-FEM-code
    from FEM import fem
    erg = fem(inp, ordner, return_all=True)
    return erg['u'][:3*len(m['X'])].reshape(-1, 3), erg


def main():
    a = argparse.ArgumentParser(description='KGT-Modell mit Hertz-Federn')
    a.add_argument('--netz', choices=list(NETZE), default='grob')
    a.add_argument('--rechnen', action='store_true',
                   help='mit FEM.py rechnen und auswerten')
    a.add_argument('--ordner', default=os.path.join(HIER, 'ergebnisse'))
    std = Parameter()
    for k, v in asdict(std).items():
        a.add_argument('--'+k, type=type(v), default=None,
                       help='Standard: %s' % v)
    a = vars(a.parse_args())
    w = dict(NETZE[a['netz']])
    w.update({k: a[k] for k in asdict(std) if a[k] is not None})
    p = Parameter(**w)
    m = baue(p)
    info = pruefe(m)
    name = 'kgt_%s_%s' % (p.lastfall, a['netz'])
    if p.rille == 'bogen':
        name += '_bogen'
    inp = os.path.join(a['ordner'], name+'.inp')
    schreibe_inp(m, inp)
    for k, v in info.items():
        print('%-22s %s' % (k, v))
    print('geschrieben:', inp)
    if not a['rechnen']:
        return
    if a['netz'] != 'grob':
        print('Hinweis: die Elementschleife bestimmt die Rechenzeit, '
              'schneller ist kgt_kontrolle.py')
    u, erg = rechne(m, inp, a['ordner'])
    e = werte_aus(m, u, erg['freac'])
    e['Q_balken'] = balkenmodell(p).tolist()
    e['parameter'] = asdict(p)
    e['modell'] = info
    with open(os.path.join(a['ordner'], name+'.json'), 'w') as f:
        json.dump(e, f, indent=1)
    np.save(os.path.join(a['ordner'], name+'_u.npy'), u)
    drucke(e)


def drucke(e):
    print('\nErgebnis')
    for k, v in e.items():
        if k not in ('Q1', 'Q2', 'Q_balken', 'druckwinkel_1', 'parameter', 'modell'):
            print('  %-24s %s' % (k, v))


if __name__ == '__main__':
    main()
