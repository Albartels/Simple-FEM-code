#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Gesamtmodell Lenkgetriebe: Spindel + Kugeln (Hertz-Federn) + Kolben mit
# Zahnluecken + Zahnkontakt (node-to-surface) + Segmentwelle.
#
# Kraftfluss: Moment und Kraft am Lenkstockhebel -> Segmentzahn -> Kontakt ->
# Kolben -> Kugeln -> Spindel -> Axiallager. Die Zahnkraft wird also nicht
# mehr vorgegeben, sie stellt sich ueber den Kontakt ein.
#
# Aufruf aus dem Hauptordner des Codes:
#   python kgt/kgt_verzahnung.py                          # nur .inp schreiben
#   python kgt/kgt_verzahnung.py --rechnen                # mit FEM.py rechnen
#   python kgt/kgt_verzahnung.py --rechnen --lenkwinkel 45
#   python kgt/kgt_verzahnung.py --rechnen --schnell      # lineare Elemente
#                                    nur einmal berechnen, gleiches Ergebnis
# Annahmen und Grenzen: siehe kgt/README.md
###############################################################################

import argparse
import json
import os
import sys
import time
from dataclasses import dataclass, asdict

import numpy as np

from kgt_modell import (Parameter, HIER, kugeln, vollwelle, ebenen, flecken,
                        federknoten, kugelmaterial, kugelkraefte,
                        hex_steifigkeit, hex_volumen, _gradient, _S)
from gehaeuse_netz import gehaeuse
from verzahnung_netz import GRAD, waelzradius, kolbenweg, kolben, segmentwelle


@dataclass
class Verzahnung(Parameter):
    lenkwinkel: float = 0.0       # Grad, legt die Kolbenstellung fest
    # Federn: 1 um Vorspannung, damit die erste Newton-Iteration im
    # Einzugsbereich des Kontakts bleibt (Kugeln federn rund 50 um ein)
    delta_0: float = 0.001
    # Verzahnung, 17-mm-Variante, Mitte der Zahnbreite
    modul: float = 12.0
    x_profil: float = 0.71
    breite: float = 115.0
    kopfkreis_r: float = 78.97
    fusskreis_r: float = 55.09
    fussradius: float = 5.44      # Werkzeugradius am Segmentzahnfuss
    luecke_tiefe: float = 11.16   # Kolben, ab Bezugslinie
    luecke_radius: float = 4.5
    freiraum_x: float = 54.0
    # Segmentwelle
    welle_d: float = 85.0
    hals_d: float = 77.0
    y_lager: float = 80.5         # Radiallager bei y = +/- y_lager
    y_hebel: float = -150.0
    hebel_l: float = 220.0
    # Kontakt
    penalty: float = 5.0e6        # N/mm je Knoten
    eindringung: float = 0.001    # Startwert, schliesst den Kontakt
    # Axiallager der Spindel: Steifigkeit je Lager in N/um, 0 = starr
    axiallager_c: float = 0.0
    # Kolbenfuehrung: 'baender' (starre Ringe, fuehrung_spiel) oder 'bohrung'
    # (elastisches Gehaeuse, Kolben laeuft mit bohrung_spiel in der Bohrung)
    fuehrung: str = 'baender'
    bohrung_spiel: float = 0.062  # radial, groesstes Spiel H7/f7 bei 170 mm
    wand: float = 11.0
    gehaeuse_l: float = 392.0
    gehaeuse_e: float = 169000.0  # GJS-500-7
    gehaeuse_nu: float = 0.275
    fenster_z: float = 78.0       # halbe Laenge der Oeffnung zum Segment
    fenster_y: float = 60.0       # halbe Breite
    kammer_x: float = 212.0       # Oberkante der Segmentkammer
    bock_z: tuple = (122.5, 183.5)
    y_rahmen: float = 156.0
    # Kontakt Kolben/Bohrung je Knoten: N = k d^n. Etwa so steif wie die
    # Gehaeusewand unter einem Knoten, steifere Werte lassen Newton flattern
    k_bohrung: float = 1.0e6
    n_bohrung: float = 1.0
    inkremente: int = 1
    el_gehaeuse: float = 14.0
    w_gehaeuse: float = 12.0
    n_wand: int = 2
    n_kammer: int = 6
    n_bock: int = 3
    # Netz
    x_schnitt: float = 32.0
    x_flach: float = 80.0
    n_fuss: int = 2
    n_flanke: int = 5
    n_zahn: int = 4
    n_grund: int = 2
    n_kranz: int = 2
    n_ring_welle: int = 2
    n_breite: int = 10
    n_grundschicht: int = 1
    el_welle: float = 22.0
    el_schulter: float = 11.0
    w_rohr: float = 16.0
    y_kolben: tuple = (0, 7, 15, 24, 34, 45, 57.5, 68)
    n_radial: int = 3


NETZE = {
    'grob': {},
    # Zahnprofil verfeinert, Rest wie grob
    'fein': dict(n_fuss=4, n_flanke=9, n_zahn=6, n_grund=4, n_kranz=3,
                 n_grundschicht=2, el_schulter=13.0, n_breite=12),
}

SEITEN = {1: (0, 1, 2, 3), 2: (4, 7, 6, 5), 3: (0, 4, 5, 1), 4: (1, 5, 6, 2),
          5: (2, 6, 7, 3), 6: (3, 7, 4, 0)}


def suche(X, P, tol=1e-5):
    from scipy.spatial import cKDTree
    d, i = cKDTree(X).query(P)
    assert d.max() < tol, 'Knoten nicht gefunden'
    return np.unique(i)


def seiten(E, menge):
    # Elementflaechen, deren vier Knoten alle in der Menge liegen
    aus = []
    for s, k in SEITEN.items():
        e = np.where(np.isin(E[:, k], menge).all(1))[0]
        aus += [(int(i), s) for i in e]
    return aus


def baue(p):
    phi = p.lenkwinkel*GRAD
    p.stellung = float(kolbenweg(p, phi))
    p.lastfall = 'verzahnung'
    kg = kugeln(p)
    halb = np.ceil(np.abs(kg['M'][:, 2]-p.stellung).max()+5.0)
    zs = ebenen([-p.lagermitte, p.stellung-halb, p.stellung+halb,
                 p.lagermitte], [p.el_axial_aussen,
                                 2*halb/(2*max(1, round(halb/p.el_axial))),
                                 p.el_axial_aussen])
    Xs, Es = vollwelle(p.kern_d/2, p.n_umfang_spindel, p.n_ring, zs)
    k = kolben(p, p.stellung)
    w = segmentwelle(p, phi)
    # Segment minimal gegen die tragende Flanke drehen
    d = p.eindringung/waelzradius(p, phi)/np.cos(p.alpha*GRAD)
    c, s = np.cos(d), np.sin(d)

    def dreh(P):
        x, z = P[:, 0]-p.achsabstand, P[:, 2]
        return np.column_stack([p.achsabstand+c*x-s*z, P[:, 1], s*x+c*z])
    n1, n2 = len(Xs), len(Xs)+len(k['X'])
    X = np.vstack([Xs, k['X'], dreh(w['X'])])
    n3 = len(X)
    Ek, Ew = k['E']+n1, w['E']+n2
    r = np.hypot(X[:n2, 0], X[:n2, 1])
    nr = np.arange(n3)
    spindel, kolb, welle = nr[:n1], nr[n1:n2], nr[n2:]
    tol = 1e-6
    mantel = spindel[np.abs(r[:n1]-p.kern_d/2) < tol]
    bohrung = kolb[np.abs(r[n1:]-p.bohrung_d/2) < tol]
    aussen = kolb[np.abs(r[n1:]-p.kolben_d/2) < tol]
    za = X[aussen, 2]-p.stellung
    A = p.fuehrung_l/2
    band = aussen[np.abs(np.abs(za)-A) <= p.fuehrung_b/2+tol]
    enden = spindel[np.abs(np.abs(X[:n1, 2])-p.lagermitte) < tol]

    # Kontaktpaare: Segmentflanke (Slave) gegen Kolbenflanke (Master)
    paare = []
    for z in (-1, 0, 1):
        sl = welle[suche(X[n2:], dreh(w['flanke'][z]))]
        ms = kolb[suche(X[n1:n2], k['flanke'][z])]
        fl = seiten(Ek, ms)
        paare.append(dict(zahn=z, slave=sl, master=ms, flaechen=fl,
                          kontakt=w['kontakt'].get(z)))

    # Federn
    fe, flecke, Xf = [], [], []
    for (ka, kb), (a, b) in federknoten(p, kg):
        fa = flecken(X, mantel, ka, p.einflussradius)
        fb = flecken(X, bohrung, kb, p.einflussradius)
        for i in range(kg['n']):
            fe.append([n3+len(Xf), n3+len(Xf)+1])
            Xf += [a[i], b[i]]
            flecke += [fa[i], fb[i]]
    ref = [n3+i for i in range(len(Xf))]

    # starre Ringe der Segmentwelle: zwei Radiallager und Hebel
    rw = np.hypot(X[:, 0]-p.achsabstand, X[:, 2])
    ringe = []
    for name, y in (('LAGER_A', p.y_lager), ('LAGER_B', -p.y_lager),
                    ('HEBEL', p.y_hebel)):
        e = welle[np.abs(X[welle, 1]-y) < tol]
        ringe.append((name, n3+len(Xf)+len(ringe), np.array([p.achsabstand, y,
                                                             0.0]),
                      e[rw[e] > rw[e].max()-1e-4]))
    X = np.vstack([X, Xf]+[q[2][None] for q in ringe])
    m2 = dict(Eg=np.zeros((0, 8), dtype=int), spalt=np.zeros((0, 2), dtype=int),
              rahmen=[], keil=[], lager=[])
    if p.axiallager_c > 0:
        # starre Endflaeche -> Lagerknoten -> Stab (k = E A/L) -> fester Punkt
        for sz in (-1, 1):
            q = len(X)
            X = np.vstack([X, [[0, 0, sz*(p.lagermitte+5)],
                               [0, 0, sz*(p.lagermitte+15)]]])
            m2['lager'].append((q, q+1, enden[sz*X[enden, 2] > 0]))
    if p.fuehrung == 'bohrung':
        g = gehaeuse(p)
        o = len(X)
        X = np.vstack([X, g['X']])
        m2['Eg'], m2['rahmen'] = g['E']+o, g['rahmen']+o
        bo = g['bohrung']+o
        # Spaltelemente: Kolbenmantel gegen Punkt der Bohrung, radial
        from scipy.spatial import cKDTree
        z0 = X[aussen, 2]
        fi = np.abs(np.arctan2(X[aussen, 1], X[aussen, 0]))
        imfenster = (np.abs(z0) < p.fenster_z) & (
            np.abs(X[aussen, 1]) < p.fenster_y) & (fi < np.pi/2)
        kn = aussen[~imfenster & (np.abs(z0) < p.gehaeuse_l/2)]
        P = X[kn].copy()
        P[:, :2] *= g['ri']/(p.kolben_d/2)
        _, nb = cKDTree(X[bo]).query(P, 4)
        o = len(X)
        X = np.vstack([X, P])
        m2['spalt'] = np.column_stack([np.arange(len(kn))+o, kn])
        m2['spalt_knoten'] = [np.sort(bo[i]) for i in nb]
        # Verdrehsicherung: Nut unten (x = -R), haelt y
        m2['keil'] = aussen[(np.abs(X[aussen, 1]) < 9.0) & (X[aussen, 0] < 0)
                            & (np.abs(za) < 72.0)]
        assert len(m2['keil']) > 2
    e = welle[np.abs(X[welle, 1]-116.0) < tol]
    axial = int(e[np.argmin(rw[e])])

    # Last am Hebel: Kraft in z am Hebelende (x = achsabstand + hebel_l)
    M = p.kraft*waelzradius(p, phi)
    FH = M/p.hebel_l
    return dict(m2, p=p, X=X, Es=Es, Ek=Ek, Ew=Ew, federn=np.array(fe), ref=ref,
                flecke=flecke, enden=enden, band=band, kg=kg, paare=paare,
                ringe=ringe, axial=axial, moment=M, hebelkraft=FH,
                band_ux=p.fuehrung_spiel*(X[band, 2]-p.stellung)/A,
                fuss_kolben=kolb[suche(X[n1:n2], k['fuss'])],
                fuss_welle=welle[suche(X[n2:n3], dreh(w['fuss']))], n3=n3)


def pruefe(m):
    X = m['X']
    for E in (m['Es'], m['Ek'], m['Ew'], m['Eg']):
        assert len(E) == 0 or hex_volumen(X[E]).min() > 0, 'Element mit negativem Volumen'
    # jeder Strukturknoten gehoert zu einem Element
    assert len(np.unique(np.concatenate([m[k].ravel() for k in
                                         ('Es', 'Ek', 'Ew')]))) == m['n3']
    return dict(knoten=len(X), hexaeder=sum(len(m[k]) for k in
                                            ('Es', 'Ek', 'Ew', 'Eg')),
                federn=len(m['federn']), kopplungen=len(m['ref'])+3+len(m['spalt'])
                + len(m['lager']), spaltelemente=len(m['spalt']),
                ndof=3*len(X)+3,
                kontaktknoten=sum(len(q['slave']) for q in m['paare']))


def schreibe_inp(m, datei):
    p, X = m['p'], m['X']
    n = m['kg']['n']
    z = []

    def liste(k):
        k = [str(int(i)+1) for i in k]
        z.extend(', '.join(k[i:i+12]) for i in range(0, len(k), 12))

    z += ['*HEADING', 'Lenkgetriebe: KGT, Kolben, Zahnkontakt, Segmentwelle, '
          'erzeugt mit kgt_verzahnung.py (mm, N)']
    z += ['** %s = %s' % kv for kv in asdict(p).items()]
    z.append('*NODE')
    z += ['%i, %.12g, %.12g, %.12g' % (i+1, *x) for i, x in enumerate(X)]
    nr, start = 1, {}
    for name, E, typ in (('SPINDEL', m['Es'], 'C3D8'),
                         ('KOLBEN', m['Ek'], 'C3D8'),
                         ('WELLE', m['Ew'], 'C3D8'),
                         ('GEHAEUSE', m['Eg'], 'C3D8'),
                         ('KUGELN_1', m['federn'][:n], 'T3D2'),
                         ('KUGELN_2', m['federn'][n:], 'T3D2'),
                         ('SPALT', m['spalt'], 'T3D2'),
                         ('AXIALLAGER', [q[:2] for q in m['lager']], 'T3D2')):
        if len(E) == 0:
            continue
        z.append('*ELEMENT, TYPE=%s, ELSET=%s' % (typ, name))
        start[name] = nr
        for e in E:
            z.append(', '.join(map(str, [nr]+[int(k)+1 for k in e])))
            nr += 1
    for i, (r, f) in enumerate(zip(m['ref'], m['flecke'])):
        z.append('*SURFACE, NAME=F%i, TYPE=NODE' % (i+1))
        liste(f)
        z += ['*COUPLING, CONSTRAINT NAME=K%i, REF NODE=%i, SURFACE=F%i'
              % (i+1, r+1, i+1), '*DISTRIBUTING', '1, 3']
    for i, (e, f) in enumerate(zip(m['spalt'], m.get('spalt_knoten', []))):
        z.append('*SURFACE, NAME=B%i, TYPE=NODE' % (i+1))
        liste(f)
        z += ['*COUPLING, CONSTRAINT NAME=KB%i, REF NODE=%i, SURFACE=B%i'
              % (i+1, e[0]+1, i+1), '*DISTRIBUTING', '1, 3']
    for i, (a, b, kn) in enumerate(m['lager']):
        z.append('*SURFACE, NAME=ENDE%i, TYPE=NODE' % (i+1))
        liste(kn)
        z += ['*COUPLING, CONSTRAINT NAME=AX%i, REF NODE=%i, SURFACE=ENDE%i'
              % (i+1, a+1, i+1), '*KINEMATIC', '3, 3']
    for name, r, _, kn in m['ringe']:
        z.append('*SURFACE, NAME=%s_RING, TYPE=NODE' % name)
        liste(kn)
        z += ['*COUPLING, CONSTRAINT NAME=%s, REF NODE=%i, SURFACE=%s_RING'
              % (name, r+1, name), '*KINEMATIC', '1, 1', '3, 3', '5, 5']
    for q in m['paare']:
        t = 'M1' if q['zahn'] < 0 else str(q['zahn'])
        z.append('*SURFACE, NAME=SEGMENT_%s, TYPE=NODE' % t)
        liste(q['slave'])
        z.append('*SURFACE, NAME=KOLBEN_%s, TYPE=ELEMENT' % t)
        z += ['%i, S%i' % (start['KOLBEN']+e, s) for e, s in q['flaechen']]
        z += ['*CONTACT PAIR, PENALTY=%g' % p.penalty,
              'SEGMENT_%s, KOLBEN_%s' % (t, t)]
    z.append('*NSET, NSET=LAGER')
    liste(m['enden'])
    z.append('*NSET, NSET=FUEHRUNG')
    liste(m['band'])
    z += ['*MATERIAL, NAME=STAHL', '*ELASTIC',
          '%g, %g' % (p.e_modul, p.nu), '*MATERIAL, NAME=KUGEL']
    z += kugelmaterial(p)
    z += ['*SOLID SECTION, ELSET=%s, MATERIAL=%s' % s for s in
          (('SPINDEL', 'STAHL'), ('KOLBEN', 'STAHL'), ('WELLE', 'STAHL'),
           ('KUGELN_1', 'KUGEL'), ('KUGELN_2', 'KUGEL'))]
    if len(m['Eg']):
        z += ['*MATERIAL, NAME=GJS', '*ELASTIC', '%g, %g'
              % (p.gehaeuse_e, p.gehaeuse_nu), '*MATERIAL, NAME=SPALT',
              '*HERTZ', '%g, %g, %g' % (-p.bohrung_spiel, p.k_bohrung,
                                        p.n_bohrung),
              '*SOLID SECTION, ELSET=GEHAEUSE, MATERIAL=GJS',
              '*SOLID SECTION, ELSET=SPALT, MATERIAL=SPALT']
    if m['lager']:
        z += ['*SOLID SECTION, ELSET=AXIALLAGER, MATERIAL=STAHL',
              '%.9g' % (p.axiallager_c*1e3*10.0/p.e_modul)]
    z += ['*BOUNDARY', 'LAGER, 1, 2' if m['lager'] else 'LAGER, 1, 3']
    for a, b, _ in m['lager']:
        z += ['%i, 1, 2' % (a+1), '%i, 1, 3' % (b+1)]
    if len(m['Eg']):
        z += ['%i, 1, 3' % (k+1) for k in m['rahmen']]
        z += ['%i, 2, 2' % (k+1) for k in m['keil']]
    else:
        z.append('FUEHRUNG, 2, 2')
    if len(m['Eg']):
        pass
    elif p.fuehrung_spiel == 0:
        z.append('FUEHRUNG, 1, 1')
    else:
        z += ['%i, 1, 1, %.9g' % (k+1, w)
              for k, w in zip(m['band'], m['band_ux'])]
    rp = {q[0]: q[1]+1 for q in m['ringe']}
    z += ['%i, 1, 3' % rp['LAGER_A'], '%i, 1, 3' % rp['LAGER_B'],
          '%i, 2, 2' % rp['HEBEL'], '%i, 2, 2' % (m['axial']+1)]
    z += ['*STEP, INC=%i' % p.inkremente, '*STATIC',
          '%.9g, 1.0' % (1.0/p.inkremente), '*SOLVER CONTROLS',
          '60, 1e-2', '*CLOAD', '%i, 3, %.10g' % (rp['HEBEL'],
                                                  m['hebelkraft']),
          '%i, 5, %.10g' % (rp['HEBEL'], -m['moment']), '*END STEP']
    os.makedirs(os.path.dirname(os.path.abspath(datei)), exist_ok=True)
    with open(datei, 'w') as f:
        f.write('\n'.join(z)+'\n')


###############################################################################
# Rechnung und Auswertung
###############################################################################
def spannung(X, E, U, e_modul, nu, gauss=False):
    # Spannungen [nel, 8, 6] (xx, yy, zz, xy, yz, xz) an den Elementecken
    # oder in den Gausspunkten
    mu, la = e_modul/2/(1+nu), e_modul*nu/(1+nu)/(1-2*nu)
    ue = U[E]
    aus = []
    for g in _S/(np.sqrt(3) if gauss else 1.0):
        G, dV = _gradient(X[E], g)
        H = np.einsum('eai,eaj->eij', ue, G)
        e = 0.5*(H+H.transpose(0, 2, 1))
        s = 2*mu*e+la*np.trace(e, axis1=1, axis2=2)[:, None, None]*np.eye(3)
        aus.append(np.column_stack([s[:, 0, 0], s[:, 1, 1], s[:, 2, 2],
                                    s[:, 0, 1], s[:, 1, 2], s[:, 0, 2]]))
    return np.array(aus).transpose(1, 0, 2)


def hauptspannungen(X, E, U, p, knoten):
    # gemittelte Knotenspannungen: groesste und kleinste Hauptspannung
    s = spannung(X, E, U, p.e_modul, p.nu)
    S = np.zeros((len(X), 6))
    n = np.zeros(len(X))
    np.add.at(S, E, s)
    np.add.at(n, E, 1)
    t = S[knoten]/n[knoten][:, None]
    M = np.zeros((len(knoten), 3, 3))
    for i, (a, b) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (1, 2),
                                (0, 2))):
        M[:, a, b] = M[:, b, a] = t[:, i]
    w = np.linalg.eigvalsh(M)
    return w[:, 2], w[:, 0]


def schnelle_assemblierung(m):
    # gleiche Schnittstelle wie src_FEM/main/assembly.py. Die Hexaeder sind
    # linear-elastisch: Ke wird einmal fuer alle berechnet. Federn rechnet
    # weiter das Element des Codes.
    from src_FEM.element.element_spring import element_spring
    from src_FEM.element.element_spring_groove import element_spring_groove
    from src_FEM.element.element_truss import element_truss
    routinen = {3: element_truss, 4: element_spring, 5: element_spring_groove}
    from src_FEM.main.sparse_matrix import SparseAssembler, add_to_matrix
    import scipy.sparse as sp
    p, X = m['p'], m['X']
    ns = sum(len(m[k]) for k in ('Es', 'Ek', 'Ew'))
    E = np.vstack([m['Es'], m['Ek'], m['Ew'], m['Eg']])
    K = hex_steifigkeit(X[E[:ns]], p.e_modul, p.nu)
    if len(m['Eg']):
        K = np.concatenate([K, hex_steifigkeit(X[m['Eg']], p.gehaeuse_e,
                                               p.gehaeuse_nu)])
    g = (3*E[:, :, None]+np.arange(3)).reshape(len(E), 24)
    dV = np.array([_gradient(X[E], v)[1] for v in _S/np.sqrt(3)]).T
    klein = {}

    def assembly(ndm, ndf, nnp, nel, elements, b_vec, u, fvol, fdyn, fint, KK):
        n = len(fint)
        if 'K' not in klein:
            a = SparseAssembler(n)
            a.add_blocks(g, K)
            klein['K'] = a.tocsr().tocoo()
        k = klein['K']
        fint -= k @ u[:, 0]
        KK.rows.append(k.row.astype(np.int64))
        KK.cols.append(k.col.astype(np.int64))
        KK.vals.append(k.data)
        for e in range(len(E), nel):
            el = elements[e]
            gd = np.reshape(el.edof, 6, order='F')
            routine = routinen[el.mat.Element_type]
            r = routine(e, ndm, ndf, el.nen, el.nqp, el.nst, el.mat,
                        b_vec, el.Xe, u[np.array(el.edof), 0],
                        el.statVar, el.statVar0)
            fint[gd] += r[2]
            add_to_matrix(KK, gd, r[3])
        # Spannungen fuer die .vtu-Ausgabe
        U = u[:3*len(X), 0].reshape(-1, 3)
        s = spannung(X, E[:ns], U, p.e_modul, p.nu, gauss=True)
        if len(m['Eg']):
            s = np.concatenate([s, spannung(X, m['Eg'], U, p.gehaeuse_e,
                                            p.gehaeuse_nu, gauss=True)])
        s = np.einsum('egi,eg->ei', s, dV)/dV.sum(1)[:, None]
        for e in range(len(E)):
            elements[e].statVar[:9] = s[e, [0, 3, 5, 3, 1, 4, 5, 4, 2]]
        return 0
    return assembly


def rechne(m, inp, ordner, schnell=False):
    import FEM
    alt = FEM.assembly
    if schnell:
        FEM.assembly = schnelle_assemblierung(m)
    try:
        erg = FEM.fem(inp, ordner, return_all=True)
    finally:
        FEM.assembly = alt
    return erg['u'][:3*len(m['X'])].reshape(-1, 3), erg


def werte_aus(m, u, erg):
    p, X = m['p'], m['X']
    n = m['kg']['n']
    phi = p.lenkwinkel*GRAD
    k = kugelkraefte(m, u)
    d, Q, Fk, mz = k['d'], k['Q'], k['Fk'], k['mz']
    U = {}
    for name, E in (('spindel', m['Es']), ('kolben', m['Ek']),
                    ('segmentwelle', m['Ew']), ('gehaeuse', m['Eg'])):
        if len(E) == 0:
            continue
        ue = u[E].reshape(len(E), 24)
        K = hex_steifigkeit(X[E], *((p.gehaeuse_e, p.gehaeuse_nu)
                                    if name == 'gehaeuse' else
                                    (p.e_modul, p.nu)))
        U[name] = float(0.5*np.einsum('ei,eij,ej->', ue, K, ue))/1e3
    U['kugeln'] = float(0.4*p.hertz_k*np.sum(d**2.5-p.delta_0**2.5))/1e3
    zaehne, fc = [], np.zeros(3)
    U['kontakt'] = 0.0
    arbeit_k = 0.0
    for q, c in zip(m['paare'], erg['contacts']):
        f = c.fcont[:3*len(X)].reshape(-1, 3)
        F = -f[q['slave']].sum(0)                  # Kraft auf den Kolben
        g = np.nan_to_num(np.minimum(c.gap, 0))
        U['kontakt'] += float(0.5*p.penalty*np.sum(g**2))/1e3
        arbeit_k -= float(np.sum(f*u))/1e3
        fc += F
        # Linienlast ueber der Zahnbreite (Randknoten: halbe Breite)
        y = np.round(X[q['slave'], 1], 6)
        yb = np.unique(y)
        kn = np.array([np.linalg.norm(f[q['slave']][y == v].sum(0))
                       for v in yb])
        b = np.gradient(yb)
        b[[0, -1]] *= 0.5
        zaehne.append(dict(zahn=q['zahn'], y=yb.tolist(),
                           linienlast_kN_mm=(kn/b/1e3).tolist(), kraft_kN=(F/1e3).tolist(),
                           knoten=int(np.sum(c.gap < 0)),
                           rho=None if q['kontakt'] is None else
                           float(q['kontakt']['rho'])))
    R = np.asarray(erg['freac'])
    band = m['band']
    zb = X[band, 2]-p.stellung
    rp = {q[0]: q[1] for q in m['ringe']}
    ndf = 3
    from src_FEM.main.coupling_constraint import global_dof
    th = erg['u'][global_dof(rp['HEBEL']+1, 5, ndf, erg['rotdofs'])]
    W = (m['hebelkraft']*u[rp['HEBEL'], 2]-m['moment']*th)/1e3
    if not len(m['Eg']):
        W += float(R[3*band]@m['band_ux'])/1e3
    fuehrung = [float(R[3*band[v*zb > 0]].sum())/1e3 for v in (-1, 1)]
    zusatz = {}
    ax = [p.axiallager_c*1e3*float(-u[a, 2]) for a, b, _ in m['lager']]
    if ax:
        U['axiallager'] = sum(q*q for q in ax)/2/(p.axiallager_c*1e3)/1e3
        zusatz['axiallager_kN'] = [q/1e3 for q in ax]
    if len(m['spalt']):
        G, Kn = m['spalt'].T
        n_ = X[Kn]-X[G]                              # zeigt nach innen
        n_ /= np.linalg.norm(n_, axis=1)[:, None]
        dr = -np.sum(n_*(u[Kn]-u[G]), axis=1)
        N = p.k_bohrung*np.maximum(dr-p.bohrung_spiel, 0)**p.n_bohrung
        arbeit_k += float(np.sum(N*dr))/1e3
        FF = N[:, None]*n_/1e3                       # Kraft auf den Kolben
        zz = X[Kn, 2]-p.stellung
        fuehrung = [FF[v*zz > 0].sum(0)[:2].tolist() for v in (-1, 1)]
        zusatz.update(
            bohrung=dict(z=zz.tolist(), phi=np.degrees(np.arctan2(
                X[Kn, 1], X[Kn, 0])).tolist(), N=N.tolist()),
            gehaeuse_u_max=float(np.linalg.norm(u[np.unique(m['Eg'])],
                                                axis=1).max()),
            bohrung_u_max=float(np.linalg.norm(u[G], axis=1).max()),
            keil_kN=float(R[3*np.array(m['keil'])+1].sum())/1e3)
    ma = np.unique(m['Ek'])
    ma = ma[np.abs(np.hypot(X[ma, 0], X[ma, 1])-p.kolben_d/2) < 1e-6]
    zusatz['kolben_axial_mm'] = float(-u[ma, 2].mean())
    # Neigung und Querlage des Kolbens aus der Bohrung (Ausgleichsgerade)
    bz = X[ma, 2]-p.stellung
    zusatz['kolben_neigung_mrad'] = [float(1e3*np.polyfit(bz, u[ma, i], 1)[0])
                                     for i in (0, 1)]
    innen = 2*sum(U.get(q, 0.0) for q in ('spindel', 'kolben', 'segmentwelle',
                                          'gehaeuse', 'axiallager')) \
        + k['arbeit']/1e3+arbeit_k
    ges = max(np.linalg.norm(fc), 1e-9)
    y_kontakt = sum(float(np.sum(np.linalg.norm(
        c.fcont[:3*len(X)].reshape(-1, 3)[q['slave']], axis=1)
        * X[q['slave'], 1])) for q, c in zip(m['paare'], erg['contacts']))/ges
    s = {}
    for name, E, kn in (('kolben', m['Ek'], m['fuss_kolben']),
                        ('segment', m['Ew'], m['fuss_welle'])):
        o, un = hauptspannungen(X, E, u, p, kn)
        i, j = o.argmax(), un.argmin()
        s[name] = dict(zug_MPa=float(o[i]), ort_zug=X[kn[i]].tolist(),
                       druck_MPa=float(un[j]), ort_druck=X[kn[j]].tolist())
    al = p.alpha*GRAD
    kr = lambda name: (R[[3*rp[name], 3*rp[name]+2]]/1e3).tolist()
    return dict(
        Q1=Q[:n].tolist(), Q2=Q[n:].tolist(), zaehne=zaehne,
        druckwinkel_1=k['winkel'][:n].tolist(),
        kontakt_mitte_y=y_kontakt,
        zahnkraft_kN=(fc/1e3).tolist(),
        soll_zahnkraft_kN=[-p.kraft*np.tan(al)/1e3, 0.0, -p.kraft/1e3],
        axialkraft_kugeln_kN=float(Fk[:, 2].sum())/1e3,
        spindelmoment_Nm=mz/1e3,
        soll_moment_Nm=float(Fk[:, 2].sum())*p.steigung/2/np.pi/1e3,
        segmentmoment_kNm=m['moment']/1e6, hebelkraft_kN=m['hebelkraft']/1e3,
        Q_max_kN=Q.max()/1e3, kugel_max=int(Q[:n].argmax())+1,
        Q_max_gegenflanke_kN=Q[n:].max()/1e3,
        fuehrung_kN=fuehrung, **zusatz,
        lager_A_kN=kr('LAGER_A'), lager_B_kN=kr('LAGER_B'),
        hebel_verdrehung_Grad=float(-th/GRAD), zahnfuss=s, energie_J=U,
        kraft_mal_weg_J=W, energiebilanz_J=innen)


def drucke(e):
    print('\nErgebnis')
    for k, v in e.items():
        if k not in ('Q1', 'Q2', 'druckwinkel_1', 'parameter', 'modell', 'bohrung'):
            print('  %-24s %s' % (k, v))


def main():
    a = argparse.ArgumentParser(description='KGT mit Verzahnung')
    a.add_argument('--netz', choices=list(NETZE), default='grob')
    a.add_argument('--rechnen', action='store_true')
    a.add_argument('--schnell', action='store_true',
                   help='Hexaeder nur einmal berechnen (linear-elastisch)')
    a.add_argument('--ordner', default=os.path.join(HIER, 'ergebnisse'))
    std = asdict(Verzahnung())
    for k in ('stellung', 'lastfall', 'y_kolben', 'bock_z'):
        std.pop(k)
    for k, v in std.items():
        a.add_argument('--'+k, type=type(v), help='Standard: %s' % v)
    a = vars(a.parse_args())
    w = dict(NETZE[a['netz']])
    w.update({k: a[k] for k in std if a[k] is not None})
    p = Verzahnung(**w)
    m = baue(p)
    info = pruefe(m)
    name = 'verzahnung_%g_%s' % (p.lenkwinkel, a['netz'])
    if p.fuehrung_spiel:
        name += '_spiel%g' % p.fuehrung_spiel
    if p.fuehrung == 'bohrung':
        name += '_gehaeuse%g' % p.bohrung_spiel
    if p.axiallager_c:
        name += '_lager%g' % p.axiallager_c
    if p.rille == 'bogen':
        name += '_bogen%g' % p.schmiegung
    inp = os.path.join(a['ordner'], name+'.inp')
    schreibe_inp(m, inp)
    for k, v in info.items():
        print('%-22s %s' % (k, v))
    print('geschrieben:', inp)
    if not a['rechnen']:
        return
    t = time.time()
    u, erg = rechne(m, inp, a['ordner'], a['schnell'])
    e = werte_aus(m, u, erg)
    e['parameter'], e['modell'] = asdict(p), info
    e['zeit_s'] = time.time()-t
    with open(os.path.join(a['ordner'], name+'.json'), 'w') as f:
        json.dump(e, f, indent=1)
    np.save(os.path.join(a['ordner'], name+'_u.npy'), u)
    drucke(e)


if __name__ == '__main__':
    main()
