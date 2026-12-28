#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Mehrkoerpermodell (MBS) des Kugelgewindetriebs als Gegenprobe zu den
# Kugelkraeften des FE-Modells. Benutzt weder den Simple-FEM-code noch die
# FE-Netze oder die zusammengefasste Federkennlinie.
#
# Koerper
#   - 67 Kugeln, je 3 Freiheitsgrade, mit Masse
#   - Kolben: starrer Koerper, 6 Freiheitsgrade
#   - Spindel: elastisch, Timoshenko-Balken mit konzentrierten Massen,
#     Enden fest (Axiallager)
# Kraftelemente
#   - je Kugel zwei Kontakte zur Spindelrille und zwei zur Kolbenrille
#     (Spitzbogen), Hertz mit eigener Konstante fuer jede Seite
#   - Fuehrungsbaender: radialer Anschlag mit Spiel, Lage stellt sich frei ein
#   - Verdrehsicherung des Kolbens
# Rillenmodell
#   'fest' : Druckwinkel bleibt 45 Grad (wie die Federn im FE-Modell)
#   'bogen': Rillen als Kreisboegen, der Druckwinkel stellt sich unter Last ein
# Zeitintegration: explizit (symplektisches Euler-Verfahren), Last als weiche
# Rampe, Daempfung, danach Ausschwingen bis zum stationaeren Zustand.
#
# Aufruf:  python kgt/kgt_mbs.py --lastfall zahn --stellung 49 --spiel 0.1
###############################################################################

import argparse
from dataclasses import replace

import numpy as np

from kgt_modell import Parameter, kugeln

DICHTE = 7.85e-9                     # t/mm^3
SCHMIEGUNG = 0.52


def hertz_konstante(p, mutter):
    # Q = C delta^1.5 fuer einen Kontakt Kugel/Rille (elliptischer Kontakt)
    from scipy.optimize import brentq
    from scipy.special import ellipe, ellipk
    g = p.kugel_d*np.cos(np.radians(p.druckwinkel))/p.d_pw
    kr = 2/p.kugel_d*(g/(1-g) if not mutter else -g/(1+g))
    A = 2/p.kugel_d-1/(SCHMIEGUNG*p.kugel_d)
    B = 2/p.kugel_d+kr
    s, F = A+B, (B-A)/(A+B)
    Es = p.e_modul/2/(1-p.nu**2)

    def f(k):
        m = 1-1/k**2
        K, E = ellipk(m), ellipe(m)
        return ((k*k+1)*E-2*K)/((k*k-1)*E)-F
    k = brentq(f, 1.0001, 200)
    m = 1-1/k**2
    K, E = ellipk(m), ellipe(m)
    # delta = 3 Q K/(2 pi a E*),  a^3 = 3 k^2 E Q/(pi s E*)
    a1 = (3*k*k*E/(np.pi*s*Es))**(1/3)
    return (3*K/(2*np.pi*a1*Es))**-1.5


def balken(z, d, E, nu):
    # Steifigkeit (Timoshenko, Kreisquerschnitt) und Massen, 6 FG je Knoten
    n = len(z)
    K, M = np.zeros((6*n, 6*n)), np.zeros(6*n)
    A, I = np.pi*d*d/4, np.pi*d**4/64
    G = E/2/(1+nu)
    for i in range(n-1):
        L = z[i+1]-z[i]
        ph = 12*E*I/(G*0.9*A*L*L)
        c = E*I/(1+ph)/L**3
        b = c*np.array([[12, 6*L, -12, 6*L],
                        [6*L, (4+ph)*L*L, -6*L, (2-ph)*L*L],
                        [-12, -6*L, 12, -6*L],
                        [6*L, (2-ph)*L*L, -6*L, (4+ph)*L*L]])
        a = 6*i
        for ix, v in (((2, 8), E*A/L), ((5, 11), G*2*I/L)):
            g = [a+q for q in ix]
            K[np.ix_(g, g)] += v*np.array([[1, -1], [-1, 1]])
        T = np.diag([1, 1, 1, 1.])
        g = [a, a+4, a+6, a+10]                    # x und Drehung um y
        K[np.ix_(g, g)] += T@b@T
        T = np.diag([1, -1, 1, -1.])
        g = [a+1, a+3, a+7, a+9]                   # y und Drehung um x
        K[np.ix_(g, g)] += T@b@T
        for q in (a, a+6):
            M[q:q+3] += DICHTE*A*L/2
            M[q+3:q+5] += DICHTE*I*L/2+DICHTE*A*L**3/24
            M[q+5] += DICHTE*I*L
    return K, M


def simuliere(p, spiel=0.0, rille='bogen', t_ende=0.03, t_rampe=0.01,
              dt=4e-7, k_fuehrung=1e7, verlauf=False):
    kg = kugeln(p)
    M0, phi, gam, n = kg['M'], kg['phi'], kg['gamma'], kg['n']
    al = np.radians(p.druckwinkel)
    c, s = np.cos(phi), np.sin(phi)
    er = np.column_stack([c, s, 0*c])
    b = np.column_stack([np.sin(gam)*s, -np.sin(gam)*c, np.full(n, np.cos(gam))])
    tg = np.cross(b, er)
    zkol = p.stellung

    # Spindel
    zs = np.linspace(-p.lagermitte, p.lagermitte, 56)
    K, ms = balken(zs, p.kern_d, p.e_modul, p.nu)
    ns = len(zs)
    e = np.clip(np.searchsorted(zs, M0[:, 2])-1, 0, ns-2)
    w = (M0[:, 2]-zs[e])/(zs[e+1]-zs[e])
    rs = M0*np.array([1, 1, 0.0])
    # Kolben (glattes Rohr)
    mk = DICHTE*np.pi/4*(p.kolben_d**2-p.bohrung_d**2)*p.kolben_l
    Jz = mk/8*(p.kolben_d**2+p.bohrung_d**2)
    Jx = Jz/2+mk*p.kolben_l**2/12
    mk = np.array([mk]*3+[Jx, Jx, Jz])
    rk = M0-np.array([0, 0, zkol])
    mb = DICHTE*np.pi/6*p.kugel_d**3
    Ci, Ca = hertz_konstante(p, False), hertz_konstante(p, True)

    # aeussere Last auf den Kolben
    F = np.array([0, 0, -p.kraft])
    Mo = np.zeros(3)
    if p.lastfall == 'zahn':
        F[0] = -p.kraft*np.tan(np.radians(p.alpha))
        Mo = np.cross([p.hebelarm(), 0, -zkol], F)
    last = np.r_[F, Mo]

    # Rillen: Richtungen Kugelmitte -> Kontakt in (er, b)
    ca, sa = np.cos(al), np.sin(al)
    d_s = np.array([[-ca, -sa], [-ca, sa]])        # Spindel, Flanke 1 und 2
    d_k = -d_s                                     # Kolben gegenueber
    h = SCHMIEGUNG*p.kugel_d-p.kugel_d/2           # Abstand der Bogenmitten

    us, vs = np.zeros((ns, 6)), np.zeros((ns, 6))
    uk, vk = np.zeros(6), np.zeros(6)
    ub, vb = np.zeros((n, 3)), np.zeros((n, 3))
    ms = ms.reshape(ns, 6)
    alpha = 2500.0                                 # massenprop. Daempfung 1/s
    cb = 0.15*2*np.sqrt(1.5*Ci*np.sqrt(0.025)*mb)  # Kontaktdaempfung Kugel

    def kontakt(rel, d, C):
        # rel: Verschiebung der Kugel gegen die Rille in (er, b) [n, 2]
        if rille == 'fest':
            pen = rel@d
            nrm = np.broadcast_to(d, rel.shape)
        else:
            q = rel+h*d
            r = np.sqrt(np.einsum('ij,ij->i', q, q))
            pen, nrm = r-h, q/r[:, None]
        return C*np.maximum(pen, 0)**1.5, nrm

    def kraefte(us, uk, ub, t):
        ue = us[e]*(1-w)[:, None]+us[e+1]*w[:, None]
        ps = ue[:, :3]+np.cross(ue[:, 3:], rs)
        pk = uk[:3]+np.cross(uk[3:], rk)
        proj = lambda x: np.column_stack([np.einsum('ij,ij->i', x, er),
                                          np.einsum('ij,ij->i', x, b)])
        a1, a2 = proj(ub-ps), proj(ub-pk)
        fs, fk, det = np.zeros((n, 2)), np.zeros((n, 2)), []
        for d in d_s:
            q, nr = kontakt(a1, d, Ci)
            fs += q[:, None]*nr
            det.append((q, nr))
        for d in d_k:
            q, nr = kontakt(a2, d, Ca)
            fk += q[:, None]*nr
            det.append((q, nr))
        Fs = fs[:, :1]*er+fs[:, 1:]*b              # auf die Spindel
        Fk = fk[:, :1]*er+fk[:, 1:]*b              # auf den Kolben
        fb = -Fs-Fk-100.0*np.einsum('ij,ij->i', ub, tg)[:, None]*tg
        g = -(K@us.ravel()).reshape(ns, 6)
        W = np.column_stack([Fs, np.cross(rs, Fs)])
        np.add.at(g, e, W*(1-w)[:, None])
        np.add.at(g, e+1, W*w[:, None])
        x = min(t/t_rampe, 1.0)
        gk = last*(x*x*(3-2*x))
        gk[:3] += Fk.sum(0)
        gk[3:] += np.cross(rk, Fk).sum(0)
        fuehr = []
        for z in (-p.fuehrung_l/2, p.fuehrung_l/2):
            v = np.array([uk[0]+uk[4]*z, uk[1]-uk[3]*z])
            r = np.hypot(*v)
            f = -k_fuehrung*max(r-spiel, 0)*v/max(r, 1e-12)
            gk[:2] += f
            gk[3] -= f[1]*z
            gk[4] += f[0]*z
            fuehr.append(f)
        gk[5] -= 1e10*uk[5]                        # Verdrehsicherung
        return g, gk, fb, det, np.array(fuehr), Fk, Fs

    nt = int(round(t_ende/dt))
    zeit, spur = [], []
    # Massenskalierung fuer die steife Fuehrung unnoetig: Kolben ist schwer
    for i in range(nt):
        g, gk, fb, det, fuehr, Fk, Fs = kraefte(us, uk, ub, i*dt)
        vs = (vs+dt*g/ms)/(1+dt*alpha)
        vs[[0, -1]] = 0.0
        vk = (vk+dt*gk/mk)/(1+dt*alpha)
        vb = (vb+dt*fb/mb)/(1+dt*cb/mb)
        us, uk, ub = us+dt*vs, uk+dt*vk, ub+dt*vb
        if verlauf and i % 250 == 0:
            zeit.append(i*dt*1e3)
            spur.append(det[2][0]+det[3][0])
    g, gk, fb, det, fuehr, Fk, Fs = kraefte(us, uk, ub, t_ende)
    Qi, Qa = det[0][0]+det[1][0], det[2][0]+det[3][0]
    trag = np.where((det[2][0] >= det[3][0])[:, None], det[2][1], det[3][1])
    mz = np.cross(rs, Fs).sum(0)[2]
    return dict(
        Q=Qa/1e3, Q_spindel=Qi/1e3,
        winkel=np.degrees(np.arctan2(np.abs(trag[:, 1]), np.abs(trag[:, 0]))),
        axialkraft_kN=float(Fk[:, 2].sum())/1e3,
        spindelmoment_Nm=float(mz)/1e3, fuehrung_kN=(fuehr/1e3).tolist(),
        rest_kolben_N=float(np.abs(gk[:3]).max()),
        rest_kugel_N=float(np.abs(fb).max()), C=(Ci, Ca),
        C_reihe=(Ci**(-2/3)+Ca**(-2/3))**-1.5, kolben=uk.copy(),
        zeit_ms=np.array(zeit), verlauf=np.array(spur)/1e3 if spur else None)


def main():
    a = argparse.ArgumentParser(description='MBS-Gegenprobe der Kugelkraefte')
    a.add_argument('--lastfall', choices=['axial', 'zahn'], default='axial')
    a.add_argument('--stellung', type=float, default=0.0)
    a.add_argument('--spiel', type=float, default=0.0)
    a.add_argument('--rille', choices=['fest', 'bogen'], default='bogen')
    a = a.parse_args()
    p = replace(Parameter(), lastfall=a.lastfall, stellung=a.stellung)
    e = simuliere(p, a.spiel, a.rille)
    print('Q_max %.3f kN (Kugel %d), Q_min %.3f, Mittel %.3f'
          % (e['Q'].max(), e['Q'].argmax()+1, e['Q'].min(), e['Q'].mean()))
    for k in ('axialkraft_kN', 'spindelmoment_Nm', 'fuehrung_kN', 'C',
              'C_reihe', 'rest_kolben_N', 'rest_kugel_N'):
        print('%-18s %s' % (k, e[k]))
    print('Druckwinkel        %.1f bis %.1f Grad'
          % (e['winkel'].min(), e['winkel'].max()))


if __name__ == '__main__':
    main()
