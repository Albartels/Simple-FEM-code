#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Geometrie und Hexaedernetze der variablen Verzahnung: Kolben mit drei
# Zahnluecken und Segmentwelle mit drei Zaehnen (Mitte der Zahnbreite, ohne
# Konus und Kopfruecknahme).
#
# Verzahnungsgesetz (wie in der Auslegung):
#   i(phi) = i_mitte + (i_ende-i_mitte) sin^2(2 phi),  r = i p/(2 pi)
#   Kolbenweg s(phi) = Integral r dphi
# Die Kolbenflanken sind eben, die Segmentflanke ist ihre Einhuellende.
#
# Koordinaten: z = Spindelachse, x = Richtung Segmentwelle, Segmentachse
# parallel zu y bei x = achsabstand, z = 0. v = achsabstand - x.
###############################################################################

import numpy as np

GRAD = np.pi/180


# ------------------------------------------------------------ Verzahnungsgesetz
def waelzradius(p, f):
    return (p.i_mitte+(p.i_ende-p.i_mitte)*np.sin(2*f)**2)*p.steigung/2/np.pi


def d_waelzradius(p, f):
    return 2*(p.i_ende-p.i_mitte)*np.sin(4*f)*p.steigung/2/np.pi


def kolbenweg(p, f):
    d = p.i_ende-p.i_mitte
    return (p.i_mitte*f+d*(f/2-np.sin(4*f)/8))*p.steigung/2/np.pi


# ---------------------------------------------------------------- Hilfsmittel
def bogenlaenge(k):
    return np.r_[0, np.cumsum(np.hypot(*np.diff(k, axis=0).T))]


def teile(k, t):
    # Punkte der Kurve k bei den Anteilen t der Bogenlaenge
    s = bogenlaenge(k)
    return np.column_stack([np.interp(np.asarray(t)*s[-1], s, k[:, i])
                            for i in (0, 1)])


def coons(u, o, l, r):
    # transfinite Interpolation: unten u, oben o [n+1], links l, rechts r [m+1]
    n, m = len(u)-1, len(l)-1
    s = np.linspace(0, 1, n+1)[None, :, None]
    t = bogenlaenge(l)/bogenlaenge(l)[-1]
    t = 0.5*(t+bogenlaenge(r)/bogenlaenge(r)[-1])[:, None, None]
    u, o, l, r = u[None], o[None], l[:, None], r[:, None]
    G = (1-t)*u+t*o+(1-s)*l+s*r-((1-t)*(1-s)*u[:, :1]+(1-t)*s*u[:, -1:]
                                 + t*(1-s)*o[:, :1]+t*s*o[:, -1:])
    G[0], G[-1], G[:, 0], G[:, -1] = u[0], o[0], l[:, 0], r[:, 0]
    return G                                          # [m+1, n+1, 2]


class Netz2D:
    def __init__(self):
        self.P, self.V = [], []

    def block(self, G):
        m, n = G.shape[0]-1, G.shape[1]-1
        o = sum(len(q) for q in self.P)
        self.P.append(G.reshape(-1, 2))
        self.V += [[o+j*(n+1)+i, o+j*(n+1)+i+1, o+(j+1)*(n+1)+i+1,
                    o+(j+1)*(n+1)+i] for j in range(m) for i in range(n)]

    def fertig(self):
        return verschmelze(np.vstack(self.P), np.array(self.V))


def verschmelze(X, E, tol=1e-6):
    # doppelte Knoten zusammenfassen (Nachbarzellen wegen Rundung pruefen)
    from scipy.spatial import cKDTree
    paare = cKDTree(X).query_pairs(tol, output_type='ndarray')
    n = np.arange(len(X))
    for a, b in paare[np.lexsort((paare[:, 0], paare[:, 1]))]:
        n[b] = min(n[b], n[a])
    neu, inv = np.unique(n, return_inverse=True)
    return X[neu], inv[E]


def extrudiere(P, V, ebenen, abb):
    # abb(P, ebene) -> 3D-Punkte
    n = len(P)
    X = np.vstack([abb(P, y) for y in ebenen])
    E = np.vstack([np.hstack([V+n*k, V+n*(k+1)])
                   for k in range(len(ebenen)-1)])
    return X, E


def ausrichten(X, E):
    a, b, d, e = (X[E[:, i]] for i in (0, 1, 3, 4))
    v = np.einsum('ij,ij->i', np.cross(b-a, d-a), e-a)
    E = E.copy()
    f = v < 0
    E[f] = E[f][:, [0, 3, 2, 1, 4, 7, 6, 5]]
    return E


# ------------------------------------------------------------- Segmentflanke
def segmentflanke(p, zahn, seite):
    # Fussausrundung und Flanke (Einhuellende) im mitdrehenden System (u, w),
    # jeweils von innen nach aussen
    f = np.linspace(-85, 85, 170001)*GRAD
    sa, ca, ta = np.sin(p.alpha*GRAD), np.cos(p.alpha*GRAD), \
        np.tan(p.alpha*GRAD)
    T = np.pi*p.modul
    bezug = waelzradius(p, 0.0)+p.x_profil*p.modul
    r, weg = waelzradius(p, f), kolbenweg(p, f)

    def ins_segment(x, v):
        return np.column_stack([x*np.cos(f)-v*np.sin(f),
                                x*np.sin(f)+v*np.cos(f)])

    def abschnitt(maske):
        i = np.where(maske)[0]
        return max(np.split(i, np.where(np.diff(i) > 1)[0]+1), key=len)

    # Kontaktpunkt = Lot vom Waelzpunkt auf die ebene Kolbenflanke
    h = seite*ca*(zahn*T+weg+seite*(T/4+bezug*ta))
    d = h-sa*r
    x, v = d*seite*ca, r+d*sa
    rho = h+seite*ca*d_waelzradius(p, f)
    i = abschnitt((v >= p.fusskreis_r+p.fussradius*(1-sa))
                  & (np.hypot(x, v) <= p.kopfkreis_r-0.4) & (rho > 0))
    flanke, winkel = ins_segment(x, v)[i], f[i]
    # Fuss: Huellkurve der Werkzeugkopfrundung
    vm = p.fusskreis_r+p.fussradius
    xm = zahn*T+seite*(T/4-(vm-bezug)*ta)+seite*p.fussradius/ca+weg
    dx, dv = -xm, r-vm
    n = np.hypot(dx, dv)
    w = np.arctan2(dx/n*seite, dv/n)
    j = abschnitt((w >= 0) & (w <= np.pi/2-p.alpha*GRAD))
    fuss = ins_segment(xm-p.fussradius*dx/n, vm-p.fussradius*dv/n)[j]
    if np.hypot(*flanke[0]) > np.hypot(*flanke[-1]):
        flanke, winkel, rho = flanke[::-1], winkel[::-1], rho[i][::-1]
    else:
        rho = rho[i]
    if np.hypot(*fuss[0]) > np.hypot(*fuss[-1]):
        fuss = fuss[::-1]
    if np.hypot(*(fuss[-1]-flanke[0])) > 0.05:
        raise ValueError('Fuss und Flanke schliessen nicht an')
    flanke[0] = fuss[-1]
    return fuss, flanke, winkel, rho


def gradierung(fuss, flanke, n_fuss, n_flanke, s_kontakt=None):
    # Knoten einer Zahnseite ab Fussmitte; ein Knoten liegt auf s_kontakt
    unten = teile(fuss, [0.6])[0]
    s = bogenlaenge(fuss)
    rest = np.vstack([unten, fuss[s > 0.6*s[-1]]])
    a = teile(rest, np.linspace(0, 1, n_fuss+1))
    t = np.linspace(0, 1, n_flanke+1)
    if s_kontakt is not None:
        k = int(np.clip(np.argmin(np.abs(t-s_kontakt)), 1, n_flanke-1))
        t = np.r_[s_kontakt*np.linspace(0, 1, k+1),
                  s_kontakt+(1-s_kontakt)*np.linspace(0, 1, n_flanke-k+1)[1:]]
    return np.vstack([a, teile(flanke, t)[1:]])


def polar(a, b, n):
    ra, rb = np.hypot(*a), np.hypot(*b)
    wa, wb = np.arctan2(a[0], a[1]), np.arctan2(b[0], b[1])
    t = np.linspace(0, 1, n+1)
    r, w = ra+(rb-ra)*t, wa+(wb-wa)*t
    return np.column_stack([r*np.sin(w), r*np.cos(w)])


def segment_profil(p, phi):
    # 2D-Netz der drei Zaehne im mitdrehenden System, Kern bis welle_d/2
    rn = p.welle_d/2
    seiten, kontakt = {}, {}
    for zahn in (-1, 0, 1):
        for seite in (-1, 1):
            fu, fl, w, rho = segmentflanke(p, zahn, seite)
            s = None
            if seite == -1 and w.min() < phi < w.max():
                o = np.argsort(w)
                sl = bogenlaenge(fl)
                s = np.interp(phi, w[o], (sl/sl[-1])[o])
                kontakt[zahn] = dict(anteil=s, rho=np.interp(phi, w[o],
                                                             rho[o]))
                if not 0.03 < s < 0.97:      # Kante: kein tragender Kontakt
                    s = None
                    del kontakt[zahn]
            seiten[zahn, seite] = (fu, gradierung(fu, fl, p.n_fuss, p.n_flanke,
                                                  s))
    N = Netz2D()
    grund = []                                   # Punkte auf dem Fusskurvenzug
    flanken = {}
    for zahn in (-1, 0, 1):
        fl, l = seiten[zahn, -1]
        fr, r = seiten[zahn, 1]
        hl = teile(fl, 0.6*np.linspace(0, 1, p.n_fuss+1))
        hr = teile(fr, 0.6*np.linspace(1, 0, p.n_fuss+1))
        if zahn == -1:                           # Rand: kurzes Stueck Fusskreis
            a = np.array(hl[0])
            w = np.arctan2(*a)-0.07
            grund.append(polar(np.hypot(*a)*np.array([np.sin(w), np.cos(w)]),
                               a, 2))
        else:
            grund.append(polar(vor, hl[0], p.n_grund))
        grund.append(hl)
        u = polar(l[0], r[0], p.n_zahn)
        grund.append(u)
        N.block(coons(u, polar(l[-1], r[-1], p.n_zahn), l, r))
        flanken[zahn] = l[p.n_fuss:]
        grund.append(hr)
        vor = hr[-1]
    a = np.array(vor)
    w = np.arctan2(*a)+0.07
    grund.append(polar(a, np.hypot(*a)*np.array([np.sin(w), np.cos(w)]), 2))
    g = [grund[0]]+[q[1:] for q in grund[1:]]
    g = np.vstack(g)
    w = np.arctan2(g[:, 0], g[:, 1])
    assert np.all(np.diff(w) > 0), 'Fusskurve nicht monoton'
    innen = rn*np.column_stack([np.sin(w), np.cos(w)])
    t = np.linspace(0, 1, p.n_kranz+1)[:, None, None]
    N.block(innen[None]*(1-t)+g[None]*t)
    Pz, Vz = N.fertig()
    return dict(P=Pz, V=Vz, w=w, g=g, flanken=flanken, kontakt=kontakt,
                rn=rn)


def segmentwelle(p, phi):
    """Netz der Segmentwelle in Weltkoordinaten beim Lenkwinkel phi [rad]."""
    q = segment_profil(p, phi)
    Pz, Vz, w, g, rn = q['P'], q['V'], q['w'], q['g'], q['rn']
    flanken, kontakt = q['flanken'], q['kontakt']

    # Welle: Kreisscheibe mit passenden Randknoten
    nz = len(w)-1
    rest = 2*np.pi-(w[-1]-w[0])
    m = max(12, int(np.ceil(rest/(20*GRAD))))
    while (nz+m) % 8:
        m += 1
    a = 0.6

    def guete(wr):
        # kleinste Ecke der Vierecke im Blockkern (sin des Eckwinkels)
        n = len(wr)//4
        q = rn*a*np.column_stack([np.sin(wr), np.cos(wr)])
        q = np.vstack([q, q[:1]])
        G = coons(q[:n+1], q[2*n:3*n+1][::-1], q[3*n:4*n+1][::-1],
                  q[n:2*n+1])
        c = [G[:-1, :-1], G[:-1, 1:], G[1:, 1:], G[1:, :-1]]
        aus = []
        for i in range(4):
            u, v = c[(i+1) % 4]-c[i], c[(i+3) % 4]-c[i]
            aus.append((u[..., 0]*v[..., 1]-u[..., 1]*v[..., 0])
                       / np.hypot(*np.moveaxis(u, -1, 0))
                       / np.hypot(*np.moveaxis(v, -1, 0)))
        aus = np.array(aus)
        return max(aus.min(), (-aus).min())       # Umlaufsinn beliebig

    # Ecken des Blockkerns: liegen die Knoten zu ungleich, Start verschieben
    for k in range(4):
        wr = np.r_[w, w[-1]+rest*np.arange(1, m+8*k)/(m+8*k)]
        g_ = [guete(np.roll(wr, -j)) for j in range(len(wr)//4)]
        if max(g_) > 0.02:
            break
    j = 0 if g_[0] > 0.02 else int(np.argmax(g_))
    wr = np.roll(wr, -j)
    n = len(wr)//4
    ring = lambda r: r*np.column_stack([np.sin(wr), np.cos(wr)])
    N = Netz2D()
    zu = lambda q: np.vstack([q, q[:1]])
    t = np.linspace(a, 1, p.n_ring_welle+1)[:, None, None]
    N.block(np.array([zu(ring(rn*float(q))) for q in t.ravel()]))
    q = zu(ring(rn*a))
    N.block(coons(q[:n+1], q[2*n:3*n+1][::-1], q[3*n:4*n+1][::-1], q[n:2*n+1]))
    Pw, Vw = N.fertig()

    b = p.breite/2
    yz = np.linspace(-b, b, p.n_breite+1)
    e = p.el_welle
    st = [-172.0, p.y_hebel, -128.5, -118.0, -p.y_lager, -b]
    yl = [st[0]]
    for u, o in zip(st[:-1], st[1:]):
        k = max(1, round((o-u)/e))
        yl += list(u+(o-u)*np.arange(1, k+1)/k)
    yr = [b]
    for u, o in ((b, p.y_lager), (p.y_lager, 116.0)):
        k = max(1, round((o-u)/e))
        yr += list(u+(o-u)*np.arange(1, k+1)/k)
    y = np.r_[yl[:-1], yz, yr[1:]]

    def welt(P, yi, hals=False):
        k = 1.0
        if hals:
            k = np.interp(yi, [-128.5, -118.0], [p.hals_d/p.welle_d, 1.0])
        u, w_ = k*P[:, 0], k*P[:, 1]
        return np.column_stack([
            p.achsabstand-(-u*np.sin(phi)+w_*np.cos(phi)),
            np.full(len(P), yi), u*np.cos(phi)+w_*np.sin(phi)])

    Xa, Ea = extrudiere(Pw, Vw, y, lambda P, yi: welt(P, yi, True))
    Xb, Eb = extrudiere(Pz, Vz, yz, welt)
    X, E = verschmelze(np.vstack([Xa, Xb]), np.vstack([Ea, Eb+len(Xa)]))
    E = ausrichten(X, E)
    fl = {z: np.vstack([welt(q, yi) for yi in yz]) for z, q in flanken.items()}
    fu = np.vstack([welt(np.vstack([g[1:-1]]), yi) for yi in yz])
    return dict(X=X, E=E, flanke=fl, fuss=fu, kontakt=kontakt)


# -------------------------------------------------------------------- Kolben
def kolben_profil(p):
    # 2D-Netz (z, x) des Kolbens oberhalb der Trennebene x_schnitt
    T = np.pi*p.modul
    al = p.alpha*GRAD
    ta = np.tan(al)
    xb = p.achsabstand-waelzradius(p, 0.0)-p.x_profil*p.modul
    x0, xk = xb-p.luecke_tiefe, xb+p.modul        # Lueckengrund, Zahnkopf
    rl, R, L = p.luecke_radius, p.kolben_d/2, p.kolben_l/2
    xs = p.x_schnitt                              # Trennebene Rohr/Oberteil
    zc = T/4+(x0+rl-xb)*ta-rl/np.cos(al)
    bog = lambda a, b, n: np.array([[zc+rl*np.sin(w), x0+rl-rl*np.cos(w)]
                                    for w in np.linspace(a, b, n+1)])
    halb = np.vstack([[[0, x0]], bog(0, np.pi/4, p.n_fuss)])
    if p.n_grund > 2:
        halb = np.vstack([np.column_stack([np.linspace(0, zc, p.n_grund//2+1),
                                           np.full(p.n_grund//2+1, x0)]),
                          halb[2:]])
    oben = bog(np.pi/4, np.pi/2-al, p.n_fuss)
    ende = np.array([T/4+(xk-xb)*ta, xk])
    t = np.linspace(0, 1, p.n_flanke+1)[1:, None]
    wand = np.vstack([oben, oben[-1]*(1-t)+ende*t])   # rechte Lueckenwand
    sp = lambda q: q*np.array([-1, 1])
    vs = lambda q, z: q+np.array([z, 0.0])

    N = Netz2D()
    kurve, flanken = [], {}
    # Schultern: Kopf bis freiraum_x, dann Bogen, oben abgeflacht
    rk = p.achsabstand-xk
    A, B = p.fuehrung_l/2, p.fuehrung_b/2
    halbk = T+halb[-1, 0]
    zb = [halbk, 62.0, A-B, A+B, L]
    ns = [max(1, round((b-a)/p.el_schulter)) for a, b in zip(zb[:-1], zb[1:])]
    zu = np.concatenate([[zb[0]]]+[a+(b-a)*np.arange(1, k+1)/k for a, b, k in
                                   zip(zb[:-1], zb[1:], ns)])
    zo = zu.copy()
    ko = T+ende[0]
    zo = ko+(zu-zu[0])*(62.0+4-ko)/(62.0-zu[0])
    zo = np.where(zu > 62.0, zu+4*np.clip((A-B-zu)/(A-B-62.0), 0, 1), zo)
    dz = np.maximum(zo-p.freiraum_x, 0)
    xo = np.where(dz < rk, p.achsabstand-np.sqrt(np.maximum(rk**2-dz**2, 0)),
                  p.x_flach)
    xo = np.minimum(xo, p.x_flach)
    u = np.column_stack([zu, np.interp(zu, [zu[0], 62.0], [halb[-1, 1], x0])])
    o = np.column_stack([zo, xo])
    nl = len(wand)
    re = np.column_stack([np.full(nl, L), np.linspace(x0, xo[-1], nl)])
    schulter = coons(u, o, vs(wand, T), re)
    N.block(schulter)
    N.block((schulter*np.array([-1, 1]))[:, ::-1])
    for q in (-1, 0, 1):
        g = np.vstack([sp(halb)[::-1], halb[1:]])
        kurve.append(vs(g, q*T))
        flanken[q] = vs(sp(wand), q*T)[p.n_fuss:]    # Wand auf Seite -z
        if q < 1:
            l, r = vs(wand, q*T), vs(sp(wand), (q+1)*T)
            tt = np.linspace(0, 1, p.n_zahn+1)[:, None]
            N.block(coons(l[0]*(1-tt)+r[0]*tt, l[-1]*(1-tt)+r[-1]*tt, l, r))
            kurve.append(l[0]*(1-tt)+r[0]*tt)
    k = np.vstack([(u*np.array([-1, 1]))[::-1]]+[q[1:] for q in kurve]
                  + [u[1:]])
    assert np.all(np.diff(k[:, 0]) > 0), 'Kolbenkontur nicht monoton'
    t = np.linspace(0, 1, p.n_grundschicht+1)[:, None]
    unten = np.column_stack([k[:, 0], np.full(len(k), xs)])
    N.block(np.array([unten*(1-a)+k*a for a in t]))
    P, V = N.fertig()
    return dict(P=P, V=V, k=k, halb=halb, oben=oben, flanken=flanken, x0=x0,
                xk=xk, T=T)


def kolben(p, s):
    """Kolben mit drei Zahnluecken und Freiraum, Mitte bei z = s."""
    q = kolben_profil(p)
    P, V, k, halb, oben = (q[i] for i in ('P', 'V', 'k', 'halb', 'oben'))
    flanken, x0, xk, T = (q[i] for i in ('flanken', 'x0', 'xk', 'T'))
    xs, R = p.x_schnitt, p.kolben_d/2
    sp = lambda q: q*np.array([-1, 1])
    vs = lambda q, z: q+np.array([z, 0.0])

    # Querrichtung: y = eta * halbe Sehne des Kolbenkreises
    ws = np.sqrt(R*R-xs*xs)
    yh = np.array(p.y_kolben)
    yh = np.r_[yh[yh < ws-3], ws]
    eta = np.r_[-yh[:0:-1], yh]/ws

    def welt(P, e):
        return np.column_stack([P[:, 1], e*np.sqrt(R*R-P[:, 1]**2), P[:, 0]+s])
    Xo, Eo = extrudiere(P, V, eta, welt)

    # Rohr: Bohrung bis Trennebene bzw. Mantel
    f1 = np.arctan2(eta*ws, xs)
    m = max(8, int(round((2*np.pi-2*f1[-1])/(p.w_rohr*GRAD))))
    f = np.r_[f1, f1[-1]+(2*np.pi-2*f1[-1])*np.arange(1, m)/m]
    aus = np.where(np.arange(len(f)) < len(f1), xs/np.cos(f), R)
    ri = p.bohrung_d/2
    G = np.array([ri*(aus/ri)**(j/p.n_radial) for j in range(p.n_radial+1)])
    G = np.dstack([G*np.cos(f), G*np.sin(f)])
    G = np.concatenate([G, G[:, :1]], axis=1)
    N = Netz2D()
    N.block(G)
    Pr, Vr = N.fertig()
    Xr, Er = extrudiere(Pr, Vr, k[:, 0]+s, lambda P, z: np.column_stack(
        [P, np.full(len(P), z)]))
    X, E = verschmelze(np.vstack([Xo, Xr]), np.vstack([Eo, Er+len(Xo)]))
    E = ausrichten(X, E)
    fl = {q: np.vstack([welt(w, e) for e in eta]) for q, w in flanken.items()}
    fu = np.vstack([welt(np.vstack([vs(q, z*T) for z in (-1, 0, 1) for q in
                                    (halb, sp(halb), oben, sp(oben))]), e)
                    for e in eta])
    return dict(X=X, E=E, flanke=fl, fuss=fu, x_grund=x0, x_kopf=xk)
