#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Parameteroptimierung des Lenkgetriebes auf Festigkeit.
#
# Vorgaben und freie Bereiche stehen in einer .ini-Datei (kgt/vorgaben.ini).
# Ablauf:
#   1 Stichprobe mit elastischem Kolben (rund 10 s je Variante). Daraus ein
#     linearer Ansatz fuer den Einfluss der Kolbenverformung auf die Kugelkraft
#   2 Suche mit starrem Kolben und diesem Ansatz (rund 1 s je Variante),
#     Differential Evolution auf dem Raster der Schrittweiten
#   3 beste Varianten mit elastischem Kolben nachrechnen, Ansatz verbessern,
#     Suche wiederholen; Endwert immer mit elastischem Kolben
#   4 auf Wunsch FE-Gesamtmodell mit dem Simple-FEM-code (--fe)
#
# Aufruf:
#   python kgt/optimierung.py kgt/vorgaben.ini --ordner kgt/ergebnisse/opt
#   python kgt/optimierung.py kgt/vorgaben.ini --nur-start    nur bewerten
#   python kgt/optimierung.py ... --fe 0 45     Bestwert mit FE nachrechnen
#   python kgt/optimierung.py --aus <Ordner>/beste.json --fe 0 45   nur FE
###############################################################################

import argparse
import configparser
import csv
import json
import os
import time
from dataclasses import asdict, fields, replace
from multiprocessing import Pool

import numpy as np

from auslegung_modell import Auslegung, Ungueltig, bewerte, fe_parameter
from kgt_modell import HIER

NAMEN = {f.name: f.type for f in fields(Auslegung)}
KENN = (('kugel_mitte_kN', 'Höchste Kugelkraft, Mitte [kN]', '%.2f'),
        ('kugel_ende_kN', 'Höchste Kugelkraft, Anschlag [kN]', '%.2f'),
        ('s0', 'Statische Sicherheit der Kugeln S₀', '%.2f'),
        ('flanke_MPa', 'Flankenpressung [MPa]', '%.0f'),
        ('fuss_segment_MPa', 'Zug Zahnfuß Segment [MPa]', '%.0f'),
        ('fuss_kolben_MPa', 'Zug Zahnfuß Kolben [MPa]', '%.0f'),
        ('welle_MPa', 'Vergleichsspannung Wellenhals [MPa]', '%.0f'),
        ('fuehrung_MPa', 'Pressung am Kolbenende [MPa]', '%.0f'),
        ('kippen_mrad', 'Kippen des Kolbens [mrad]', '%.2f'),
        ('axial_mm', 'Kolbenweg unter Last [mm]', '%.3f'),
        ('achsabstand', 'Achsabstand [mm]', '%.1f'))


def lies(datei):
    """Rueckgabe: Startauslegung, freie Bereiche {name: (von, bis, schritt)}"""
    c = configparser.ConfigParser(inline_comment_prefixes=('#', ';'))
    if not c.read(datei, encoding='utf-8'):
        raise SystemExit('Datei nicht gefunden: %s' % datei)
    fest, frei = {}, {}
    for teil in ('parameter', 'grenzen'):
        for k, v in (c[teil].items() if teil in c else ()):
            if k not in NAMEN:
                raise SystemExit('Unbekannter Parameter in %s: %s' % (datei, k))
            try:
                if '..' in v:
                    b, _, s = v.partition('/')
                    von, bis = (float(q) for q in b.split('..'))
                    s = float(s) if s.strip() else (bis-von)/40
                    if not (bis > von and s > 0):
                        raise ValueError
                    frei[k] = (von, bis, s)
                else:
                    fest[k] = float(v)
            except ValueError:
                raise SystemExit('Wert nicht lesbar: %s = %s' % (k, v))
    ziel = c.get('ziel', 'ziel', fallback='festigkeit')
    if ziel not in ('festigkeit', 'bauraum'):
        raise SystemExit('ziel muss festigkeit oder bauraum sein')
    return replace(Auslegung(), **fest), frei, ziel


def raster(x, frei):
    # Punkt aus [0, 1]^n auf das Raster der Schrittweiten
    w = {}
    for t, (k, (a, b, s)) in zip(x, frei.items()):
        n = int(np.floor((b-a)/s+1e-9))
        w[k] = round(a+s*round(float(np.clip(t, 0, 1))*n), 6)
    return w


def guete(e, ziel):
    # kleiner ist besser; ungueltige Varianten: None
    if e is None:
        return 10.0
    a = np.array(list(e['auslastung'].values()))
    if ziel == 'bauraum':
        return float(max(a.max()-1, 0)*10+e['achsabstand']/117.4
                     + e['kolben_l']/274.0)
    return float(a.max()+0.05*a.mean())


def rechne(a):
    try:
        e = bewerte(a)
    except Ungueltig as f:
        return None, str(f)
    e['kolben_l'] = a.kolben_l
    return e, ''


def rechne_elastisch(a):
    try:
        e = bewerte(a, elastisch=True)
    except Ungueltig as f:
        return None, str(f)
    e['kolben_l'] = a.kolben_l
    return e, ''


class Kugelfaktor:
    """Linearer Ansatz: Kugelkraft elastisch/starr ueber den freien Groessen"""
    def __init__(self, frei):
        self.frei, self.x, self.y, self.g = frei, [], [], []

    def zeile(self, w):
        return [1.0]+[2*(w[k]-a)/(b-a)-1 for k, (a, b, s) in
                      self.frei.items()]

    def dazu(self, w, e, gewicht=1.0):
        self.x.append(self.zeile(w))
        self.y.append(e['k_kugel'])
        self.g.append(gewicht)

    def passe_an(self):
        X, y, g = np.array(self.x), np.array(self.y), np.sqrt(self.g)[:, None]
        R = 0.05*np.eye(X.shape[1])
        R[0, 0] = 0
        self.m = np.average(y, axis=0, weights=self.g)
        self.c = np.linalg.solve((g*X).T@(g*X)+R, (g*X).T@(g*(y-self.m)))
        return float(np.abs(X@self.c+self.m-y).max())

    def __call__(self, w):
        k = np.array(self.zeile(w))@self.c+self.m
        return dict(k_kugel_mitte=float(k[0]), k_kugel_ende=float(k[1]))


def stichprobe(start, frei, pool, anzahl, saat):
    # gueltige Varianten im ganzen Bereich, Vorauswahl mit dem starren Modell
    rng = np.random.default_rng(saat+100)
    w = [{k: float(np.clip(getattr(start, k), a, b))
          for k, (a, b, s) in frei.items()}]
    for _ in range(20):
        x = [raster(q, frei) for q in rng.random((4*anzahl, len(frei)))]
        for q, (e, _g) in zip(x, pool.map(rechne_ohne_fuss, [
                replace(start, **q) for q in x], chunksize=1)):
            if e and len(w) < anzahl:
                w.append(q)
        if len(w) >= anzahl:
            break
    return w


def rechne_ohne_fuss(a):
    try:
        return bewerte(a, fuss=False), ''
    except Ungueltig as f:
        return None, str(f)


def optimiere(start, frei, ziel, pool, population=24, generationen=30,
              saat=1, ausgabe=print, faktor=None, erste=()):
    rng = np.random.default_rng(saat)
    n = len(frei)
    speicher, liste = {}, []

    def werte(xs):
        w = [raster(x, frei) for x in xs]
        neu = []
        for q in w:
            k = tuple(q.values())
            if k not in speicher and k not in neu:
                neu.append(k)
        neue = [dict(zip(frei, k)) for k in neu]
        aus = pool.map(rechne, [replace(start, **q, **(faktor(q) if faktor
                                                       else {}))
                                for q in neue], chunksize=1)
        for k, (e, grund) in zip(neu, aus):
            speicher[k] = e
            liste.append((dict(zip(frei, k)), e, grund))
        return np.array([guete(speicher[tuple(q.values())], ziel) for q in w])

    X = rng.random((population, n))
    # Startentwurf, soweit er in den Bereichen liegt
    X[0] = [np.clip((getattr(start, k)-a)/(b-a), 0, 1)
            for k, (a, b, s) in frei.items()]
    for i, w in enumerate(erste):
        X[i+1] = [(w[k]-a)/(b-a) for k, (a, b, s) in frei.items()]
    f = werte(X)
    # ungueltige Startpunkte ersetzen
    for _ in range(12):
        u = f >= 10
        if u.sum() <= population//4:
            break
        neu = X[0]+rng.normal(size=(int(u.sum()), n))*0.25
        X[u] = np.clip(neu, 0, 1)
        f[u] = werte(X[u])
    for g in range(generationen):
        i = np.array([rng.choice(population, 3, replace=False)
                      for _ in range(population)])
        b = X[np.argmin(f)]
        F = rng.uniform(0.4, 0.9, (population, 1))
        V = X+F*(b-X)*(rng.random((population, 1)) < 0.6) \
            + F*(X[i[:, 0]]-X[i[:, 1]])
        V = np.where((V < 0) | (V > 1), rng.random(V.shape)*0.5+0.5*X, V)
        m = rng.random(V.shape) < 0.8
        m[np.arange(population), rng.integers(n, size=population)] = True
        V = np.where(m, V, X)
        fv = werte(V)
        besser = fv <= f
        X[besser], f[besser] = V[besser], fv[besser]
        ausgabe('Generation %2d  bester Wert %.4f  Varianten %i  %s'
                % (g+1, f.min(), len(speicher), raster(X[np.argmin(f)], frei)))
        gut = f[f < 10]
        if g > 8 and np.ptp(np.sort(gut)[:population*3//4]) < 5e-4:
            break
    return raster(X[np.argmin(f)], frei), liste


def suche(start, frei, ziel, pool, a, ausgabe):
    """Schritte 1 bis 3, siehe Kopf der Datei."""
    kf = Kugelfaktor(frei)
    elastisch, liste = [], []

    def dazu(ws, gewicht):
        aus = pool.map(rechne_elastisch, [replace(start, **w) for w in ws],
                       chunksize=1)
        for w, (e, _g) in zip(ws, aus):
            if e:
                kf.dazu(w, e, gewicht)
                elastisch.append((guete(e, ziel), w, e))
    dazu(stichprobe(start, frei, pool, a.stichprobe, a.saat), 1.0)
    ausgabe('Stichprobe: %i Varianten, Ansatz auf %.3f genau'
            % (len(kf.y), kf.passe_an()))
    for r in range(a.runden):
        elastisch.sort(key=lambda q: q[0])
        w, l = optimiere(start, frei, ziel, pool, a.population,
                         a.generationen if r == 0 else a.generationen//2,
                         a.saat+r, ausgabe, kf, [q[1] for q in elastisch[:5]])
        liste += l
        # die besten verschiedenen Varianten elastisch nachrechnen
        g = sorted((q for q in l if q[1]), key=lambda q: guete(q[1], ziel))
        bekannt = [q[1] for q in elastisch]
        neu = [q[0] for q in g if q[0] not in bekannt][:6]
        dazu(neu, 3.0)
        elastisch.sort(key=lambda q: q[0])
        b = elastisch[0]
        ausgabe('Runde %i: bester Wert elastisch %.4f %s, Ansatz auf %.3f'
                % (r+1, b[0], b[1], kf.passe_an()))
    return b[1], b[2], liste, elastisch


def empfindlichkeit(a, pool):
    """Aenderung der Auslastungen, wenn eine Groesse einzeln um den genannten
    Schritt steigt (auch fuer Vorgaben)."""
    schritte = dict(steigung=1, gaenge=1, d_pw=2, modul=0.5, alpha=1,
                    x_profil=0.05, breite=5, kolben_l=20, bohrung_spiel=-0.01,
                    wand=2, hals_d=3)
    paare, var = [], []
    for k, s in schritte.items():
        for vz in (1, -1):
            paare.append((k, vz*s))
            var.append(replace(a, **{k: getattr(a, k)+vz*s}))
    return [(k, s, e, g) for (k, s), (e, g) in
            zip(paare, pool.map(rechne_elastisch, var, chunksize=1))]


# ------------------------------------------------------------------ Ausgabe
def zahl(v, fmt='%g'):
    return (fmt % v).replace('.', ',').replace('-', '−')


def bericht(datei, start, e0, best, e1, frei, ziel, liste, emp, bilder, zeit,
            n_elastisch):
    z = ['# Optimierung Lenkgetriebe', '', 'Ziel: **%s**, %i Varianten gerechnet '
         'in %s min, davon %i gültig und %i mit elastischem Kolben.' % (
             ziel, len(liste), zahl(zeit/60, '%.0f'),
             sum(q[1] is not None for q in liste), n_elastisch),
         '', '## Parameter', '', '| Größe | Start | Ergebnis | Bereich |',
         '|---|---|---|---|']
    for k in frei:
        z.append('| %s | %s | **%s** | %s bis %s |' % (
            k, zahl(getattr(start, k)), zahl(getattr(best, k)),
            zahl(frei[k][0]), zahl(frei[k][1])))
    f = asdict(best)
    z += ['', 'Fest vorgegeben: '+', '.join('%s = %s' % (k, zahl(v)) for k, v
                                            in f.items() if k not in frei
                                            and not k.startswith('k_')), '',
          '## Ergebnisse', '', '| Größe | Start | Ergebnis |', '|---|---|---|']
    for k, t, fm in KENN:
        z.append('| %s | %s | %s |' % (t, zahl(e0[k], fm) if e0 else '–',
                                       zahl(e1[k], fm)))
    z += ['', '| Auslastung (Soll ≤ 1) | Start | Ergebnis |', '|---|---|---|']
    for k, v in e1['auslastung'].items():
        z.append('| %s | %s | %s%s |' % (
            k, zahl(e0['auslastung'][k], '%.2f') if e0 else '–',
            zahl(v, '%.2f'), '' if v <= 1.0005 else ' **nicht erfüllt**'))
    z += ['', '## Einfluss einzelner Größen auf das Ergebnis', '',
          'Änderung der Auslastung in Prozentpunkten, alles andere bleibt '
          'gleich.', '',
          '| Änderung | '+' | '.join(e1['auslastung'])+' |',
          '|---|'+'---|'*len(e1['auslastung'])]
    for k, s, e, g in emp:
        t = '%s %s%s' % (k, '+' if s > 0 else '−', zahl(abs(s)))
        z.append('| %s | %s |' % (t, ' | '.join(
            zahl(100*(e['auslastung'][q]-v), '%+.0f')
            for q, v in e1['auslastung'].items()) if e else 'nicht möglich: '
            + g+' |'*(len(e1['auslastung'])-1)))
    z += ['']+['![](%s)' % b for b in bilder]
    z += ['', 'Schnelles Modell, Grenzen siehe kgt/README.md Teil 6. Ergebnis '
          'mit dem FE-Gesamtmodell nachrechnen und fachlich prüfen lassen.', '']
    with open(datei, 'w', encoding='utf-8') as h:
        h.write('\n'.join(z))


def bild(datei, e0, e1, liste):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from kgt_bilder import BLAU, NEBEN, ORANGE
    f, (a, b) = plt.subplots(2, 1, figsize=(8.5, 9.5), layout='constrained')
    n = list(e1['auslastung'])
    y = np.arange(len(n))[::-1]
    if e0:
        a.barh(y+0.19, [100*e0['auslastung'][k] for k in n], 0.34, color=BLAU,
               label='Start')
    a.barh(y-0.19, [100*e1['auslastung'][k] for k in n], 0.34, color=ORANGE,
           label='Optimiert')
    for e, d in ((e0, 0.19), (e1, -0.19)):
        if e:
            for yy, k in zip(y, n):
                a.text(100*e['auslastung'][k]+1.5, yy+d,
                       '%.0f %%' % (100*e['auslastung'][k]), va='center',
                       fontsize=10)
    a.axvline(100, color='#444444', lw=1.3, ls='--')
    a.set_yticks(y, n)
    a.set(xlabel='Auslastung vorhanden/zulässig [%]', xlim=(0, 150))
    a.legend(frameon=False, loc='lower right')
    a.set_title('Nachweise vor und nach der Optimierung', loc='left',
                fontsize=12)
    g = [q[1] for q in liste if q[1]]
    x = [q['achsabstand'] for q in g]
    v = [100*max(q['auslastung'].values()) for q in g]
    b.plot(x, v, 'o', ms=4, color=NEBEN, alpha=0.5, mew=0,
           label='gerechnete Varianten')
    for e, c, t in ((e0, BLAU, 'Start'), (e1, ORANGE, 'Optimiert')):
        if e:
            b.plot(e['achsabstand'], 100*max(e['auslastung'].values()), 'o',
                   ms=11, color=c, mec='white', mew=1.5, label=t)
    b.axhline(100, color='#444444', lw=1.3, ls='--')
    b.set(xlabel='Achsabstand [mm]', ylabel='größte Auslastung [%]',
          ylim=(min(v+[100])-8, min(max(v), 220)))
    b.legend(frameon=False, loc='upper right')
    b.set_title('Bauraum gegen Festigkeit', loc='left', fontsize=12)
    for q in (a, b):
        q.spines[['top', 'right']].set_visible(False)
    f.savefig(datei, dpi=130)
    plt.close(f)


def fe_pruefung(a, winkel, ordner):
    """Gesamtmodell mit dem Simple-FEM-code, rund 10 min je Stellung."""
    import kgt_verzahnung as V
    aus = {}
    for w in winkel:
        p = fe_parameter(a, float(w))
        m = V.baue(p)
        V.pruefe(m)
        inp = os.path.join(ordner, 'fe_%g.inp' % w)
        V.schreibe_inp(m, inp)
        u, erg = V.rechne(m, inp, ordner, True)
        e = V.werte_aus(m, u, erg)
        np.save(inp[:-4]+'_u.npy', u)
        with open(inp[:-4]+'.json', 'w') as h:
            json.dump(e, h, indent=1)
        aus[w] = e
        print('FE %g Grad: Q_max %.3f kN, S0 %.2f' % (
            w, e['Q_max_kN'], a.kugel_grenze*(a.kugel_d/10.5)**2/e['Q_max_kN']),
            flush=True)
    return aus


def main():
    a = argparse.ArgumentParser(description='Optimierung des Lenkgetriebes')
    a.add_argument('vorgaben', nargs='?',
                   default=os.path.join(HIER, 'vorgaben.ini'))
    a.add_argument('--ordner', default=os.path.join(HIER, 'ergebnisse', 'opt'))
    a.add_argument('--population', type=int, default=24)
    a.add_argument('--generationen', type=int, default=30)
    a.add_argument('--runden', type=int, default=3)
    a.add_argument('--stichprobe', type=int, default=24)
    a.add_argument('--saat', type=int, default=1)
    a.add_argument('--prozesse', type=int, default=os.cpu_count())
    a.add_argument('--nur-start', action='store_true')
    a.add_argument('--fe', type=float, nargs='+', metavar='WINKEL')
    a.add_argument('--aus', metavar='BESTE.JSON',
                   help='vorhandenes Ergebnis nur mit FE nachrechnen')
    a = a.parse_args()
    if a.aus:
        with open(a.aus) as h:
            best = Auslegung(**json.load(h)['auslegung'])
        fe_pruefung(best, a.fe or [0.0], os.path.dirname(a.aus) or '.')
        return
    # die Prozesse teilen sich die Kerne, nicht die Matrixroutinen
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    start, frei, ziel = lies(a.vorgaben)
    e0, grund = rechne_elastisch(start)
    if a.nur_start or not frei:
        if e0 is None:
            raise SystemExit('Nicht moeglich: '+grund)
        for k, t, f in KENN:
            print('%-42s %s' % (t, f % e0[k]))
        for k, v in e0['auslastung'].items():
            print('Auslastung %-31s %.2f' % (k, v))
        return
    os.makedirs(a.ordner, exist_ok=True)
    t = time.time()
    with Pool(a.prozesse) as pool:
        w, e1, liste, elastisch = suche(start, frei, ziel, pool, a,
                                        lambda s: print(s, flush=True))
        best = replace(start, **w)
        emp = empfindlichkeit(best, pool)
    zeit = time.time()-t
    o = lambda n: os.path.join(a.ordner, n)
    with open(o('beste.json'), 'w') as h:
        json.dump(dict(auslegung=asdict(best), ergebnis=e1, start=e0), h,
                  indent=1, default=float)
    with open(o('varianten.csv'), 'w', newline='', encoding='utf-8') as h:
        c = csv.writer(h, delimiter=';')
        c.writerow(list(frei)+[k for k, _, _ in KENN]+['auslastung_max',
                                                       'grund'])
        for q, e, g in liste:
            c.writerow(list(q.values())+([e[k] for k, _, _ in KENN]
                       + [max(e['auslastung'].values())] if e else
                       ['']*(len(KENN)+1))+[g])
    bild(o('optimierung.png'), e0, e1, liste)
    bericht(o('bericht.md'), start, e0, best, e1, frei, ziel, liste, emp,
            ['optimierung.png'], zeit, len(elastisch))
    print('Bericht: '+o('bericht.md'))
    if a.fe:
        fe_pruefung(best, a.fe, a.ordner)


if __name__ == '__main__':
    main()
