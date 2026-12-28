#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Tragbilder und Flankenpressung aus den Ergebnissen von kgt_verzahnung.py.
#
# Das FE-Netz loest die Kontaktbreite nicht auf. Aus der Linienlast w(y) des
# FE-Modells und dem Kruemmungsradius rho der Segmentflanke folgt nach Hertz
# (Zylinder gegen Ebene):
#   p0 = sqrt(w E*/(pi rho)),  a = sqrt(4 w rho/(pi E*)),  E* = E/(2(1-nu^2))
#
# Aufruf:  python kgt/kgt_tragbild.py <Ordner Lenkwinkel> <json fuer 45 Grad>
###############################################################################

import glob
import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from kgt_bilder import BLAU, NEBEN, TEXT, gitter
from kgt_modell import HIER
from kgt_verzahnung import Verzahnung
from verzahnung_netz import GRAD, segmentflanke, waelzradius

GRENZE = 2400.0                      # MPa, aus der Auslegung (1500*1.6)
FARBEN = 'YlOrRd'


def hertz(w, rho, p):
    # w in kN/mm -> Pressung [MPa] und halbe Kontaktbreite [mm]
    Es = p.e_modul/2/(1-p.nu**2)
    return (np.sqrt(w*1e3*Es/np.pi/rho), np.sqrt(4*w*1e3*rho/np.pi/Es))


def kontaktlinie(p, zahn, f):
    # Radius am Segment, Tiefe unter dem Kolbenzahnkopf, Kruemmung;
    # None: kein Kontaktpunkt auf der Flanke (Kante)
    _, fl, w, rho = segmentflanke(p, zahn, -1)
    if not w.min() < f < w.max():
        return None
    i = np.abs(w-f).argmin()
    q = fl[i]
    v = -q[0]*np.sin(f)+q[1]*np.cos(f)
    kopf = waelzradius(p, 0.0)+p.x_profil*p.modul-p.modul
    return float(np.hypot(*q)), float(v-kopf), float(rho[i])


def lies(ordner):
    aus = []
    for n in glob.glob(os.path.join(ordner, 'verzahnung_*_grob.json')):
        e = json.load(open(n))
        g = e['parameter']['lenkwinkel']
        p = Verzahnung(lenkwinkel=g)
        for z in e['zaehne']:
            F = np.linalg.norm(z['kraft_kN'])
            if F < 1.0:
                continue
            k = kontaktlinie(p, z['zahn'], g*GRAD)
            w = np.array(z['linienlast_kN_mm'])
            d = dict(grad=g, zahn=z['zahn'], F=F, y=np.array(z['y']), w=w,
                     kante=k is None)
            if k is not None:
                d.update(R=k[0], t=k[1], rho=k[2])
                d['p0'], d['a'] = hertz(w, k[2], p)
            aus.append(d)
    return sorted(aus, key=lambda d: (d['zahn'], d['grad']))


def bild_tragbild(L, datei):
    f, b = plt.subplots(2, 3, figsize=(10, 9.2), sharex=True, sharey='row',
                        layout='constrained')
    for zeile, key in enumerate(('R', 't')):
        for a, zahn in zip(b[zeile], (-1, 0, 1)):
            T = sorted([d for d in L if d['zahn'] == zahn and not d['kante']],
                       key=lambda d: d[key])
            Y = np.array([d['y'] for d in T])
            H = np.array([np.full(len(d['y']), d[key]) for d in T])
            P = np.array([d['p0'] for d in T])
            c = a.pcolormesh(Y, H, P, shading='gouraud', cmap=FARBEN, vmin=0,
                             vmax=GRENZE)
            letzte = -99
            for d in sorted(T, key=lambda d: d[key]):
                a.plot(d['y'], np.full(len(d['y']), d[key]), color=TEXT,
                       lw=0.5, alpha=0.5)
                if abs(d[key]-letzte) > (1.1 if key == 'R' else 0.65):
                    a.text(60, d[key], ('%g°' % d['grad']).replace('.', ',')
                           .replace('-', '−'), fontsize=9, va='center',
                           color=NEBEN)
                    letzte = d[key]
            a.set_xlim(-60, 80)
            a.set_xticks([-50, 0, 50])
            if zeile == 0:
                a.set_title('Zahn %d' % (zahn+2), loc='left', fontsize=12)
                a.set_ylim(56, 80)
            else:
                if zahn == 0:            # nicht im Modell, siehe Auslegung
                    a.fill_between([-57.5, 57.5], 0, 1.5, fc='none', ec=NEBEN,
                                   hatch='///', lw=0)
                    a.text(-57, -0.25, 'Kopfrücknahme vorgesehen', fontsize=9,
                           color=NEBEN)
                a.set_xlabel('Breite y [mm]')
                a.set_ylim(17, -1)
    b[0, 0].set_ylabel('Segment: Radius [mm], oben = Zahnkopf')
    b[1, 0].set_ylabel('Kolben: Tiefe unter Zahnkopf [mm]')
    f.colorbar(c, ax=b, shrink=0.6, label='Hertzsche Pressung [MPa]',
               location='bottom', aspect=40, extend='max')
    f.suptitle('Tragbilder der tragenden Flanke, zusammengesetzt aus %d '
               'Lenkwinkeln (− y = Hebelseite)' % len({d['grad'] for d in L}),
               x=0.01, ha='left', fontsize=12)
    f.savefig(datei)
    plt.close(f)


def bild_45(name, datei):
    e = json.load(open(name))
    p = Verzahnung(lenkwinkel=45.0)
    z = max(e['zaehne'], key=lambda q: q['knoten'])
    R, t, rho = kontaktlinie(p, z['zahn'], 45*GRAD)
    y, w = np.array(z['y']), np.array(z['linienlast_kN_mm'])
    yy = np.linspace(y[0], y[-1], 400)
    p0, a0 = hertz(np.interp(yy, y, w), rho, p)
    pm = hertz(np.linalg.norm(z['kraft_kN'])/p.breite, rho, p)
    f, (a, b) = plt.subplots(2, 1, figsize=(8.5, 8.6), layout='constrained')
    s = np.linspace(-1.5, 1.5, 301)
    P = p0*np.sqrt(np.maximum(1-(s[:, None]/a0)**2, 0))
    c = a.pcolormesh(yy, s, np.where(P > 0, P, np.nan), cmap=FARBEN, vmin=0,
                     vmax=GRENZE, shading='nearest')
    f.colorbar(c, ax=a, label='Pressung [MPa]')
    a.set(ylabel='Abstand von der Berührlinie [mm]',
          xlabel='Breite y [mm], − = Hebelseite')
    a.set_title('Tragbild bei 45° (Zahnhöhe stark überhöht)', loc='left',
                fontsize=12)
    b.plot(yy, p0, color=BLAU, lw=2, label='mit Lastverteilung aus dem '
           'FE-Modell')
    b.axhline(pm[0], color=NEBEN, ls=':', lw=1.6,
              label='bei gleichmäßiger Last: %.0f MPa' % pm[0])
    b.axhline(GRENZE, color=TEXT, ls='--', lw=1.6, label='zulässig: 2400 MPa')
    b.annotate('%.0f MPa' % p0.max(), (yy[p0.argmax()], p0.max()), (10, 2),
               textcoords='offset points')
    gitter(b)
    b.set(ylim=(0, 3700), xlabel='Breite y [mm], − = Hebelseite',
          ylabel='Höchste Pressung p₀ [MPa]')
    b.legend(frameon=False, loc='upper right', fontsize=10)
    b.set_title('Pressung über der Zahnbreite bei 45°', loc='left',
                fontsize=12)
    f.savefig(datei)
    plt.close(f)
    print('45 Grad: rho %.1f mm, Radius %.1f, p0 %.0f bis %.0f MPa, '
          'gleichmaessig %.0f, Kontaktbreite 2a %.2f bis %.2f mm'
          % (rho, R, p0.min(), p0.max(), pm[0], 2*a0.min(), 2*a0.max()))


def main():
    L = lies(sys.argv[1])
    print(' Winkel Zahn  Kraft[kN] Anteil  rho[mm] KHb  p0max[MPa]')
    for d in sorted(L, key=lambda d: d['grad']):
        ges = sum(q['F'] for q in L if q['grad'] == d['grad'])
        print('%7.1f %4d %9.0f %7.2f %s' % (
            d['grad'], d['zahn']+2, d['F'], d['F']/ges, '  Kante' if d['kante']
            else '%8.1f %5.2f %8.0f' % (d['rho'], d['w'].max()*115/d['F'],
                                        d['p0'].max())))
    z = os.path.join(HIER, 'bilder')
    bild_tragbild(L, os.path.join(z, 'bild8_tragbild.png'))
    bild_45(sys.argv[2], os.path.join(z, 'bild9_pressung_45.png'))


if __name__ == '__main__':
    main()
