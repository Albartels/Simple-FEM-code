#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Einfluss des Spiels zwischen Kolben und Gehaeusebohrung
# Aufruf: python kgt/kgt_spiel_bilder.py [Ergebnisordner]
# Noetig: Ergebnisse 0 und 45 Grad mit --fuehrung bohrung --axiallager_c 2500
# --rille bogen und --bohrung_spiel 0.062, 0.04, 0.022, 0.007
###############################################################################

import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from kgt_bilder import BLAU, ORANGE, gitter
from kgt_bohrung_druck import druck, kennwerte
from kgt_modell import HIER
from kgt_verzahnung import Verzahnung, baue

SPIELE = (0.062, 0.04, 0.022, 0.007)
S0_KRAFT = 6.88      # kN: zulaessige Kugelkraft fuer S0 = 1


def main():
    o = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HIER, 'ergebnisse')
    z = os.path.join(HIER, 'bilder')
    erg = {}
    for w in (0, 45):
        for s in SPIELE:
            m = baue(Verzahnung(lenkwinkel=float(w), fuehrung='bohrung',
                                axiallager_c=2500.0, rille='bogen',
                                bohrung_spiel=s))
            e = json.load(open(os.path.join(
                o, 'verzahnung_%d_grob_gehaeuse%g_lager2500_bogen0.52.json'
                % (w, s))))
            N = e['bohrung']['N']
            F, q, A = druck(m, N)
            k = kennwerte(m, N, q, A)
            r = dict(Q=e['Q_max_kN'], S0=S0_KRAFT/e['Q_max_kN'],
                     neig=float(np.hypot(*e['kolben_neigung_mrad'])),
                     p_max=max(v['p_max'] for v in k.values()),
                     p=max(v['p_ende'] for v in k.values()),
                     p20=max(v['p_20mm'] for v in k.values()),
                     weg=e['kolben_axial_mm'],
                     geh=e['gehaeuse_u_max'], Q1=np.array(e['Q1'])/1e3,
                     bil=e['kraft_mal_weg_J']/e['energiebilanz_J']-1)
            r['kraft'] = [round(float(v['kraft_kN']), 1) for v in k.values()]
            erg[w, s] = r
            print(w, s, {a: b if isinstance(b, list) else float('%.4g' % b)
                         for a, b in r.items() if a != 'Q1'})

    f, ax = plt.subplots(2, 2, figsize=(9.5, 8), layout='constrained')
    for a, (key, t, y) in zip(ax.flat, (
            ('Q', 'Höchste Kugelkraft', 'kN'),
            ('neig', 'Kippen des Kolbens', 'mrad'),
            ('p', 'Druckspitze am Kolbenende (netzabhängig)', 'MPa'),
            ('p20', 'Kontaktdruck, Mittel über rund 25 mm', 'MPa'))):
        for w, c in ((0, BLAU), (45, ORANGE)):
            a.plot([1e3*s for s in SPIELE], [erg[w, s][key] for s in SPIELE],
                   '-o', ms=8, lw=2, color=c, mec='white', mew=1.5,
                   label='Lenkwinkel %d°' % w)
        if key == 'Q':
            a.axhline(S0_KRAFT/1.5, color='#777777', ls='--', lw=1.2)
            a.text(66, S0_KRAFT/1.5-0.08, 'Ziel S₀ = 1,5', ha='right',
                   va='top', fontsize=10)
        gitter(a)
        a.set(xlim=(0, 68), ylim=(0, None), xlabel='Spiel radial [µm]',
              ylabel=y)
        a.set_title(t, loc='left', fontsize=12)
    ax[0, 0].legend(frameon=False, loc='lower left', fontsize=10)
    f.savefig(os.path.join(z, 'bild16_spiel.png'))
    plt.close(f)

    # Kugelkraefte: groesstes und kleinstes Spiel
    f, ax = plt.subplots(2, 1, figsize=(8.5, 8), layout='constrained')
    for a, w in zip(ax, (0, 45)):
        for s, c in ((0.062, BLAU), (0.007, ORANGE)):
            a.plot(np.arange(1, 68), erg[w, s]['Q1'], color=c, lw=2,
                   label=('Spiel %g mm' % s).replace('.', ','))
        gitter(a)
        a.set(xlim=(0, 68), ylim=(0, 8), xlabel='Kugel Nr.',
              ylabel='Kugelkraft [kN]')
        a.legend(frameon=False, ncol=2, loc='upper right', fontsize=10)
        a.set_title('Kugelkräfte, Lenkwinkel %d°' % w, loc='left',
                    fontsize=12)
    f.savefig(os.path.join(z, 'bild17_spiel_kugelkraefte.png'))


if __name__ == '__main__':
    main()
