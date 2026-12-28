#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Vergleich der Kugelkraefte: FE-Modelle gegen Mehrkoerpermodell (kgt_mbs.py)
# Aufruf:  python kgt/kgt_mbs_vergleich.py [Ordner mit verzahnung_*.json]
# glattes Rohr: kgt_kontrolle.py (gleiches Ergebnis wie FEM.py),
# mit Verzahnung: Ergebnisse von kgt_verzahnung.py
###############################################################################

import json
import os
import sys
from dataclasses import replace

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from kgt_bilder import BLAU, ORANGE, TUERKIS, TEXT, NEBEN, gitter
from kgt_kontrolle import loese
from kgt_mbs import simuliere
from kgt_modell import HIER, Parameter, baue, werte_aus

FAELLE = (('Mitte, ohne Kippmoment', 'axial', 0.0, 0.0, None),
          ('Mitte, Zahnkraft', 'zahn', 0.0, 0.0, '0_grob'),
          ('Mitte, Zahnkraft, Spiel 0,1 mm', 'zahn', 0.0, 0.1,
           '0_grob_spiel0.1'),
          ('Hubende, Zahnkraft', 'zahn', 49.19375, 0.0, '45_grob'),
          ('Hubende, Zahnkraft, Spiel 0,1 mm', 'zahn', 49.19375, 0.1,
           '45_grob_spiel0.1'))


def main():
    o = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HIER, 'ergebnisse')
    erg = []
    for name, last, st, sp, zahn in FAELLE:
        p = replace(Parameter(), lastfall=last, stellung=st, hub=49.19375)
        m = baue(replace(p, fuehrung_spiel=sp))
        fe = werte_aus(m, loese(m), m['freac'])
        a = simuliere(p, sp, 'fest', verlauf=True)
        b = simuliere(p, sp, 'bogen')
        q = np.array(fe['Q1'])/1e3
        z = None
        if zahn:
            z = np.array(json.load(open(os.path.join(
                o, 'verzahnung_%s.json' % zahn)))['Q1'])/1e3
        d = a['Q']-q
        print('%-34s Qmax FE %.2f (%d) MBS fest %.2f (%d) bogen %.2f (%d) '
              'verzahnt %s | fest-FE: mittel %.0f N, max %.0f N, r %.3f | '
              'Winkel %.1f-%.1f | Fuehrung FE %s MBS %s | Rest %.1e N' % (
                  name, q.max(), q.argmax()+1, a['Q'].max(),
                  a['Q'].argmax()+1, b['Q'].max(), b['Q'].argmax()+1,
                  '-' if z is None else '%.2f (%d)' % (z.max(), z.argmax()+1),
                  1e3*np.abs(d).mean(), 1e3*np.abs(d).max(),
                  np.corrcoef(a['Q'], q)[0, 1], b['winkel'].min(),
                  b['winkel'].max(), np.round(fe['fuehrung_kN'], 1),
                  np.round(np.array(a['fuehrung_kN'])[:, 0], 1),
                  max(a['rest_kolben_N'], b['rest_kolben_N'])), flush=True)
        erg.append((name, q, a, b, z))

    f, ax = plt.subplots(4, 1, figsize=(8.5, 13), sharex=True, sharey=True,
                         layout='constrained')
    for a, (name, q, m1, m2, z) in zip(ax, erg[1:]):
        x = np.arange(1, len(q)+1)
        a.plot(x, q, color=TEXT, lw=1.6, ls='--', label='FE, glattes Rohr')
        a.plot(x, m1['Q'], color=BLAU, lw=2, label='MBS, Druckwinkel fest 45°')
        a.plot(x, m2['Q'], color=TUERKIS, lw=2, label='MBS, Druckwinkel frei')
        a.plot(x, z, color=ORANGE, lw=1.6, label='FE, mit Verzahnung')
        gitter(a)
        a.set(ylim=(0, 7), xlim=(0, len(q)+1), ylabel='Kugelkraft [kN]')
        a.set_title(name, loc='left', fontsize=12)
    ax[0].legend(frameon=False, ncol=2, fontsize=10, loc='lower center')
    ax[-1].set_xlabel('Kugel Nr. (1 = Seite −z, 67 = Seite +z)')
    f.savefig(os.path.join(HIER, 'bilder', 'bild10_mbs_vergleich.png'))
    plt.close(f)

    f, (a, b) = plt.subplots(2, 1, figsize=(8.5, 7), layout='constrained')
    m1, m2 = erg[2][2], erg[2][3]
    for i in range(67):
        a.plot(m1['zeit_ms'], m1['verlauf'][:, i], color=NEBEN, lw=0.4,
               alpha=0.5)
    for i, c in ((m1['Q'].argmax(), ORANGE), (m1['Q'].argmin(), BLAU)):
        a.plot(m1['zeit_ms'], m1['verlauf'][:, i], color=c, lw=2,
               label='Kugel %d' % (i+1))
    gitter(a)
    a.set(xlabel='Zeit [ms]', ylabel='Kugelkraft [kN]', xlim=(0, 30),
          ylim=(0, None))
    a.legend(frameon=False)
    a.set_title('Einschwingen im MBS-Modell (Mitte, Spiel 0,1 mm, Last in '
                '10 ms)', loc='left', fontsize=12)
    b.plot(np.arange(1, 68), m2['winkel'], color=TUERKIS, lw=2)
    b.axhline(45, color=TEXT, ls='--', lw=1.4)
    b.text(1, 45.3, 'FE-Modell: fest 45°')
    gitter(b)
    b.set(xlabel='Kugel Nr.', ylabel='Druckwinkel [°]', ylim=(40, 60),
          xlim=(0, 68))
    b.set_title('Druckwinkel unter Last', loc='left', fontsize=12)
    f.savefig(os.path.join(HIER, 'bilder', 'bild11_mbs_dynamik.png'))


if __name__ == '__main__':
    main()
