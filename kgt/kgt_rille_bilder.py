#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Vergleich der Federmodelle rille = fest und rille = bogen
# Aufruf:  python kgt/kgt_rille_bilder.py [Ergebnisordner]
###############################################################################

import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from kgt_bilder import BLAU, ORANGE, gitter
from kgt_modell import HIER


def lade(o, w, bogen, gehaeuse=True):
    n = 'verzahnung_%d_grob%s_lager2500%s.json' % (
        w, '_gehaeuse0.062' if gehaeuse else '', '_bogen0.52' if bogen else '')
    return json.load(open(os.path.join(o, n)))


def main():
    o = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HIER, 'ergebnisse')
    z = os.path.join(HIER, 'bilder')
    i = np.arange(1, 68)

    f, b = plt.subplots(2, 1, figsize=(8.5, 8), layout='constrained')
    for a, w in zip(b, (0, 45)):
        for bo, c, t in ((0, BLAU, 'bisher, Winkel fest 45°'),
                         (1, ORANGE, 'neu, Winkel stellt sich ein')):
            q = np.array(lade(o, w, bo)['Q1'])/1e3
            a.plot(i, q, color=c, lw=2, label=t)
            k = q.argmax()
            a.plot(i[k], q[k], 'o', ms=8, color=c, mec='white', mew=1.5)
            a.annotate(('%.2f kN' % q[k]).replace('.', ','), (i[k], q[k]),
                       (58, -6) if bo else (10, 6), textcoords='offset points', fontsize=11)
        gitter(a)
        a.set(ylim=(0, 8), xlim=(0, 68), ylabel='Kugelkraft [kN]',
              xlabel='Kugel Nr.')
        a.legend(frameon=False, ncol=2, loc='upper right', fontsize=10)
        a.set_title('Kugelkräfte im Gehäuse, 166 kN, Lenkwinkel %d°' % w,
                    loc='left', fontsize=12)
    f.savefig(os.path.join(z, 'bild14_federmodell_kugelkraefte.png'))
    plt.close(f)

    f, a = plt.subplots(figsize=(8.5, 4.2), layout='constrained')
    for w, c in ((0, BLAU), (45, ORANGE)):
        a.plot(i, lade(o, w, 1)['druckwinkel_1'], color=c, lw=2,
               label='Lenkwinkel %d°' % w)
    a.axhline(45, color='#777777', lw=1.2, ls='--')
    a.text(67.5, 45.3, 'bisher 45°', ha='right', fontsize=10)
    gitter(a)
    a.set(xlim=(0, 68), ylim=(40, 60), yticks=range(40, 61, 5), xlabel='Kugel Nr.',
          ylabel='Druckwinkel [°]')
    a.legend(frameon=False, ncol=2, loc='upper right', fontsize=10)
    a.set_title('Druckwinkel je Kugel im neuen Modell', loc='left',
                fontsize=12)
    f.savefig(os.path.join(z, 'bild15_druckwinkel.png'))
    plt.close(f)


if __name__ == '__main__':
    main()
