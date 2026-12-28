#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Bilder zum Gesamtmodell mit elastischem Gehaeuse und Axiallagern
# Aufruf:  python kgt/kgt_gehaeuse_bilder.py [Ergebnisordner]
###############################################################################

import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from kgt_bilder import BLAU, ORANGE, TUERKIS, TEXT, NEBEN, gitter
from kgt_modell import HIER
from kgt_verzahnung import Verzahnung, baue
from kgt_verzahnung_bilder import oberflaeche

KOMMA = lambda v, _: ('%g' % round(v, 4)).replace('.', ',')


def bild_gehaeuse(o, datei):
    # verformtes Gehaeuse, Farbe = Verschiebung, Kolben als Kante
    name = 'verzahnung_45_grob_gehaeuse0.062_lager2500'
    m = baue(Verzahnung(lenkwinkel=45.0, fuehrung='bohrung',
                        axiallager_c=2500.0))
    u = np.load(os.path.join(o, name+'_u.npy'))
    X, f = m['X'], oberflaeche(m['Eg'])
    P = (X+100*u)[f][:, :, [2, 1, 0]]
    w = 1e3*np.linalg.norm(u, axis=1)[f].mean(1)
    nm = matplotlib.colors.Normalize(0, w.max())
    fig = plt.figure(figsize=(9, 6.4))
    a = fig.add_axes([0, 0, 0.86, 0.93], projection='3d')
    a.add_collection3d(Poly3DCollection(P, facecolors=plt.cm.YlOrRd(nm(w)),
                                        edgecolors='#00000055',
                                        linewidths=0.3))
    a.set(xlim=(-190, 190), ylim=(-190, 190), zlim=(-140, 240))
    a.set_box_aspect((1, 1, 1), zoom=1.15)
    a.view_init(22, -60)
    a.set_axis_off()
    fig.colorbar(plt.cm.ScalarMappable(nm, 'YlOrRd'),
                 cax=fig.add_axes([0.89, 0.25, 0.02, 0.5]),
                 label='Verschiebung [µm]')
    fig.text(0.03, 0.95, 'Vereinfachtes Gehäuse bei 45°, Verformung '
             '100-fach', fontsize=13)
    fig.savefig(datei)
    plt.close(fig)


def bild_kraefte(o, datei):
    f, b = plt.subplots(3, 1, figsize=(8.5, 11.5), layout='constrained')
    for a, w in zip(b, (0, 45)):
        for n, c, t in (('_lager2500', BLAU, 'starre Führungsbänder'),
                        ('_gehaeuse0.062_lager2500', ORANGE,
                         'elastische Bohrung, Spiel 0,062 mm')):
            e = json.load(open(os.path.join(
                o, 'verzahnung_%d_grob%s.json' % (w, n))))
            a.plot(np.arange(1, 68), np.array(e['Q1'])/1e3, color=c, lw=2,
                   label=t)
        gitter(a)
        a.set(ylim=(0, 8), xlim=(0, 68), ylabel='Kugelkraft [kN]',
              xlabel='Kugel Nr.')
        a.legend(frameon=False, ncol=2, loc='upper left', fontsize=10)
        a.set_title('Kugelkräfte, Lenkwinkel %d°' % w, loc='left',
                    fontsize=12)
        q = e['bohrung']
        z, N = np.round(q['z'], 3), np.array(q['N'])/1e3
        zz = np.unique(z)
        zz = zz[np.r_[True, np.diff(zz) > 3]]
        s = [N[np.abs(z-v) < 3].sum() for v in zz]
        b[2].plot(zz, s, '-o', ms=5, color=TUERKIS if w else TEXT, lw=2,
                  label='%d°' % w)
    a = b[2]
    gitter(a)
    a.legend(frameon=False)
    a.set(xlabel='Lage am Kolben, z ab Kolbenmitte [mm]',
          ylabel='Kontaktkraft je Knotenring [kN]')
    a.set_title('Wo der Kolben in der Bohrung anliegt', loc='left',
                fontsize=12)
    f.savefig(datei)
    plt.close(f)


def main():
    o = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HIER, 'ergebnisse')
    z = os.path.join(HIER, 'bilder')
    bild_gehaeuse(o, os.path.join(z, 'bild12_gehaeuse.png'))
    bild_kraefte(o, os.path.join(z, 'bild13_gehaeuse_kraefte.png'))


if __name__ == '__main__':
    main()
