#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Resiliences of bolt and clamped plates according to VDI 2230 (through bolt,
# concentric, deformation cone) for examples/bolt_pretension_3d.inp and the
# predicted bolt forces, see docs/bolt_pretension.md
#
# usage: python docs/evaluate_vdi2230.py
#
# coded by abartels
###############################################################################

import numpy as np

from generate_bolt_pretension_3d import (R_S, R_H, R_W, R_P, T_P, E_BOLT,
                                         E_PLATE, F_V, F_A)


def resiliences():
    d, d_h, d_w, D_A, l_K = 2*R_S, 2*R_H, 2*R_W, 2*R_P, 2*T_P
    # bolt: shank without thread, head and nut with 0.5 d each
    delta_S = (l_K+2*0.5*d)/(E_BOLT*np.pi*R_S**2)
    # plates: deformation cone, valid if the cone fits into the plates
    tan_phi = 0.362+0.032*np.log(l_K/d_w/2)+0.153*np.log(D_A/d_w)
    D_G = d_w+l_K*tan_phi
    if D_G > D_A:
        raise ValueError('cone limited by the outer diameter: not covered')
    delta_P = 2*np.log((d_w+d_h)*(D_G-d_h)/((d_w-d_h)*(D_G+d_h))) \
        / (E_PLATE*np.pi*d_h*tan_phi)
    return delta_S, delta_P


if __name__ == '__main__':
    dS, dP = resiliences()
    phi = dP/(dS+dP)
    print('delta_S = %.4e mm/N   delta_P = %.4e mm/N   Phi = %.4f'
          % (dS, dP, phi))
    print('F_S = %.0f N   F_K = %.0f N'
          % (F_V+phi*F_A, F_V-(1-phi)*F_A))
