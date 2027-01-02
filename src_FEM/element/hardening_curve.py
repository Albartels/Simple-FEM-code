#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Multilinear isotropic hardening: the yield stress sig_y(p) is interpolated
# linearly between the points (sigma, eps_p) of *PLASTIC and is constant
# behind the last point (ideal plasticity, as in Abaqus).
#
#   curve: array [2 x n], first row eps_p (starts with 0, increasing),
#          second row sig_y
#
# The return mapping of the J2 plasticity has one scalar unknown, the
# increment dp of the equivalent plastic strain:
#
#   f(dp) = q_tr - 3 G dp - sig_y(p_n+dp) = 0
#
# f is piecewise linear and decreasing. Therefore no local Newton iteration is
# needed: the segment of the curve with the change of sign is searched and the
# linear equation is solved exactly, also for increments over several points.
#
# coded by abartels
###############################################################################

import numpy as np


def yield_stress(curve,p):
    return float(np.interp(p,curve[0],curve[1]))


def plastic_increment(curve,q_tr,G,p_n):
    # q_tr: equivalent trial stress, G: shear modulus, p_n: equivalent
    #       plastic strain of the last converged increment
    # returns dp, sig_y(p_n+dp) and the slope H=dsig_y/dp of the active
    # segment; dp=0 for an elastic increment (q_tr<=sig_y(p_n))
    a=p_n
    s_a=yield_stress(curve,p_n)
    f_a=q_tr-s_a
    if f_a<=0.0:
        return (0.0,s_a,0.0)

    for (b,s_b) in zip(curve[0],curve[1]):
        if b<=p_n:
            continue
        H=(s_b-s_a)/(b-a)
        if q_tr-3.0*G*(b-p_n)-s_b<=0.0:
            dpa=f_a/(3.0*G+H)
            return (a-p_n+dpa,s_a+H*dpa,H)
        # next segment
        a,s_a=b,s_b
        f_a=q_tr-3.0*G*(b-p_n)-s_b

    # behind the last point: ideal plasticity
    return (a-p_n+f_a/(3.0*G),s_a,0.0)
