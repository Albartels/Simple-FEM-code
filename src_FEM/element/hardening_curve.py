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


###############################################################################
# temperature dependent hardening (thermoplasticity): several curves, each for
# one temperature, linear interpolation between the temperatures, constant
# outside of the given range (as in Abaqus)
#   curves: list of (theta_j, curve_j) with increasing temperatures
###############################################################################

def curve_at_temperature(curves,theta):
    # returns the curve at the temperature theta and its derivative
    # dsig_y/dtheta at the same points eps_p (both piecewise linear in eps_p)
    temps=[th for (th,curve) in curves]
    if len(curves)==1 or theta<=temps[0] or theta>=temps[-1]:
        curve=curves[0][1] if theta<=temps[0] else curves[-1][1]
        return (curve,np.zeros(curve.shape[1]))
    jj=int(np.searchsorted(temps,theta))
    (t1,c1),(t2,c2)=curves[jj-1],curves[jj]
    p=np.union1d(c1[0],c2[0])
    s1=np.interp(p,c1[0],c1[1])
    s2=np.interp(p,c2[0],c2[1])
    slope=(s2-s1)/(t2-t1)
    return (np.array([p,s1+slope*(theta-t1)]),slope)
