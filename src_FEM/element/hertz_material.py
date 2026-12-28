#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Hertz type force law of a spring, e.g. the replacement of a ball between two
# raceways (compression only):
#
#   d = delta + delta_0
#   F = k d^n   for d > 0   (n=1.5: Hertz point contact, n=1: linear)
#   F = 0       for d <= 0  (lift-off)
#
# delta  : approach of the two spring nodes (calculated by the element)
# delta_0: initial compression: >0 preload (oversize), <0 clearance
# k      : stiffness constant, unit force/length^n (both contacts of a ball)
#
# returns the compressive force F >= 0 and the tangent dF/d(delta)
#
# coded by abartels
###############################################################################


def hertz_material(delta,delta_0,k,n=1.5):

    d=delta+delta_0
    if d<=0.0:
        return (0.0,0.0)

    return (k*d**n,k*n*d**(n-1.0))
