#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# This function gives an interpolated value back for the discretized loadcurve
# loadcurve: first row time, second row factor (piecewise linear)
# Outside of the defined time range the first/last value is kept constant.
#
# coded by abartels
###############################################################################

import numpy as np

def scale_factor(loadcurve, time):

    return float(np.interp(time,loadcurve[0],loadcurve[1]))


def facet_area_vector(X):
    # area vector (area times unit normal) of a 3d element face, direction:
    # right-hand rule for the node order
    # X: coordinates [nodes x 3], 3 nodes: triangle, 4 nodes: quadrilateral,
    #    6 nodes: triangle with mid-side nodes 4=1-2, 5=2-3, 6=3-1 (sum of
    #    four plane triangles)
    if len(X)==4:
        return 0.5*np.cross(X[2]-X[0],X[3]-X[1])
    tri=[(0,1,2)] if len(X)==3 else [(0,3,5),(3,1,4),(5,4,2),(3,4,5)]
    return sum(0.5*np.cross(X[b]-X[a],X[c]-X[a]) for a,b,c in tri)
