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
