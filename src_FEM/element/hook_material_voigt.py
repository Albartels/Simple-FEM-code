#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Linear elastic Hook material in Voigt notation, same material law as in
# hook_material.py (tensor notation). Order of the components and factor 2 of
# the shear strains: see voigt.py. Material response is defined in R3.
#
# coded by abartels
###############################################################################

import numpy as np


def hook_material_voigt(mat_parameter,eps):
    # eps [6]: strain with engineering shear strains
    # returns stress sig [6] and material stiffness DD [6 x 6]

    # material parameter
    mu1=mat_parameter[0]/2.0/(1.0+mat_parameter[1])
    lambda1=mat_parameter[0]*mat_parameter[1] \
        /(1.0+mat_parameter[1])/(1.0-2.0*mat_parameter[1])

    DD=np.diag([2.0*mu1,2.0*mu1,2.0*mu1,mu1,mu1,mu1])
    DD[:3,:3]+=lambda1
    sig=DD.dot(eps)

    return (sig,DD)
