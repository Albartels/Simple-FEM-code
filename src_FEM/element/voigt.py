#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Conversion between tensor and Voigt notation.
#
# Order of the components: 11, 22, 33, 12, 23, 13
#   stress   : [s11, s22, s33, s12, s23, s13]
#   strain   : [e11, e22, e33, 2 e12, 2 e23, 2 e13]   (engineering shear)
#   stiffness: DD[I,J]=EE[i,j,k,l] with I=(ij), J=(kl), 6 x 6
# With the factor 2 in the strain: sig:eps = sig_v . eps_v and
# sig_v = DD . eps_v.
#
# Intended use: a material model is developed and tested in tensor notation
# (hook_material.py). An additional Voigt version (hook_material_voigt.py)
# can be checked against it with these functions, see tests/test_voigt.py.
#
# coded by abartels
###############################################################################

import numpy as np

# tensor indices (i,j) of the Voigt components
VOIGT=((0,0),(1,1),(2,2),(0,1),(1,2),(0,2))
IV=np.array([i for (i,j) in VOIGT])
JV=np.array([j for (i,j) in VOIGT])
# position of the tensor component (i,j) in the Voigt vector
POS=np.array([[0,3,5],[3,1,4],[5,4,2]])


def stress_to_voigt(sig):
    return np.asarray(sig)[IV,JV]


def stress_to_tensor(sigv):
    return np.asarray(sigv)[POS]


def strain_to_voigt(eps):
    eps=np.asarray(eps)
    return eps[IV,JV]+np.where(IV==JV,0.0,eps[JV,IV])


def strain_to_tensor(epsv):
    epsv=np.asarray(epsv)
    return np.where(np.eye(3,dtype=bool),1.0,0.5)*epsv[POS]


def stiffness_to_voigt(EE):
    # EE needs the minor symmetries EE_ijkl=EE_jikl=EE_ijlk
    return np.asarray(EE)[IV[:,None],JV[:,None],IV[None,:],JV[None,:]]
