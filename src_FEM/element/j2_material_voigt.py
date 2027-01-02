#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# J2 plasticity with multilinear isotropic hardening in Voigt notation, same
# material law as in j2_material.py (tensor notation, with the equations).
# Order of the components and factor 2 of the shear strains: see voigt.py.
#
# coded by abartels
###############################################################################

import numpy as np

from src_FEM.element.hardening_curve import plastic_increment

# factor of the shear components: |s|^2 = s . (SHEAR s) (stress components)
SHEAR=np.array([1.0,1.0,1.0,2.0,2.0,2.0])
ONE=np.array([1.0,1.0,1.0,0.0,0.0,0.0])
ONExONE=np.outer(ONE,ONE)
# deviatoric projection: dev(sig) = 2 G IDEV eps (engineering shear strains)
IDEV=np.diag([1.0,1.0,1.0,0.5,0.5,0.5])-ONExONE/3.0


def j2_material_voigt(mat_parameter,eps,epsp_n,p_n):
    # eps, epsp_n [6]: strains with engineering shear strains
    # returns sig [6], consistent tangent DD [6 x 6], epsp [6], p

    GG=mat_parameter[0]/2.0/(1.0+mat_parameter[1])
    KK=mat_parameter[0]/3.0/(1.0-2.0*mat_parameter[1])

    # trial state
    epse=eps-epsp_n
    pressure=KK*(epse[0]+epse[1]+epse[2])
    s_tr=2.0*GG*IDEV.dot(epse)
    norm=np.sqrt(s_tr.dot(SHEAR*s_tr))
    q_tr=np.sqrt(1.5)*norm

    (dp,sig_y,H)=plastic_increment(mat_parameter[2],q_tr,GG,p_n)

    if dp<=0.0:
        # elastic increment
        return (pressure*ONE+s_tr,KK*ONExONE+2.0*GG*IDEV,
                np.array(epsp_n),p_n)

    nn=s_tr/norm
    beta=1.0-3.0*GG*dp/q_tr
    sig=pressure*ONE+beta*s_tr
    DD=KK*ONExONE+2.0*GG*beta*IDEV \
        +6.0*GG**2*(dp/q_tr-1.0/(3.0*GG+H))*np.outer(nn,nn)

    return (sig,DD,epsp_n+np.sqrt(1.5)*dp*SHEAR*nn,p_n+dp)
