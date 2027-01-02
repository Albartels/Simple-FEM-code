#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Thermoplastic material in Voigt notation, same material law as in
# j2_thermo_material.py (tensor notation, with the equations).
# Order of the components and factor 2 of the shear strains: see voigt.py.
#
# coded by abartels
###############################################################################

import numpy as np

from src_FEM.element.j2_material_voigt import SHEAR, ONE, ONExONE, IDEV
from src_FEM.element.j2_thermo_material import dissipation
from src_FEM.element.thermal_expansion import stress_coefficient


def j2_thermo_material_voigt(mat_parameter,eps,theta,theta_I,epsp_n,p_n):
    # eps, epsp_n [6]: strains with engineering shear strains
    # returns sig, DD, dsig/dtheta, epsp, p, D, dD/deps, dD/dtheta

    GG=mat_parameter[0]/2.0/(1.0+mat_parameter[1])
    KK=mat_parameter[0]/3.0/(1.0-2.0*mat_parameter[1])
    b_th=stress_coefficient(mat_parameter)

    # trial state
    epse=eps-epsp_n
    sig_vol=(KK*(epse[0]+epse[1]+epse[2])-b_th*(theta-theta_I))*ONE
    s_tr=2.0*GG*IDEV.dot(epse)
    norm=np.sqrt(s_tr.dot(SHEAR*s_tr))
    q_tr=np.sqrt(1.5)*norm

    (dp,H,dp_q,dp_t,D,D_q,D_t)=dissipation(mat_parameter,q_tr,GG,theta,p_n)

    if dp<=0.0:
        # elastic increment
        return (sig_vol+s_tr,KK*ONExONE+2.0*GG*IDEV,-b_th*ONE,
                np.array(epsp_n),p_n,0.0,np.zeros(6),0.0)

    nn=s_tr/norm
    beta=1.0-3.0*GG*dp/q_tr
    DD=KK*ONExONE+2.0*GG*beta*IDEV \
        +6.0*GG**2*(dp/q_tr-dp_q)*np.outer(nn,nn)
    dq=np.sqrt(6.0)*GG*nn

    return (sig_vol+beta*s_tr,DD,-b_th*ONE-dq*dp_t,
            epsp_n+np.sqrt(1.5)*dp*SHEAR*nn,p_n+dp,D,D_q*dq,D_t)
