#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Thermoplastic material: J2 plasticity with multilinear isotropic hardening,
# temperature dependent yield stress sig_y(p,theta), thermal expansion and
# plastic dissipation, tensor notation. Extension of j2_material.py.
#
#   sig = K tr(eps) I + 2 G dev(eps-eps_p) - b (theta-theta_I) I
#   return mapping at the current temperature (implicit Euler):
#       q_tr - 3 G dp - sig_y(p_n+dp,theta) = 0
#   plastic dissipation per volume in the increment:
#       D = sig : deps_p = sig_y dp
#   (the part eta D is the heat source in the first law of thermodynamics,
#    eta: Taylor-Quinney coefficient, see element_thermoplastic.py)
#
# Derivatives with n = s_tr/|s_tr|, H = dsig_y/dp, S = dsig_y/dtheta:
#   ddp/deps    = sqrt(6) G n/(3 G+H),      ddp/dtheta = -S/(3 G+H)
#   dsig/deps   = EE (see j2_material.py)
#   dsig/dtheta = -b I - sqrt(6) G n ddp/dtheta
#   dD/deps     = (sig_y+H dp) ddp/deps
#   dD/dtheta   = (sig_y+H dp) ddp/dtheta + S dp
#
# coded by abartels
###############################################################################

import numpy as np

from src_FEM.element.hardening_curve import curve_at_temperature, \
    plastic_increment
from src_FEM.element.thermal_expansion import stress_coefficient


def dissipation(mat_parameter,q_tr,GG,theta,p_n):
    # scalar part, used in tensor and in Voigt notation
    # returns dp, H, ddp/dq_tr, ddp/dtheta, D, dD/dq_tr, dD/dtheta
    (curve,slope)=curve_at_temperature(mat_parameter[3],theta)
    (dp,sig_y,H)=plastic_increment(curve,q_tr,GG,p_n)
    if dp<=0.0:
        return (0.0,)*7
    S=float(np.interp(p_n+dp,curve[0],slope))
    dp_q=1.0/(3.0*GG+H)
    dp_t=-S*dp_q
    return (dp,H,dp_q,dp_t,sig_y*dp,(sig_y+H*dp)*dp_q,
            (sig_y+H*dp)*dp_t+S*dp)


def j2_thermo_material(tdm,mat_parameter,eps,theta,theta_I,epsp_n,p_n):
    # mat_parameter: [E, nu, THERMAL, curves, eta]
    # returns sig, EE, dsig/dtheta, epsp, p, D, dD/deps, dD/dtheta

    II2=np.identity(tdm)
    GG=mat_parameter[0]/2.0/(1.0+mat_parameter[1])
    KK=mat_parameter[0]/3.0/(1.0-2.0*mat_parameter[1])
    b_th=stress_coefficient(mat_parameter)

    # trial state
    epse=eps-epsp_n
    s_tr=2.0*GG*(epse-np.trace(epse)/3.0*II2)
    norm=np.sqrt(np.sum(s_tr*s_tr))
    q_tr=np.sqrt(1.5)*norm
    sig_vol=(KK*np.trace(epse)-b_th*(theta-theta_I))*II2

    (dp,H,dp_q,dp_t,D,D_q,D_t)=dissipation(mat_parameter,q_tr,GG,theta,p_n)

    IxI=np.einsum('ij,kl->ijkl',II2,II2)
    Idev=0.5*(np.einsum('ik,jl->ijkl',II2,II2)
              +np.einsum('jk,il->ijkl',II2,II2))-IxI/3.0

    if dp<=0.0:
        # elastic increment
        return (sig_vol+s_tr,KK*IxI+2.0*GG*Idev,-b_th*II2,np.array(epsp_n),
                p_n,0.0,np.zeros((tdm,tdm)),0.0)

    nn=s_tr/norm
    beta=1.0-3.0*GG*dp/q_tr
    EE=KK*IxI+2.0*GG*beta*Idev \
        +6.0*GG**2*(dp/q_tr-dp_q)*np.einsum('ij,kl->ijkl',nn,nn)
    # dq_tr/deps = sqrt(6) G n
    dq=np.sqrt(6.0)*GG*nn

    return (sig_vol+beta*s_tr,EE,-b_th*II2-dq*dp_t,
            epsp_n+np.sqrt(1.5)*dp*nn,p_n+dp,D,D_q*dq,D_t)
