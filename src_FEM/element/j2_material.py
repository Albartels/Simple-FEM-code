#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Elasto-plastic material with J2 (von Mises) yield function, associated flow
# rule and multilinear isotropic hardening in small strain theory, tensor
# notation. Material response is defined in R3 (tdm=3).
#
#   eps   = eps_e + eps_p,   sig = K tr(eps) I + 2 G dev(eps-eps_p)
#   Phi   = q - sig_y(p) <= 0,   q = sqrt(3/2) |dev(sig)|
#   deps_p= dp N,   N = 3/2 dev(sig)/q,   p: equivalent plastic strain
#
# Implicit Euler scheme (radial return), trial state with frozen eps_p:
#   s_tr = 2 G dev(eps-eps_p_n),   q_tr = sqrt(3/2) |s_tr|
#   q_tr - 3 G dp - sig_y(p_n+dp) = 0   -->> dp, see hardening_curve.py
#   sig = K tr(eps) I + (1-3 G dp/q_tr) s_tr
#
# Consistent (algorithmic) tangent dsig/deps with n = s_tr/|s_tr|:
#   EE = K I x I + 2 G (1-3 G dp/q_tr) I_dev
#        + 6 G^2 (dp/q_tr - 1/(3 G+H)) n x n
#
# coded by abartels
###############################################################################

import numpy as np

from src_FEM.element.hardening_curve import plastic_increment


def j2_material(tdm,mat_parameter,eps,epsp_n,p_n):
    # mat_parameter: [E, nu, curve], eps: total strain,
    # epsp_n, p_n  : plastic strain (tensor) and equivalent plastic strain of
    #                the last converged increment (history variables)
    # returns stress, consistent tangent and the new history variables

    II2=np.identity(tdm)

    # shear and bulk modulus
    GG=mat_parameter[0]/2.0/(1.0+mat_parameter[1])
    KK=mat_parameter[0]/3.0/(1.0-2.0*mat_parameter[1])

    # trial state
    epse=eps-epsp_n
    s_tr=2.0*GG*(epse-np.trace(epse)/3.0*II2)
    norm=np.sqrt(np.sum(s_tr*s_tr))
    q_tr=np.sqrt(1.5)*norm

    (dp,sig_y,H)=plastic_increment(mat_parameter[2],q_tr,GG,p_n)

    # fourth order tensors
    IxI=np.einsum('ij,kl->ijkl',II2,II2)
    Idev=0.5*(np.einsum('ik,jl->ijkl',II2,II2)
              +np.einsum('jk,il->ijkl',II2,II2))-IxI/3.0

    if dp<=0.0:
        # elastic increment
        sig=KK*np.trace(epse)*II2+s_tr
        EE=KK*IxI+2.0*GG*Idev
        return (sig,EE,np.array(epsp_n),p_n)

    nn=s_tr/norm
    beta=1.0-3.0*GG*dp/q_tr
    sig=KK*np.trace(epse)*II2+beta*s_tr
    EE=KK*IxI+2.0*GG*beta*Idev \
        +6.0*GG**2*(dp/q_tr-1.0/(3.0*GG+H))*np.einsum('ij,kl->ijkl',nn,nn)

    return (sig,EE,epsp_n+np.sqrt(1.5)*dp*nn,p_n+dp)
