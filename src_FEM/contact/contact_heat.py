#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Frictional heat and heat transfer of the 2d node-to-segment contact: the
# contribution of the contact surfaces to the first law of thermodynamics.
#
# It is a surface term and therefore no part of the element routines: the
# contact routine (penalty_contact_nts.py) adds it directly to the temperature
# rows of the global vector fcont and the global matrix K.
#
# 1) Dissipation of slave node s in the increment (D = 0 for sticking nodes)
#      D = t * slip,   slip = (|g_T| - mu p/eps_T) sign(g_T)
#        = mu p (|g_T| - mu p/eps_T) >= 0
#    slip: movement of the anchor point in the return mapping (friction.py).
#    The elastic part t^2/(2 eps_T) of the penalty spring is not dissipated.
#    With dg_T = T0.du, dp = -eps_N N.du, s = sign(g_T):
#      dD = mu p s T0.du - (|g_T| - 2 mu p/eps_T) mu eps_N N.du
#
# 2) Heat flow into the nodes [s,1,2] of the contact element
#      f = S W - Q C
#      S = eta D/dt            frictional heat (steady state: 0)
#      W = beta e_s + (1-beta) M,   M = [0, 1-xi, xi]    (distribution)
#      Q = H (theta_s - theta_m),   H = h_c A_s,  theta_m = M.theta
#                              heat transfer slave -->> master
#      C = e_s - M
#    The sum over the three nodes is S: no heat is lost in the interface.
#
# 3) Tangent K = -df/d(u,theta), M' = [0,-1,1]
#      dxi  = (1/l T + g_N/l^2 N0).du
#      K_tu = -W x dS - (S (1-beta) + Q) M' x dxi
#             - H (theta_2-theta_1) C x dxi
#      K_tt = H C x C
#
# eta: part of the dissipation converted to heat, beta: part of the heat which
# flows into the slave surface, h_c: conductance, A_s: area of the slave node
# (see penalty_contact_nts.py for xi, l, g_N, N, T, N0, friction.py for T0)
#
# coded by abartels
###############################################################################

import numpy as np


def segment_vectors(xs,x1,x2):
    # returns xi, g_N, l, a, n, N, N0 and dxi/du
    d=x2-x1
    l=np.linalg.norm(d)
    a=d/l
    n=np.array([a[1],-a[0]])
    xi=np.dot(xs-x1,a)/l
    gN=np.dot(xs-x1,n)
    N=np.concatenate([n,-(1.0-xi)*n,-xi*n])
    T=np.concatenate([a,-(1.0-xi)*a,-xi*a])
    N0=np.concatenate([np.zeros(2),-n,n])
    return (xi,gN,l,a,n,N,N0,T/l+gN/l**2*N0)


def frictional_dissipation(xs,x1,x2,xi0,eps_N,eps_T,mu):
    # dissipated work D of one slave node in the increment and dD/du,
    # xi0: anchor point at the beginning of the increment
    (xi,gN,l,a,n,N,N0,dxi)=segment_vectors(xs,x1,x2)
    gT=(xi-xi0)*l
    r=-mu*eps_N*gN/eps_T            # radius of the stick region mu p/eps_T
    if abs(gT)<=r:
        return (0.0,np.zeros(6))
    T0=np.concatenate([a,-(1.0-xi0)*a,-xi0*a])+gN/l*N0
    mup=r*eps_T
    return (mup*(abs(gT)-r),
            mup*np.sign(gT)*T0-(abs(gT)-2.0*r)*mu*eps_N*N)


def heat_element(xs,x1,x2,theta,S,dS,beta,H):
    # heat flow vector (3) of the nodes [s,1,2], K_tu (3x6), K_tt (3x3)
    # theta: temperatures of the nodes, S, dS: frictional heat and dS/du
    (xi,gN,l,a,n,N,N0,dxi)=segment_vectors(xs,x1,x2)
    M=np.array([0.0,1.0-xi,xi])
    dM=np.array([0.0,-1.0,1.0])
    es=np.array([1.0,0.0,0.0])
    W=beta*es+(1.0-beta)*M
    C=es-M
    Q=H*C.dot(theta)
    f=S*W-Q*C
    Ktu=-np.outer(W,dS)-(S*(1.0-beta)+Q)*np.outer(dM,dxi) \
        -H*dM.dot(theta)*np.outer(C,dxi)
    return (f,Ktu,H*np.outer(C,C))
