#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Frictional heat and heat transfer of the contact: the contribution of the
# contact surfaces to the first law of thermodynamics.
#
# It is a surface term and therefore no part of the element routines: the
# contact routines add it directly to the temperature rows of the global vector
# fcont and the global matrix K.
#
# 1) Dissipation of slave node s in the increment (D = 0 for sticking nodes)
#      D = t . slip = mu p (q - mu p/eps_T) >= 0,   q = |g_T|
#    slip: movement of the anchor point in the return mapping (friction.py).
#    The elastic part t^2/(2 eps_T) of the penalty spring is not dissipated.
#      dD = mu p dq + (q - 2 mu p/eps_T) mu dp,     dp = -eps_N dg_N
#    (the same equation for all contact types, see slip_work)
#
# 2) Heat flow into the nodes [s,1,..] of the contact element, M: shape
#    functions of the master surface at the projection point (slave: 0)
#      f = S W - Q C
#      S = eta D/dt            frictional heat (steady state: 0)
#      W = beta e_s + (1-beta) M                         (distribution)
#      Q = H (theta_s - theta_m),   H = h_c A_s,  theta_m = M.theta
#                              heat transfer slave -->> master
#      C = e_s - M
#    The sum over the nodes is S: no heat is lost in the interface.
#    Rigid body: no dofs of the master, constant temperature theta_R, the part
#    (1-beta) S + Q flows into the rigid body (leaves the model)
#
# 3) Tangent K = -df/d(u,theta), dM: derivative of M with respect to u
#      K_tu = -W x dS - (S (1-beta) + Q) dM - H C x (theta.dM)
#      K_tt = H C x C
#
# eta: part of the dissipation converted to heat, beta: part of the heat which
# flows into the slave surface, h_c: conductance, A_s: area of the slave node
#
# 2d node-to-segment (see penalty_contact_nts.py for xi, l, g_N, N, T, N0,
# friction.py for T0):  M = [0,1-xi,xi],  dxi = (1/l T + g_N/l^2 N0).du,
#                       dq = sign(g_T) T0.du
#
# coded by abartels
###############################################################################

import numpy as np


def slip_work(q,dq,p,dp,eps_T,mu):
    # dissipated work D of the return mapping and its derivative dD
    # q: norm of the tangential gap (trial), p: normal force
    r=mu*p/eps_T                    # radius of the stick region
    if q<=r:
        return (0.0,np.zeros(len(dp)))
    return (mu*p*(q-r),mu*p*dq+(q-2.0*r)*mu*dp)


def heat_rate_factor(heat,dt):
    # frictional heat per dissipated work (steady state: none)
    return 0.0 if dt is None else heat['eta']/dt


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
    T0=np.concatenate([a,-(1.0-xi0)*a,-xi0*a])+gN/l*N0
    return slip_work(abs(gT),np.sign(gT)*T0,-eps_N*gN,-eps_N*N,eps_T,mu)


def rigid_dissipation(x,n,dndx,x0,gN,eps_N,eps_T,mu):
    # as frictional_dissipation for a rigid plane, circle or sphere (2d, 3d),
    # derivative with respect to the position x of the slave node, x0: anchor
    # point, g_T and G = dg_T/dx: see friction.py
    d=x-x0
    C=np.zeros((len(x),len(x))) if dndx is None else dndx
    P=np.eye(len(x))-np.outer(n,n)
    gT=P@d
    G=P-np.dot(n,d)*C-np.outer(n,C@d)
    q=np.linalg.norm(gT)
    if q==0.0:
        return (0.0,np.zeros(len(x)))
    return slip_work(q,gT/q@G,-eps_N*gN,-eps_N*n,eps_T,mu)


def heat_element(xs,x1,x2,theta,S,dS,beta,H):
    # 2d node-to-segment: see heat_flow
    (xi,gN,l,a,n,N,N0,dxi)=segment_vectors(xs,x1,x2)
    return heat_flow(np.array([1.0-xi,xi]),np.outer([-1.0,1.0],dxi),theta,S,
                     dS,beta,H)


def heat_flow(Nm,dNm,theta,S,dS,beta,H):
    # heat flow vector of the nodes [s,1,..,nm], K_tu, K_tt
    # Nm, dNm: shape functions of the master nodes at the projection point and
    # their derivatives with respect to the displacements of the element
    # theta: temperatures of the nodes, S, dS: frictional heat and dS/du
    es=np.zeros(len(Nm)+1)
    es[0]=1.0
    M=np.append(0.0,Nm)
    dM=np.vstack([np.zeros(dNm.shape[1]),dNm])
    W=beta*es+(1.0-beta)*M
    C=es-M
    Q=H*C.dot(theta)
    return (S*W-Q*C,
            -np.outer(W,dS)-(S*(1.0-beta)+Q)*dM-H*np.outer(C,theta.dot(dM)),
            H*np.outer(C,C))
