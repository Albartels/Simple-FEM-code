#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Thermomechanical element for 3d and 2d plane strain: linear elasticity with
# thermal expansion and heat conduction (first law of thermodynamics), small
# strain setting, tensor notation. Monolithic: dofs per node u_1, .., u_ndm,
# theta (ndf=ndm+1). Material equations: see thermal_expansion.py.
#
# Residual (sign convention rsd = fint+fvol+fdyn+fsur, K = -d(rsd)/du),
# implicit Euler scheme, g_a = grad N_a, h: see heat_rate():
#   displacements: f_ai = -int sig_ij g_aj dV + int N_a b_i dV
#   temperature  : f_a  = -int k grad(theta).g_a dV          (-->> finte)
#                         -int N_a h dV                      (-->> fdyne)
# Stiffness:
#   K_uu = int g_aj C_ijkl g_bl dV        K_ut = -int b g_ai N_b dV
#   K_tu = int N_a dh/dtr(eps) g_bj dV    K_tt = int k g_a.g_b
#                                                + N_a dh/dtheta N_b dV
# K is nonsymmetric.
#
# additional arguments (compared with element_linear_elastic):
#   un      [ndf x nen]: dofs of the last converged increment
#   theta_I [nen]      : initial temperature
#   dt                 : time increment, None: steady state
#
# state variables: 0-8 averaged stress, 9 volume, 10 equivalent plastic strain
#   (here 0), 11-13 averaged heat flux vector
#
# coded by abartels
###############################################################################

import sys
import numpy as np

# self defined modules
from src_FEM.element.ansatz_function import gaussintegrationdata, \
    shape_function
from src_FEM.element.hook_material import hook_material
from src_FEM.element.thermal_expansion import stress_coefficient, heat_rate

# number of state variables
NST_THERMO=14


def element_thermoelastic(e,ndm,ndf,nen,nqp,nst,mat,b_vec,Xe,ue,statVar,
                          statVar0,un,theta_I,dt):

    finte=np.zeros(ndf*nen)
    fvole=np.zeros(ndf*nen)
    fdyne=np.zeros(ndf*nen)
    Ke=np.zeros((ndf*nen,ndf*nen))

    # tensor dimension
    tdm=3
    II=np.identity(tdm)

    totdV=0.0
    hstress=np.zeros((tdm,tdm))
    hflux=np.zeros(3)

    Xe=np.asarray(Xe,dtype=float)
    ue=np.asarray(ue)
    un=np.asarray(un)
    b_th=stress_coefficient(mat.Parameter)
    cond=mat.Parameter[2]['k']

    # gauss points and shape functions for complete element
    w1,q1=gaussintegrationdata(ndm,nen,nqp)
    shp,dshp=shape_function(ndm,nen,q1)

    for q in range(nqp):

        # jacobian, volume and gradient of the shape functions
        Jac=Xe.dot(dshp[q])
        detJac=np.linalg.det(Jac)
        if detJac<=0.0:
            sys.exit('Error: detJac <= 0 -->> element distortion')
        dV=detJac*w1[q]
        totdV+=dV
        N=shp[q]
        G=dshp[q].dot(np.linalg.inv(Jac))

        # linearized strain and increment of its trace
        h1=ue[:ndm].dot(G)
        eps=np.zeros((tdm,tdm))
        eps[:ndm,:ndm]=0.5*(h1.T+h1)
        dvol=np.trace(h1)-np.trace(un[:ndm].dot(G))

        # temperature, its increment and gradient
        theta=N.dot(ue[ndm])
        dtheta=theta-N.dot(un[ndm])
        grad=ue[ndm].dot(G)

        # hooks law with thermal strain
        [sig,EE]=hook_material(tdm,mat.Parameter,eps)
        sig=sig-b_th*(theta-N.dot(theta_I))*II

        # first law of thermodynamics
        (h,dh_dtheta,dh_dvol)=heat_rate(mat.Parameter,theta,dtheta,dvol,dt)

        hstress+=sig*dV
        hflux[:ndm]-=cond*grad*dV

        # element rhs and stiffness
        EEdV=EE[:ndm,:ndm,:ndm,:ndm]*dV
        for aa in range(nen):
            ra=slice(aa*ndf,aa*ndf+ndm)
            ta=aa*ndf+ndm
            fvole[ra]+=N[aa]*b_vec*dV
            finte[ra]-=sig[:ndm,:ndm].dot(G[aa])*dV
            finte[ta]-=cond*grad.dot(G[aa])*dV
            fdyne[ta]-=N[aa]*h*dV
            for bb in range(nen):
                rb=slice(bb*ndf,bb*ndf+ndm)
                tb=bb*ndf+ndm
                Ke[ra,rb]+=np.einsum('k,ikjl,l->ij',G[aa],EEdV,G[bb])
                Ke[ra,tb]-=b_th*G[aa]*N[bb]*dV
                Ke[ta,rb]+=N[aa]*dh_dvol*G[bb]*dV
                Ke[ta,tb]+=(cond*G[aa].dot(G[bb])
                            +N[aa]*dh_dtheta*N[bb])*dV

    statVar[0:9]=(hstress/totdV).reshape(9)
    statVar[9]=totdV
    statVar[10]=0.0
    statVar[11:14]=hflux/totdV

    return (fvole,fdyne,finte,Ke)
