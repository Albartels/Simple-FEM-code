#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Thermoplastic element for 3d and 2d plane strain in Voigt notation. Same
# element, state variables and results as in element_thermoplastic.py (tensor
# notation, with the equations), but faster.
#
# Input: *SOLID SECTION, ELSET=.., MATERIAL=.., FORMULATION=VOIGT
#
# coded by abartels
###############################################################################

import numpy as np

# self defined modules
from src_FEM.element.ansatz_function import b_matrix
from src_FEM.element.element_plastic import NHIST, element_gradients
from src_FEM.element.element_thermoplastic import NHEAD_TP
from src_FEM.element.j2_material_voigt import SHEAR, ONE
from src_FEM.element.j2_thermo_material_voigt import j2_thermo_material_voigt
from src_FEM.element.thermal_expansion import heat_rate
from src_FEM.element.voigt import stress_to_tensor


def element_thermoplastic_voigt(e,ndm,ndf,nen,nqp,nst,mat,b_vec,Xe,ue,
                                statVar,statVar0,un,theta_I,dt):

    finte=np.zeros(ndf*nen)
    fvole=np.zeros(ndf*nen)
    fdyne=np.zeros(ndf*nen)
    Ke=np.zeros((ndf*nen,ndf*nen))

    hstress=np.zeros(6)
    hflux=np.zeros(3)
    hp=0.0
    hD=0.0

    ue=np.asarray(ue)
    un=np.asarray(un)
    cond=mat.Parameter[2]['k']
    # heat per dissipation and time increment
    eta=0.0 if dt is None else mat.Parameter[4]/dt

    # positions of the displacements and temperatures in the element vectors
    dofs=np.arange(ndf*nen).reshape(nen,ndf)
    iu=dofs[:,:ndm].reshape(ndm*nen)
    it=dofs[:,ndm]
    uv=ue[:ndm].reshape(ndm*nen,order='F')
    duv=uv-un[:ndm].reshape(ndm*nen,order='F')

    (shp,Gq,dVq,Gmq)=element_gradients(e,ndm,nen,nqp,
                                       np.asarray(Xe,dtype=float))
    totdV=dVq.sum()

    for q in range(nqp):

        dV=dVq[q]
        N=shp[q]
        G=Gq[q]
        div=Gmq[q].reshape(ndm*nen)         # tr(eps) = div . uv
        B=b_matrix(G)+np.outer(ONE/3.0,div-G.reshape(ndm*nen))

        # temperature, its increment and gradient
        theta=N.dot(ue[ndm])
        dtheta=theta-N.dot(un[ndm])
        grad=ue[ndm].dot(G)

        # material law with the history of the last converged increment
        ih=NHEAD_TP+NHIST*q
        epsp_n=SHEAR*np.asarray(statVar0[ih:ih+6],dtype=float)
        [sig,DD,sig_t,epsp,p,D,D_eps,D_t]=j2_thermo_material_voigt(
            mat.Parameter,B.dot(uv),theta,N.dot(theta_I),epsp_n,
            statVar0[ih+6])
        statVar[ih:ih+6]=epsp/SHEAR
        statVar[ih+6]=p

        # first law of thermodynamics
        (h,dh_dtheta,dh_dvol)=heat_rate(mat.Parameter,theta,dtheta,
                                        div.dot(duv),dt)

        hstress+=sig*dV
        hflux[:ndm]-=cond*grad*dV
        hp+=p*dV
        hD+=D*dV

        # element rhs and stiffness
        fvole[iu]+=np.outer(N,b_vec).reshape(ndm*nen)*dV
        finte[iu]-=B.T.dot(sig)*dV
        finte[it]-=cond*G.dot(grad)*dV
        fdyne[it]-=N*(h-eta*D)*dV
        Ke[np.ix_(iu,iu)]+=B.T.dot(DD).dot(B)*dV
        Ke[np.ix_(iu,it)]+=np.outer(B.T.dot(sig_t),N)*dV
        Ke[np.ix_(it,iu)]+=np.outer(N,dh_dvol*div-eta*D_eps.dot(B))*dV
        Ke[np.ix_(it,it)]+=(cond*G.dot(G.T)
                            +(dh_dtheta-eta*D_t)*np.outer(N,N))*dV

    statVar[0:9]=stress_to_tensor(hstress/totdV).reshape(9)
    statVar[9]=totdV
    statVar[10]=hp/totdV
    statVar[11:14]=hflux/totdV
    statVar[14]=statVar0[14]+hD/totdV

    return (fvole,fdyne,finte,Ke)
