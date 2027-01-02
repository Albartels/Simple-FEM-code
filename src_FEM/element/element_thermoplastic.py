#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Thermoplastic element for 3d and 2d plane strain: J2 plasticity with
# temperature dependent multilinear hardening, thermal expansion, heat
# conduction and plastic dissipation, small strain setting, tensor notation.
# Monolithic: dofs per node u_1, .., u_ndm, theta. It combines
# element_thermoelastic.py (residuals, arguments) and element_plastic.py
# (history variables, B-bar method for CPE4 and C3D8).
#
# First law of thermodynamics with the plastic dissipation D of the increment
# (see j2_thermo_material.py) and the Taylor-Quinney coefficient eta (part of
# the plastic work which is converted to heat):
#   rho c dtheta/dt = -div q + eta D/dt [- thermoelastic coupling]
# Steady state (dt=None): no dissipation (it is a rate).
#
# Stiffness (B_ijak: strain operator with B-bar, gm: mean gradient):
#   K_uu = int B_ijak EE_ijmn B_mnbl dV
#   K_ut = int B_ijak dsig_ij/dtheta N_b dV
#   K_tu = int N_a (dh/dtr(eps) gm_bl - eta/dt dD/deps_ij B_ijbl) dV
#   K_tt = int k g_a.g_b + N_a (dh/dtheta - eta/dt dD/dtheta) N_b dV
#
# state variables:
#   0-8 averaged stress, 9 volume, 10 averaged equivalent plastic strain,
#   11-13 averaged heat flux, 14 averaged plastic work per volume (sum of D),
#   from NHEAD_TP on, NHIST values per Gauss point: eps_p (11, 22, 33, 12, 23,
#   13), p
#
# coded by abartels
###############################################################################

import numpy as np

# self defined modules
from src_FEM.element.element_plastic import NHIST, element_gradients
from src_FEM.element.j2_thermo_material import j2_thermo_material
from src_FEM.element.thermal_expansion import heat_rate
from src_FEM.element.voigt import stress_to_voigt, stress_to_tensor

# number of state variables: NHEAD_TP + NHIST per Gauss point
NHEAD_TP=15


def element_thermoplastic(e,ndm,ndf,nen,nqp,nst,mat,b_vec,Xe,ue,statVar,
                          statVar0,un,theta_I,dt):

    finte=np.zeros(ndf*nen)
    fvole=np.zeros(ndf*nen)
    fdyne=np.zeros(ndf*nen)
    Ke=np.zeros((ndf*nen,ndf*nen))

    # tensor dimension
    tdm=3
    II=np.identity(tdm)
    Ik=II[:,:ndm]

    hstress=np.zeros((tdm,tdm))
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

    (shp,Gq,dVq,Gmq)=element_gradients(e,ndm,nen,nqp,
                                       np.asarray(Xe,dtype=float))
    totdV=dVq.sum()

    for q in range(nqp):

        dV=dVq[q]
        N=shp[q]
        Gm=Gmq[q]
        G=np.zeros((nen,tdm))
        G[:,:ndm]=Gq[q]

        # strain operator B_ijak, see element_plastic.py
        BB=0.5*(np.einsum('ik,aj->ijak',Ik,G)+np.einsum('jk,ai->ijak',Ik,G)) \
            +np.einsum('ij,ak->ijak',II,Gm-Gq[q])/3.0
        eps=np.einsum('ijak,ka->ij',BB,ue[:ndm])
        dvol=np.einsum('ak,ka->',Gm,ue[:ndm]-un[:ndm])

        # temperature, its increment and gradient
        theta=N.dot(ue[ndm])
        dtheta=theta-N.dot(un[ndm])
        grad=ue[ndm].dot(Gq[q])

        # material law with the history of the last converged increment
        ih=NHEAD_TP+NHIST*q
        [sig,EE,sig_t,epsp,p,D,D_eps,D_t]=j2_thermo_material(
            tdm,mat.Parameter,eps,theta,N.dot(theta_I),
            stress_to_tensor(statVar0[ih:ih+6]),statVar0[ih+6])
        statVar[ih:ih+6]=stress_to_voigt(epsp)
        statVar[ih+6]=p

        # first law of thermodynamics
        (h,dh_dtheta,dh_dvol)=heat_rate(mat.Parameter,theta,dtheta,dvol,dt)

        hstress+=sig*dV
        hflux[:ndm]-=cond*grad*dV
        hp+=p*dV
        hD+=D*dV

        # element rhs
        fvole[iu]+=np.outer(N,b_vec).reshape(ndm*nen)*dV
        finte[iu]-=np.einsum('ijak,ij->ak',BB,sig).reshape(ndm*nen)*dV
        finte[it]-=cond*Gq[q].dot(grad)*dV
        fdyne[it]-=N*(h-eta*D)*dV

        # element stiffness
        EB=np.tensordot(EE,BB,2)
        Ke[np.ix_(iu,iu)]+=np.tensordot(BB,EB,((0,1),(0,1))) \
            .reshape(ndm*nen,ndm*nen)*dV
        Ke[np.ix_(iu,it)]+=np.einsum('ijak,ij,b->akb',BB,sig_t,N) \
            .reshape(ndm*nen,nen)*dV
        Ke[np.ix_(it,iu)]+=np.einsum('a,bl->abl',N,dh_dvol*Gm
            -eta*np.einsum('ij,ijbl->bl',D_eps,BB)).reshape(nen,ndm*nen)*dV
        Ke[np.ix_(it,it)]+=(cond*Gq[q].dot(Gq[q].T)
                            +(dh_dtheta-eta*D_t)*np.outer(N,N))*dV

    statVar[0:9]=(hstress/totdV).reshape(9)
    statVar[9]=totdV
    statVar[10]=hp/totdV
    statVar[11:14]=hflux/totdV
    statVar[14]=statVar0[14]+hD/totdV

    return (fvole,fdyne,finte,Ke)
