#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Elasto-plastic element formulation (J2, multilinear isotropic hardening) for
# 3d and 2d plane strain in Voigt notation. Same element, same state variables
# and same results as in element_plastic.py (tensor notation), but faster.
# B-bar method (CPE4, C3D8): B_bar = B + 1/3 [1,1,1,0,0,0] x (gm-g) with the
# rows g, gm of the divergence and its mean value, div u = g . ue
#
# Input: *SOLID SECTION, ELSET=.., MATERIAL=.., FORMULATION=VOIGT
#
# coded by abartels
###############################################################################

import numpy as np

# self defined modules
from src_FEM.element.ansatz_function import b_matrix
from src_FEM.element.element_plastic import NHEAD, NHIST, element_gradients
from src_FEM.element.j2_material_voigt import j2_material_voigt, SHEAR, ONE
from src_FEM.element.voigt import stress_to_tensor


def element_plastic_voigt(e,ndm,ndf,nen,nqp,nst,mat,b_vec,
    Xe,ue,statVar,statVar0):

    # initializing vectors and stiffness matrix
    finte=np.zeros(ndf*nen)
    fvole=np.zeros(ndf*nen)
    fdyne=np.zeros(ndf*nen)     # zero: statics
    Ke=np.zeros((ndf*nen,ndf*nen))

    hstress=np.zeros(6)
    hp=0.0

    # element displacements in the order of the element dofs
    uv=np.asarray(ue)[:ndm,:nen].reshape(ndm*nen,order='F')
    Xe=np.asarray(Xe,dtype=float)

    (shp,G,dVq,Gm)=element_gradients(e,ndm,nen,nqp,Xe)
    totdV=dVq.sum()

    for q in range(nqp):

        dV=dVq[q]
        B=b_matrix(G[q])+np.outer(ONE/3.0,(Gm[q]-G[q]).reshape(ndm*nen))

        # material law with the history of the last converged increment
        # (stored: tensor components, engineering shear strain = 2 eps_ij)
        ih=NHEAD+NHIST*q
        epsp_n=SHEAR*np.asarray(statVar0[ih:ih+6],dtype=float)
        [sig,DD,epsp,p]=j2_material_voigt(mat.Parameter,B.dot(uv),epsp_n,
                                          statVar0[ih+6])
        statVar[ih:ih+6]=epsp/SHEAR
        statVar[ih+6]=p

        hstress+=sig*dV
        hp+=p*dV

        # element rhs and stiffness
        fvole+=np.outer(shp[q],b_vec).reshape(ndm*nen)*dV
        finte-=B.T.dot(sig)*dV
        Ke+=B.T.dot(DD).dot(B)*dV

    # averaged values for the output
    statVar[0:9]=stress_to_tensor(hstress/totdV).reshape(9)
    statVar[9]=totdV
    statVar[10]=hp/totdV

    return (fvole,fdyne,finte,Ke)
