#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Linear elastic element formulation for 3d and 2d plane strain in Voigt
# notation. Same element as in element_linear_elastic.py (tensor notation):
# identical fvole, finte, Ke and state variables up to round-off, but faster,
# because the loops over the node pairs are replaced by matrix products
#
#       eps = B ue,    finte = -sum_q B^T sig dV,    Ke = sum_q B^T DD B dV
#
# Input: *SOLID SECTION, ELSET=.., MATERIAL=.., FORMULATION=VOIGT
#
# coded by abartels
###############################################################################

import sys
import numpy as np

# self defined modules
from src_FEM.element.ansatz_function import gaussintegrationdata, \
    shape_function
from src_FEM.element.hook_material_voigt import hook_material_voigt
from src_FEM.element.voigt import VOIGT, stress_to_tensor


def b_matrix(G):
    # strain-displacement matrix B [6 x ndm*nen], G=dN/dX [nen x ndm]
    # (2d plane strain: the rows 33, 23 and 13 are zero)
    (nen,ndm)=G.shape
    B=np.zeros((6,ndm*nen))
    for row,(i,j) in enumerate(VOIGT):
        if i>=ndm or j>=ndm:
            continue
        B[row,i::ndm]=G[:,j]
        if i!=j:
            B[row,j::ndm]=G[:,i]
    return B


def element_linear_elastic_voigt(e,ndm,ndf,nen,nqp,nst,mat,b_vec,
    Xe,ue,statVar,statVar0):

    # initializing vectors and stiffness matrix
    finte=np.zeros(ndf*nen)
    fvole=np.zeros(ndf*nen)
    fdyne=np.zeros(ndf*nen)     # zero: statics
    Ke=np.zeros((ndf*nen,ndf*nen))

    totdV=0.0
    hstress=np.zeros(6)

    # element displacements in the order of the element dofs
    # [u_11, u_12, .., u_21, ..]
    uv=np.asarray(ue)[:ndm,:nen].reshape(ndm*nen,order='F')
    Xe=np.asarray(Xe,dtype=float)

    # gauss points and shape functions for complete element
    w1,q1=gaussintegrationdata(ndm,nqp)
    shp,dshp=shape_function(ndm,nen,nqp,q1)

    for q in range(nqp):

        # jacobian, volume and gradient of the shape functions
        dN=dshp[nqp*q:nqp*q+nen]
        Jac=Xe.dot(dN)
        detJac=np.linalg.det(Jac)
        if detJac<=0.0:
            sys.exit('Error: detJac <= 0 -->> element distortion')
        dV=detJac*w1[q]
        totdV+=dV
        B=b_matrix(dN.dot(np.linalg.inv(Jac)))

        # material law
        [sig,DD]=hook_material_voigt(mat.Parameter,B.dot(uv))
        hstress+=sig*dV

        # element rhs and stiffness
        fvole+=np.outer(shp[nqp*q:nqp*q+nen],b_vec).reshape(ndm*nen)*dV
        finte-=B.T.dot(sig)*dV
        Ke+=B.T.dot(DD).dot(B)*dV

    # store history in statVar: averaged stress (9 components) and volume
    statVar[:9]=stress_to_tensor(hstress/totdV).reshape(9)
    if nst>=10:
        statVar[9]=totdV

    return (fvole,fdyne,finte,Ke)
