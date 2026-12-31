#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Linear elastic truss element (2 nodes) with arbitrary direction in space,
# small strain setting. Same interface as element_linear_elastic, therefore it
# can be combined with continuum elements in one model.
#
#   t   = (X_2-X_1)/L                       direction of the truss
#   eps = sum_a dN_a/ds (t . u_a)           axial strain
#   sig = E eps                             axial stress
#   f_a = -sig dN_a/ds t A L,   K_ab = E dN_a/ds dN_b/ds (t x t) A L
#
# The truss has only axial stiffness: the displacements perpendicular to the
# truss have to be supported by other elements or boundary conditions.
#
# material parameter: [E, A] (Youngs-modulus, cross section area)
# state variables   : stress tensor sig (t x t) in R3 (9 components, row by
#                     row) and volume, as for the continuum elements,
#                     10: axial force (tension > 0), 11: not used
#
# coded by abartels
###############################################################################

import sys
import numpy as np

# self defined modules
from src_FEM.element.ansatz_function import gaussintegrationdata, \
    shape_function


def element_truss(e,ndm,ndf,nen,nqp,nst,mat,b_vec,Xe,ue,statVar,statVar0):

    finte=np.zeros(ndf*nen)
    fvole=np.zeros(ndf*nen)
    fdyne=np.zeros(ndf*nen)
    Ke=np.zeros((ndf*nen,ndf*nen))

    EE=mat.Parameter[0]
    area=mat.Parameter[1]

    Xe=np.array(Xe,dtype=float)
    ue=ue[0:ndm,0:nen]

    # Gauss points and shape functions of the 1d line element
    w1,q1=gaussintegrationdata(1,nqp)
    shp,dshp=shape_function(1,nen,nqp,q1)

    totdV=0.0
    hstress=np.zeros((3,3))

    for q in range(nqp):

        # tangent vector dX/dxi, jacobian and direction of the truss
        dN=dshp[range(nqp*q,nqp*q+nen),0]
        dX=Xe.dot(dN)
        Jac=np.linalg.norm(dX)
        if Jac<=0.0:
            sys.exit('Error: truss element %i has zero length' %(e+1))
        t=dX/Jac

        dV=area*Jac*w1[q]
        totdV+=dV

        # derivative of the shape functions w.r.t. the arc length
        G=dN/Jac

        # axial strain and stress
        eps=t.dot(ue).dot(G)
        sig=EE*eps
        tt=np.zeros((3,3))
        tt[:ndm,:ndm]=np.outer(t,t)
        hstress+=sig*tt*dV

        # element rhs and stiffness
        for aa in range(nen):
            ra=slice(aa*ndf,aa*ndf+ndm)
            fvole[ra]+=shp[aa+nqp*q]*b_vec*dV
            finte[ra]+=-sig*G[aa]*t*dV
            for bb in range(nen):
                rb=slice(bb*ndf,bb*ndf+ndm)
                Ke[ra,rb]+=EE*G[aa]*G[bb]*np.outer(t,t)*dV

    statVar[:9]=(hstress/totdV).reshape(9)
    statVar[9]=totdV
    # axial force: mean value N = int sig dV / L
    statVar[10]=np.trace(hstress)/totdV*area

    return (fvole,fdyne,finte,Ke)
