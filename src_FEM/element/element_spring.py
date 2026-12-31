#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Nonlinear spring element (2 nodes) with arbitrary direction in space, e.g.
# as replacement of a ball. The characteristic is defined by a material law,
# here hertz_material. Small strain setting: the direction t is constant.
#
#   t     = (X_2-X_1)/L             direction of the spring
#   delta = -t . (u_2-u_1)          approach of the nodes (compression > 0)
#   F     = F(delta)                compressive force of the material law
#   f_1 = -F t, f_2 = F t,   K_ab = +/- dF/ddelta (t x t)
#
# Open springs have no stiffness. To avoid a singular system, a small numerical
# stiffness is used in the tangent for them. It does not enter the force, the
# converged solution is not changed.
#
# material parameter: [delta_0, k, n], see hertz_material.py
# state variables   : 0-9: zero (no stress and volume, as the spring has no
#                     cross section), 10: axial force (tension > 0),
#                     11: compression delta+delta_0 (<0: gap)
#
# Balls in circular grooves, contact angle depends on the load: see
# element_spring_groove.py (*HERTZ, TYPE=GROOVE)
#
# coded by abartels
###############################################################################

import sys
import numpy as np

# self defined modules
from src_FEM.element.hertz_material import hertz_material

# numerical stiffness: fraction of the stiffness at the compression REF_COMP*L
STAB=1.0e-3
REF_COMP=1.0e-4


def element_spring(e,ndm,ndf,nen,nqp,nst,mat,b_vec,Xe,ue,statVar,statVar0):

    finte=np.zeros(ndf*nen)
    fvole=np.zeros(ndf*nen)
    fdyne=np.zeros(ndf*nen)
    Ke=np.zeros((ndf*nen,ndf*nen))

    (delta_0,k,n)=mat.Parameter

    Xe=np.array(Xe,dtype=float)
    dX=Xe[:,1]-Xe[:,0]
    L=np.linalg.norm(dX)
    if L<=0.0:
        sys.exit('Error: spring element %i has zero length, the nodes define '
                 'its direction' %(e+1))
    t=dX/L

    # approach of the nodes, force and tangent of the material law
    delta=-t.dot(ue[0:ndm,1]-ue[0:ndm,0])
    (F,dF)=hertz_material(delta,delta_0,k,n)

    # numerical stiffness, only used in the tangent
    kmin=STAB*hertz_material(REF_COMP*L,0.0,k,n)[1]
    dF=max(dF,kmin)

    # element rhs and stiffness (sign: node 1, node 2)
    sign=[-1.0,1.0]
    for aa in range(nen):
        ra=slice(aa*ndf,aa*ndf+ndm)
        finte[ra]+=sign[aa]*F*t
        for bb in range(nen):
            rb=slice(bb*ndf,bb*ndf+ndm)
            Ke[ra,rb]+=sign[aa]*sign[bb]*dF*np.outer(t,t)

    statVar[10]=-F
    statVar[11]=delta+delta_0

    return (fvole,fdyne,finte,Ke)
