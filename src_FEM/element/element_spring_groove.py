#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Ball between two raceway grooves with the shape of a circular arc. The two
# nodes are the centres of curvature of the grooves, not the contact points
# (as for element_spring). The contact angle follows the displacements.
#
#   s     = direction of the groove (helix around the given axis)
#   P     = I - s x s                 the ball rolls freely in direction s
#   a     = P (X_2+u_2-X_1-u_1)       vector between the centres
#   A     = |a|,  t = a/A             t depends on the displacements
#   A_0   = |P (X_2-X_1)|             = 2 r - d (r: groove radius, d: ball)
#   delta = A - A_0                   approach of the ball to both grooves
#   F     = F(delta)                  force law, see hertz_material.py
#   f_1 = F t, f_2 = -F t             the centres are pulled together
#   K_ab  = +/- ( dF/ddelta (t x t) + F/A (P - t x t) )
#
# The centre of each groove is on the opposite side of the ball, therefore the
# distance A increases if the ball is compressed. The second part of K is the
# geometric stiffness of the rotating force.
#
# material parameter: [delta_0, k, n, axis point (3), axis direction (3), lead]
#                     lead: axial distance of one turn (right-handed > 0),
#                     0: ring groove as in a deep groove ball bearing
# state variables   : 0-9: zero, 10: force (-F: the ball is compressed),
#                     11: compression delta+delta_0 (<0: gap),
#                     12-14: force vector on node 2
#
# coded by abartels
###############################################################################

import sys
import numpy as np

# self defined modules
from src_FEM.element.hertz_material import hertz_material
from src_FEM.element.element_spring import STAB, REF_COMP


def groove_direction(x,parameter):
    # unit tangent vector of the helix through the point x
    point=np.array(parameter[0:3],dtype=float)
    axis=np.array(parameter[3:6],dtype=float)
    axis=axis/np.linalg.norm(axis)
    r=np.asarray(x,dtype=float)-point
    r=r-r.dot(axis)*axis
    # |axis x r| = radius: one turn has the length 2 pi radius
    s=np.cross(axis,r)+parameter[6]/(2.0*np.pi)*axis
    if np.linalg.norm(r)<=0.0:
        return None
    return s/np.linalg.norm(s)


def element_spring_groove(e,ndm,ndf,nen,nqp,nst,mat,b_vec,Xe,ue,statVar,
                          statVar0):

    finte=np.zeros(ndf*nen)
    fvole=np.zeros(ndf*nen)
    fdyne=np.zeros(ndf*nen)
    Ke=np.zeros((ndf*nen,ndf*nen))

    (delta_0,k,n)=mat.Parameter[0:3]

    Xe=np.array(Xe,dtype=float)
    dX=Xe[:,1]-Xe[:,0]
    L=np.linalg.norm(dX)
    s=groove_direction(0.5*(Xe[:,0]+Xe[:,1]),mat.Parameter[3:10])
    if L<=0.0 or s is None:
        sys.exit('Error: groove spring %i needs two different nodes, which '
                 'are not on the axis' %(e+1))
    if abs(s.dot(dX))>0.05*L:
        sys.exit('Error: groove spring %i is not perpendicular to the groove '
                 '- check axis and lead' %(e+1))
    P=np.eye(3)-np.outer(s,s)

    # current vector between the centres of curvature
    A0=np.linalg.norm(P.dot(dX))
    a=P.dot(dX+ue[0:ndm,1]-ue[0:ndm,0])
    A=np.linalg.norm(a)
    if A<=1.0e-6*A0:
        sys.exit('Error: groove spring %i: the contact angle is not defined '
                 '(centres coincide)' %(e+1))
    t=a/A
    (F,dF)=hertz_material(A-A0,delta_0,k,n)

    # numerical stiffness, only used in the tangent
    kmin=STAB*hertz_material(REF_COMP*L,0.0,k,n)[1]
    dF=max(dF,kmin)

    tt=np.outer(t,t)
    Kn=dF*tt+F/A*(P-tt)

    # element rhs and stiffness (sign: node 1, node 2)
    sign=[-1.0,1.0]
    for aa in range(nen):
        ra=slice(aa*ndf,aa*ndf+ndm)
        finte[ra]-=sign[aa]*F*t
        for bb in range(nen):
            rb=slice(bb*ndf,bb*ndf+ndm)
            Ke[ra,rb]+=sign[aa]*sign[bb]*Kn

    statVar[10]=-F
    statVar[11]=A-A0+delta_0
    statVar[12:15]=(-F*t).tolist()

    return (fvole,fdyne,finte,Ke)
