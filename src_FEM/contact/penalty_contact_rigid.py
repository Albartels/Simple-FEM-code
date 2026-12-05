#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Penalty contact between deformable body and a rigid body
# (node-to-rigid-surface, frictionless, small strain setting)
#
# First step: the rigid body is represented by a (moving) rigid plane
#   (1d: point, 2d: line, 3d: plane), defined by
#     X_R   : a point on the rigid surface in the reference configuration
#     n     : unit outward normal of the rigid body, i.e. pointing towards
#             the deformable body
#     u_R(t): rigid body translation scaled by the load curve
#
# For every slave node A of the deformable body the normal gap reads
#     g_A = ( X_A + u_A - X_R - u_R(t) ) . n
# Penetration occurs for g_A < 0. The penalty potential
#     Pi_c = 1/2 * eps * sum_A <-g_A>^2      (<x> = Macaulay bracket)
# leads to the contact force acting on node A (pushing it out of the body)
#     f_A = -eps * <-g_A> * (-n) = -eps * g_A * n      if g_A < 0
# and to the contact stiffness
#     K_AA = eps * n x n                                if g_A < 0
#
# Sign convention of the code: rsd = fint + fvol + fsur + fcont, where fint
# is already defined as negative internal force, and K = -d(rsd)/du.
# Therefore fcont is added to the residual and eps*n x n to K.
#
# coded by abartels
###############################################################################

import numpy as np


def contact_rigid_plane(ndm,ndf,nnp,X1,u,contact,load_factor,fcont,K):

    # current position of rigid surface
    X_R=contact.X_R+contact.u_R*load_factor
    n=contact.normal
    eps=contact.penalty

    # gap of all slave nodes (stored for output)
    gap=np.zeros(len(contact.slave_nodes))
    nactive=0

    for ii,node in enumerate(contact.slave_nodes):
        # global dofs of slave node (only displacement dofs 0..ndm-1)
        dofs=[(node-1)*ndf+jj for jj in range(ndm)]

        # current position of slave node: small strain -->> x=X+u
        x=X1[node-1,0:ndm]+u[dofs,0]

        # normal gap
        g=np.dot(x-X_R,n)
        gap[ii]=g

        if g<0.0:
            nactive+=1
            # contact force on node (residual contribution)
            fcont[dofs]+=-eps*g*n
            # contact stiffness
            K[np.ix_(dofs,dofs)]+=eps*np.outer(n,n)

    contact.gap=gap
    contact.nactive=nactive

    return 0
