#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Penalty contact between deformable body and a rigid body
# (node-to-rigid-surface, frictionless, small strain setting)
#
# The rigid body is translated by u_R(t)=u_R*factor(t) (load curve).
# For every slave node A with current position x_A=X_A+u_A a normal gap g_A
# and an outward normal n_A of the rigid body (pointing towards the
# deformable body) is computed. Penetration occurs for g_A < 0.
# The penalty potential
#     Pi_c = 1/2 * eps * sum_A <-g_A>^2      (<x> = Macaulay bracket)
# leads to the contact force on node A (pushing it out of the rigid body)
#     f_A = -eps * g_A * n_A                            if g_A < 0
# and the contact stiffness K_AA = -d f_A / d u_A.
#
# Implemented rigid bodies (contact.rigid_type):
#
# 'plane'  (1d: point, 2d: line, 3d: plane): point X_R, constant normal n
#     g = (x - X_R) . n
#     K_AA = eps * n x n
#
# 'circle' (2d: circle, 3d: sphere): center c, radius R
#     d = |x - c|,  n = (x - c)/d,  g = d - R
#     dn/dx = (I - n x n)/d
#     K_AA = eps * ( n x n + g/d * (I - n x n) )
#     optional: only a half circle is contact surface, i.e. only points
#     with (x - c) . half >= 0 are checked (e.g. half=[0,-1]: lower half)
#
# Sign convention of the code: rsd = fint + fvol + fsur + fcont, where fint
# is already defined as negative internal force, and K = -d(rsd)/du.
# Therefore fcont is added to the residual and K_AA to K.
#
# coded by abartels
###############################################################################

import numpy as np


def rigid_gap_normal(ndm,x,contact,load_factor):
    # returns gap g, outward normal n, and the matrix dn/dx (None if n=const)
    # and a flag whether x lies in the region of the rigid contact surface

    # current position of the rigid body reference point
    X_R=contact.X_R+contact.u_R*load_factor

    if contact.rigid_type=='plane':
        n=contact.normal
        g=np.dot(x-X_R,n)
        return (g,n,None,True)

    elif contact.rigid_type=='circle':
        r=x-X_R
        d=np.linalg.norm(r)
        if d<1.0e-12*contact.radius:
            # node exactly at center: normal undefined
            return (0.0,np.zeros(ndm),None,False)
        n=r/d
        g=d-contact.radius
        dndx=(np.eye(ndm)-np.outer(n,n))/d
        # half circle: only the side in direction of contact.half
        inside=True
        if contact.half is not None:
            inside=(np.dot(r,contact.half)>=0.0)
        return (g,n,dndx,inside)


def contact_rigid(ndm,ndf,nnp,X1,u,contact,load_factor,fcont,K):

    eps=contact.penalty

    # gap of all slave nodes (stored for output)
    gap=np.zeros(len(contact.slave_nodes))
    nactive=0

    for ii,node in enumerate(contact.slave_nodes):
        # global dofs of slave node (only displacement dofs 0..ndm-1)
        dofs=[(node-1)*ndf+jj for jj in range(ndm)]

        # current position of slave node: small strain -->> x=X+u
        x=X1[node-1,0:ndm]+u[dofs,0]

        # normal gap and normal
        (g,n,dndx,inside)=rigid_gap_normal(ndm,x,contact,load_factor)
        gap[ii]=g if inside else np.nan

        if inside and g<0.0:
            nactive+=1
            # contact force on node (residual contribution)
            fcont[dofs]+=-eps*g*n
            # contact stiffness
            KAA=eps*np.outer(n,n)
            if dndx is not None:
                KAA+=eps*g*dndx
            K[np.ix_(dofs,dofs)]+=KAA

    contact.gap=gap
    contact.nactive=nactive

    return 0

