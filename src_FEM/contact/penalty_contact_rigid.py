#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Penalty contact between deformable body and a rigid body
# (node-to-rigid-surface, small strain setting, optional friction)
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
# Implemented rigid bodies (contact.type):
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
# Optional Coulomb friction (contact.mu>0, 2d and 3d): see friction.py,
# the anchor points are fixed to the rigid body (translated by u_R(t))
#
# Thermomechanical models: frictional heat and heat transfer to the rigid body
# with the constant temperature theta_R, see contact_heat.py
#
# coded by abartels
###############################################################################

import numpy as np

from src_FEM.main.sparse_matrix import add_to_matrix

from src_FEM.contact.contact_heat import rigid_dissipation, heat_rate_factor
from src_FEM.contact.friction import rigid_friction, OPEN, SLIP


def rigid_gap_normal(ndm,x,contact,load_factor):
    # returns gap g, outward normal n, and the matrix dn/dx (None if n=const)
    # and a flag whether x lies in the region of the rigid contact surface

    # current position of the rigid body reference point
    X_R=contact.X_R+contact.u_R*load_factor

    if contact.type=='plane':
        n=contact.normal
        g=np.dot(x-X_R,n)
        return (g,n,None,True)

    elif contact.type=='circle':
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


def contact_rigid(ndm,ndf,nnp,X1,u,contact,load_factor,fcont,K,dt=None):
    # dt: time increment for the frictional heat (None: steady state)

    eps=contact.penalty

    # gap of all slave nodes (stored for output)
    gap=np.zeros(len(contact.slave_nodes))
    nactive=0

    # friction: state and history (trial values), rigid body translation
    mu=getattr(contact,'mu',0.0) if ndm>1 else 0.0
    if mu>0.0:
        uR=contact.u_R*load_factor
        uR_n=getattr(contact,'uR_n',contact.u_R*contact.lambda_n)
        contact.state=np.full(len(contact.slave_nodes),OPEN)
        contact.tforce=np.zeros((len(contact.slave_nodes),ndm))
        contact.hist_trial=[None]*len(contact.slave_nodes)
        contact.limiter=[]
        contact.work_trial=np.zeros(len(contact.slave_nodes))
    # heat of the contact surface (None: insulated)
    heat=getattr(contact,'heat',None)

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
            add_to_matrix(K,dofs,KAA)

            if mu>0.0:
                # anchor point fixed to the rigid body (body coordinates
                # X_0, current position X_0+u_R); new contact: position of
                # the node at the beginning of the increment
                X0=contact.hist[ii]
                if X0 is None:
                    X0=X1[node-1,0:ndm]+u[dofs,1]-uR_n
                (ff,Kf,state,t,x0_new,limit)=rigid_friction(
                    x,n,dndx,X0+uR,g,eps,contact.eps_T,mu,
                    contact.slipdir[ii])
                contact.slipdir[ii]=t/np.linalg.norm(t) \
                    if state==SLIP else None
                fcont[dofs]+=ff
                add_to_matrix(K,dofs,Kf)
                contact.state[ii]=state
                contact.tforce[ii]=t
                contact.hist_trial[ii]=x0_new-uR
                if limit is not None:
                    contact.limiter.append((dofs,)+limit)
                # dissipated work of the increment
                (D,dD)=rigid_dissipation(x,n,dndx,X0+uR,g,eps,contact.eps_T,
                                         mu)
                contact.work_trial[ii]=D
            else:
                (D,dD)=(0.0,np.zeros(ndm))

            if heat is not None:
                # temperature row of fcont and K
                rate=heat_rate_factor(heat,dt)
                H=heat['conductance']*heat['area'][ii]
                tdof=(node-1)*ndf+ndm
                fcont[tdof]+=heat['beta']*rate*D \
                    -H*(u[tdof,0]-heat['theta_R'])
                Kq=np.zeros((ndm+1,ndm+1))
                Kq[ndm,:ndm]=-heat['beta']*rate*dD
                Kq[ndm,ndm]=H
                add_to_matrix(K,dofs+[tdof],Kq)

    contact.gap=gap
    contact.nactive=nactive

    return 0

