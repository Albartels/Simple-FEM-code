#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Penalty contact between two deformable bodies in 3d:
# node-to-surface (NTS) algorithm, small strain setting, frictionless
# (the contact kinematics is evaluated in the current configuration x=X+u)
# Theory: docs/contact_3d_surface_to_surface.md, sections 3 and 5
#
# slave node x_s, master face = bilinear quadrilateral (C3D8 face)
#   x_m(xi) = sum_a N_a(xi) x_a,   xi=(xi^1,xi^2) in [-1,1]^2
#   a_al = x_m,al                      (tangent vectors)
#   m_ab = a_a . a_b,  m^ab = inv(m)   (metric)
#   n    = a_1 x a_2 / |a_1 x a_2|     (unit outward normal of master body,
#                                       the face nodes are ordered such that
#                                       n points out of the master body)
#   h_ab = x_m,ab . n                  (curvature, only h_12 for bilinear
#                                       faces = warping of the face)
# Closest point projection (local Newton):
#   r_al = (x_s - x_m(xi)) . a_al = 0,   A_ab dxi^b = r_a,
#   A_ab = m_ab - g h_ab
#   g    = (x_s - x_m(xi)) . n         (normal gap, g<0: penetration)
#
# Contact element dofs u_c = [u_s, u_1, u_2, u_3, u_4] (15 dofs) and
#   N     = [ n,    -N_1 n,     ..., -N_4 n     ]       (dg = N . du)
#   T_al  = [ a_al, -N_1 a_al,  ..., -N_4 a_al  ]
#   N_al  = [ 0,     N_1,al n,  ...,  N_4,al n  ]
#   D^al  = (A^-1)^ab (T_b + g N_b)                     (dxi^al = D^al . du)
# Linearization of the gap variation (checked with finite differences):
#   DdG = - (d^a_c - g m^ab h_bc) (N_a x D^c + D^c x N_a)
#         - (h_ac - g h_ab m^bd h_dc) D^a x D^c
#         + g m^ac N_a x N_c
# Penalty potential Pi_c = 1/2 eps <-g>^2 gives
#   f_c = -eps g N                     (residual contribution)
#   K_c =  eps ( N x N + g DdG )
# For a straight 2d segment (h=0) this is the tangent of
# penalty_contact_nts.py.
#
# Search: for every slave node all master faces (bounding box filter) are
# checked, the face with a valid projection (|xi^al|<=1+tol) and smallest
# |g| is taken (global brute force search). If there is none, the master
# faces are slightly extended (|xi^al|<=1+XI_EXT, boundary of the master
# surface). Slave nodes without a valid projection (outside of the master
# surface or above a convex edge) are not in contact.
#
# Sign convention of the code: rsd = fint + fvol + fsur + fcont, where fint
# is already defined as negative internal force, and K = -d(rsd)/du.
#
# coded by abartels
###############################################################################

import numpy as np

# corner coordinates of the bilinear quadrilateral
XI_A=np.array([-1.0,1.0,1.0,-1.0])
ETA_A=np.array([-1.0,-1.0,1.0,1.0])
# mixed second derivative d2N_a/dxi deta (constant)
D2N=0.25*XI_A*ETA_A

# tolerance of the projection: |xi|<=1+XI_TOL (slave nodes on edges between
# two master faces are found despite round-off)
XI_TOL=1.0e-8
# extension of the master faces: if no face has a projection with
# |xi|<=1+XI_TOL, a projection with |xi|<=1+XI_EXT is accepted (slave nodes
# on the boundary of the master surface do not lose the contact because of
# round-off or small tangential movements)
XI_EXT=0.02


def shape_quad(xi):
    # shape functions N_a and derivatives dN_a/dxi^al (2x4)
    N=0.25*(1.0+XI_A*xi[0])*(1.0+ETA_A*xi[1])
    dN=0.25*np.array([XI_A*(1.0+ETA_A*xi[1]),ETA_A*(1.0+XI_A*xi[0])])
    return (N,dN)


def project_on_face(xs,Xm,maxiter=30,tol=1.0e-13):
    # closest point projection of xs onto the bilinear face Xm (4x3)
    # returns xi (None if the local Newton iteration fails)
    xi=np.zeros(2)
    x12=D2N@Xm
    for _ in range(maxiter):
        (N,dN)=shape_quad(xi)
        a=dN@Xm
        r=xs-N@Xm
        res=a@r
        J=a@a.T
        J[0,1]-=r@x12
        J[1,0]-=r@x12
        try:
            dxi=np.linalg.solve(J,res)
        except np.linalg.LinAlgError:
            return None
        xi=xi+dxi
        if np.max(np.abs(xi))>10.0:
            return None
        if np.max(np.abs(dxi))<tol:
            return xi
    return None


def nts3d_kinematics(xs,Xm,xi=None):
    # projection point xi, gap g and surface quantities of slave node xs on
    # master face Xm (4x3); None if the projection does not exist
    if xi is None:
        xi=project_on_face(xs,Xm)
        if xi is None:
            return None
    (N,dN)=shape_quad(xi)
    a=dN@Xm
    nn=np.cross(a[0],a[1])
    n=nn/np.linalg.norm(nn)
    g=np.dot(xs-N@Xm,n)
    m=a@a.T
    h=np.zeros((2,2))
    h[0,1]=h[1,0]=np.dot(D2N@Xm,n)
    return (xi,g,n,a,m,h,N,dN)


def nts3d_element(xs,Xm,eps,kin=None):
    # contact force vector and stiffness of one 3d NTS contact element
    # dofs: [u_s,u_1,u_2,u_3,u_4] (each 3 components)
    if kin is None:
        kin=nts3d_kinematics(xs,Xm)
    (xi,g,n,a,m,h,N,dN)=kin
    z3=np.zeros(3)

    Nv=np.concatenate([n]+[-N[k]*n for k in range(4)])
    T=[np.concatenate([a[al]]+[-N[k]*a[al] for k in range(4)])
       for al in range(2)]
    Na=[np.concatenate([z3]+[dN[al,k]*n for k in range(4)])
        for al in range(2)]

    mi=np.linalg.inv(m)
    Ai=np.linalg.inv(m-g*h)
    D=[sum(Ai[al,be]*(T[be]+g*Na[be]) for be in range(2))
       for al in range(2)]

    mh=mi@h
    hmh=h@mi@h
    DdG=np.zeros((15,15))
    for al in range(2):
        for ga in range(2):
            c=(1.0 if al==ga else 0.0)-g*mh[al,ga]
            DdG-=c*(np.outer(Na[al],D[ga])+np.outer(D[ga],Na[al]))
            DdG-=(h[al,ga]-g*hmh[al,ga])*np.outer(D[al],D[ga])
            DdG+=g*mi[al,ga]*np.outer(Na[al],Na[ga])

    fc=-eps*g*Nv
    Kc=eps*(np.outer(Nv,Nv)+g*DdG)
    return (fc,Kc,xi,g)


def contact_nts3d(ndm,ndf,nnp,X1,u,contact,fcont,K):

    if ndm!=3:
        raise SystemExit('Error: node-to-surface contact (3d) requires ndm=3')
    if getattr(contact,'mu',0.0)>0.0:
        raise SystemExit('Error: friction is not implemented for the 3d '
                         'node-to-surface contact')

    eps=contact.penalty
    dofs=lambda node: [(node-1)*ndf+d for d in range(3)]
    x=lambda node: X1[node-1,0:3]+u[dofs(node),0]

    faces=contact.master_segments
    Xf=[np.array([x(nn) for nn in face]) for face in faces]

    # bounding boxes of the master faces, enlarged by the face size
    lo=np.array([X.min(axis=0) for X in Xf])
    hi=np.array([X.max(axis=0) for X in Xf])
    size=np.max(hi-lo,axis=1)
    lo-=size[:,None]
    hi+=size[:,None]

    gap=np.full(len(contact.slave_nodes),np.nan)
    seg_active=np.zeros(len(contact.slave_nodes),dtype=int)
    nactive=0

    for ii,ns in enumerate(contact.slave_nodes):
        xs=x(ns)

        # search: face with valid projection and minimal |g| (faces with
        # the projection inside are preferred to extended faces)
        best=None
        inbox=np.nonzero(np.all((xs>=lo)&(xs<=hi),axis=1))[0]
        for jj in inbox:
            if ns in faces[jj]:
                continue
            kin=nts3d_kinematics(xs,Xf[jj])
            if kin is None:
                continue
            outside=np.max(np.abs(kin[0]))-1.0
            if outside>XI_EXT:
                continue
            key=(outside>XI_TOL,abs(kin[1]))
            if best is None or key<best[2]:
                best=(jj,kin,key)
        if best is None:
            continue

        (jj,kin,key)=best
        gap[ii]=kin[1]

        if kin[1]<0.0:
            nactive+=1
            seg_active[ii]=jj+1
            (fc,Kc,xi,g)=nts3d_element(xs,Xf[jj],eps,kin)
            cdofs=dofs(ns)+[d for nn in faces[jj] for d in dofs(nn)]
            fcont[cdofs]+=fc
            K[np.ix_(cdofs,cdofs)]+=Kc

    contact.gap=gap
    contact.segment=seg_active
    contact.nactive=nactive

    return 0
