#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Penalty contact between two deformable bodies in 2d:
# node-to-segment (NTS) algorithm, small strain setting (optional friction)
# (the contact kinematics is evaluated in the current configuration x=X+u)
#
# slave node x_s, master segment x_1 -->> x_2 (linear)
#   l  = |x_2 - x_1|,   a = (x_2 - x_1)/l          (unit tangent)
#   n  = (a_2, -a_1)                               (unit outward normal)
#        -->> master segments have to be ordered counter clockwise around
#             the master body, such that n points out of the master body
#   xi = (x_s - x_1) . a / l                       (projection, 0<=xi<=1)
#   g  = (x_s - x_1) . n                           (normal gap)
#
# Contact is active for 0<=xi<=1 and g<0. With the element dof vector
# u_c=[u_s,u_1,u_2] the following vectors are defined
#   N  = [ n, -(1-xi) n, -xi n ]
#   T  = [ a, -(1-xi) a, -xi a ]
#   N0 = [ 0, -n,         n    ]
# Variation and linearization of the gap (see e.g. Wriggers, Computational
# Contact Mechanics):
#   dg   = N . du
#   DdG  = -1/l (T x N0 + N0 x T) - g/l^2 N0 x N0
# Penalty potential Pi_c = 1/2 eps <-g>^2 gives
#   f_c  = -eps g N                                (residual contribution)
#   K_c  =  eps ( N x N + g DdG )
#        =  eps ( N x N - g/l (T x N0 + N0 x T) - g^2/l^2 N0 x N0 )
#
# Search: for every slave node all master segments are checked, the segment
# with 0<=xi<=1 and smallest |g| is taken (global brute force search).
#
# Sign convention of the code: rsd = fint + fvol + fsur + fcont, where fint
# is already defined as negative internal force, and K = -d(rsd)/du.
#
# Optional Coulomb friction (contact.mu>0): see friction.py
# Thermomechanical models (ndf=3, temperature as last dof): frictional heat and
# heat transfer between the surfaces, see contact_heat.py
#
# coded by abartels
###############################################################################

import numpy as np

from src_FEM.main.sparse_matrix import add_to_matrix

from src_FEM.contact.contact_heat import frictional_dissipation, \
    heat_element, heat_rate_factor
from src_FEM.contact.friction import nts_friction, OPEN, SLIP
from src_FEM.contact.penalty_contact_nts3d import contact_nts3d


def nts_kinematics(xs,x1,x2):
    # returns xi, g, l, a, n of slave node xs on master segment x1-x2
    d=x2-x1
    l=np.linalg.norm(d)
    a=d/l
    n=np.array([a[1],-a[0]])
    xi=np.dot(xs-x1,a)/l
    g=np.dot(xs-x1,n)
    return (xi,g,l,a,n)


def nts_element(xs,x1,x2,eps):
    # contact force vector and stiffness of one NTS contact element
    # dofs: [u_s,u_1,u_2] (each 2 components)
    (xi,g,l,a,n)=nts_kinematics(xs,x1,x2)
    N=np.concatenate([n,-(1.0-xi)*n,-xi*n])
    T=np.concatenate([a,-(1.0-xi)*a,-xi*a])
    N0=np.concatenate([np.zeros(2),-n,n])

    fc=-eps*g*N
    Kc=eps*(np.outer(N,N)-g/l*(np.outer(T,N0)+np.outer(N0,T))
            -g*g/(l*l)*np.outer(N0,N0))
    return (fc,Kc,xi,g)


def contact_nts(ndm,ndf,nnp,X1,u,contact,fcont,K,dt=None):
    # dt: time increment for the frictional heat (None: steady state)

    if ndm==3:
        # 3d: node-to-surface contact with bilinear master faces
        return contact_nts3d(ndm,ndf,nnp,X1,u,contact,fcont,K,dt)
    if ndm!=2:
        raise SystemExit('Error: node-to-segment contact only in 2d and 3d')

    eps=contact.penalty
    x=lambda node: X1[node-1,0:2]+u[[(node-1)*ndf,(node-1)*ndf+1],0]
    dofs=lambda node: [(node-1)*ndf,(node-1)*ndf+1]

    # current positions of master nodes of all segments
    segs=contact.master_segments

    gap=np.full(len(contact.slave_nodes),np.nan)
    seg_active=np.zeros(len(contact.slave_nodes),dtype=int)
    nactive=0

    # friction: positions at the beginning of the increment (last converged
    # state u[:,1]) for new anchor points, state and history (trial values)
    mu=getattr(contact,'mu',0.0)
    if mu>0.0:
        x_n=lambda node: X1[node-1,0:2]+u[[(node-1)*ndf,(node-1)*ndf+1],1]
        contact.state=np.full(len(contact.slave_nodes),OPEN)
        contact.tforce=np.zeros(len(contact.slave_nodes))
        contact.hist_trial=[None]*len(contact.slave_nodes)
        contact.limiter=[]
        contact.work_trial=np.zeros(len(contact.slave_nodes))

    # contact surfaces in the first law of thermodynamics (None: insulated)
    heat=getattr(contact,'heat',None)

    for ii,ns in enumerate(contact.slave_nodes):
        xs=x(ns)

        # search: segment with valid projection and minimal |g|
        best=None
        for jj,(n1,n2) in enumerate(segs):
            if ns==n1 or ns==n2:
                continue
            (xi,g,l,a,n)=nts_kinematics(xs,x(n1),x(n2))
            if 0.0<=xi<=1.0 and (best is None or abs(g)<abs(best[1])):
                best=(jj,g)
        if best is None:
            continue

        jj=best[0]
        (n1,n2)=segs[jj]
        gap[ii]=best[1]

        if best[1]<0.0:
            nactive+=1
            seg_active[ii]=jj+1
            (fc,Kc,xi,g)=nts_element(xs,x(n1),x(n2),eps)
            cdofs=dofs(ns)+dofs(n1)+dofs(n2)
            fcont[cdofs]+=fc
            add_to_matrix(K,cdofs,Kc)

            if mu>0.0:
                xi0=anchor(contact,ii,jj,ns,n1,n2,x,x_n)
                s_prev=contact.slipdir[ii]
                (ff,Kf,state,t,xi0_new,limit)=nts_friction(
                    xs,x(n1),x(n2),xi0,eps,contact.eps_T,mu,
                    0.0 if s_prev is None else s_prev)
                contact.slipdir[ii]=np.sign(t) if state==SLIP else None
                fcont[cdofs]+=ff
                add_to_matrix(K,cdofs,Kf)
                contact.state[ii]=state
                contact.tforce[ii]=t
                contact.hist_trial[ii]=(jj,xi0_new)
                if limit is not None:
                    contact.limiter.append((cdofs,)+limit)
                # dissipated work of the increment
                (D,dD)=frictional_dissipation(xs,x(n1),x(n2),xi0,eps,
                                              contact.eps_T,mu)
                contact.work_trial[ii]=D
            else:
                (D,dD)=(0.0,np.zeros(6))

            if heat is not None:
                # temperature rows of fcont and K
                rate=heat_rate_factor(heat,dt)
                tdofs=[(node-1)*ndf+ndm for node in (ns,n1,n2)]
                (fq,Ktu,Ktt)=heat_element(xs,x(n1),x(n2),u[tdofs,0],
                    rate*D,rate*dD,heat['beta'],
                    heat['conductance']*heat['area'][ii])
                fcont[tdofs]+=fq
                Kq=np.zeros((9,9))
                Kq[6:,:6]=Ktu
                Kq[6:,6:]=Ktt
                add_to_matrix(K,cdofs+tdofs,Kq)

    contact.gap=gap
    contact.segment=seg_active
    contact.nactive=nactive

    return 0


def anchor(contact,ii,jj,ns,n1,n2,x,x_n):
    # convective coordinate xi_0 of the anchor point of slave node ii on the
    # (current) master segment jj = n1 -->> n2
    def project(p,q1,q2):
        d=q2-q1
        return np.dot(p-q1,d)/np.dot(d,d)

    h=contact.hist[ii]
    if h is None:
        # new contact: anchor at the position of the slave node at the
        # beginning of the increment (on the segment at that time)
        return project(x_n(ns),x_n(n1),x_n(n2))
    (jj0,xi0)=h
    if jj0==jj:
        return xi0
    # the slave node changed the segment: the material anchor point on the
    # old segment is projected onto the new one (kept fixed in the tangent)
    (m1,m2)=contact.master_segments[jj0]
    p=(1.0-xi0)*x(m1)+xi0*x(m2)
    return project(p,x(n1),x(n2))
