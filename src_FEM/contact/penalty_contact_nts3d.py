#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Penalty contact between two deformable bodies in 3d:
# node-to-surface (NTS) algorithm, small strain setting, frictionless
# (the contact kinematics is evaluated in the current configuration x=X+u)
# Theory: docs/contact_3d_surface_to_surface.md, sections 3 and 5
#
# slave node x_s, master face = bilinear quadrilateral (C3D8 face) or plane
# triangle (C3D4 face; the faces of C3D10 are divided into 4 triangles, see
# linear_triangles). The formulas are written for the quadrilateral. Triangle:
# 3 nodes (12 contact dofs), xi^1,xi^2>=0, xi^1+xi^2<=1, h_ab=0.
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
# Optional Coulomb friction (contact.mu>0, algorithm as in friction.py):
# every slave node in contact has an anchor point xi_0 (convective
# coordinates on its master face, history variable). Tangential gap (vector
# in the tangent plane at the current projection point xi):
#   d   = x_s - x_m(xi_0),   P = I - n x n,   g_T = P d
#   G   = dg_T/du = dd - n x (n.dd + d.dn) - (d.n) dn      (3x15)
#   dd  = [I, -N_1(xi_0) I, ..., -N_4(xi_0) I]
#   dn  = -m^ab a_b x (N_a + h_ac D^c)   (rotation of the normal, including
#                                         the movement of the projection)
# Return mapping with p = -eps_N g_N, t_tr = eps_T g_T:
#   stick |t_tr| <= mu p: t = t_tr,           dt = eps_T G
#   slip:  e = t_tr/|t_tr|, t = mu p e,
#          dt = -mu eps_N e x N + mu p/|t_tr| eps_T (I - e x e) G
# Friction force and tangent (non-symmetric):
#   f_f = -G^T t,   K_f = G^T dt + d(G^T t)/du|_(t fixed)
# The last term (second derivatives of g_T) is computed by complex step
# differentiation of G. After slip the anchor is moved such that
# eps_T g_T = t (local Newton iteration for xi_0).
# Stabilization of the Newton iteration (stick tangent for nodes without
# slip in the same direction in the last iteration, step length control)
# as in friction.py.
#
# Thermomechanical models: frictional heat and heat transfer between the
# surfaces, see contact_heat.py (dN_a/du = N_a,al D^al)
#
# coded by abartels
###############################################################################

import numpy as np

from src_FEM.main.sparse_matrix import add_to_matrix

from src_FEM.element.ansatz_function import shape_function, D2N_QUAD
from src_FEM.contact.contact_heat import slip_work, heat_flow, \
    heat_rate_factor
from src_FEM.contact.friction import OPEN, STICK, SLIP, TANGENT

# tolerance of the projection: |xi|<=1+XI_TOL (slave nodes on edges between
# two master faces are found despite round-off)
XI_TOL=1.0e-8
# (|xi|-1, triangle: see outside_face)
# extension of the master faces: if no face has a projection with
# |xi|<=1+XI_TOL, a projection with |xi|<=1+XI_EXT is accepted (slave nodes
# on the boundary of the master surface do not lose the contact because of
# round-off or small tangential movements)
XI_EXT=0.02


# triangles of a face with 6 nodes (local nodes, same orientation)
SUB_TRIANGLES=[(0,3,5),(3,1,4),(5,4,2),(3,4,5)]


def linear_triangles(faces):
    # faces with 6 nodes (C3D10) -->> 4 triangles with 3 nodes (same
    # orientation), all other faces are not changed
    out=[]
    for f in faces:
        if len(f)==6:
            out+=[[f[i] for i in tri]
                  for tri in SUB_TRIANGLES]
        else:
            out.append(list(f))
    return out


def mixed_derivative(Xm):
    # x_m,12 (other second derivatives are zero), plane triangle: 0
    return D2N_QUAD@Xm if len(Xm)==4 else 0.0*Xm[0]


def outside_face(xi,nf):
    # distance of the projection point from the face in local coordinates
    # (<=0: inside), edge length 2 as for the quadrilateral
    if nf==4:
        return np.max(np.abs(xi))-1.0
    return 2.0*max(-xi[0],-xi[1],xi[0]+xi[1]-1.0)


def project_on_face(xs,Xm,maxiter=30,tol=1.0e-13):
    # closest point projection of xs onto the face Xm (4x3 or 3x3)
    # returns xi (None if the local Newton iteration fails)
    xi=np.zeros(2)
    x12=mixed_derivative(Xm)
    for _ in range(maxiter):
        (N,dN)=shape_function(2,len(Xm),xi)
        a=dN.T@Xm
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
    # master face Xm (4x3 or 3x3); None if the projection does not exist
    if xi is None:
        xi=project_on_face(xs,Xm)
        if xi is None:
            return None
    (N,dN)=shape_function(2,len(Xm),xi)
    a=dN.T@Xm
    nn=np.cross(a[0],a[1])
    n=nn/np.linalg.norm(nn)
    g=np.dot(xs-N@Xm,n)
    m=a@a.T
    h=np.zeros((2,2))
    h[0,1]=h[1,0]=np.dot(mixed_derivative(Xm),n)
    return (xi,g,n,a,m,h,N,dN)


def nts3d_projection(kin):
    # vectors N, T_al, N_al of a contact element and D^al (movement of the
    # projection point dxi^al = D^al . du)
    (xi,g,n,a,m,h,N,dN)=kin
    nf=len(N)
    z3=np.zeros(3)
    Nv=np.concatenate([n]+[-N[k]*n for k in range(nf)])
    T=[np.concatenate([a[al]]+[-N[k]*a[al] for k in range(nf)])
       for al in range(2)]
    Na=[np.concatenate([z3]+[dN[k,al]*n for k in range(nf)])
        for al in range(2)]
    Ai=np.linalg.inv(m-g*h)
    D=[sum(Ai[al,be]*(T[be]+g*Na[be]) for be in range(2))
       for al in range(2)]
    return (Nv,Na,D)


def nts3d_dissipation(xs,Xm,xi0,eps_N,eps_T,mu):
    # dissipated work D of one slave node in the increment and dD/du, xi_0:
    # anchor point at the beginning of the increment
    (gT,G,gN,Nv,xi)=tangential_kinematics(xs,Xm,xi0)
    q=np.linalg.norm(gT)
    if q==0.0:
        return (0.0,np.zeros(len(Nv)))
    return slip_work(q,gT/q@G,-eps_N*gN,-eps_N*Nv,eps_T,mu)


def nts3d_element(xs,Xm,eps,kin=None):
    # contact force vector and stiffness of one 3d NTS contact element
    # dofs: [u_s,u_1,u_2,u_3(,u_4)] (each 3 components)
    if kin is None:
        kin=nts3d_kinematics(xs,Xm)
    (xi,g,n,a,m,h,N,dN)=kin
    nf=len(Xm)
    (Nv,Na,D)=nts3d_projection(kin)
    mi=np.linalg.inv(m)

    mh=mi@h
    hmh=h@mi@h
    DdG=np.zeros((3+3*nf,3+3*nf))
    for al in range(2):
        for ga in range(2):
            c=(1.0 if al==ga else 0.0)-g*mh[al,ga]
            DdG-=c*(np.outer(Na[al],D[ga])+np.outer(D[ga],Na[al]))
            DdG-=(h[al,ga]-g*hmh[al,ga])*np.outer(D[al],D[ga])
            DdG+=g*mi[al,ga]*np.outer(Na[al],Na[ga])

    fc=-eps*g*Nv
    Kc=eps*(np.outer(Nv,Nv)+g*DdG)
    return (fc,Kc,xi,g)


###############################################################################
# Coulomb friction (3d node-to-surface)
###############################################################################
H_CS=1.0e-30


def cnorm(v):
    # euclidean norm, analytic (complex step)
    return np.sqrt(np.sum(v*v))


def tangential_kinematics(xs,Xm,xi0):
    # tangential gap g_T (3) and its gradient G (3x15), normal gap g_N and
    # its gradient N (15) of slave node xs on master face Xm (4x3) with the
    # anchor xi_0 (triangle, Xm 3x3: 12 instead of 15 components); complex
    # arithmetic possible (complex step)
    xi=project_on_face(xs,Xm)
    if xi is None:
        return None
    (N,dN)=shape_function(2,len(Xm),xi)
    a=dN.T@Xm
    nn=np.cross(a[0],a[1])
    n=nn/cnorm(nn)
    gN=np.dot(xs-N@Xm,n)
    m=a@a.T
    h=np.zeros((2,2),dtype=Xm.dtype)
    h[0,1]=h[1,0]=np.dot(mixed_derivative(Xm),n)
    z3=np.zeros(3)
    nf=len(Xm)

    Nv=np.concatenate([n]+[-N[k]*n for k in range(nf)])
    T=[np.concatenate([a[al]]+[-N[k]*a[al] for k in range(nf)])
       for al in range(2)]
    Na=[np.concatenate([z3]+[dN[k,al]*n for k in range(nf)])
        for al in range(2)]
    mi=np.linalg.inv(m)
    Ai=np.linalg.inv(m-gN*h)
    D=[sum(Ai[al,be]*(T[be]+gN*Na[be]) for be in range(2))
       for al in range(2)]
    # derivative of the normal (3x15)
    dn=0.0
    for al in range(2):
        w=Na[al]+h[al,0]*D[0]+h[al,1]*D[1]
        for be in range(2):
            dn=dn-mi[al,be]*np.outer(a[be],w)

    (N0,_)=shape_function(2,len(Xm),np.asarray(xi0,dtype=float))
    d=xs-N0@Xm
    dd=np.hstack([np.eye(3)]+[-N0[k]*np.eye(3) for k in range(nf)])
    dn_=np.dot(d,n)
    gT=d-dn_*n
    G=dd-np.outer(n,n@dd+d@dn)-dn_*dn
    return (gT,G,gN,Nv,xi)


def anchor_after_slip(xs,Xm,xi,t,eps_T,xi0):
    # anchor xi_0 with eps_T P (x_s - x_m(xi_0)) = t: the tangential
    # components (tangent vectors a_al at the projection point xi) of
    # x_s - x_m(xi_0) - t/eps_T vanish
    (N,dN)=shape_function(2,len(Xm),xi)
    a=dN.T@Xm
    y=xs-t/eps_T
    z=np.array(xi0,dtype=float)
    for _ in range(30):
        (Nz,dNz)=shape_function(2,len(Xm),z)
        r=a@(y-Nz@Xm)
        J=a@(dNz.T@Xm).T
        dz=np.linalg.solve(J,r)
        z=z+dz
        if np.max(np.abs(dz))<1.0e-13:
            break
    return z


def nts3d_friction(xs,Xm,xi0,eps_N,eps_T,mu,e_prev=None):
    # friction force (residual contribution, 15 components), tangent, state,
    # tangential force vector t, new anchor xi_0 and step length limiter
    # e_prev: slip direction of the last iteration (None: none)
    (gT,G,gN,Nv,xi)=tangential_kinematics(xs,Xm,xi0)
    p=-eps_N*gN
    t_tr=eps_T*gT
    nt=np.linalg.norm(t_tr)

    slip_tangent=False
    if nt<=mu*p:
        state=STICK
        t=t_tr
        dt=eps_T*G
    else:
        state=SLIP
        e=t_tr/nt
        t=mu*p*e
        slip_tangent=not (TANGENT=='previous' and
                          (e_prev is None or np.dot(e,e_prev)<=0.0))
        if not slip_tangent:
            # no slip in this direction in the last iteration: stick tangent
            # (stabilization)
            dt=eps_T*G
        else:
            dt=-mu*eps_N*np.outer(e,Nv) \
                +mu*p/nt*eps_T*(np.eye(3)-np.outer(e,e))@G

    # second derivatives of g_T: d(G^T t)/du at fixed t (complex step)
    q=np.concatenate([xs,Xm.ravel()]).astype(complex)
    Kt=np.zeros((len(q),len(q)))
    for kk in range(len(q)):
        qc=q.copy()
        qc[kk]+=1j*H_CS
        Gc=tangential_kinematics(qc[0:3],qc[3:].reshape(-1,3),xi0)[1]
        Kt[:,kk]=(Gc.T@t).imag/H_CS

    f=-G.T@t
    Kf=G.T@dt+Kt
    xi0_new=np.array(xi0,dtype=float) if state==STICK else \
        anchor_after_slip(xs,Xm,xi,t,eps_T,xi0)
    limit=None
    if state==SLIP and slip_tangent:
        limit=(e@G,nt/eps_T,mu*p/eps_T)
    return (f,Kf,state,t,xi0_new,limit)


def anchor3d(contact,ii,jj,ns,x,x_n):
    # convective coordinates xi_0 of the anchor point of slave node ii on
    # the (current) master face jj
    faces=contact.master_segments
    h=contact.hist[ii]
    if h is None:
        # new contact: anchor at the projection of the slave node at the
        # beginning of the increment (on the face at that time)
        Xn=np.array([x_n(nn) for nn in faces[jj]])
        xi0=project_on_face(x_n(ns),Xn)
        if xi0 is None:
            xi0=project_on_face(x(ns),np.array([x(nn) for nn in faces[jj]]))
        return xi0
    (jj0,xi0)=h
    if jj0==jj:
        return xi0
    # the slave node changed the face: the material anchor point on the old
    # face is projected onto the new one (kept fixed in the tangent)
    Xm=np.array([x(nn) for nn in faces[jj0]])
    (N0,_)=shape_function(2,len(Xm),xi0)
    pnt=N0@Xm
    z=project_on_face(pnt,np.array([x(nn) for nn in faces[jj]]))
    return xi0 if z is None else z


def keep_triangle(xs,Xf,faces,jj0,jj):
    # triangles: a slave node close to the edge between two triangles can
    # jump between them in every Newton iteration (the normals are different,
    # no convergence). It stays on the triangle jj0 of the last iteration as
    # long as the projection is inside of the extended triangle and the new
    # face jj is a neighbour. Returns the kinematics on jj0 or None.
    if jj0<0 or jj0==jj or len(faces[jj0])!=3 or \
       not set(faces[jj0])&set(faces[jj]):
        return None
    kin=nts3d_kinematics(xs,Xf[jj0])
    if kin is None or outside_face(kin[0],3)>XI_EXT:
        return None
    return kin


def contact_nts3d(ndm,ndf,nnp,X1,u,contact,fcont,K,dt=None):
    # dt: time increment for the frictional heat (None: steady state)

    if ndm!=3:
        raise SystemExit('Error: node-to-surface contact (3d) requires ndm=3')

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

    # faces of the last Newton iteration (number+1, 0: no contact)
    last=getattr(contact,'segment',None)
    if last is None or len(last)!=len(contact.slave_nodes):
        last=np.zeros(len(contact.slave_nodes),dtype=int)
    gap=np.full(len(contact.slave_nodes),np.nan)
    seg_active=np.zeros(len(contact.slave_nodes),dtype=int)
    nactive=0

    # friction: positions at the beginning of the increment (last converged
    # state u[:,1]) for new anchor points, state and history (trial values)
    mu=getattr(contact,'mu',0.0)
    if mu>0.0:
        x_n=lambda node: X1[node-1,0:3]+u[dofs(node),1]
        contact.state=np.full(len(contact.slave_nodes),OPEN)
        contact.tforce=np.zeros((len(contact.slave_nodes),3))
        contact.hist_trial=[None]*len(contact.slave_nodes)
        contact.limiter=[]
        contact.work_trial=np.zeros(len(contact.slave_nodes))
    # contact surfaces in the first law of thermodynamics (None: insulated)
    heat=getattr(contact,'heat',None)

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
            outside=outside_face(kin[0],len(faces[jj]))
            if outside>XI_EXT:
                continue
            key=(outside>XI_TOL,abs(kin[1]))
            if best is None or key<best[2]:
                best=(jj,kin,key)
        if best is None:
            continue

        (jj,kin,key)=best
        kold=keep_triangle(xs,Xf,faces,last[ii]-1,jj)
        if kold is not None:
            (jj,kin)=(last[ii]-1,kold)
        gap[ii]=kin[1]

        if kin[1]<0.0:
            nactive+=1
            seg_active[ii]=jj+1
            (fc,Kc,xi,g)=nts3d_element(xs,Xf[jj],eps,kin)
            cdofs=dofs(ns)+[d for nn in faces[jj] for d in dofs(nn)]
            fcont[cdofs]+=fc
            add_to_matrix(K,cdofs,Kc)

            if mu>0.0:
                xi0=anchor3d(contact,ii,jj,ns,x,x_n)
                (ff,Kf,state,t,xi0_new,limit)=nts3d_friction(
                    xs,Xf[jj],xi0,eps,contact.eps_T,mu,contact.slipdir[ii])
                contact.slipdir[ii]=t/np.linalg.norm(t) if state==SLIP \
                    else None
                fcont[cdofs]+=ff
                add_to_matrix(K,cdofs,Kf)
                contact.state[ii]=state
                contact.tforce[ii]=t
                contact.hist_trial[ii]=(jj,xi0_new)
                if limit is not None:
                    contact.limiter.append((cdofs,)+limit)
                # dissipated work of the increment
                (D,dD)=nts3d_dissipation(xs,Xf[jj],xi0,eps,contact.eps_T,mu)
                contact.work_trial[ii]=D
            else:
                (D,dD)=(0.0,np.zeros(len(cdofs)))

            if heat is not None:
                # temperature rows of fcont and K
                rate=heat_rate_factor(heat,dt)
                tdofs=[(node-1)*ndf+ndm for node in [ns]+list(faces[jj])]
                dxi=np.array(nts3d_projection(kin)[2])
                (fq,Ktu,Ktt)=heat_flow(kin[6],kin[7]@dxi,u[tdofs,0],rate*D,
                    rate*dD,heat['beta'],
                    heat['conductance']*heat['area'][ii])
                fcont[tdofs]+=fq
                nu=len(cdofs)
                Kq=np.zeros((nu+len(tdofs),nu+len(tdofs)))
                Kq[nu:,:nu]=Ktu
                Kq[nu:,nu:]=Ktt
                add_to_matrix(K,cdofs+tdofs,Kq)

    contact.gap=gap
    contact.segment=seg_active
    contact.nactive=nactive

    return 0
