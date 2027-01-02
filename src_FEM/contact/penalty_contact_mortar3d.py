#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Penalty contact between two deformable bodies in 3d:
# surface-to-surface contact (mortar method), small strain setting,
# frictionless (contact kinematics in the current configuration x=X+u)
# Theory: docs/contact_3d_surface_to_surface.md, section 6
#
# Slave and master surface: bilinear faces (C3D8), linear triangles (C3D4) or
# quadratic triangles (C3D10), ordered such that the face normal points out
# of the body (slave normal -> towards master). All combinations are possible.
#
# Mortar integrals over the overlap of slave face and master face
# (segment-based integration, as for the mortar tie):
#   D_jk = int W_j N^s_k dA,   M_jl = int W_j N^m_l dA
# W_j: interpolation of the contact pressure and weight of the gap,
# C3D8, C3D4: W_j = N^s_j
# C3D10: the faces are divided into 4 plane triangles (facets). W_j is linear
#   on every facet, N_k remain the quadratic shape functions of the face.
#   (With W_j = N^s_j the corner nodes had the area A_j = int N_j dA = 0 and
#   their gap could not be controlled.)
# The facets are used for the overlap, the projections and the normals.
# Weighted gap and nodal area of slave node j (sum_j W_j = sum_k N_k = 1):
#   d_j = sum_l M_jl x_l - sum_k D_jk x_k     (= int W_j (x_m - x_s) dA)
#   g_j = n_j . d_j                           (weighted gap, <0: penetration)
#   A_j = sum_k D_jk                          (= int W_j dA)
#   n_j : averaged unit normal of the slave faces at node j
# Penalty (eps: pressure per length of mean penetration):
#   p_j = eps <-g_j> / A_j                    (contact pressure of node j)
# Contact forces (virtual work of the mortar pressure z_j = p_j n_j):
#   slave node k : f_k = - sum_j p_j D_jk n_j
#   master node l: f_l = + sum_j p_j M_jl n_j
# A constant pressure is transferred exactly across non-matching meshes
# (contact patch test, sum_j W_j = 1 and sum_j p_j D_jk = p int N_k dA), the
# forces are in equilibrium (sum_k D_jk = sum_l M_jl = A_j).
#
# Tangent K = -df/du (consistent, non-symmetric), with the derivatives of
# D, M (overlap polygon, projections), of the nodal normals n_j and of the
# nodal areas A_j. The derivatives of D and M of one pair of faces with
# respect to the nodal coordinates of both facets (24 for two quadrilaterals)
# are computed by complex step differentiation (exact to machine precision),
# all directions at once
# (batch dimension of the arrays). The decisions of the polygon clipping are
# taken on the real part, which is identical for all directions.
#
# Search: pairs of slave and master faces with overlapping bounding boxes
# (enlarged by the face size) and opposite normals.
#
# Sign convention of the code: rsd = fint + fvol + fsur + fcont, where fint
# is already defined as negative internal force, and K = -d(rsd)/du.
#
# Optional Coulomb friction (contact.mu>0, algorithm as in friction.py),
# objective weighted slip increment of slave node j (Gitterle et al. 2010)
#   u_j = sum_l (M_jl - M^n_jl) x_l - sum_k (D_jk - D^n_jk) x_k
# with the rows D^n, M^n of the last converged increment (new contact: of
# the beginning of the increment), evaluated with the current positions,
# i.e. the slip of the slave relative to the material points of the master.
# History: tangential traction t^n_j and the rows D^n, M^n.
#   trial  t_tr = P_j (t^n_j + eps_T u_j/A_j),   P_j = I - n_j x n_j
#   stick  |t_tr| <= mu p_j: t = t_tr
#   slip   t = mu p_j e,  e = t_tr/|t_tr|
# The traction z_j = p_j n_j + t_j (t: on the master, -t on the slave) is
# distributed with D and M: slave -D_jk z_j, master M_jl z_j. Consistent
# tangent (with the derivatives of D, M, n_j, A_j, see above), stabilization
# of the Newton iteration as in friction.py.
#
# Thermomechanical models (see contact_heat.py for eta, beta, h_c):
#   dissipated work of slave node j, q_j = |t_tr|/eps_T
#     W_j = A_j mu p_j (q_j - mu p_j/eps_T)
#   frictional heat S_j = eta W_j/dt, weighted temperature difference
#     TH_j = sum_k D_jk th_k - sum_l M_jl th_l  (= int W_j (th_s-th_m) dA)
#   heat flow into slave node k and master node l (D, M distribute it in the
#   same way as the traction, sum_k D_jk = sum_l M_jl = A_j: no heat is lost)
#     f_k = sum_j D_jk (beta S_j - h_c TH_j)/A_j
#     f_l = sum_j M_jl ((1-beta) S_j + h_c TH_j)/A_j
#   Tangent with the derivatives of D, M, A_j and W_j (see mortar_heat).
#
# coded by abartels
###############################################################################

import numpy as np

from src_FEM.main.sparse_matrix import add_to_matrix

from src_FEM.element.ansatz_function import shape_function, CORNERS
from src_FEM.contact.penalty_contact_nts3d import SUB_TRIANGLES
from src_FEM.main.tie_constraint import GP_TRI, GW_TRI
from src_FEM.contact.contact_heat import slip_work, heat_rate_factor
from src_FEM.contact.friction import OPEN, STICK, SLIP, TANGENT

# complex step
H_CS=1.0e-30

# local coordinates of the nodes of the triangle with 6 nodes
XI_TRI6=np.array([[0.0,0.0],[1.0,0.0],[0.0,1.0],
                  [0.5,0.0],[0.5,0.5],[0.0,0.5]])


def cnorm(v):
    # euclidean norm (last axis), analytic (complex step)
    return np.sqrt(np.sum(v*v,axis=-1))


def face_normal(X,corner=None):
    # unit normal of facets X (B,4,3) at the center or at a corner, triangles
    # X (B,3,3): constant normal
    if X.shape[1]==3:
        nn=np.cross(X[:,1]-X[:,0],X[:,2]-X[:,0])
    elif corner is None:
        nn=np.cross(X[:,2]-X[:,0],X[:,3]-X[:,1])
    else:
        _,dN=shape_function(2,4,CORNERS[2,4][corner])
        a=np.einsum('ka,bkd->bad',dN,X)
        nn=np.cross(a[:,0],a[:,1])
    return nn/cnorm(nn)[:,None]


def polygon_area_b(P):
    # signed area of polygons P (list of (B,2) vertices)
    A=0.0
    for ii in range(len(P)):
        p,q=P[ii],P[(ii+1)%len(P)]
        A=A+0.5*(p[:,0]*q[:,1]-q[:,0]*p[:,1])
    return A


def clip_b(subject,clip):
    # Sutherland-Hodgman: clip polygon 'subject' with the convex polygon
    # 'clip' (both counter-clockwise, lists of (B,2) vertices); decisions on
    # the real part of the first entry of the batch
    out=list(subject)
    nc=len(clip)
    for ii in range(nc):
        if len(out)==0:
            break
        a,b=clip[ii],clip[(ii+1)%nc]
        e=b-a
        cross=lambda p: e[:,0]*(p[:,1]-a[:,1])-e[:,1]*(p[:,0]-a[:,0])
        inside=lambda p: cross(p)[0].real>=-1.0e-14
        def intersect(p,q):
            cp,cq=cross(p),cross(q)
            return p+(q-p)*(cp/(cp-cq))[:,None]
        inp=out
        out=[]
        for jj in range(len(inp)):
            p,q=inp[jj-1],inp[jj]
            if inside(q):
                if not inside(p):
                    out.append(intersect(p,q))
                out.append(q)
            elif inside(p):
                out.append(intersect(p,q))
    return out


def project_along(x,n,X,maxiter=25,tol=1.0e-13):
    # projection of the points x (B,3) along the direction n (B,3) onto the
    # facets X (B,4,3) or (B,3,3): x_face(xi) = x + t n  -->> xi (B,2)
    B,nf=X.shape[0:2]
    xi=np.zeros((B,2),dtype=x.dtype)
    t=np.zeros(B,dtype=x.dtype)
    for _ in range(maxiter):
        N,dN=shape_function(2,nf,xi)
        R=np.einsum('bk,bkd->bd',N,X)-x-t[:,None]*n
        a=np.einsum('bka,bkd->bad',dN,X)
        J=np.stack([a[:,0],a[:,1],-n],axis=2)
        dz=np.linalg.solve(J,-R[:,:,None])[:,:,0]
        xi=xi+dz[:,0:2]
        t=t+dz[:,2]
        if np.max(np.abs(dz))<tol:
            break
    return xi


def face_functions(nf,sub,xi):
    # shape functions of the displacements at the points xi of a facet with
    # nf corners; sub: number of the triangle in a face with 6 nodes (None:
    # the facet is the whole face)
    N,_=shape_function(2,nf,xi)
    if sub is None:
        return N
    return shape_function(2,6,N@XI_TRI6[list(SUB_TRIANGLES[sub])])[0]


def mortar_pair(Xs,Xm,subs=None,subm=None):
    # mortar integrals of slave facets Xs (B,ns,3) and master facets
    # Xm (B,nm,3), ns,nm = 3 or 4 corners; subs, subm: see face_functions()
    # returns D (B,ns,nks), M (B,ns,nkm) or None (no overlap), nks, nkm:
    # number of nodes of the faces (3, 4 or 6)
    B=Xs.shape[0]
    # auxiliary plane of the slave face
    c=np.mean(Xs,axis=1)
    n=face_normal(Xs)
    e1=Xs[:,1]-Xs[:,0]
    e1=e1-np.sum(e1*n,axis=1)[:,None]*n
    e1=e1/cnorm(e1)[:,None]
    e2=np.cross(n,e1)
    to2d=lambda X: [np.stack([np.sum((X[:,a]-c)*e1,axis=1),
                              np.sum((X[:,a]-c)*e2,axis=1)],axis=1)
                    for a in range(X.shape[1])]
    Ps=to2d(Xs)
    Pm=to2d(Xm)
    if polygon_area_b(Ps)[0].real<0.0:
        Ps=Ps[::-1]
    if polygon_area_b(Pm)[0].real<0.0:
        Pm=Pm[::-1]
    As=polygon_area_b(Ps)[0].real
    # overlap polygon
    P=clip_b(Pm,Ps)
    if len(P)<3 or polygon_area_b(P)[0].real<=1.0e-12*As:
        return None
    # triangulation around the center of the (convex) overlap polygon
    pc=sum(P)/len(P)
    pts=[]
    wts=[]
    for ii in range(len(P)):
        T0,T1,T2=pc,P[ii],P[(ii+1)%len(P)]
        At=polygon_area_b([T0,T1,T2])
        if abs(At[0].real)<=1.0e-14*As:
            continue
        At=At*np.sign(At[0].real)
        for g,w in zip(GP_TRI,GW_TRI):
            pts.append(T0+g[0]*(T1-T0)+g[1]*(T2-T0))
            wts.append(w*At)
    ng=len(pts)
    p2=np.stack(pts,axis=1)                       # (B,ng,2)
    dA=np.stack(wts,axis=1)                       # (B,ng)
    x=c[:,None,:]+p2[:,:,0:1]*e1[:,None,:]+p2[:,:,1:2]*e2[:,None,:]
    # projection of all integration points (along the slave normal) onto
    # the slave and the master face
    rep=lambda Y: np.repeat(Y,ng,axis=0)
    xf=x.reshape(B*ng,3)
    nf=rep(n)
    ns,nm=Xs.shape[1],Xm.shape[1]
    xis=project_along(xf,nf,rep(Xs))
    W,_=shape_function(2,ns,xis)                  # weights (pressure)
    Ns=face_functions(ns,subs,xis)
    Nm=face_functions(nm,subm,project_along(xf,nf,rep(Xm)))
    W=W.reshape(B,ng,-1)
    Ns=Ns.reshape(B,ng,-1)
    Nm=Nm.reshape(B,ng,-1)
    D=np.einsum('bg,bgj,bgk->bjk',dA,W,Ns)
    M=np.einsum('bg,bgj,bgk->bjk',dA,W,Nm)
    return D,M


def mortar_pair_derivatives(Xs,Xm,subs=None,subm=None):
    # D, M and their derivatives dD, dM (last index) with respect to the
    # coordinates [Xs (ns x 3), Xm (nm x 3)] of the corners of the facets
    # (complex step, all directions at once)
    ns=len(Xs)
    X=np.concatenate([Xs,Xm]).astype(complex)
    nd=X.size
    Xb=np.repeat(X[None],nd+1,axis=0)
    for ii in range(nd):
        Xb[ii+1,ii//3,ii%3]+=1j*H_CS
    res=mortar_pair(Xb[:,:ns],Xb[:,ns:],subs,subm)
    if res is None:
        return None
    D,M=res
    dD=np.moveaxis(D[1:].imag/H_CS,0,2)
    dM=np.moveaxis(M[1:].imag/H_CS,0,2)
    return D[0].real,M[0].real,dD,dM


def nodal_normal(Xf,corners):
    # averaged unit normal of a slave node from its facets, Xf: list of
    # (B,4,3) or (B,3,3) (corners: local corner of the node in each facet)
    v=0.0
    for X,c in zip(Xf,corners):
        v=v+face_normal(X,c)
    return v/cnorm(v)[:,None]


def nodal_normal_derivative(Xf,corners):
    # nodal normal n (3) and list of dn (3, 3*corners) with respect to the
    # corners of every facet, Xf: list of (4,3) or (3,3)
    off=np.cumsum([0]+[X.size for X in Xf])
    nd=off[-1]
    Xb=[np.repeat(X.astype(complex)[None],nd+1,axis=0) for X in Xf]
    for f,X in enumerate(Xf):
        for ii in range(X.size):
            Xb[f][off[f]+ii+1,ii//3,ii%3]+=1j*H_CS
    n=nodal_normal(Xb,corners)
    dn=(n[1:].imag/H_CS).T
    return n[0].real,[dn[:,off[f]:off[f+1]] for f in range(len(Xf))]


def facets(faces):
    # facets (corner nodes, nodes of the face, number of the triangle) of the
    # faces; 6 nodes (C3D10): 4 triangles, otherwise the face itself
    out=[]
    for f in faces:
        if len(f)==6:
            out+=[([f[i] for i in tri],list(f),sub)
                  for sub,tri in enumerate(SUB_TRIANGLES)]
        else:
            out.append((list(f),list(f),None))
    return out


def mortar_setup(contact):
    # topology of the surfaces (once): facets, slave nodes and their facets
    if hasattr(contact,'node_faces'):
        return
    contact.sfacets=facets(contact.slave_faces)
    contact.mfacets=facets(contact.master_segments)
    sidx={n:i for i,n in enumerate(contact.slave_nodes)}
    node_faces=[[] for _ in contact.slave_nodes]
    for a,(cn,fn,sub) in enumerate(contact.sfacets):
        for c,nn in enumerate(cn):
            node_faces[sidx[nn]].append((a,c))
    contact.sidx=sidx
    contact.node_faces=node_faces


def find_pairs(Xs,Xm,sfacets,mfacets,numbers):
    # pairs (a,b,D,M) of the slave facets a in numbers (coordinates Xs) and
    # the master facets b (coordinates Xm) with overlap: bounding boxes
    # (enlarged by the facet sizes) and opposite normals
    box=lambda X: (X.min(axis=0),X.max(axis=0))
    mlo,mhi=map(np.array,zip(*[box(X) for X in Xm]))
    msize=np.max(mhi-mlo,axis=1)
    mnrm=np.zeros((len(Xm),3))
    for nf in (3,4):
        idx=[b for b,X in enumerate(Xm) if len(X)==nf]
        if len(idx)>0:
            mnrm[idx]=face_normal(np.array([Xm[b] for b in idx]))
    pairs=[]
    for a in numbers:
        X=Xs[a]
        lo,hi=box(X)
        delta=max(np.max(hi-lo),0.0)
        snrm=face_normal(X[None])[0]
        cand=np.nonzero(np.all((lo-delta-msize[:,None]<=mhi)
                               &(hi+delta+msize[:,None]>=mlo),axis=1)
                        &(mnrm@snrm<0.0))[0]
        for b in cand:
            res=mortar_pair(X[None],Xm[b][None],sfacets[a][2],mfacets[b][2])
            if res is not None:
                pairs.append((a,b,res[0][0],res[1][0]))
    return pairs


def mortar_rows(pairs,sfacets,mfacets,node):
    # rows of D and M of one slave node: {slave node: D_jk},{master node: M_jl}
    Drow={}
    Mrow={}
    for (a,b,D,M) in pairs:
        if node not in sfacets[a][0]:
            continue
        al=sfacets[a][0].index(node)
        for k,nn in enumerate(sfacets[a][1]):
            Drow[nn]=Drow.get(nn,0.0)+D[al,k]
        for l,nn in enumerate(mfacets[b][1]):
            Mrow[nn]=Mrow.get(nn,0.0)+M[al,l]
    return Drow,Mrow


def old_rows(contact,j,x_n):
    # D, M rows of slave node j at the beginning of the increment (new
    # contact during the increment); cached for the increment, the cache is
    # cleared in friction_commit
    if not hasattr(contact,'rows_cache'):
        contact.rows_cache={}
    if j not in contact.rows_cache:
        sfacets=contact.sfacets
        mfacets=contact.mfacets
        Xs=[np.array([x_n(nn) for nn in f[0]]) for f in sfacets]
        Xm=[np.array([x_n(nn) for nn in f[0]]) for f in mfacets]
        pairs=find_pairs(Xs,Xm,sfacets,mfacets,
                         [a for (a,c) in contact.node_faces[j]])
        contact.rows_cache[j]=mortar_rows(pairs,sfacets,mfacets,
                                          contact.slave_nodes[j])
    return contact.rows_cache[j]


def mortar_friction(n,dn,p,dp,A,dA,d,dd,hist,eps_T,mu,e_prev,x,dE):
    # Coulomb friction of one slave node (see header): tangential traction t
    # and its derivative dt, state, trial values, dissipated work W and dW
    #   hist: (t_n, D_n row, M_n row) of the last converged increment
    #   dE(node): 3 x nl matrix of du_node/du (local dofs)
    (t_n,Dn,Mn)=hist
    dn_=np.zeros(3)
    ddn=0.0
    for nn,c in Mn.items():
        dn_=dn_+c*x(nn)
        ddn=ddn+c*dE(nn)
    for nn,c in Dn.items():
        dn_=dn_-c*x(nn)
        ddn=ddn-c*dE(nn)
    ut=d-dn_                                  # weighted slip increment
    dut=dd-ddn
    v=t_n+eps_T*ut/A
    dv=eps_T*(dut/A-np.outer(ut,dA)/A**2)
    nv=np.dot(n,v)
    t_tr=v-nv*n
    dt_tr=dv-np.outer(n,n@dv+v@dn)-nv*dn
    nt=np.linalg.norm(t_tr)

    limit=None
    if nt<=mu*p:
        state=STICK
        t=t_tr
        dt=dt_tr
    else:
        state=SLIP
        e=t_tr/nt
        t=mu*p*e
        slip_tangent=not (TANGENT=='previous' and
                          (e_prev is None or np.dot(e,e_prev)<=0.0))
        if slip_tangent:
            dt=mu*np.outer(e,dp)+mu*p/nt*(np.eye(3)-np.outer(e,e))@dt_tr
            # step length control: tangential trial "gap" in slip direction
            limit=(e@dt_tr/eps_T,nt/eps_T,mu*p/eps_T)
        else:
            # no slip in this direction in the last iteration: stick tangent
            # (stabilization)
            dt=dt_tr
    # dissipated work
    (w,dw)=(0.0,np.zeros(len(dA)))
    if nt>0.0:
        (w,dw)=slip_work(nt/eps_T,t_tr/nt@dt_tr/eps_T,p,dp,eps_T,mu)
    return (t,dt,state,limit,A*w,A*dw+w*dA)


def mortar_heat(terms,theta,S,dS,A,dA,beta,h):
    # heat flow into the local nodes caused by one slave node (see header),
    # K_tu and K_tt. terms: list of (local node, sign, coef, dcoef, dofs) with
    # the coefficients D_jk (sign -1) and M_jl (sign +1), theta: temperatures
    # of the local nodes, S, dS: frictional heat and its derivative
    (nn,nl)=(len(theta),len(dA))
    TH=0.0
    dTH=np.zeros(nl)
    cT=np.zeros(nn)                 # dTH/dtheta
    for (k,sgn,coef,dcoef,pmap) in terms:
        TH-=sgn*coef*theta[k]
        dTH[pmap]-=sgn*theta[k]*dcoef
        cT[k]-=sgn*coef
    f=np.zeros(nn)
    Ktu=np.zeros((nn,nl))
    for (k,sgn,coef,dcoef,pmap) in terms:
        part=beta if sgn<0.0 else 1.0-beta
        v=(part*S+sgn*h*TH)/A
        f[k]+=coef*v
        Ktu[k]-=coef*((part*dS+sgn*h*dTH)/A-v/A*dA)
        Ktu[k,pmap]-=dcoef*v
    return (f,Ktu,h/A*np.outer(cT,cT))


def contact_mortar3d(ndm,ndf,nnp,X1,u,contact,fcont,K,dt_heat=None):
    # dt_heat: time increment for the frictional heat (None: steady state)

    if ndm!=3:
        raise SystemExit('Error: surface-to-surface contact requires ndm=3')
    mortar_setup(contact)

    eps=contact.penalty
    dofs=lambda node: [(node-1)*ndf+d for d in range(3)]
    x=lambda node: X1[node-1,0:3]+u[dofs(node),0]

    sfacets=contact.sfacets
    mfacets=contact.mfacets
    snodes=contact.slave_nodes
    sidx=contact.sidx
    # coordinates of the facet corners (Xs, Xm) and of the face nodes (Ys, Ym)
    Xs=[np.array([x(nn) for nn in f[0]]) for f in sfacets]
    Xm=[np.array([x(nn) for nn in f[0]]) for f in mfacets]
    Ys=[np.array([x(nn) for nn in f[1]]) for f in sfacets]
    Ym=[np.array([x(nn) for nn in f[1]]) for f in mfacets]

    # friction: positions at the beginning of the increment (last converged
    # state u[:,1]), state and history (trial values)
    mu=getattr(contact,'mu',0.0)
    if mu>0.0:
        x_n=lambda node: X1[node-1,0:3]+u[dofs(node),1]
        contact.state=np.full(len(snodes),OPEN)
        contact.tforce=np.zeros((len(snodes),3))
        contact.hist_trial=[None]*len(snodes)
        contact.limiter=[]
        contact.work_trial=np.zeros(len(snodes))
    # contact surfaces in the first law of thermodynamics (None: insulated)
    heat=getattr(contact,'heat',None)

    # nodal normals of the slave surface
    nrm=np.zeros((len(snodes),3))
    for j,nf in enumerate(contact.node_faces):
        Xf=[Xs[a][None] for (a,c) in nf]
        nrm[j]=nodal_normal(Xf,[c for (a,c) in nf])[0]

    # mortar integrals of all pairs of faces, weighted gaps, nodal areas
    pairs=find_pairs(Xs,Xm,sfacets,mfacets,range(len(sfacets)))
    A=np.zeros(len(snodes))
    d=np.zeros((len(snodes),3))
    for (a,b,D,M) in pairs:
        for al,nn in enumerate(sfacets[a][0]):
            j=sidx[nn]
            A[j]+=np.sum(D[al])
            d[j]+=M[al]@Ym[b]-D[al]@Ys[a]

    # weighted gaps, active set
    Amax=np.max(A) if len(A)>0 else 0.0
    has=A>1.0e-10*Amax
    g=np.einsum('jd,jd->j',nrm,d)
    gap=np.full(len(snodes),np.nan)
    gap[has]=g[has]/A[has]
    active=has&(g<0.0)
    pres=np.zeros(len(snodes))
    pres[active]=-eps*g[active]/A[active]

    # forces and consistent tangent of every active slave node
    deriv={}
    for j in np.nonzero(active)[0]:
        jpairs=[(ip,sfacets[a][0].index(snodes[j]))
                for ip,(a,b,D,M) in enumerate(pairs)
                if snodes[j] in sfacets[a][0]]
        nf=contact.node_faces[j]

        # friction history: traction and D, M rows of the last converged
        # increment (new contact: rows at the beginning of the increment)
        hist=None
        if mu>0.0:
            hist=contact.hist[j]
            if hist is None:
                (Dn,Mn)=old_rows(contact,j,x_n)
                if sum(Dn.values())<=1.0e-10*Amax:
                    (Dn,Mn)=mortar_rows(pairs,sfacets,mfacets,snodes[j])
                hist=(np.zeros(3),Dn,Mn)

        # local nodes: nodes of the pairs, of the faces of the normal and of
        # the friction history
        loc={}
        for (ip,al) in jpairs:
            (a,b,D,M)=pairs[ip]
            for nn in sfacets[a][1]+mfacets[b][1]:
                loc.setdefault(nn,len(loc))
        for (a,c) in nf:
            for nn in sfacets[a][0]:
                loc.setdefault(nn,len(loc))
        if hist is not None:
            for nn in list(hist[1])+list(hist[2]):
                loc.setdefault(nn,len(loc))
        nl=3*len(loc)
        li=lambda nn: slice(3*loc[nn],3*loc[nn]+3)

        def dE(nn):
            E=np.zeros((3,nl))
            E[:,li(nn)]=np.eye(3)
            return E

        # normal and its derivative
        Xf=[Xs[a] for (a,c) in nf]
        (n,dn_f)=nodal_normal_derivative(Xf,[c for (a,c) in nf])
        dn=np.zeros((3,nl))
        for f,(a,c) in enumerate(nf):
            for k,nn in enumerate(sfacets[a][0]):
                dn[:,li(nn)]+=dn_f[f][:,3*k:3*k+3]

        # mortar coefficients of the node and derivatives of d_j, A_j
        terms=[]
        dA=np.zeros(nl)
        dd=np.zeros((3,nl))
        for (ip,al) in jpairs:
            (a,b,D,M)=pairs[ip]
            if ip not in deriv:
                deriv[ip]=mortar_pair_derivatives(
                    Xs[a],Xm[b],sfacets[a][2],mfacets[b][2])
            (D,M,dD,dM)=deriv[ip]
            # D, M depend on the corners of the facets (cnodes), the forces
            # act on all nodes of the faces (pnodes)
            cnodes=sfacets[a][0]+mfacets[b][0]
            pnodes=sfacets[a][1]+mfacets[b][1]
            ns=len(sfacets[a][1])
            pmap=np.concatenate([np.arange(3*loc[nn],3*loc[nn]+3)
                                 for nn in cnodes])
            for k in range(len(pnodes)):
                nn=pnodes[k]
                (sgn,coef,dcoef,xk)=(-1.0,D[al,k],dD[al,k],Ys[a][k]) if k<ns \
                    else (1.0,M[al,k-ns],dM[al,k-ns],Ym[b][k-ns])
                r=li(nn)
                terms.append((r,sgn,coef,dcoef,pmap))
                dd[:,pmap]+=sgn*np.outer(xk,dcoef)
                dd[:,r]+=sgn*coef*np.eye(3)
                if k<ns:
                    dA[pmap]+=dcoef

        # p = -eps g/A,  g = n . d
        dg=d[j]@dn+n@dd
        dp=-eps*dg/A[j]+eps*g[j]/A[j]**2*dA

        # contact traction z = p n + t and its derivative
        z=pres[j]*n
        dz=np.outer(n,dp)+pres[j]*dn
        if mu>0.0:
            (t,dt,state,limit,W,dW)=mortar_friction(
                n,dn,pres[j],dp,A[j],dA,d[j],dd,hist,contact.eps_T,mu,
                contact.slipdir[j],x,dE)
            z=z+t
            dz=dz+dt
            contact.slipdir[j]=t/np.linalg.norm(t) if state==SLIP else None
            contact.state[j]=state
            contact.work_trial[j]=W
            contact.tforce[j]=t
            contact.hist_trial[j]=(t,)+mortar_rows(pairs,sfacets,mfacets,
                                                   snodes[j])

        # forces -D_jk z (slave), M_jl z (master) and tangent K = -df/du
        f=np.zeros(nl)
        Kj=np.zeros((nl,nl))
        for (r,sgn,coef,dcoef,pmap) in terms:
            f[r]+=sgn*coef*z
            Kj[r][:,pmap]-=sgn*np.outer(z,dcoef)
            Kj[r]-=sgn*coef*dz

        gd=np.zeros(nl,dtype=int)
        for nn in loc:
            gd[li(nn)]=dofs(nn)
        fcont[gd]+=f
        add_to_matrix(K,gd,Kj)
        if heat is not None:
            # temperature rows of fcont and K
            if mu==0.0:
                (W,dW)=(0.0,np.zeros(nl))
            rate=heat_rate_factor(heat,dt_heat)
            td=np.zeros(len(loc),dtype=int)
            for nn in loc:
                td[loc[nn]]=(nn-1)*ndf+ndm
            (fq,Ktu,Ktt)=mortar_heat(
                [(t[0].start//3,)+t[1:] for t in terms],
                u[td,0],rate*W,rate*dW,A[j],dA,heat['beta'],
                heat['conductance'])
            fcont[td]+=fq
            Kq=np.zeros((nl+len(td),nl+len(td)))
            Kq[nl:,:nl]=Ktu
            Kq[nl:,nl:]=Ktt
            add_to_matrix(K,np.append(gd,td),Kq)
        if mu>0.0 and limit is not None:
            contact.limiter.append((list(gd),)+limit)

    contact.gap=gap
    contact.pressure=pres
    contact.area=A
    contact.nactive=int(np.sum(active))
    contact.segment=np.zeros(len(snodes),dtype=int)

    return 0
