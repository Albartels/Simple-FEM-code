#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Penalty contact between two deformable bodies in 3d:
# surface-to-surface contact (mortar method), small strain setting,
# frictionless (contact kinematics in the current configuration x=X+u)
# Theory: docs/contact_3d_surface_to_surface.md, section 6
#
# Slave and master surface: bilinear faces (C3D8 faces), ordered such that
# the face normal points out of the body (slave normal -> towards master).
#
# Mortar integrals over the overlap of slave face and master face
# (segment-based integration, as for the mortar tie):
#   D_jk = int N^s_j N^s_k dA,   M_jl = int N^s_j N^m_l dA
# Weighted gap and nodal area of slave node j (standard shape functions as
# weights, sum_k N_k = 1):
#   d_j = sum_l M_jl x_l - sum_k D_jk x_k     (= int N_j (x_m - x_s) dA)
#   g_j = n_j . d_j                           (weighted gap, <0: penetration)
#   A_j = sum_k D_jk                          (= int N_j dA)
#   n_j : averaged unit normal of the slave faces at node j
# Penalty (eps: pressure per length of mean penetration):
#   p_j = eps <-g_j> / A_j                    (contact pressure of node j)
# Contact forces (virtual work of the mortar pressure z_j = p_j n_j):
#   slave node k : f_k = - sum_j p_j D_jk n_j
#   master node l: f_l = + sum_j p_j M_jl n_j
# A constant pressure is transferred exactly across non-matching meshes
# (contact patch test), the forces are in equilibrium (sum_k D_jk =
# sum_l M_jl = A_j).
#
# Tangent K = -df/du (consistent, non-symmetric), with the derivatives of
# D, M (overlap polygon, projections), of the nodal normals n_j and of the
# nodal areas A_j. The derivatives of D and M of one pair of faces with
# respect to its 24 nodal coordinates are computed by complex step
# differentiation (exact to machine precision), all 24 directions at once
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
# coded by abartels
###############################################################################

import numpy as np

from src_FEM.main.sparse_matrix import add_to_matrix

from src_FEM.main.tie_constraint import GP_TRI, GW_TRI
from src_FEM.contact.friction import OPEN, STICK, SLIP, TANGENT

# corner coordinates of the bilinear quadrilateral
XI_A=np.array([-1.0,1.0,1.0,-1.0])
ETA_A=np.array([-1.0,-1.0,1.0,1.0])

# complex step
H_CS=1.0e-30


def cnorm(v):
    # euclidean norm (last axis), analytic (complex step)
    return np.sqrt(np.sum(v*v,axis=-1))


def shape_b(xi):
    # shape functions N (B,4) and derivatives dN (B,2,4) at xi (B,2)
    s=1.0+XI_A[None,:]*xi[:,0:1]
    t=1.0+ETA_A[None,:]*xi[:,1:2]
    N=0.25*s*t
    dN=0.25*np.stack([XI_A[None,:]*t,ETA_A[None,:]*s],axis=1)
    return N,dN


def face_normal(X,corner=None):
    # unit normal of faces X (B,4,3) at the center or at a corner
    if corner is None:
        nn=np.cross(X[:,2]-X[:,0],X[:,3]-X[:,1])
    else:
        xi=np.array([[XI_A[corner],ETA_A[corner]]])
        _,dN=shape_b(xi)
        a=np.einsum('ak,bkd->bad',dN[0],X)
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
    # bilinear faces X (B,4,3): x_face(xi) = x + t n  -->> xi (B,2)
    B=x.shape[0]
    xi=np.zeros((B,2),dtype=x.dtype)
    t=np.zeros(B,dtype=x.dtype)
    for _ in range(maxiter):
        N,dN=shape_b(xi)
        R=np.einsum('bk,bkd->bd',N,X)-x-t[:,None]*n
        a=np.einsum('bak,bkd->bad',dN,X)
        J=np.stack([a[:,0],a[:,1],-n],axis=2)
        dz=np.linalg.solve(J,-R[:,:,None])[:,:,0]
        xi=xi+dz[:,0:2]
        t=t+dz[:,2]
        if np.max(np.abs(dz))<tol:
            break
    return xi


def mortar_pair(Xs,Xm):
    # mortar integrals of slave faces Xs (B,4,3) and master faces Xm (B,4,3)
    # returns D (B,4,4), M (B,4,4) or None (no overlap)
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
                    for a in range(4)]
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
    Ns,_=shape_b(project_along(xf,nf,rep(Xs)))
    Nm,_=shape_b(project_along(xf,nf,rep(Xm)))
    Ns=Ns.reshape(B,ng,4)
    Nm=Nm.reshape(B,ng,4)
    D=np.einsum('bg,bgj,bgk->bjk',dA,Ns,Ns)
    M=np.einsum('bg,bgj,bgk->bjk',dA,Ns,Nm)
    return D,M


def mortar_pair_derivatives(Xs,Xm):
    # D, M (4x4) and their derivatives dD, dM (4x4x24) with respect to the
    # coordinates [Xs (4x3), Xm (4x3)] (complex step, all directions at once)
    X=np.concatenate([Xs,Xm]).astype(complex)
    Xb=np.repeat(X[None],25,axis=0)
    for ii in range(24):
        Xb[ii+1,ii//3,ii%3]+=1j*H_CS
    res=mortar_pair(Xb[:,0:4],Xb[:,4:8])
    if res is None:
        return None
    D,M=res
    dD=np.moveaxis(D[1:].imag/H_CS,0,2)
    dM=np.moveaxis(M[1:].imag/H_CS,0,2)
    return D[0].real,M[0].real,dD,dM


def nodal_normal(Xf,corners):
    # averaged unit normal of a slave node from its faces Xf (B,nf,4,3)
    # (corners: local corner of the node in each face)
    v=0.0
    for f,c in enumerate(corners):
        v=v+face_normal(Xf[:,f],c)
    return v/cnorm(v)[:,None]


def nodal_normal_derivative(Xf,corners):
    # nodal normal n (3) and dn (3, 3*4*nf) with respect to the face nodes
    nf=Xf.shape[0]
    nd=12*nf
    Xb=np.repeat(Xf.astype(complex)[None],nd+1,axis=0)
    for ii in range(nd):
        Xb[ii+1,ii//12,(ii%12)//3,ii%3]+=1j*H_CS
    n=nodal_normal(Xb,corners)
    return n[0].real,(n[1:].imag/H_CS).T


def mortar_setup(contact):
    # topology of the slave surface (once): slave nodes and their faces
    if hasattr(contact,'node_faces'):
        return
    sidx={n:i for i,n in enumerate(contact.slave_nodes)}
    node_faces=[[] for _ in contact.slave_nodes]
    for a,face in enumerate(contact.slave_faces):
        for c,nn in enumerate(face):
            node_faces[sidx[nn]].append((a,c))
    contact.sidx=sidx
    contact.node_faces=node_faces


def find_pairs(Xs,Xm,faces):
    # pairs (a,b,D,M) of the slave faces a in faces (coordinates Xs) and the
    # master faces b (coordinates Xm) with overlap: bounding boxes (enlarged
    # by the face sizes) and opposite normals
    box=lambda X: (X.min(axis=0),X.max(axis=0))
    mlo,mhi=map(np.array,zip(*[box(X) for X in Xm]))
    msize=np.max(mhi-mlo,axis=1)
    mnrm=face_normal(np.array(Xm))
    pairs=[]
    for a in faces:
        X=Xs[a]
        lo,hi=box(X)
        delta=max(np.max(hi-lo),0.0)
        snrm=face_normal(X[None])[0]
        cand=np.nonzero(np.all((lo-delta-msize[:,None]<=mhi)
                               &(hi+delta+msize[:,None]>=mlo),axis=1)
                        &(mnrm@snrm<0.0))[0]
        for b in cand:
            res=mortar_pair(X[None],Xm[b][None])
            if res is not None:
                pairs.append((a,b,res[0][0],res[1][0]))
    return pairs


def mortar_rows(pairs,sfaces,mfaces,node):
    # rows of D and M of one slave node: {slave node: D_jk},{master node: M_jl}
    Drow={}
    Mrow={}
    for (a,b,D,M) in pairs:
        if node not in sfaces[a]:
            continue
        al=list(sfaces[a]).index(node)
        for k,nn in enumerate(sfaces[a]):
            Drow[nn]=Drow.get(nn,0.0)+D[al,k]
        for l,nn in enumerate(mfaces[b]):
            Mrow[nn]=Mrow.get(nn,0.0)+M[al,l]
    return Drow,Mrow


def old_rows(contact,j,x_n):
    # D, M rows of slave node j at the beginning of the increment (new
    # contact during the increment); cached for the increment
    key=getattr(contact,'lambda_n',None)
    if getattr(contact,'rows_key',None)!=key:
        contact.rows_cache={}
        contact.rows_key=key
    if j not in contact.rows_cache:
        sfaces=contact.slave_faces
        mfaces=contact.master_segments
        Xs=[np.array([x_n(nn) for nn in f]) for f in sfaces]
        Xm=[np.array([x_n(nn) for nn in f]) for f in mfaces]
        pairs=find_pairs(Xs,Xm,[a for (a,c) in contact.node_faces[j]])
        contact.rows_cache[j]=mortar_rows(pairs,sfaces,mfaces,
                                          contact.slave_nodes[j])
    return contact.rows_cache[j]


def mortar_friction(n,dn,p,dp,A,dA,d,dd,hist,eps_T,mu,e_prev,x,dE):
    # Coulomb friction of one slave node (see header): tangential traction t
    # and its derivative dt, state, trial values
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
    return (t,dt,state,limit)


def contact_mortar3d(ndm,ndf,nnp,X1,u,contact,fcont,K):

    if ndm!=3:
        raise SystemExit('Error: surface-to-surface contact requires ndm=3')
    mortar_setup(contact)

    eps=contact.penalty
    dofs=lambda node: [(node-1)*ndf+d for d in range(3)]
    x=lambda node: X1[node-1,0:3]+u[dofs(node),0]

    sfaces=contact.slave_faces
    mfaces=contact.master_segments
    snodes=contact.slave_nodes
    sidx=contact.sidx
    Xs=[np.array([x(nn) for nn in f]) for f in sfaces]
    Xm=[np.array([x(nn) for nn in f]) for f in mfaces]

    # friction: positions at the beginning of the increment (last converged
    # state u[:,1]), state and history (trial values)
    mu=getattr(contact,'mu',0.0)
    if mu>0.0:
        x_n=lambda node: X1[node-1,0:3]+u[dofs(node),1]
        contact.state=np.full(len(snodes),OPEN)
        contact.tforce=np.zeros((len(snodes),3))
        contact.hist_trial=[None]*len(snodes)
        contact.limiter=[]

    # nodal normals of the slave surface
    nrm=np.zeros((len(snodes),3))
    for j,nf in enumerate(contact.node_faces):
        Xf=np.array([[Xs[a] for (a,c) in nf]])
        nrm[j]=nodal_normal(Xf,[c for (a,c) in nf])[0]

    # mortar integrals of all pairs of faces, weighted gaps, nodal areas
    pairs=find_pairs(Xs,Xm,range(len(sfaces)))
    A=np.zeros(len(snodes))
    d=np.zeros((len(snodes),3))
    for (a,b,D,M) in pairs:
        for al,nn in enumerate(sfaces[a]):
            j=sidx[nn]
            A[j]+=np.sum(D[al])
            d[j]+=M[al]@Xm[b]-D[al]@Xs[a]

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
        jpairs=[(ip,list(sfaces[a]).index(snodes[j]))
                for ip,(a,b,D,M) in enumerate(pairs) if snodes[j] in sfaces[a]]
        nf=contact.node_faces[j]

        # friction history: traction and D, M rows of the last converged
        # increment (new contact: rows at the beginning of the increment)
        hist=None
        if mu>0.0:
            hist=contact.hist[j]
            if hist is None:
                (Dn,Mn)=old_rows(contact,j,x_n)
                if sum(Dn.values())<=1.0e-10*Amax:
                    (Dn,Mn)=mortar_rows(pairs,sfaces,mfaces,snodes[j])
                hist=(np.zeros(3),Dn,Mn)

        # local nodes: nodes of the pairs, of the faces of the normal and of
        # the friction history
        loc={}
        for (ip,al) in jpairs:
            (a,b,D,M)=pairs[ip]
            for nn in list(sfaces[a])+list(mfaces[b]):
                loc.setdefault(nn,len(loc))
        for (a,c) in nf:
            for nn in sfaces[a]:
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
        Xf=np.array([Xs[a] for (a,c) in nf])
        (n,dn_f)=nodal_normal_derivative(Xf,[c for (a,c) in nf])
        dn=np.zeros((3,nl))
        for f,(a,c) in enumerate(nf):
            for k,nn in enumerate(sfaces[a]):
                dn[:,li(nn)]+=dn_f[:,12*f+3*k:12*f+3*k+3]

        # mortar coefficients of the node and derivatives of d_j, A_j
        terms=[]
        dA=np.zeros(nl)
        dd=np.zeros((3,nl))
        for (ip,al) in jpairs:
            (a,b,D,M)=pairs[ip]
            if ip not in deriv:
                deriv[ip]=mortar_pair_derivatives(Xs[a],Xm[b])
            (D,M,dD,dM)=deriv[ip]
            pnodes=list(sfaces[a])+list(mfaces[b])
            pmap=np.concatenate([np.arange(3*loc[nn],3*loc[nn]+3)
                                 for nn in pnodes])
            for k in range(8):
                nn=pnodes[k]
                (sgn,coef,dcoef,xk)=(-1.0,D[al,k],dD[al,k],Xs[a][k]) if k<4 \
                    else (1.0,M[al,k-4],dM[al,k-4],Xm[b][k-4])
                r=li(nn)
                terms.append((r,sgn,coef,dcoef,pmap))
                dd[:,pmap]+=sgn*np.outer(xk,dcoef)
                dd[:,r]+=sgn*coef*np.eye(3)
                if k<4:
                    dA[pmap]+=dcoef

        # p = -eps g/A,  g = n . d
        dg=d[j]@dn+n@dd
        dp=-eps*dg/A[j]+eps*g[j]/A[j]**2*dA

        # contact traction z = p n + t and its derivative
        z=pres[j]*n
        dz=np.outer(n,dp)+pres[j]*dn
        if mu>0.0:
            (t,dt,state,limit)=mortar_friction(
                n,dn,pres[j],dp,A[j],dA,d[j],dd,hist,contact.eps_T,mu,
                contact.slipdir[j],x,dE)
            z=z+t
            dz=dz+dt
            contact.slipdir[j]=t/np.linalg.norm(t) if state==SLIP else None
            contact.state[j]=state
            contact.tforce[j]=t
            contact.hist_trial[j]=(t,)+mortar_rows(pairs,sfaces,mfaces,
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
        if mu>0.0 and limit is not None:
            contact.limiter.append((list(gd),)+limit)

    contact.gap=gap
    contact.pressure=pres
    contact.area=A
    contact.nactive=int(np.sum(active))
    contact.segment=np.zeros(len(snodes),dtype=int)

    return 0
