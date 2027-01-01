#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# The function gaussintegrationdata() defines the Gauss points in the local 
# coordinates q and the weighting factors w for the element integration. The
# rule is selected by the shape of the element (line, quad, hex, tet).
# The function shape_function() defines the shape functions and their derivatives
# w.r.t. the local coordinates. It is the only definition of the shape functions
# and is used by the elements, the 3d contact and the tie constraints
# (exception: 2d node-to-segment contact, closed form with xi in [0,1]).
# The function b_matrix() defines the strain-displacement matrix in Voigt notation.
#
# coded by abartels
###############################################################################


import numpy as np
import sys
from numpy import sqrt

from src_FEM.element.voigt import VOIGT


# shape of the elements, key: (ndm,nen)
ELEMENT_SHAPE={(1,2):'line',(2,4):'quad',(3,8):'hex',(3,4):'tet',(3,10):'tet'}


def gaussintegrationdata(ndm,nen,nqp):
    # sum of the weights = volume of the element in local coordinates:
    # line 2, quad 4, hex 8, tet 1/6
    if (ndm,nen) not in ELEMENT_SHAPE:
        sys.exit('Error: no integration rule for ndm=%i, nen=%i' %(ndm,nen))
    shape=ELEMENT_SHAPE[ndm,nen]
    
    # initialization of weighting factors and Gauss points
    w=np.zeros(nqp)
    q=np.zeros((nqp,ndm))
    
    if shape=='line':
        if nqp==1:
            w[0]=2.0
            q[0][0]=0.0
        else:
            sys.exit('Error: no integration rule for %s, nqp=%i' %(shape,nqp))
    elif shape=='quad':
        if nqp==1:
            w[0]=4.0;
            q[0][0]=0.0; q[0][1]=0.0; 
        elif nqp==4:
            w[0]=1.0; w[1]=1.0; w[2]=1.0; w[3]=1.0;
            a1=1.0/sqrt(3.0);
            q[0][0]=-a1; q[0][1]=-a1;
            q[1][0]= a1; q[1][1]=-a1;
            q[2][0]= a1; q[2][1]= a1;
            q[3][0]=-a1; q[3][1]= a1;
        else:
            sys.exit('Error: no integration rule for %s, nqp=%i' %(shape,nqp))
    elif shape=='hex':
        if nqp==8:
            w[0]=1.0; w[1]=1.0; w[2]=1.0; w[3]=1.0;
            w[4]=1.0; w[5]=1.0; w[6]=1.0; w[7]=1.0;
            a1=1.0/sqrt(3.0);
            q[0][0]=-a1; q[0][1]=-a1; q[0][2]=-a1;
            q[1][0]= a1; q[1][1]=-a1; q[1][2]=-a1;
            q[2][0]= a1; q[2][1]= a1; q[2][2]=-a1;
            q[3][0]=-a1; q[3][1]= a1; q[3][2]=-a1;
            q[4][0]=-a1; q[4][1]=-a1; q[4][2]= a1;
            q[5][0]= a1; q[5][1]=-a1; q[5][2]= a1;
            q[6][0]= a1; q[6][1]= a1; q[6][2]= a1;
            q[7][0]=-a1; q[7][1]= a1; q[7][2]= a1;
        else:
            sys.exit('Error: no integration rule for %s, nqp=%i' %(shape,nqp))
    elif shape=='tet':
        if nqp==1:
            # exact for linear functions
            w[0]=1.0/6.0
            q[0]=[0.25,0.25,0.25]
        elif nqp==4:
            # exact for quadratic functions
            w[:]=1.0/24.0
            a1=(5.0-sqrt(5.0))/20.0; b1=(5.0+3.0*sqrt(5.0))/20.0
            q[0]=[a1,a1,a1]
            q[1]=[b1,a1,a1]
            q[2]=[a1,b1,a1]
            q[3]=[a1,a1,b1]
        else:
            sys.exit('Error: no integration rule for %s, nqp=%i' %(shape,nqp))
    
    
    return (w,q)


# corner coordinates xi_a of the elements with (multi-)linear shape functions,
# key: (ndm,nen)
CORNERS={
    (1,2): np.array([[-1.0],[1.0]]),
    (2,4): np.array([[-1.0,-1.0],[1.0,-1.0],[1.0,1.0],[-1.0,1.0]]),
    (3,8): np.array([[-1.0,-1.0,-1.0],[1.0,-1.0,-1.0],
                     [1.0,1.0,-1.0],[-1.0,1.0,-1.0],
                     [-1.0,-1.0,1.0],[1.0,-1.0,1.0],
                     [1.0,1.0,1.0],[-1.0,1.0,1.0]])}

# mixed second derivative d2N_a/dxi deta of the 4-noded quadrilateral
# (constant, the other second derivatives are zero)
D2N_QUAD=0.25*CORNERS[2,4][:,0]*CORNERS[2,4][:,1]

# tetrahedron and triangle (faces of the tetrahedron): local coordinates
# xi_i>=0, sum xi_i<=1, volume or area coordinates
#   L_1 = 1-sum xi_i,  L_2 = xi_1,  L_3 = xi_2  (,  L_4 = xi_3)

# corner nodes of the edges with the mid-side nodes 5-10 (order as in Abaqus
# and vtk: 5=1-2, 6=2-3, 7=3-1, 8=1-4, 9=2-4, 10=3-4), starting at 0
TET_EDGES=np.array([[0,1],[1,2],[2,0],[0,3],[1,3],[2,3]])
# triangle with mid-side nodes 4=1-2, 5=2-3, 6=3-1
TRI_EDGES=TET_EDGES[:3]


def shape_function_simplex(ndm,nen,xi):
    # tetrahedron with 4 nodes (linear) or 10 nodes (quadratic), triangle
    # with 3 or 6 nodes, input and output see shape_function()
    #   linear:    N_a = L_a
    #   quadratic: N_a = L_a (2 L_a - 1)   corner nodes
    #              N_m = 4 L_a L_b         mid-side node of the edge a-b
    L=np.concatenate([1.0-xi.sum(axis=-1,keepdims=True),xi],axis=-1)
    # derivatives dL_a/dxi_i
    dL=np.vstack([-np.ones(ndm),np.eye(ndm)])*np.ones_like(L)[...,None]
    if nen==ndm+1:
        return (L,dL)
    a,b=(TET_EDGES if ndm==3 else TRI_EDGES).T
    shp=np.concatenate([L*(2.0*L-1.0),4.0*L[...,a]*L[...,b]],axis=-1)
    dshp=np.concatenate([(4.0*L-1.0)[...,None]*dL,
                         4.0*(L[...,a,None]*dL[...,b,:]
                              +L[...,b,None]*dL[...,a,:])],axis=-2)
    return (shp,dshp)


def shape_function(ndm,nen,xi):
    # shape functions and derivatives w.r.t. the local coordinates at one or
    # several points; the only definition for elements, contact and tie
    #   line, quadrilateral, hexahedron:
    #   N_a = prod_i 1/2 (1 + xi_ai xi_i)     (xi_a: corner a)
    #   tetrahedron, triangle: see shape_function_simplex()
    # input:  xi   (...,ndm)      local coordinates, real or complex
    #                             (complex step derivatives)
    # output: shp  (...,nen)      N_a
    #         dshp (...,nen,ndm)  dN_a/dxi_i
    # e.g. Gauss points q (nqp,ndm) -->> shp[q,a], dshp[q,a,i]
    if (ndm,nen) in [(3,4),(3,10),(2,3),(2,6)]:
        return shape_function_simplex(ndm,nen,np.asarray(xi))
    if (ndm,nen) not in CORNERS:
        sys.exit('Error: no shape functions for ndm=%i, nen=%i' %(ndm,nen))
    c=CORNERS[ndm,nen]
    xi=np.asarray(xi)
    
    # factors 1/2 (1 + xi_ai xi_i) of all nodes and directions (...,nen,ndm)
    f=0.5*(1.0+c*xi[...,None,:])
    dshp=0.5*c*np.ones_like(f)
    shp=f[...,0]
    for ii in range(1,ndm):
        shp=shp*f[...,ii]
    # product rule: factors of all other directions
    for ii in range(ndm):
        for jj in range(ndm):
            if jj!=ii:
                dshp[...,ii]*=f[...,jj]
    
    return (shp,dshp)


def b_matrix(G):
    # strain-displacement matrix B [6 x ndm*nen] in Voigt notation (order of
    # the components see voigt.py): eps = B ue, G=dN/dX [nen x ndm], real or
    # complex (2d plane strain: the rows 33, 23 and 13 are zero)
    (nen,ndm)=G.shape
    B=np.zeros((6,ndm*nen),dtype=G.dtype)
    for row,(i,j) in enumerate(VOIGT):
        if i>=ndm or j>=ndm:
            continue
        B[row,i::ndm]=G[:,j]
        if i!=j:
            B[row,j::ndm]=G[:,i]
    return B
