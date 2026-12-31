#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# The function gaussintegrationdata() defines the Gauss points in the local 
# coordinates q and the weighting factors w for the element integration.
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


def gaussintegrationdata(ndm,nqp):
    
    # initialization of weighting factors and Gauss points
    w=np.zeros(nqp)
    q=np.zeros((nqp,ndm))
    
    if ndm==1:
        if nqp==1:
            w[0]=2.0
            q[0][0]=0.0
        else:
            sys.exit('so far no further implementation for 1D elements')
    elif ndm==2:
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
            sys.exit('2D error: so far no implementation for nqp:',str(nqp))
    elif ndm==3:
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
            sys.exit('so far no further implementation for 3D elements')
    else:
        sys.exit('fatal error ndm:',str(ndm))
    
    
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


def shape_function(ndm,nen,xi):
    # shape functions and derivatives w.r.t. the local coordinates at one or
    # several points; the only definition for elements, contact and tie
    #   N_a = prod_i 1/2 (1 + xi_ai xi_i)     (xi_a: corner a)
    # input:  xi   (...,ndm)      local coordinates, real or complex
    #                             (complex step derivatives)
    # output: shp  (...,nen)      N_a
    #         dshp (...,nen,ndm)  dN_a/dxi_i
    # e.g. Gauss points q (nqp,ndm) -->> shp[q,a], dshp[q,a,i]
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
