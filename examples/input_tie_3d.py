#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Input example: tie of surfaces in 3d (8-noded hexahedral elements)
#
# Two independently meshed blocks with non-matching nodes at the interface
# z = 1 are coupled with a surface tie constraint (master-slave coupling):
#   - lower block [0,1]x[0,1]x[0,1]: 3x3x2 elements (fine)   -> slave nodes
#   - upper block [0,1]x[0,1]x[1,2]: 2x2x2 elements (coarse) -> master surface
#
# Loading: uniform tension p on the top surface, bottom surface supported in
# z-direction, rigid body motions in x,y suppressed at two nodes. The exact
# solution is a homogeneous stress state sigma_zz = p (patch test).
#
# The output variables are identical to the other examples (see
# input_beam.py), additionally:
# ties: list of tie definitions (see src_FEM/main/tie_constraint.py)
#
# coded by abartels
###############################################################################

import numpy as np

from src_FEM.main.structured_mesh import block_3d


def input_tie_3d():
    name='tie_3d_'
    #self defined variables
    nmat=1; ndf=3; nparts=2; nst=10; nqp=8;

    # mesh: two independent blocks
    nx_l=3; ny_l=3; nz_l=2   # lower block (slave side)
    nx_u=2; ny_u=2; nz_u=2   # upper block (master side)
    X_l,conn_l,node_l=block_3d(0.0,1.0,0.0,1.0,0.0,1.0,nx_l,ny_l,nz_l)
    X_u,conn_u,node_u=block_3d(0.0,1.0,0.0,1.0,1.0,2.0,nx_u,ny_u,nz_u,
                               node_offset=np.shape(X_l)[0])

    #coordinates
    X1=np.vstack([X_l,X_u])
    [nnp,ndm]=np.shape(X1)

    #connectivity
    connectivity=np.vstack([conn_l,conn_u])
    [nel,nen]=np.shape(connectivity)
    material_number=[1]*nel

    # defining material parameter
    material=[[0 for i in range(4)] for j in range(nmat)]
    material[0][0]=1 # material 1
    material[0][1]=1
    material[0][2:4]=[1000,0.3]

    # tie constraint: surface tie at the interface z=1
    # master: bottom faces of the upper block (4-noded),
    # slave: top faces of the lower block (4-noded)
    # formulation: 'surface_to_surface' (mortar, passes the patch test) or
    #              'node_to_surface' (point-wise projection of slave nodes)
    ties=[{'name':'interface',
           'type':'surface',
           'formulation':'surface_to_surface',
           'master':[[node_u(i,j,0),node_u(i+1,j,0),
                      node_u(i+1,j+1,0),node_u(i,j+1,0)]
                     for j in range(ny_u) for i in range(nx_u)],
           'slave':[[node_l(i,j,nz_l),node_l(i+1,j,nz_l),
                     node_l(i+1,j+1,nz_l),node_l(i,j+1,nz_l)]
                    for j in range(ny_l) for i in range(nx_l)],
           'position_tolerance':None,  # default: 5% of master face diagonal
           'adjust':False,             # move slave nodes onto master surface
           'dofs':None}]               # None: all dofs are tied

    # dirichlet boundary conditons
    # drlt: node,LC,DOF
    drlt=[[node_l(i,j,0),0,3] for j in range(ny_l+1) for i in range(nx_l+1)]
    drlt.append([node_l(0,0,0),0,1])     # suppress rigid body motion
    drlt.append([node_l(0,0,0),0,2])
    drlt.append([node_l(nx_l,0,0),0,2])
    drlt=np.array(drlt).astype(int)
    drltLoad=np.zeros(len(drlt))

    # neumann boundary conditions: uniform tension p on top surface
    # consistent nodal forces p*A/4 per face and node
    p=10.0
    A=(1.0/nx_u)*(1.0/ny_u)
    fnode=np.zeros((nx_u+1,ny_u+1))
    for j in range(ny_u):
        for i in range(nx_u):
            fnode[i:i+2,j:j+2]+=0.25*p*A
    neum=np.array([[node_u(i,j,nz_u),0,3] for j in range(ny_u+1)
                   for i in range(nx_u+1)]).astype(int)
    neumLoad=np.array([fnode[i,j] for j in range(ny_u+1)
                       for i in range(nx_u+1)])

    # body force vector
    b_vec=np.zeros(3)

    # load curve
    loadcurve=np.array([[0.0,2.0],[0.0,2.0]]) # first row time, second row value

    # solution properties
    dt=0.5
    stopTime=1
    maxiter=5
    maxstep=2
    tol=10e-8

    solveparameter=[dt,stopTime,maxiter,maxstep,tol]

    return (name,nparts,nmat,ndf,ndm,nst,nnp,nel,nen,nqp,X1,connectivity,
            material_number,material,
            drlt,drltLoad,neum,neumLoad,b_vec,loadcurve,
            solveparameter,ties)
