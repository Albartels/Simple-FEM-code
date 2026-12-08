#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Input example: tie of lines in 2d (plane strain, 4-noded elements)
#
# Two independently meshed blocks with non-matching nodes at the interface
# y = 1 are coupled with a tie constraint (master-slave coupling):
#   - lower block [0,2]x[0,1]: 4x2 elements (fine)   -> slave nodes
#   - upper block [0,2]x[1,2]: 3x2 elements (coarse) -> master line
# The coarser mesh should be the master (as in Abaqus).
#
# Loading: uniform tension p on the top edge, bottom edge supported in
# y-direction, node 1 fixed in x-direction. The exact solution is a
# homogeneous stress state sigma_yy = p (patch test), which is reproduced
# exactly by the surface-to-surface (mortar) tie, although the meshes do not
# match.
#
# The output variables are identical to the other examples (see
# input_3el_plane_strain.py), additionally:
# ties: list of tie definitions (see src_FEM/main/tie_constraint.py)
#
# coded by abartels
###############################################################################

import numpy as np

from src_FEM.main.structured_mesh import block_2d


def input_tie_2d():
    name='tie_2d_'
    #self defined variables
    nmat=1; ndf=2; nparts=2; nst=10; nqp=4;

    # mesh: two independent blocks
    nx_l=4; ny_l=2   # lower block (slave side)
    nx_u=3; ny_u=2   # upper block (master side)
    X_l,conn_l,node_l=block_2d(0.0,2.0,0.0,1.0,nx_l,ny_l)
    X_u,conn_u,node_u=block_2d(0.0,2.0,1.0,2.0,nx_u,ny_u,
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

    # tie constraint: line tie at the interface y=1
    # master: segments of the upper block, slave: segments of the lower block
    # formulation: 'surface_to_surface' (mortar, passes the patch test) or
    #              'node_to_surface' (point-wise projection of slave nodes,
    #              small error for non-matching meshes)
    ties=[{'name':'interface',
           'type':'line',
           'formulation':'surface_to_surface',
           'master':[[node_u(i,0),node_u(i+1,0)] for i in range(nx_u)],
           'slave':[[node_l(i,ny_l),node_l(i+1,ny_l)] for i in range(nx_l)],
           'position_tolerance':None,  # default: 5% of master segment length
           'adjust':False,             # move slave nodes onto master line
           'dofs':None}]               # None: all dofs are tied

    # dirichlet boundary conditons
    # drlt: node,LC,DOF
    drlt=[[node_l(i,0),0,2] for i in range(nx_l+1)]  # bottom: u_y=0
    drlt.append([node_l(0,0),0,1])                   # node 1: u_x=0
    drlt=np.array(drlt).astype(int)
    drltLoad=np.zeros(len(drlt)) # float type

    # neumann boundary conditions: uniform tension p on top edge
    # consistent nodal forces p*h/2 per edge and node
    p=10.0
    h=2.0/nx_u
    fnode=np.zeros(nx_u+1)
    for i in range(nx_u):
        fnode[i]+=0.5*p*h
        fnode[i+1]+=0.5*p*h
    neum=np.array([[node_u(i,ny_u),0,2] for i in range(nx_u+1)]).astype(int)
    neumLoad=fnode

    # body force vector
    b_vec=np.zeros(2)

    # load curve
    loadcurve=np.array([[0.0,2.0],[0.0,2.0]]) # first row time, second row value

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
