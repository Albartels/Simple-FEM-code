#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Input example: node-to-segment (NTS) penalty contact between two
# deformable bodies in 2d (plane strain, frictionless, non-matching meshes)
#
#              u_y(t) prescribed, u_x=0
#             /////////////
#             o--o--o--o--o
#             |  |  |  |  |    body 2: elastic block (slave body)
#             o--o--o--o--o    bottom nodes = slave nodes
#                               initial gap g0
#   o-----o-----o-----o-----o-----o   top segments = master surface
#   |     |     |     |     |     |   body 1: elastic foundation
#   o-----o-----o-----o-----o-----o
#   ///////////////////////////////   bottom edge clamped
#
# The master segments are ordered counter clockwise around the master body,
# i.e. along the top edge of the foundation from right to left, such that
# the outward normal (right hand side of n1 -->> n2) points upwards.
# The finer discretized body is chosen as slave body.
#
# contactparameter=[penalty,slave_nodes,'nts',master_segments]
#   see input_contact() in src_FEM/main/get_input.py
#
# coded by abartels
###############################################################################

import numpy as np


def rectangle_mesh(x0,y0,width,height,nelx,nely,node_offset):
    # structured mesh of a rectangle, nodes row by row from the bottom
    xx=np.linspace(x0,x0+width,nelx+1)
    yy=np.linspace(y0,y0+height,nely+1)
    X=np.array([[x,y] for y in yy for x in xx])
    conn=[]
    for jj in range(nely):
        for ii in range(nelx):
            n1=node_offset+jj*(nelx+1)+ii+1
            conn.append([n1,n1+1,n1+nelx+2,n1+nelx+1])
    # node numbers of bottom and top edge (from left to right)
    bottom=[node_offset+ii+1 for ii in range(nelx+1)]
    top=[node_offset+nely*(nelx+1)+ii+1 for ii in range(nelx+1)]
    return (X,conn,bottom,top)


def input_contact_nts_2d():
    name='contact_nts_2d_'
    #self defined variables
    nmat=2; ndf=2; nparts=2; nst=10; nqp=4;

    # body 1: foundation (master body)
    (X_1,conn_1,bottom_1,top_1)=rectangle_mesh(0.0,0.0,3.0,1.0,12,4,0)
    # body 2: block on top (slave body), initial gap g0, non-matching mesh
    g0=0.01
    (X_2,conn_2,bottom_2,top_2)=rectangle_mesh(1.0,1.0+g0,1.0,0.5,7,3,
                                               len(X_1))

    X1=np.concatenate([X_1,X_2])
    [nnp,ndm]=np.shape(X1)
    connectivity=np.array(conn_1+conn_2)
    [nel,nen]=np.shape(connectivity)
    material_number=[1]*len(conn_1)+[2]*len(conn_2)

    # defining material parameter
    material=[[0 for i in range(4)] for j in range(nmat)]
    material[0][0]=1 # material 1: foundation
    material[0][1]=1 # element type: linear elastic 2d/3d
    material[0][2:4]=[1000,0.3]
    material[1][0]=2 # material 2: block
    material[1][1]=1
    material[1][2:4]=[2000,0.3]

    # dirichlet boundary conditons (node,LC,DOF):
    # foundation bottom clamped, block top: u_x=0, u_y prescribed
    drlt=[[nn,0,dof] for nn in bottom_1 for dof in [1,2]]
    drltLoad=[0.0]*len(drlt)
    for nn in top_2:
        drlt+=[[nn,0,1],[nn,0,2]]
        drltLoad+=[0.0,-0.06]
    drlt=np.array(drlt).astype(int)
    drltLoad=np.array(drltLoad)

    # neumann boundary conditions: none (dummy entry with zero load)
    neum=np.zeros([1,3]).astype(int)
    neum[0]=[nnp,0,1]
    neumLoad=np.zeros(1)

    # body force vector
    b_vec=np.zeros(2)

    # load curve: linear increase (first row time, second row factor)
    loadcurve=np.array([[0.0,2.0],[0.0,2.0]])

    # solution properties
    dt=0.1
    stopTime=1.0
    maxiter=20
    maxstep=10
    tol=10e-8

    solveparameter=[dt,stopTime,maxiter,maxstep,tol]

    # contact: slave nodes = bottom of block,
    # master segments = top of foundation, counter clockwise (right to left)
    penalty=1.0e5
    slave_nodes=bottom_2
    master_segments=[[top_1[ii+1],top_1[ii]] for ii in range(len(top_1)-1)]
    master_segments.reverse()
    contactparameter=[penalty,slave_nodes,'nts',master_segments]

    return (name,nparts,nmat,ndf,ndm,nst,nnp,nel,nen,nqp,X1,connectivity,
            material_number,material,
            drlt,drltLoad,neum,neumLoad,b_vec,loadcurve,
            solveparameter,contactparameter)
