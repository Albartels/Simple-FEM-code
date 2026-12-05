#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Input example: rigid half circle (indenter) pressed into an elastic
# rectangular block (plane strain, penalty contact, frictionless)
#
#                  ___
#                 /   \       rigid half circle (radius R), flat side on top
#                 \___/       moves downwards by u_R(t), initial gap g0
#   o---o---o---o---o---o---o   top nodes = contact slave nodes
#   |   |   |   |   |   |   |
#   o---o---o---o---o---o---o
#   |   |   |   |   |   |   |
#   o---o---o---o---o---o---o
#   /////////////////////////   bottom edge clamped
#
# The indenter is described by its center and radius. Only the lower half
# of the circle (half=[0,-1]) is a contact surface.
#
# contactparameter=[penalty,slave_nodes,'circle',center,radius,u_R,half]
#   see input_contact() in src_FEM/main/get_input.py
#
# coded by abartels
###############################################################################

import numpy as np

def input_contact_indenter_2d():
    name='contact_indenter_2d_'
    #self defined variables
    nmat=1; ndf=2; nparts=1; nst=10; nqp=4;

    # block geometry and discretization
    width=4.0; height=2.0
    nelx=40; nely=10
    xx=np.linspace(0.0,width,nelx+1)
    yy=np.linspace(0.0,height,nely+1)

    #coordinates: row by row starting at the bottom
    X1=np.array([[x,y] for y in yy for x in xx])
    [nnp,ndm]=np.shape(X1)

    #connectivity (counter clockwise)
    connectivity=[]
    for jj in range(nely):
        for ii in range(nelx):
            n1=jj*(nelx+1)+ii+1
            connectivity.append([n1,n1+1,n1+nelx+2,n1+nelx+1])
    connectivity=np.array(connectivity)
    [nel,nen]=np.shape(connectivity)
    material_number=[1]*nel

    # defining material parameter
    material=[[0 for i in range(4)] for j in range(nmat)]
    material[0][0]=1 # material 1
    material[0][1]=1 # element type: linear elastic 2d/3d
    material[0][2:4]=[1000,0.3]

    # dirichlet boundary conditons: bottom edge clamped (node,LC,DOF)
    bottom_nodes=[ii+1 for ii in range(nelx+1)]
    drlt=np.array([[nn,0,dof] for nn in bottom_nodes for dof in [1,2]]).astype(int)
    drltLoad=np.zeros(len(drlt))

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

    # contact: rigid half circle above the block, moving downwards
    R=1.0
    g0=0.02
    penalty=1.0e5
    slave_nodes=[nely*(nelx+1)+ii+1 for ii in range(nelx+1)]   # top nodes
    center=[0.5*width,height+R+g0]
    u_R=[0.0,-0.2]
    half=[0.0,-1.0]        # lower half of circle is contact surface
    contactparameter=[penalty,slave_nodes,'circle',center,R,u_R,half]

    return (name,nparts,nmat,ndf,ndm,nst,nnp,nel,nen,nqp,X1,connectivity,
            material_number,material,
            drlt,drltLoad,neum,neumLoad,b_vec,loadcurve,
            solveparameter,contactparameter)
