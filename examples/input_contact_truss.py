#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Input example: 1d truss pressed against a rigid wall (penalty contact)
#
#   |>o---o---o---o---o---o  -->F     | rigid wall
#     x=0                 x=L   gap g0 |
#
# The truss (length L, EA) is clamped at x=0, the end node is loaded by a
# force F(t). After closing the initial gap g0 the end node gets in contact
# with the rigid wall. Analytical solution of the end displacement:
#   F*L/EA <= g0 :  u_end = F*L/EA                       (no contact)
#   F*L/EA >  g0 :  u_end = (F+eps*g0)/(EA/L+eps)         (penalty contact)
#   for eps -->> infinity u_end -->> g0 (exact constraint)
#
# Input is identical to the other examples, additionally (see also
# input_contact() in src_FEM/main/get_input.py):
# contactparameter=[penalty,slave_nodes,'plane',X_R,normal,u_R]
#   penalty    : penalty parameter eps
#   slave_nodes: list of nodes which can get in contact with the rigid body
#   X_R        : point on the rigid surface (reference configuration)
#   normal     : outward normal of rigid body (pointing to deformable body)
#   u_R        : translation of the rigid body, scaled with the load curve
#
# coded by abartels
###############################################################################

import numpy as np

def input_contact_truss():
    name='contact_truss_'
    #self defined variables
    nmat=1; ndf=1; nparts=1; nst=2; nqp=1;

    #coordinates
    el=5
    L=10.0
    X1=np.linspace(0,L,el+1).reshape([el+1,1])
    (nnp,ndm)=np.shape(X1)

    #connectivity
    connectivity=np.array([[ii,ii+1] for ii in range(1,el+1)])
    [nel,nen]=np.shape(connectivity)
    material_number=[1]*nel

    # defining material parameter
    material=[[0 for i in range(4)] for j in range(nmat)]
    material[0][0]=1 # material 1
    material[0][1]=2 # element type: 1d truss
    material[0][2:4]=[1000,0.5] # e-modul and cross section

    # dirichlet boundary conditons: node,LC,DOF
    drlt=np.zeros([1,3]).astype(int)
    drlt[0]=[1,0,1]
    drltLoad=np.zeros(1)

    # neumann boundary conditions: node,LC,DOF
    neum=np.zeros([1,3]).astype(int)
    neumLoad=np.zeros(1)
    neum[0]=[nnp,0,1]
    neumLoad[0]=100.0

    # body force vector
    b_vec=np.zeros(1)

    # load curve: linear increase (first row time, second row factor)
    loadcurve=np.array([[0.0,2.0],[0.0,2.0]])

    # solution properties
    dt=0.1
    stopTime=1.0
    maxiter=10
    maxstep=10
    tol=10e-8

    solveparameter=[dt,stopTime,maxiter,maxstep,tol]

    # contact with rigid wall at x=L+g0, normal of the wall points in -x
    g0=0.5
    penalty=1.0e5
    slave_nodes=[nnp]
    X_R=[L+g0]
    normal=[-1.0]
    u_R=[0.0]           # wall is fixed
    contactparameter=[penalty,slave_nodes,'plane',X_R,normal,u_R]

    return (name,nparts,nmat,ndf,ndm,nst,nnp,nel,nen,nqp,X1,connectivity,
            material_number,material,
            drlt,drltLoad,neum,neumLoad,b_vec,loadcurve,
            solveparameter,contactparameter)
