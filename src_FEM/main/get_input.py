#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# In this function the input data is sorted. Imported for the structs module
# the structs solveParam, mat and elements are filled. 
#
# coded by abartels
###############################################################################

from src_FEM.main.structs import *
from src_FEM.main.help_functions import local_dof
import sys
import numpy as np

def input_data(nmat,nel,nen,ndm,ndf,nst,nqp,nnp,
        material,material_number,connectivity,X1,
        drlt,neum,
        solveparameter,rotdofs=None):
    # rotdofs: additional rotational dofs of coupling reference nodes
    #          {(node, abaqus dof): global dof index}, see
    #          coupling_constraint.py (None: no additional dofs)
    
    # nen,nst,nqp: number of nodes, state variables and Gauss points, lists
    #              with one entry per element

    # include solveparameter
    solveParam=solve_param()
    solveParam.dt=solveparameter[0]
    solveParam.stopTime=solveparameter[1]
    solveParam.maxstep=solveparameter[3]
    solveParam.maxiter=solveparameter[2]
    solveParam.tol=solveparameter[4]
    # automatic incrementation (cutback), see read_inp.py (*STATIC)
    solveParam.dt_min=solveparameter[5] if len(solveparameter)>5 \
        else solveParam.dt
    solveParam.dt_max=solveparameter[6] if len(solveparameter)>6 \
        else solveParam.dt
    solveParam.direct=solveparameter[7] if len(solveparameter)>7 else True

    # filling material parameter to mat
    mat=[mat_param() for i in range(nmat)]

    for m in range(nmat):
        mat[m].Mat_number=material[m][0]
        mat[m].Element_type=material[m][1]
        mat[m].Parameter=material[m][2:]
    


    # multiplying element class
    elements=[element() for i in range(nel)]

    # filling elements as struct with connectivity, elements dof's, 
    # stateVar, statVar0
    for e in range(nel):
        elements[e].mat=mat[material_number[e]-1]
        #
        nene=nen[e]
        elements[e].nen=nene
        elements[e].nst=nst[e]
        elements[e].nqp=nqp[e]
        elements[e].cn=[0]*nene
        for ii in range(nene):
            elements[e].cn[ii]=connectivity[e][ii]
            #
        elements[e].edof=[[0 for i in range(nene)] for j in range(ndf)]
        for ii in range(nene):
            for jj in range(ndf):
                elements[e].edof[jj][ii]=ndf*connectivity[e][ii]+jj-ndf

        # coordinates
        elements[e].Xe= [[0 for i in range(nene)] for j in range(ndm)]    
        for ii in range(nene):
            for jj in range(ndm):
                elements[e].Xe[jj][ii]=X1[connectivity[e][ii]-1][jj]
                    #
        # initializing state variables
        elements[e].statVar=[0 for i in range(nst[e])]
        elements[e].statVar0=[0 for i in range(nst[e])] 
    
    # define vector with all dofs
    if rotdofs is None:
        rotdofs={}
    numallDofs=nnp*ndf+len(rotdofs)
    allDofs=list(range(numallDofs))

    def gdof(node,dof):
        ld=local_dof(dof,ndm,ndf)
        if ld is not None:
            return (node-1)*ndf+ld
        if (node,dof) in rotdofs:
            return rotdofs[(node,dof)]
        sys.exit('Error: dof %i of node %i does not exist' %(dof,node))

    numdrltDofs=len(drlt)
    drltDofs=[0]*numdrltDofs
    for ii in range(numdrltDofs):
        drltDofs[ii]=gdof(drlt[ii][0],drlt[ii][2])
      
    numneumDofs=len(neum)
    neumDofs=[0]*numneumDofs
    for ii in range(numneumDofs):
        neumDofs[ii]=gdof(neum[ii][0],neum[ii][2])
            
    
    numfreeDofs=numallDofs-numdrltDofs
    freeDofs=list(set(allDofs)-set(drltDofs))
    
    
    return (elements,solveParam,numallDofs,allDofs,numdrltDofs,drltDofs,
            numneumDofs,neumDofs,numfreeDofs,freeDofs)



###############################################################################
# Sorting the contact input into the struct contact_param.
# contactparameter=[penalty,slave_nodes,type,...] with
#   penalty    : penalty parameter eps
#   slave_nodes: list of node numbers (starting at 1) which can get in contact
#   type       : contact type (rigid body or node-to-segment), followed by
#                its geometry:
#
#   'plane' : [penalty,slave_nodes,'plane',X_R,normal,u_R]
#       X_R    : point on the rigid surface (reference configuration)
#       normal : outward normal of rigid body (pointing to deformable body)
#       u_R    : rigid body translation, scaled with the load curve
#
#   'circle': [penalty,slave_nodes,'circle',center,radius,u_R,half]
#       (2d: circle, 3d: sphere)
#       center : center of the circle (reference configuration)
#       radius : radius of the circle
#       u_R    : rigid body translation, scaled with the load curve
#       half   : optional direction vector d: only the half circle with
#                (x-center).d>=0 is a contact surface (None: full circle)
#
#   'nts'   : [penalty,slave_nodes,'nts',master_segments]
#       node-to-segment contact between deformable bodies (2d), node-to-
#       surface contact (3d)
#       master_segments: 2d: list of node pairs [n1,n2] (node numbers
#                starting at 1) describing the master surface, ordered
#                counter clockwise around the master body (outward normal
#                on the right hand side of n1 -->> n2); 3d: faces
#                [n1,n2,n3,n4] with outward normal (x3-x1)x(x4-x2)
#
#   'mortar': [penalty,slave_nodes,'mortar',master_faces,slave_faces]
#       surface-to-surface (mortar) contact between deformable bodies (3d),
#       faces [n1,n2,n3,n4] with outward normal (x3-x1)x(x4-x2)
#
# If no contact is defined (contactparameter=None), None is returned.
#
# friction: None (frictionless) or {'mu':mu,'penalty':eps_T} (Coulomb
# friction, eps_T=None: eps_T=eps, see src_FEM/contact/friction.py),
# optional 'heat':{'eta':..,'beta':..,'conductance':h_c,'area':[..]} (area per
# slave node): heat of the contact surfaces, see src_FEM/contact/contact_heat.py
###############################################################################

def input_contact(ndm,nnp,contactparameter,friction=None):

    if contactparameter is None:
        return None

    contact=contact_param()
    contact.penalty=float(contactparameter[0])
    contact.slave_nodes=[int(nn) for nn in contactparameter[1]]
    contact.type=contactparameter[2]

    if contact.type=='plane':
        contact.X_R=np.array(contactparameter[3],dtype=float).reshape(ndm)
        normal=np.array(contactparameter[4],dtype=float).reshape(ndm)
        contact.normal=normal/np.linalg.norm(normal)
        contact.u_R=np.array(contactparameter[5],dtype=float).reshape(ndm)
    elif contact.type=='circle':
        if ndm<2:
            sys.exit('Error: rigid circle requires ndm>=2')
        contact.X_R=np.array(contactparameter[3],dtype=float).reshape(ndm)
        contact.radius=float(contactparameter[4])
        contact.u_R=np.array(contactparameter[5],dtype=float).reshape(ndm)
        half=contactparameter[6] if len(contactparameter)>6 else None
        if half is None:
            contact.half=None
        else:
            half=np.array(half,dtype=float).reshape(ndm)
            contact.half=half/np.linalg.norm(half)
        if contact.radius<=0.0:
            sys.exit('Error: radius of rigid circle has to be positive')
    elif contact.type=='nts':
        if ndm not in [2,3]:
            sys.exit('Error: node-to-segment contact only implemented in 2d '
                     'and 3d')
        contact.master_segments=[[int(nn) for nn in seg]
                                 for seg in contactparameter[3]]
        for seg in contact.master_segments:
            if len(seg) not in ([2] if ndm==2 else [3,4]):
                sys.exit('Error: master segments need %s nodes in %id'
                         %('2' if ndm==2 else '3 or 4',ndm))
            for nn in seg:
                if nn<1 or nn>nnp:
                    sys.exit('Error: master node %i does not exist' %nn)
        contact.segment=np.zeros(len(contact.slave_nodes),dtype=int)
    elif contact.type=='mortar':
        if ndm!=3:
            sys.exit('Error: surface-to-surface contact only implemented in '
                     '3d')
        contact.master_segments=[[int(nn) for nn in f]
                                 for f in contactparameter[3]]
        contact.slave_faces=[[int(nn) for nn in f]
                             for f in contactparameter[4]]
        for f in contact.master_segments+contact.slave_faces:
            if len(f) not in [3,4,6]:
                sys.exit('Error: surface-to-surface contact needs faces with '
                         '3, 4 or 6 nodes')
            for nn in f:
                if nn<1 or nn>nnp:
                    sys.exit('Error: contact node %i does not exist' %nn)
        contact.segment=np.zeros(len(contact.slave_nodes),dtype=int)
    else:
        sys.exit('Error: contact type %s not defined' %contact.type)

    if contact.penalty<=0.0:
        sys.exit('Error: penalty parameter has to be positive')
    for nn in contact.slave_nodes:
        if nn<1 or nn>nnp:
            sys.exit('Error: contact slave node %i does not exist' %nn)

    # initialize output quantities
    contact.gap=np.zeros(len(contact.slave_nodes))
    contact.nactive=0

    # Coulomb friction: friction coefficient, tangential penalty, history
    # (anchor point per slave node, None: not in contact) and load factor
    # of the last converged increment
    contact.mu=0.0
    contact.eps_T=contact.penalty
    if friction is not None:
        contact.mu=float(friction['mu'])
        if friction.get('penalty') is not None:
            contact.eps_T=float(friction['penalty'])
        if contact.mu<0.0:
            sys.exit('Error: friction coefficient has to be >= 0')
        if contact.eps_T<=0.0:
            sys.exit('Error: tangential penalty has to be positive')
    # thermomechanical models: frictional heat and heat transfer (None:
    # insulated), accumulated dissipated work of the slave nodes
    contact.heat=None if friction is None else friction.get('heat')
    contact.friction_work=np.zeros(len(contact.slave_nodes))
    contact.hist=[None]*len(contact.slave_nodes)
    contact.hist_trial=[None]*len(contact.slave_nodes)
    contact.lambda_n=0.0
    contact.slipdir=[None]*len(contact.slave_nodes)

    return contact
