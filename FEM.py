#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Simple FE-code for developing material routines
# (optional: penalty contact with rigid body or between deformable bodies,
#  tie constraints = master-slave coupling of nodes)
# The code is written using free accessible python libaries
# (numpy,time,sys,vtk), where vtk is not default installed usually.
# For the output .vtu files are generated which can be viewed using paraview.
#
# The boundary value problem is defined in an input file in (a subset of)
# the Abaqus input format (.inp), see src_FEM/main/read_inp.py and the
# examples in the folder examples.
#
# usage:  python FEM.py <input file> [--output-dir <folder>]
#
# example calls (from the folder containing FEM.py):
#   python FEM.py examples/truss_1d.inp              # 1d truss (T1D2)
#   python FEM.py examples/L_shape_plane_strain.inp  # 2d plane strain (CPE4)
#   python FEM.py examples/beam_3d.inp               # 3d beam (C3D8)
#   python FEM.py examples/contact_truss_1d.inp      # truss vs. rigid wall
#   python FEM.py examples/contact_block_2d.inp      # moving rigid plane
#   python FEM.py examples/contact_indenter_2d.inp   # rigid half circle
#   python FEM.py examples/contact_nts_2d.inp        # node-to-segment
#   python FEM.py examples/tie_2d.inp                # line tie (2d)
#   python FEM.py examples/tie_3d.inp                # surface tie (3d)
#   python FEM.py examples/beam_3d.inp --output-dir beam_results
#   python FEM.py -h                                 # help
#
# in Anaconda-Spyder the input file is given as command line option:
#   Run -->> Configuration per file -->> Command line options:
#   examples/beam_3d.inp
#
# coded by abartels
###############################################################################

# for installation of vtk
#$ conda install -c anaconda vtk

import os
import time
import argparse
import numpy as np

# self defined routines and modules
from src_FEM.main.read_inp import read_inp
from src_FEM.main.get_input import input_data, input_contact
from src_FEM.main.help_functions import scale_factor
from src_FEM.main.assembly import assembly
from src_FEM.main.solve import solve
from src_FEM.main.output_vtk import output_vtk
from src_FEM.main.output_terminal import output_terminal, output_contact, \
    output_tie
from src_FEM.main.tie_constraint import tie_preprocessing, \
    tie_transformation, enforce_tie, tie_forces
from src_FEM.contact.penalty_contact_rigid import contact_rigid
from src_FEM.contact.penalty_contact_nts import contact_nts
from src_FEM.contact.output_rigid_vtk import output_rigid_vtk


# default folder for the .vtu output files
OUTPUT_DIR='results'


def fem(input_file,output_dir=OUTPUT_DIR):

    start_time=time.time()

    ###########################################################################
    # reading input file
    ###########################################################################
    print('Input file: %s \n' %input_file)
    [io_file_name,nparts,nmat,ndf,ndm,nst,nnp,nel,nen,nqp,X1,connectivity,
        material_number,material,
        drlt,drltLoad,neum,neumLoad,b_vec,loadcurve,
        solveparameter,contactparameter,ties]=read_inp(input_file)

    # tie constraints: coupling coefficients of the slave nodes
    # (before input_data, because slave nodes can be adjusted)
    [tie_constr,X1]=tie_preprocessing(ties,X1,ndm,ndf)

    [elements,solveParam,numallDofs,allDofs,numdrltDofs,drltDofs,
        numneumDofs,neumDofs,numfreeDofs,freeDofs] = input_data(nmat,nel,
        nen,ndm,ndf,nst,nnp,
        material,material_number,connectivity,X1,
        drlt,neum,
        solveparameter)

    # tie constraints: transformation u = T u_I (None: no ties)
    tie=tie_transformation(tie_constr,ndf,nnp,drltDofs)

    # contact definition (None: no contact)
    contact=input_contact(ndm,nnp,contactparameter)

    os.makedirs(output_dir,exist_ok=True)
    io_file_name=os.path.join(output_dir,io_file_name)

    solve_time0=time.time()
    print('Preprocessing Time: %12.8fs \n' %(solve_time0-start_time))

    ###########################################################################
    # analysis: loop over load steps
    ###########################################################################

    # displacement vector: [:,0] current, [:,1] last converged step
    u=np.zeros((ndf*nnp,2))

    nsteps=min(solveParam.maxstep,
               int(round(solveParam.stopTime/solveParam.dt)))

    for step in range(1,nsteps+1):
        tot_time=step*solveParam.dt
        load_factor=scale_factor(loadcurve,tot_time)
        print('Load Time: %6.4f   Step: %2i' %(tot_time,step))
        print('Load Factor:',load_factor)

        # rhs: forces due to neumann load fsur
        fsur=np.zeros(ndf*nnp)
        fsur[neumDofs]=neumLoad*load_factor

        # dirichlet boundary: prescribed values for current time
        u[drltDofs,0]=drltLoad*load_factor

        # slave dofs consistent with master dofs: u_s = C u_m
        enforce_tie(u,tie)

        # newton iteration
        rsn=1.0
        iter1=0
        while (rsn>solveParam.tol and iter1<=solveParam.maxiter):

            # assembly of force vectors (internal, volume, dynamic) and
            # stiffness matrix
            s_assembly_time=time.time()
            fint=np.zeros(nnp*ndf)
            fvol=np.zeros(nnp*ndf)
            fdyn=np.zeros(nnp*ndf)
            K=np.zeros((nnp*ndf,nnp*ndf))
            assembly(ndm,ndf,nen,nst,nnp,nel,nqp,elements,b_vec,u,
                     fvol,fdyn,fint,K)

            # penalty contact: contact forces and stiffness
            fcont=np.zeros(nnp*ndf)
            if contact is not None:
                if contact.type=='nts':
                    contact_nts(ndm,ndf,nnp,X1,u,contact,fcont,K)
                else:
                    contact_rigid(ndm,ndf,nnp,X1,u,contact,load_factor,
                                  fcont,K)
            e_assembly_time=time.time()

            # residual and solution of the linearized system
            rsd=np.zeros(ndf*nnp)
            rsd[freeDofs]=fint[freeDofs]+fvol[freeDofs] \
                +fsur[freeDofs]+fdyn[freeDofs]+fcont[freeDofs]

            [rsn,u]=solve(ndf,nnp,iter1,numfreeDofs,freeDofs,
                          solveParam.tol,rsd,K,u,tie)
            e_solving_time=time.time()

            print('Iter.: %2i # Res. 2-norm: %+12.7E '
                  '# Ass. Time: %8.8fs # Sol. Time: %8.8fs'
                  %(iter1,rsn,e_assembly_time-s_assembly_time,
                    e_solving_time-e_assembly_time))
            if contact is not None:
                print('         # active contact nodes: %3i # min. gap: '
                      '%+12.7E' %(contact.nactive,
                                  np.nanmin(np.append(contact.gap,np.inf))))
            iter1+=1

        if rsn>solveParam.tol:
            print('Warning: no convergence within %i iterations'
                  %solveParam.maxiter)

        # update for new time step: displacements and state variables
        u[:,1]=u[:,0]
        for ee in range(nel):
            elements[ee].statVar0=list(elements[ee].statVar)

        # reaction forces: equilibrium at dirichlet dofs
        freac=np.zeros(nnp*ndf)
        freac[drltDofs]=-(fint[drltDofs]+fvol[drltDofs]
                          +fsur[drltDofs]+fdyn[drltDofs]+fcont[drltDofs])

        # tie (constraint) forces on slave and master nodes
        ftie=tie_forces(rsd,tie,nnp*ndf) if tie is not None else None

        solve_time=time.time()
        print('Solution time for %2i. step: %12.8fs'
              %(step,solve_time-solve_time0))
        solve_time0=solve_time

        #######################################################################
        # output: .vtu file and terminal
        #######################################################################
        output_vtk(io_file_name,ndm,ndf,nen,nel,nnp,step,tot_time,
            X1,elements,fsur,fvol,fdyn,freac,u,fcont,ftie)

        output_terminal(ndm,ndf,nnp,X1,u[:,0],fsur+fvol+fdyn+freac+fcont)

        if tie is not None:
            output_tie(ndf,tie,ftie)

        if contact is not None:
            output_rigid_vtk(io_file_name,ndm,step,X1,contact,load_factor)
            output_contact(ndm,ndf,contact,fcont)

        post_time=time.time()
        print('Postprocessing time for %2i. step: %12.8fs \n'
              %(step,post_time-solve_time0))

    print('Total computation Time: %12.8fs' %(time.time()-start_time))

    return u[:,0]


def parse_arguments():
    parser=argparse.ArgumentParser(
        description='Simple FE-code: solves the boundary value problem '
                    'defined in an Abaqus style input file (.inp)',
        epilog='example: python FEM.py examples/beam_3d.inp')
    parser.add_argument('input_file',
        help='input file in Abaqus format (.inp), e.g. examples/beam_3d.inp')
    parser.add_argument('--output-dir',default=OUTPUT_DIR,
        help='folder for the .vtu output files (default: %(default)s)')
    args=parser.parse_args()

    # relative paths are also searched relative to the location of FEM.py
    input_file=args.input_file
    if not os.path.isfile(input_file):
        input_file=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                args.input_file)
    if not os.path.isfile(input_file):
        parser.error('input file %s not found' %args.input_file)
    return (input_file,args.output_dir)


if __name__=='__main__':
    (input_file,output_dir)=parse_arguments()
    fem(input_file,output_dir)
