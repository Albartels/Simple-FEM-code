#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Simple FE-code for developing material routines (without contact)
# The code is written using free accessible python libaries
# (numpy,time,sys,vtk), where vtk is not default installed usually.
# For the output .vtu files are generated which can be viewed using paraview.
#
# The boundary value problem is defined in an input file in (a subset of)
# the Abaqus input format (.inp), see src_FEM/main/read_inp.py and the
# examples in the folder examples.
#
# usage:  python FEM.py [input file]
#         without argument the input file INPUT_FILE (see below) is used
#
# coded by abartels
###############################################################################

# for installation of vtk
#$ conda install -c anaconda vtk

import os
import sys
import time
import numpy as np

# self defined routines and modules
from src_FEM.main.read_inp import read_inp
from src_FEM.main.get_input import input_data
from src_FEM.main.help_functions import scale_factor
from src_FEM.main.assembly import assembly
from src_FEM.main.solve import solve
from src_FEM.main.output_vtk import output_vtk
from src_FEM.main.output_terminal import output_terminal


###############################################################################
# input file (used if no input file is given as command line argument)
#   examples/truss_1d.inp              1d truss, 2-node truss elements
#   examples/L_shape_plane_strain.inp  3 element test, plane strain, 4 nodes
#   examples/beam_3d.inp               3d beam, 8-node hexahedral elements
###############################################################################
INPUT_FILE='examples/beam_3d.inp'

# folder for the .vtu output files
OUTPUT_DIR='results'


def fem(input_file):

    start_time=time.time()

    ###########################################################################
    # reading input file
    ###########################################################################
    print('Input file: %s \n' %input_file)
    [io_file_name,nparts,nmat,ndf,ndm,nst,nnp,nel,nen,nqp,X1,connectivity,
        material_number,material,
        drlt,drltLoad,neum,neumLoad,b_vec,loadcurve,
        solveparameter,contactparameter]=read_inp(input_file)

    if contactparameter is not None:
        sys.exit('Error: contact is not implemented in this version')

    [elements,solveParam,numallDofs,allDofs,numdrltDofs,drltDofs,
        numneumDofs,neumDofs,numfreeDofs,freeDofs] = input_data(nmat,nel,
        nen,ndm,ndf,nst,nnp,
        material,material_number,connectivity,X1,
        drlt,neum,
        solveparameter)

    os.makedirs(OUTPUT_DIR,exist_ok=True)
    io_file_name=os.path.join(OUTPUT_DIR,io_file_name)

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
            e_assembly_time=time.time()

            # residual and solution of the linearized system
            rsd=np.zeros(ndf*nnp)
            rsd[freeDofs]=fint[freeDofs]+fvol[freeDofs] \
                +fsur[freeDofs]+fdyn[freeDofs]

            [rsn,u]=solve(ndf,nnp,iter1,numfreeDofs,freeDofs,
                          solveParam.tol,rsd,K,u)
            e_solving_time=time.time()

            print('Iter.: %2i # Res. 2-norm: %+12.7E '
                  '# Ass. Time: %8.8fs # Sol. Time: %8.8fs'
                  %(iter1,rsn,e_assembly_time-s_assembly_time,
                    e_solving_time-e_assembly_time))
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
                          +fsur[drltDofs]+fdyn[drltDofs])

        solve_time=time.time()
        print('Solution time for %2i. step: %12.8fs'
              %(step,solve_time-solve_time0))
        solve_time0=solve_time

        #######################################################################
        # output: .vtu file and terminal
        #######################################################################
        output_vtk(io_file_name,ndm,ndf,nen,nel,nnp,step,tot_time,
            X1,elements,fsur,fvol,fdyn,freac,u)

        output_terminal(ndm,ndf,nnp,X1,u[:,0],fsur+fvol+fdyn+freac)

        post_time=time.time()
        print('Postprocessing time for %2i. step: %12.8fs \n'
              %(step,post_time-solve_time0))

    print('Total computation Time: %12.8fs' %(time.time()-start_time))

    return u[:,0]


if __name__=='__main__':
    input_file=sys.argv[1] if len(sys.argv)>1 else INPUT_FILE
    # relative paths are also searched relative to the location of FEM.py
    if not os.path.isfile(input_file):
        input_file=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                input_file)
    fem(input_file)
