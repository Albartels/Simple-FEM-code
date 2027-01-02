#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Solving the linearized system of equations deleting the dirichlet related
# dofs. Solving the Dofs of free nodes.
# K is a sparse scipy matrix (CSR, see sparse_matrix.py): direct sparse LU
# decomposition, works also for the nonsymmetric stiffness matrices of
# friction. A dense numpy matrix K is still accepted (numpy.linalg.solve).
#
# Sparse solvers (see configure_solver):
#   superlu: SuperLU (scipy.sparse.linalg.splu), one core
#   pardiso: PARDISO of the Intel MKL (module pypardiso, optional), several
#            cores, much faster for large 3d models, only for x86 processors
#   auto:    pardiso if pypardiso is installed, otherwise superlu (default)
# PARDISO replaces too small pivots instead of reporting a singular matrix. In
# this case (and for an inaccurate solution) the system is solved again with
# SuperLU: singular systems are detected in the same way with both solvers.
#
# Optional: constraints (ties, couplings). The dependent dofs are
# eliminated with the transformation du = TF du_F (see tie_constraint.py):
#       (TF^T K TF) du_F = TF^T rsd
#
# coded by abartels
###############################################################################

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import os
import sys


# limit of the estimated condition number (diagonally scaled matrix) for the
# warning of a nearly singular system
COND_LIMIT=1.0e12


# largest relative residual of a PARDISO solution
PARDISO_RES=1.0e-8

# used sparse solver ('superlu' or 'pardiso'), see configure_solver()
SOLVER={'name':'superlu','pardiso':None,'cores':None}


def configure_solver(name=None,cores=None):
    # selection of the sparse solver, name: auto, superlu or pardiso
    # (None: environment variable FEM_SOLVER, default auto)
    # cores: number of cores of PARDISO (None: default of the MKL, all cores
    # or the environment variables MKL_NUM_THREADS, OMP_NUM_THREADS)
    # returns a text for the output
    if name is None:
        name=os.environ.get('FEM_SOLVER','auto')
    name=name.lower()
    if name not in ['auto','superlu','pardiso']:
        sys.exit('Error: solver %s not available (auto, superlu, pardiso)'
                 %name)
    if cores is not None and cores<1:
        sys.exit('Error: the number of cores has to be at least 1')
    SOLVER['name']='superlu'
    if name!='superlu':
        try:
            if SOLVER['pardiso'] is None:
                # one instance for all calls (several instances can crash)
                import pypardiso
                SOLVER['pardiso']=pypardiso.PyPardisoSolver()
                SOLVER['cores']=SOLVER['pardiso'].libmkl.MKL_Get_Max_Threads()
            SOLVER['name']='pardiso'
        except (ImportError,OSError) as err:
            if name=='pardiso':
                sys.exit('Error: PARDISO is not available (%s), installation: '
                         'pip install pypardiso' %err)
    if SOLVER['name']=='superlu':
        if cores is not None and cores>1:
            print('Warning: SuperLU uses only one core, for several cores '
                  'install PARDISO (pip install pypardiso)')
        return 'SuperLU (1 core)'
    mkl=SOLVER['pardiso'].libmkl
    # default of the MKL: resets the value of an earlier call
    mkl.MKL_Set_Num_Threads(SOLVER['cores'] if cores is None else cores)
    n=mkl.MKL_Get_Max_Threads()
    return 'PARDISO (%i core%s)' %(n,'' if n==1 else 's')


def solve_pardiso(K,rhs):
    # solution with PARDISO, None: failed, singular or inaccurate
    solver=SOLVER['pardiso']
    K=sp.csr_matrix(K)
    try:
        sol=solver.solve(K,np.asfortranarray(rhs))
        # iparm(14): number of replaced pivots
        perturbed=solver.get_iparm(14)
    except Exception as err:
        # PyPardisoError (error code of PARDISO), empty rows, ...
        print('Warning: PARDISO failed (%s), SuperLU is used' %err)
        return None
    finally:
        solver.free_memory()
    if perturbed>0 or not np.all(np.isfinite(sol)):
        return None
    res=np.linalg.norm(K@sol-rhs,axis=0)
    if np.any(res>PARDISO_RES*np.linalg.norm(rhs,axis=0)):
        return None
    return sol


def solve_sparse(K,rhs):
    if SOLVER['name']=='pardiso':
        sol=solve_pardiso(K,rhs)
        if sol is not None:
            return sol
    # default column order (COLAMD): with pivoting much faster than
    # MMD_AT_PLUS_A for large 3d models
    return spla.splu(sp.csc_matrix(K)).solve(rhs)


def check_and_solve(KFF,rsdF,dofs,name):
    # solve KFF duF = rsdF with readable error messages for dofs without
    # stiffness (e.g. unconnected nodes, rotations of a reference node,
    # which are not coupled) and singular systems (rigid body motions)
    sparse=sp.issparse(KFF)
    diag=np.abs(KFF.diagonal())
    zero=np.nonzero(diag<=1.0e-12*max(diag.max(),1.0e-300))[0]
    if len(zero)>0:
        sys.exit('Error: no stiffness for %s%s: the dof is not connected to '
                 'an element or a constraint, add a boundary condition or '
                 'a coupling' %(', '.join(name(dofs[ii]) for ii in zero[:5]),
                                ' ...' if len(zero)>5 else ''))
    try:
        # second right hand side: random vector to estimate the condition
        # number (round-off can hide a singular matrix, e.g. a joint of
        # trusses which all lie in one inclined plane)
        scale=np.sqrt(diag)
        test=np.random.default_rng(0).standard_normal(len(rsdF))
        rhs=np.column_stack([rsdF,scale*test])
        if sparse:
            sol=solve_sparse(KFF,rhs)
        else:
            sol=np.linalg.solve(KFF,rhs)
        duF=sol[:,0]
    except (np.linalg.LinAlgError,RuntimeError):
        sys.exit('Error: singular stiffness matrix: the model is not '
                 'sufficiently supported (rigid body motion), check the '
                 'boundary conditions and constraints (e.g. rotation of a '
                 'reference node about the line of its coupling nodes)')
    if not np.all(np.isfinite(duF)):
        sys.exit('Error: no finite solution, check boundary conditions and '
                 'constraints')
    vec=scale*sol[:,1]
    if np.linalg.norm(vec)>COND_LIMIT*np.linalg.norm(test):
        print('Warning: stiffness matrix is nearly singular, the solution '
              'can be wrong: check the supports, largest movement at %s '
              '(trusses only have axial stiffness)'
              %name(dofs[int(np.argmax(np.abs(vec)))]))
    return duF


def solve(ndf,nnp,iter1,numfreeDofs,freeDofs,tol,rsd,K,u,tie=None,name=None):
    # name: function global dof index -->> name of the dof (error messages)

    if tie is not None:
        return solve_tie(tol,rsd,K,u,tie)

    # 2-norm of residuum
    rsn=np.linalg.norm(rsd)

    if rsn>=tol:

        # define solution vector of free DOFs
        #duF=np.zeros(numfreeDofs)

        # define corresponding rhs
        rsdF=rsd[freeDofs]

        # reducing stiffness matrix to free Dofs
        if sp.issparse(K):
            freeIdx=np.asarray(freeDofs)
            KFF=sp.csr_matrix(K)[freeIdx][:,freeIdx]
        else:
            KFF=K[np.ix_(freeDofs,freeDofs)]

        # solve system of equations
        if name is None:
            name=lambda d:'node %i, dof %i' %(d//ndf+1,d%ndf+1)
        duF=check_and_solve(KFF,rsdF,freeDofs,name)

        # update displacemnet vector
        u[freeDofs,0]+=duF

    return (rsn,u)


def solve_tie(tol,rsd,K,u,tie):

    # reduced residuum: slave forces are transferred to the master dofs
    rsdF=tie.TF.T.dot(rsd)

    # 2-norm of reduced residuum
    rsn=np.linalg.norm(rsdF)

    if rsn>=tol:

        # reduced stiffness matrix
        # (TF sparse: KFF sparse for sparse K, dense for dense K)
        KFF=tie.TF.T@K@tie.TF

        # solve system of equations
        name=tie.dof_name if tie.dof_name is not None else \
            (lambda d:'dof %i' %d)
        duF=check_and_solve(KFF,rsdF,tie.freeIndepDofs,name)

        # update displacement vector: slave dofs follow the master dofs
        u[:,0]+=tie.TF.dot(duF)

    return (rsn,u)
