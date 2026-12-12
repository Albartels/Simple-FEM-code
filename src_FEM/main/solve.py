#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Solving the linearized system of equations deleting the dirichlet related
# dofs. Solving the Dofs of free nodes.
# K is a sparse scipy matrix (CSR, see sparse_matrix.py): direct sparse LU
# decomposition (SuperLU, scipy.sparse.linalg.splu), works also for the
# nonsymmetric stiffness matrices of friction. A dense numpy matrix K is still
# accepted (numpy.linalg.solve).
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
import sys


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
        if sparse:
            duF=spla.splu(sp.csc_matrix(KFF)).solve(rsdF)
        else:
            duF=np.linalg.solve(KFF,rsdF)
    except (np.linalg.LinAlgError,RuntimeError):
        sys.exit('Error: singular stiffness matrix: the model is not '
                 'sufficiently supported (rigid body motion), check the '
                 'boundary conditions and constraints (e.g. rotation of a '
                 'reference node about the line of its coupling nodes)')
    if not np.all(np.isfinite(duF)):
        sys.exit('Error: no finite solution, check boundary conditions and '
                 'constraints')
    return duF


def solve(ndf,nnp,iter1,numfreeDofs,freeDofs,tol,rsd,K,u,tie=None):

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
        duF=check_and_solve(KFF,rsdF,freeDofs,
            lambda d:'node %i, dof %i' %(d//ndf+1,d%ndf+1))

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
