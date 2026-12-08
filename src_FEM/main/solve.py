#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Solving the linearized system of equations deleting the dirichlet related
# dofs. Solving the Dofs of free nodes.
# Using here the linalg.solve function of numpy
#
# Optional: tie constraints (master-slave coupling). The slave dofs are
# eliminated with the transformation du = TF du_F (see tie_constraint.py):
#       (TF^T K TF) du_F = TF^T rsd
#
# coded by abartels
###############################################################################

import numpy as np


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
        KFF=K[np.ix_(freeDofs,freeDofs)]

        # solve system of equations
        duF=np.linalg.solve(KFF,rsdF)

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
        KFF=tie.TF.T.dot(K).dot(tie.TF)

        # solve system of equations
        duF=np.linalg.solve(KFF,rsdF)

        # update displacement vector: slave dofs follow the master dofs
        u[:,0]+=tie.TF.dot(duF)

    return (rsn,u)
