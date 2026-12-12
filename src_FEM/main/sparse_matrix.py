#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Sparse assembly of the global stiffness matrix.
#
# The element (and contact) matrices are collected as triplets (row, column,
# value) in coordinate format (COO). Entries with the same (row, column) are
# summed up in tocsr(), which returns a scipy.sparse CSR matrix
# [nall x nall]. Only the non-zero blocks are stored: memory and time grow
# linearly with the number of elements instead of quadratically with the
# number of dofs (dense matrix).
#
#   K = SparseAssembler(nall)
#   K.add(dofs, Ke)            # one element matrix,  Ke [n x n]
#   K.add_blocks(gdofs, Kes)   # many element matrices, gdofs [nel x n],
#                              #                        Kes   [nel x n x n]
#   Kcsr = K.tocsr()
#
# add_to_matrix(K, dofs, Ke) adds Ke either to a dense numpy matrix or to a
# SparseAssembler (element and contact routines work with both).
#
# coded by abartels
###############################################################################

import numpy as np
import scipy.sparse as sp


class SparseAssembler():

    def __init__(self, n):
        self.shape = (n, n)
        self.rows = []
        self.cols = []
        self.vals = []

    def add(self, dofs, Ke):
        dofs = np.asarray(dofs, dtype=np.int64)
        m = len(dofs)
        self.rows.append(np.repeat(dofs, m))
        self.cols.append(np.tile(dofs, m))
        self.vals.append(np.asarray(Ke, dtype=float).reshape(m*m))

    def add_blocks(self, gdofs, Kes):
        # gdofs [nel x m], Kes [nel x m x m]
        gdofs = np.asarray(gdofs, dtype=np.int64)
        (nel, m) = gdofs.shape
        self.rows.append(np.repeat(gdofs, m, axis=1).reshape(nel*m*m))
        self.cols.append(np.tile(gdofs, (1, m)).reshape(nel*m*m))
        self.vals.append(np.asarray(Kes, dtype=float).reshape(nel*m*m))

    def tocsr(self):
        if len(self.vals) == 0:
            return sp.csr_matrix(self.shape)
        K = sp.coo_matrix((np.concatenate(self.vals),
                           (np.concatenate(self.rows),
                            np.concatenate(self.cols))), shape=self.shape)
        # duplicate entries are summed up during the conversion
        return K.tocsr()


def add_to_matrix(K, dofs, Ke):
    if isinstance(K, SparseAssembler):
        K.add(dofs, Ke)
    else:
        K[np.ix_(dofs, dofs)] += Ke
