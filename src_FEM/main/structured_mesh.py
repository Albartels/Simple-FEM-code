#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Simple generator for structured meshes of rectangular (2d, 4-noded quads)
# and cuboid (3d, 8-noded hexahedrons) blocks. Used in the tie tests and to
# generate the tie examples (two independently meshed blocks).
# Node numbers start at 1 + node_offset (input convention of the FE code).
#
# coded by abartels
###############################################################################

import numpy as np


def block_2d(x0, x1, y0, y1, nx, ny, node_offset=0):
    # returns coordinates [nnp x 2], connectivity [nel x 4] and
    # a function node(i,j) -> node number (i: x-index, j: y-index)
    xs = np.linspace(x0, x1, nx+1)
    ys = np.linspace(y0, y1, ny+1)
    node = lambda i, j: node_offset+1+i+j*(nx+1)
    X = np.array([[x, y] for y in ys for x in xs])
    conn = np.array([[node(i, j), node(i+1, j), node(i+1, j+1), node(i, j+1)]
                     for j in range(ny) for i in range(nx)])
    return X, conn, node


def block_3d(x0, x1, y0, y1, z0, z1, nx, ny, nz, node_offset=0):
    # returns coordinates [nnp x 3], connectivity [nel x 8] and
    # a function node(i,j,k) -> node number
    xs = np.linspace(x0, x1, nx+1)
    ys = np.linspace(y0, y1, ny+1)
    zs = np.linspace(z0, z1, nz+1)
    node = lambda i, j, k: node_offset+1+i+j*(nx+1)+k*(nx+1)*(ny+1)
    X = np.array([[x, y, z] for z in zs for y in ys for x in xs])
    conn = np.array([[node(i, j, k), node(i+1, j, k), node(i+1, j+1, k),
                      node(i, j+1, k), node(i, j, k+1), node(i+1, j, k+1),
                      node(i+1, j+1, k+1), node(i, j+1, k+1)]
                     for k in range(nz) for j in range(ny) for i in range(nx)])
    return X, conn, node
