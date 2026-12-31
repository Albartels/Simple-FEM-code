#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# the function is reqired for the module output_vtk. An unstructured grid is
# defined using 3d vtkPoints and InsertNextCell. Every element has its own cell
# type, therefore different element types can be combined. See also vtk
# references 
#
# coded by abartels
###############################################################################

#from vtk import *
import vtk
import sys

# vtk cell types: (ndm,nen) -->> cell type
CELL_TYPES={(1,2):vtk.VTK_LINE,(2,4):vtk.VTK_QUAD,(3,2):vtk.VTK_LINE,
            (3,8):vtk.VTK_HEXAHEDRON,(3,4):vtk.VTK_TETRA,
            (3,10):vtk.VTK_QUADRATIC_TETRA}

def create_unstructuredgrid_vtk(ndm,nel,nnp,X1,elements,
                                unstructuredGrid):


    ### nsert all points/coordinates: here in 3D independent on ndm
    points=vtk.vtkPoints()
    if ndm==1:
        for ii in range(nnp):
            points.InsertNextPoint(X1[ii,0],0.0,0.0)
    elif ndm==2:
        for ii in range(nnp):
            points.InsertNextPoint(X1[ii,0],X1[ii,1],0.0)
    else:
        for ii in range(nnp):
            points.InsertNextPoint(X1[ii,0],X1[ii,1],X1[ii,2])
            
    unstructuredGrid.SetPoints(points)

    ### define the cells: cell type and connectivity of every element
    unstructuredGrid.Allocate(nel)
    for ee in range(nel):
        cn=elements[ee].cn
        if (ndm,len(cn)) not in CELL_TYPES:
            sys.exit('so far no further implementation for this element')
        unstructuredGrid.InsertNextCell(CELL_TYPES[(ndm,len(cn))],len(cn),
                                        [nn-1 for nn in cn])
    ### end element loop

    return 0
