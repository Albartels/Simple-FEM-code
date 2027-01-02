#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# For this function the module vtk is required. 
# In this function the output is generated in a .vtu/.vtk format. The generated
# data is stored accordingly, here in an unstructured grid format. 
#
# coded by abartels
###############################################################################

#from vtk import *
import vtk
import numpy as np

# self defined module
from src_FEM.main.create_unstructuredgrid_vtk import *

def spring_force(element):
    # force vector of a spring (material law *HERTZ) acting on its second
    # node, the first node gets the opposite force:
    #   f_2 = F t = -N t,  t = (X_2-X_1)/L,  N: axial force (tension > 0)
    # groove springs (*HERTZ, TYPE=GROOVE): the direction depends on the
    # displacements, the element stores the vector
    if getattr(getattr(element,'mat',None),'Element_type',4)==5:
        return np.array(element.statVar[12:15],dtype=float)
    dX=np.array(element.Xe,dtype=float)
    t=dX[:,1]-dX[:,0]
    return -element.statVar[10]*t/np.linalg.norm(t)


def output_vtk(io_file_name,ndm,ndf,nel,nnp,step,time,
        X1,elements,fsur,fvol,fdyn,freac,u,fcont=None,ftie=None,rot=None):
    
    # in this routine only writing data into files
    # point, elements and connectivity is managed by 
    # create_unstructuredgrid_vtk()
    
    print('creation of output file:',io_file_name+str(step)+'.vtu')

    # contact forces: zero if no contact is defined
    if fcont is None:
        fcont=np.zeros(nnp*ndf)
    
    
    # storing the time
    ttime=vtk.vtkDoubleArray()
    ttime.SetName('TIME')
    ttime.SetNumberOfTuples(1)
    ttime.SetTuple1(0,time)
    
    # start writing point data into vtk arrays
    # vector data: displacement: always 3D
    u_data=vtk.vtkDoubleArray()
    u_data.SetName('Displacements')
    u_data.SetNumberOfComponents(3)
    # vector data: volume, dynamic and surface forces
    fvol_data=vtk.vtkDoubleArray()
    fvol_data.SetName('F_vol')
    fvol_data.SetNumberOfComponents(3)
    fdyn_data=vtk.vtkDoubleArray()
    fdyn_data.SetName('F_dyn')
    fdyn_data.SetNumberOfComponents(3)
    fsur_data=vtk.vtkDoubleArray()    
    fsur_data.SetName('F_sur')
    fsur_data.SetNumberOfComponents(3)
    freac_data=vtk.vtkDoubleArray()    
    freac_data.SetName('F_freac')
    freac_data.SetNumberOfComponents(3)
    fcont_data=vtk.vtkDoubleArray()
    fcont_data.SetName('F_contact')
    fcont_data.SetNumberOfComponents(3)
    # constraint forces: only written if ties/couplings are defined
    if ftie is not None:
        ftie_data=vtk.vtkDoubleArray()
        ftie_data.SetName('F_constraint')
        ftie_data.SetNumberOfComponents(3)
        for inp in range(nnp):
            fn=[0.0,0.0,0.0]
            for ii in range(min(ndm,3)):
                fn[ii]=ftie[ndf*inp+ii]
            ftie_data.InsertNextTuple3(fn[0],fn[1],fn[2])
    for inp in range(nnp):
        if (ndm==1):
            u_data.InsertNextTuple3(u[ndf*inp,0],0.0,0.0)
            fvol_data.InsertNextTuple3(fvol[ndf*inp],0.0,0.0)
            fdyn_data.InsertNextTuple3(fdyn[ndf*inp],0.0,0.0)
            fsur_data.InsertNextTuple3(fsur[ndf*inp],0.0,0.0)
            freac_data.InsertNextTuple3(freac[ndf*inp],0.0,0.0)
            fcont_data.InsertNextTuple3(fcont[ndf*inp],0.0,0.0)
        if (ndm==2):
            u_data.InsertNextTuple3(u[ndf*inp,0],u[ndf*inp+1,0],0.0)
            fvol_data.InsertNextTuple3(fvol[ndf*inp],fvol[ndf*inp+1],0.0)
            fdyn_data.InsertNextTuple3(fdyn[ndf*inp],fdyn[ndf*inp+1],0.0)
            fsur_data.InsertNextTuple3(fsur[ndf*inp],fsur[ndf*inp+1],0.0)
            freac_data.InsertNextTuple3(freac[ndf*inp],freac[ndf*inp+1],0.0)
            fcont_data.InsertNextTuple3(fcont[ndf*inp],fcont[ndf*inp+1],0.0)
        if (ndm==3):
            u_data.InsertNextTuple3(u[ndf*inp,0],u[ndf*inp+1,0],u[ndf*inp+2,0])
            fvol_data.InsertNextTuple3(fvol[ndf*inp],fvol[ndf*inp+1],fvol[ndf*inp+2])
            fdyn_data.InsertNextTuple3(fdyn[ndf*inp],fdyn[ndf*inp+1],fdyn[ndf*inp+2])
            fsur_data.InsertNextTuple3(fsur[ndf*inp],fsur[ndf*inp+1],fsur[ndf*inp+2])
            freac_data.InsertNextTuple3(freac[ndf*inp],freac[ndf*inp+1],freac[ndf*inp+2])
            fcont_data.InsertNextTuple3(fcont[ndf*inp],fcont[ndf*inp+1],fcont[ndf*inp+2])
    # temperature (only thermomechanical models, dof ndm+1)
    thermal=ndf>ndm
    if thermal:
        temp_data=vtk.vtkDoubleArray()
        temp_data.SetName('Temperature')
        temp_data.SetNumberOfComponents(1)
        for inp in range(nnp):
            temp_data.InsertNextValue(u[ndf*inp+ndm,0])
    ### end point data
    
    
    # start writing cell data
    # material number
    mat_data=vtk.vtkDoubleArray()
    mat_data.SetName('Material_Element-Type')
    mat_data.SetNumberOfComponents(1)
    volume_data=vtk.vtkDoubleArray()
    volume_data.SetName('Volume_Element')
    volume_data.SetNumberOfComponents(1)
    stress_data=vtk.vtkDoubleArray()
    stress_data.SetName('Sigma')
    if ndm==1:
        stress_data.SetNumberOfComponents(1)
        for iel in range(nel):
            mat_data.InsertNextValue(elements[iel].mat.Mat_number)
            # statVar may contain 1x1 arrays (1d element) -->> scalar
            volume_data.InsertNextValue(
                float(np.ravel(elements[iel].statVar[1])[0]))
            stress_data.InsertNextValue(
                float(np.ravel(elements[iel].statVar[0])[0]))
    else:
        stress_data.SetNumberOfComponents(9)    
        for iel in range(nel):
            mat_data.InsertNextValue(elements[iel].mat.Mat_number)
            volume_data.InsertNextValue(elements[iel].statVar[9])
            stress_data.InsertNextTuple9(elements[iel].statVar[0],
                elements[iel].statVar[1],elements[iel].statVar[2],
                elements[iel].statVar[3],elements[iel].statVar[4],
                elements[iel].statVar[5],elements[iel].statVar[6],
                elements[iel].statVar[7],elements[iel].statVar[8])   
    # axial force of trusses and springs (tension > 0, zero for all other
    # elements), only written if these elements are used
    axial=any(elements[iel].mat.Element_type in [3,4,5] for iel in range(nel))
    if axial:
        axial_data=vtk.vtkDoubleArray()
        axial_data.SetName('Axial_Force')
        axial_data.SetNumberOfComponents(1)
        for iel in range(nel):
            axial_data.InsertNextValue(elements[iel].statVar[10]
                if elements[iel].mat.Element_type in [3,4,5] else 0.0)
    # equivalent plastic strain (mean value of the element, zero for elements
    # without plasticity), only written if *PLASTIC is used
    plastic=any(elements[iel].mat.Element_type in [7,8,11,12]
                for iel in range(nel))
    if plastic:
        plastic_data=vtk.vtkDoubleArray()
        plastic_data.SetName('Eq_Plastic_Strain')
        plastic_data.SetNumberOfComponents(1)
        for iel in range(nel):
            plastic_data.InsertNextValue(elements[iel].statVar[10]
                if elements[iel].mat.Element_type in [7,8,11,12] else 0.0)
    # plastic work per volume (thermoplasticity)
    work=any(elements[iel].mat.Element_type in [11,12] for iel in range(nel))
    if work:
        work_data=vtk.vtkDoubleArray()
        work_data.SetName('Plastic_Work')
        work_data.SetNumberOfComponents(1)
        for iel in range(nel):
            work_data.InsertNextValue(elements[iel].statVar[14]
                if elements[iel].mat.Element_type in [11,12] else 0.0)
    # force vector of the springs (zero for all other elements), only written
    # if springs are used
    springs=any(elements[iel].mat.Element_type in [4,5] for iel in range(nel))
    if springs:
        spring_data=vtk.vtkDoubleArray()
        spring_data.SetName('Spring_Force')
        spring_data.SetNumberOfComponents(3)
        for iel in range(nel):
            if elements[iel].mat.Element_type in [4,5]:
                f=spring_force(elements[iel])
                spring_data.InsertNextTuple3(f[0],f[1],f[2])
            else:
                spring_data.InsertNextTuple3(0.0,0.0,0.0)
    # heat flux vector (mean value of the element)
    if thermal:
        flux_data=vtk.vtkDoubleArray()
        flux_data.SetName('Heat_Flux')
        flux_data.SetNumberOfComponents(3)
        for iel in range(nel):
            flux_data.InsertNextTuple3(*elements[iel].statVar[11:14])
    ### end cell data
    
    
    # writing into unstructured grid
    unstructuredGrid=vtk.vtkUnstructuredGrid()
    create_unstructuredgrid_vtk(ndm,nel,nnp,X1,elements,
                                unstructuredGrid)
    unstructuredGrid.GetFieldData().AddArray(ttime)
    unstructuredGrid.GetPointData().AddArray(u_data)
    if thermal:
        unstructuredGrid.GetPointData().AddArray(temp_data)
        unstructuredGrid.GetCellData().AddArray(flux_data)
    unstructuredGrid.GetPointData().AddArray(fsur_data)
    unstructuredGrid.GetPointData().AddArray(fvol_data)
    unstructuredGrid.GetPointData().AddArray(fdyn_data)
    unstructuredGrid.GetPointData().AddArray(freac_data)
    unstructuredGrid.GetPointData().AddArray(fcont_data)
    if ftie is not None:
        unstructuredGrid.GetPointData().AddArray(ftie_data)
    # rotations of the coupling reference nodes (zero at all other nodes)
    if rot is not None:
        rot_data=vtk.vtkDoubleArray()
        rot_data.SetName('Rotation')
        rot_data.SetNumberOfComponents(3)
        for inp in range(nnp):
            rot_data.InsertNextTuple3(rot[inp,0],rot[inp,1],rot[inp,2])
        unstructuredGrid.GetPointData().AddArray(rot_data)
    unstructuredGrid.GetCellData().AddArray(mat_data)
    unstructuredGrid.GetCellData().AddArray(volume_data)
    unstructuredGrid.GetCellData().AddArray(stress_data)
    if axial:
        unstructuredGrid.GetCellData().AddArray(axial_data)
    if plastic:
        unstructuredGrid.GetCellData().AddArray(plastic_data)
    if work:
        unstructuredGrid.GetCellData().AddArray(work_data)
    if springs:
        unstructuredGrid.GetCellData().AddArray(spring_data)


    # writing to .vtk file in XML format
    writer=vtk.vtkXMLUnstructuredGridWriter()
    vtk_file_name=io_file_name+str(step)+'.vtu'
    writer.SetFileName(vtk_file_name)
    writer.SetInputData(unstructuredGrid)
    writer.SetDataModeToAscii()
    writer.Write()

    return 0