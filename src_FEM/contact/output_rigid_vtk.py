#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Output of the rigid contact body in its current position as .vtp file
# (polydata), such that it can be displayed together with the deformable
# body in paraview.
#   1d: point, 2d: line / (half) circle, 3d: plane / sphere
#
# coded by abartels
###############################################################################

import numpy as np
import vtk


def output_rigid_vtk(io_file_name,ndm,step,X1,contact,load_factor,tag=''):

    # only for rigid bodies (node-to-segment: both bodies are deformable)
    if contact.type not in ['plane','circle']:
        return 0

    # current position of rigid body reference point (always 3d for vtk)
    X_R=np.zeros(3)
    X_R[:ndm]=contact.X_R+contact.u_R*load_factor

    # characteristic size of deformable body for plotting planes
    size=np.max(np.max(X1,axis=0)-np.min(X1,axis=0))

    polydata=None
    if ndm==1:
        points=vtk.vtkPoints()
        points.InsertNextPoint(X_R)
        vert=vtk.vtkCellArray()
        vert.InsertNextCell(1)
        vert.InsertCellPoint(0)
        polydata=vtk.vtkPolyData()
        polydata.SetPoints(points)
        polydata.SetVerts(vert)

    elif ndm==2:
        if contact.type=='plane':
            # line along tangent t=(-n2,n1)
            t=np.array([-contact.normal[1],contact.normal[0],0.0])
            pts=[X_R-0.75*size*t,X_R+0.75*size*t]
        else:
            # (half) circle as polyline
            if contact.half is None:
                phi=np.linspace(0.0,2.0*np.pi,121)
            else:
                phi0=np.arctan2(contact.half[1],contact.half[0])
                phi=np.linspace(phi0-0.5*np.pi,phi0+0.5*np.pi,61)
            pts=[X_R+contact.radius*np.array([np.cos(p),np.sin(p),0.0])
                 for p in phi]
            if contact.half is not None:
                # close half circle with its flat side
                pts.append(pts[0])
        points=vtk.vtkPoints()
        polyline=vtk.vtkPolyLine()
        polyline.GetPointIds().SetNumberOfIds(len(pts))
        for ii,p in enumerate(pts):
            points.InsertNextPoint(p)
            polyline.GetPointIds().SetId(ii,ii)
        lines=vtk.vtkCellArray()
        lines.InsertNextCell(polyline)
        polydata=vtk.vtkPolyData()
        polydata.SetPoints(points)
        polydata.SetLines(lines)

    else:
        if contact.type=='plane':
            source=vtk.vtkPlaneSource()
            n=contact.normal
            # two in-plane directions
            a=np.cross(n,[1.0,0.0,0.0])
            if np.linalg.norm(a)<0.1:
                a=np.cross(n,[0.0,1.0,0.0])
            a=a/np.linalg.norm(a)
            b=np.cross(n,a)
            origin=X_R-0.75*size*(a+b)
            source.SetOrigin(origin)
            source.SetPoint1(origin+1.5*size*a)
            source.SetPoint2(origin+1.5*size*b)
        else:
            source=vtk.vtkSphereSource()
            source.SetCenter(X_R)
            source.SetRadius(contact.radius)
            source.SetThetaResolution(48)
            source.SetPhiResolution(24)
        source.Update()
        polydata=source.GetOutput()

    writer=vtk.vtkXMLPolyDataWriter()
    vtp_file_name=io_file_name+'rigid_'+tag+str(step)+'.vtp'
    writer.SetFileName(vtp_file_name)
    writer.SetInputData(polydata)
    writer.SetDataModeToAscii()
    writer.Write()

    return 0
