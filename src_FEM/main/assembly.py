#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Assembly of all element rhs (finte,fvole,fdyne) and stiffnesses (Ke).
# New element routines should be added here using a new Element_type
#
# K: dense numpy matrix [nall x nall] or SparseAssembler (sparse_matrix.py),
# in the latter case the element matrices are collected as triplets.
#
# Thermomechanical elements (temperature as additional dof) also need the dofs
# of the last converged increment u[:,1], the initial temperature of their
# nodes (elements[e].theta_I) and the time increment dt (None: steady state).
#
# coded by abartels
###############################################################################

import sys
import numpy as np

from src_FEM.main.sparse_matrix import add_to_matrix

# self defined elements
from src_FEM.element.element_linear_elastic import  *
from src_FEM.element.element_linear_elastic_1d import  *
from src_FEM.element.element_linear_elastic_voigt import \
    element_linear_elastic_voigt
from src_FEM.element.element_plastic import element_plastic
from src_FEM.element.element_plastic_voigt import element_plastic_voigt
from src_FEM.element.element_thermoelastic import element_thermoelastic
from src_FEM.element.element_thermoelastic_voigt import \
    element_thermoelastic_voigt
from src_FEM.element.element_thermoplastic import element_thermoplastic
from src_FEM.element.element_thermoplastic_voigt import \
    element_thermoplastic_voigt
from src_FEM.element.element_truss import element_truss
from src_FEM.element.element_spring import element_spring
from src_FEM.element.element_spring_groove import element_spring_groove

# thermomechanical elements: 9, 10: thermoelasticity, 11, 12:
# thermoplasticity (first number: tensor notation, second: Voigt notation)
THERMO_ELEMENTS={9:element_thermoelastic,10:element_thermoelastic_voigt,
                 11:element_thermoplastic,12:element_thermoplastic_voigt}


def assembly(ndm,ndf,nnp,nel,elements,b_vec,u,
                 fvol,fdyn,fint,K,dt=None):
    
    # b_vec: body force vector of every element [nel x ndm]
    # loop over all elements
    for e in range(nel):
        
        # the element types can be different: number of nodes, Gauss points
        # and state variables of element e
        nen=elements[e].nen
        nqp=elements[e].nqp
        nst=elements[e].nst
        
        # gdof list: list of global degree's of freedom for element e
        # already stored in elements[e].edof -->> now in vector
        gdof=np.reshape(elements[e].edof,(ndf*nen),order='F')
        
        # element solution vector in ue [ndf]x[nen]
        ue=u[np.array(elements[e].edof).reshape(ndf,nen),0].reshape([ndf,nen])
        
        # calculate element stiffness depending on the material law,
        # element type
        if elements[e].mat.Element_type==1:
            
            [fvole,fdyne,finte,Ke]=element_linear_elastic(
                    e,ndm,ndf,nen,nqp,nst,
                    elements[e].mat,b_vec[e],elements[e].Xe,
                    ue,elements[e].statVar,elements[e].statVar0)
            
        elif elements[e].mat.Element_type==2:
            #print('element type:', elements[e].mat.Element_type)
            
            [fvole,fdyne,finte,Ke]=element_linear_elastic_1d(
                    e,ndm,ndf,nen,nqp,nst,
                    elements[e].mat,b_vec[e],elements[e].Xe,
                    ue,elements[e].statVar,elements[e].statVar0)

        elif elements[e].mat.Element_type==3:
            
            [fvole,fdyne,finte,Ke]=element_truss(
                    e,ndm,ndf,nen,nqp,nst,
                    elements[e].mat,b_vec[e],elements[e].Xe,
                    ue,elements[e].statVar,elements[e].statVar0)

        elif elements[e].mat.Element_type==4:
            
            [fvole,fdyne,finte,Ke]=element_spring(
                    e,ndm,ndf,nen,nqp,nst,
                    elements[e].mat,b_vec[e],elements[e].Xe,
                    ue,elements[e].statVar,elements[e].statVar0)

        elif elements[e].mat.Element_type==5:
            
            [fvole,fdyne,finte,Ke]=element_spring_groove(
                    e,ndm,ndf,nen,nqp,nst,
                    elements[e].mat,b_vec[e],elements[e].Xe,
                    ue,elements[e].statVar,elements[e].statVar0)

        elif elements[e].mat.Element_type==6:
            
            # same element as type 1, but in Voigt notation
            [fvole,fdyne,finte,Ke]=element_linear_elastic_voigt(
                    e,ndm,ndf,nen,nqp,nst,
                    elements[e].mat,b_vec[e],elements[e].Xe,
                    ue,elements[e].statVar,elements[e].statVar0)

        elif elements[e].mat.Element_type==7:
            
            # J2 plasticity with multilinear hardening, tensor notation
            [fvole,fdyne,finte,Ke]=element_plastic(
                    e,ndm,ndf,nen,nqp,nst,
                    elements[e].mat,b_vec[e],elements[e].Xe,
                    ue,elements[e].statVar,elements[e].statVar0)

        elif elements[e].mat.Element_type==8:
            
            # same element as type 7, but in Voigt notation
            [fvole,fdyne,finte,Ke]=element_plastic_voigt(
                    e,ndm,ndf,nen,nqp,nst,
                    elements[e].mat,b_vec[e],elements[e].Xe,
                    ue,elements[e].statVar,elements[e].statVar0)
        elif elements[e].mat.Element_type in THERMO_ELEMENTS:
            
            # thermomechanical elements
            routine=THERMO_ELEMENTS[elements[e].mat.Element_type]
            un=u[np.array(elements[e].edof).reshape(ndf,nen),1]
            [fvole,fdyne,finte,Ke]=routine(
                    e,ndm,ndf,nen,nqp,nst,
                    elements[e].mat,b_vec[e],elements[e].Xe,
                    ue,elements[e].statVar,elements[e].statVar0,
                    un,elements[e].theta_I,dt)

        else:
            sys.exit('Error: element type %s not defined - check input!'
                     %elements[e].mat.Element_type)
            
            
        # assembling of element force vectors
        fint[gdof]+=finte
        fvol[gdof]+=fvole
        fdyn[gdof]+=fdyne
        
        # assembly of element stiffness Ke into global stiffness K
        add_to_matrix(K,gdof,Ke)

    return 0
