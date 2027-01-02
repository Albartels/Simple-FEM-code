#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Thermomechanical element (linear elasticity, thermal expansion, heat
# conduction) for 3d and 2d plane strain in Voigt notation. Same element,
# state variables and results as in element_thermoelastic.py (tensor notation,
# with the equations), but faster.
#
# Input: *SOLID SECTION, ELSET=.., MATERIAL=.., FORMULATION=VOIGT
#
# coded by abartels
###############################################################################

import sys
import numpy as np

# self defined modules
from src_FEM.element.ansatz_function import gaussintegrationdata, \
    shape_function, b_matrix
from src_FEM.element.hook_material_voigt import hook_material_voigt
from src_FEM.element.thermal_expansion import stress_coefficient, heat_rate
from src_FEM.element.voigt import stress_to_tensor

ONE=np.array([1.0,1.0,1.0,0.0,0.0,0.0])


def element_thermoelastic_voigt(e,ndm,ndf,nen,nqp,nst,mat,b_vec,Xe,ue,
                                statVar,statVar0,un,theta_I,dt):

    finte=np.zeros(ndf*nen)
    fvole=np.zeros(ndf*nen)
    fdyne=np.zeros(ndf*nen)
    Ke=np.zeros((ndf*nen,ndf*nen))

    totdV=0.0
    hstress=np.zeros(6)
    hflux=np.zeros(3)

    Xe=np.asarray(Xe,dtype=float)
    ue=np.asarray(ue)
    un=np.asarray(un)
    b_th=stress_coefficient(mat.Parameter)
    cond=mat.Parameter[2]['k']

    # positions of the displacements and temperatures in the element vectors
    dofs=np.arange(ndf*nen).reshape(nen,ndf)
    iu=dofs[:,:ndm].reshape(ndm*nen)
    it=dofs[:,ndm]
    uv=ue[:ndm].reshape(ndm*nen,order='F')
    duv=uv-un[:ndm].reshape(ndm*nen,order='F')

    # gauss points and shape functions for complete element
    w1,q1=gaussintegrationdata(ndm,nen,nqp)
    shp,dshp=shape_function(ndm,nen,q1)

    for q in range(nqp):

        # jacobian, volume and gradient of the shape functions
        Jac=Xe.dot(dshp[q])
        detJac=np.linalg.det(Jac)
        if detJac<=0.0:
            sys.exit('Error: detJac <= 0 -->> element distortion')
        dV=detJac*w1[q]
        totdV+=dV
        N=shp[q]
        G=dshp[q].dot(np.linalg.inv(Jac))
        B=b_matrix(G)
        div=G.reshape(ndm*nen)          # tr(eps) = div . uv

        # temperature, its increment and gradient
        theta=N.dot(ue[ndm])
        dtheta=theta-N.dot(un[ndm])
        grad=ue[ndm].dot(G)

        # hooks law with thermal strain, first law of thermodynamics
        [sig,DD]=hook_material_voigt(mat.Parameter,B.dot(uv))
        sig=sig-b_th*(theta-N.dot(theta_I))*ONE
        (h,dh_dtheta,dh_dvol)=heat_rate(mat.Parameter,theta,dtheta,
                                        div.dot(duv),dt)

        hstress+=sig*dV
        hflux[:ndm]-=cond*grad*dV

        # element rhs and stiffness
        fvole[iu]+=np.outer(N,b_vec).reshape(ndm*nen)*dV
        finte[iu]-=B.T.dot(sig)*dV
        finte[it]-=cond*G.dot(grad)*dV
        fdyne[it]-=N*h*dV
        Ke[np.ix_(iu,iu)]+=B.T.dot(DD).dot(B)*dV
        Ke[np.ix_(iu,it)]-=b_th*np.outer(div,N)*dV
        Ke[np.ix_(it,iu)]+=dh_dvol*np.outer(N,div)*dV
        Ke[np.ix_(it,it)]+=(cond*G.dot(G.T)+dh_dtheta*np.outer(N,N))*dV

    statVar[0:9]=stress_to_tensor(hstress/totdV).reshape(9)
    statVar[9]=totdV
    statVar[10]=0.0
    statVar[11:14]=hflux/totdV

    return (fvole,fdyne,finte,Ke)
