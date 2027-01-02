#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Elasto-plastic element formulation (J2, multilinear isotropic hardening) for
# 3d and 2d plane strain, small strain setting, tensor notation. Same element
# as element_linear_elastic.py, but with the material law j2_material.py and
# history variables at every Gauss point.
#
# state variables (list statVar, statVar0: last converged increment):
#   0-8 : averaged stress tensor (row by row)
#   9   : element volume
#   10  : averaged equivalent plastic strain p (output)
#   from NHEAD on, NHIST values per Gauss point:
#         eps_p (11, 22, 33, 12, 23, 13, tensor components), p
#
# B-bar method (CPE4, C3D8): plastic flow is isochoric, with the standard
# strains the fully integrated linear elements lock (no limit load). Therefore
# the volumetric part of the strain is replaced by its mean value over the
# element (as in Abaqus):
#   eps_bar = eps + 1/3 (div_mean - div u) I,  div_mean = int div u dV / V
# In index notation: deps_ij = B_ijak du_ak (node a, direction k) with
#   B_ijak = 1/2 (d_ik G_aj + d_jk G_ai) + 1/3 d_ij (Gm_ak - G_ak)
#   f_ak = -int B_ijak sig_ij dV,  K_akbl = int B_ijak EE_ijmn B_mnbl dV
# Tetrahedra: standard strains, Gm=G (C3D4 locks, use C3D10).
#
# The history is read from statVar0 and written to statVar, the commit is done
# in FEM.py after convergence. A cutback therefore needs no special treatment.
#
# coded by abartels
###############################################################################

import sys
import numpy as np

# self defined modules
from src_FEM.element.ansatz_function import gaussintegrationdata, \
    shape_function
from src_FEM.element.j2_material import j2_material
from src_FEM.element.voigt import stress_to_voigt, stress_to_tensor

# number of state variables: NHEAD + NHIST per Gauss point
NHEAD=11
NHIST=7
# elements (ndm,nen) with the B-bar method
B_BAR=[(2,4),(3,8)]


def element_gradients(e,ndm,nen,nqp,Xe):
    # shape functions shp[q,a], gradients G[q,a,i], volumes dV[q] of the Gauss
    # points and gradients Gm[q,a,i] of the volumetric strain
    w1,q1=gaussintegrationdata(ndm,nen,nqp)
    shp,dshp=shape_function(ndm,nen,q1)
    G=np.zeros((nqp,nen,ndm))
    dV=np.zeros(nqp)
    for q in range(nqp):
        Jac=Xe.dot(dshp[q])
        detJac=np.linalg.det(Jac)
        if detJac<=0.0:
            sys.exit('Error: detJac <= 0 -->> element distortion')
        dV[q]=detJac*w1[q]
        G[q]=dshp[q].dot(np.linalg.inv(Jac))
    Gm=G
    if (ndm,nen) in B_BAR:
        Gm=np.broadcast_to(np.tensordot(dV,G,1)/dV.sum(),G.shape)
    return (shp,G,dV,Gm)


def element_plastic(e,ndm,ndf,nen,nqp,nst,mat,b_vec,Xe,ue,statVar,statVar0):

    # initializing vectors and stiffness matrix
    finte=np.zeros(ndf*nen)
    fvole=np.zeros(ndf*nen)
    fdyne=np.zeros(ndf*nen)     # zero: statics
    Ke=np.zeros((ndf*nen,ndf*nen))

    # tensor dimension
    tdm=3
    II=np.identity(tdm)

    hstress=np.zeros((tdm,tdm))
    hp=0.0

    Xe=np.asarray(Xe,dtype=float)
    xe=np.asarray(ue)[0:ndm,0:nen]

    (shp,Gq,dVq,Gmq)=element_gradients(e,ndm,nen,nqp,Xe)
    totdV=dVq.sum()
    # identity [tdm x ndm] for the displacement directions k
    Ik=II[:,:ndm]

    for q in range(nqp):

        dV=dVq[q]
        G=np.zeros((nen,tdm))
        G[:,:ndm]=Gq[q]

        # strain operator B_ijak, see above
        BB=0.5*(np.einsum('ik,aj->ijak',Ik,G)+np.einsum('jk,ai->ijak',Ik,G)) \
            +np.einsum('ij,ak->ijak',II,Gmq[q]-Gq[q])/3.0

        # linearized strain (plane strain: eps_p_33 is not 0)
        eps=np.einsum('ijak,ka->ij',BB,xe)

        # material law with the history of the last converged increment
        ih=NHEAD+NHIST*q
        epsp_n=stress_to_tensor(statVar0[ih:ih+6])
        [sig,EE,epsp,p]=j2_material(tdm,mat.Parameter,eps,epsp_n,
                                    statVar0[ih+6])
        statVar[ih:ih+6]=stress_to_voigt(epsp)
        statVar[ih+6]=p

        hstress+=sig*dV
        hp+=p*dV

        # element rhs and stiffness, order of the dofs: node a, direction k
        fvole+=np.outer(shp[q],b_vec).reshape(ndm*nen)*dV
        finte-=np.einsum('ijak,ij->ak',BB,sig).reshape(ndm*nen)*dV
        EB=np.tensordot(EE,BB,2)
        Ke+=np.tensordot(BB,EB,((0,1),(0,1))).reshape(ndm*nen,ndm*nen)*dV

    # averaged values for the output
    statVar[0:9]=(hstress/totdV).reshape(9)
    statVar[9]=totdV
    statVar[10]=hp/totdV

    return (fvole,fdyne,finte,Ke)
