#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Check: can the frictional heat be included in the first law of
# thermodynamics? The heat source of a slipping contact node is
#
#   D_i = t_i * (slip of the anchor point in the increment) / dt
#
# The friction force t and the anchor point (history variable) are already
# available. This script calculates the dissipated work of
# examples/contact_press_slide_2d.inp from these quantities and compares it
# with the energy balance
#
#   external work = elastic energy + penalty energy + frictional dissipation
#
# The code is not changed, the routines are only observed. The balance has an
# error of first order in the time increment (implicit Euler, trapezoidal
# rule of the external work): it is evaluated for decreasing increments.
# usage (from the folder containing FEM.py): python docs/check_friction_heat.py
#
# coded by abartels
###############################################################################

import contextlib
import io
import os
import re
import sys
import tempfile

import numpy as np

ROOT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')
sys.path.insert(0,ROOT)

import FEM
from src_FEM.contact import penalty_contact_nts as nts
from src_FEM.main.assembly import assembly
from src_FEM.main.sparse_matrix import SparseAssembler


def energies(ninc):
    # ninc: number of increments of each step
    text=open(os.path.join(ROOT,'examples','contact_press_slide_2d.inp')).read()
    text=re.sub(r'INC=\d+','INC=%i' %(10*ninc),text)
    text=re.sub(r'\*STATIC\n[^\n]*','*STATIC\n%.12g, 1.' %(1.0/ninc),text)

    current=[]                      # (t, slip) of the last assembly
    result={'diss':0.0,'work':0.0,'u':None,'f':None}

    nts_friction=nts.nts_friction
    contact_nts=FEM.contact_nts
    commit=FEM.friction_commit
    terminal=FEM.output_terminal

    def observe_friction(xs,x1,x2,xi0,*args):
        res=nts_friction(xs,x1,x2,xi0,*args)
        current.append((res[3],np.linalg.norm(x2-x1)*(res[4]-xi0)))
        return res

    def observe_contact(*args):
        current.clear()
        return contact_nts(*args)

    def observe_commit(contact,factor):
        result['diss']+=sum(t*slip for (t,slip) in current)
        return commit(contact,factor)

    def observe_output(ndm,ndf,nnp,X1,u,forces):
        u0=result['u'] if result['u'] is not None else np.zeros_like(u)
        f0=result['f'] if result['f'] is not None else np.zeros_like(u)
        # reaction forces at the top of the block (no contact nodes)
        top=np.repeat(X1[:,1]>X1[:,1].max()-1.0e-9,ndf)
        result['work']+=0.5*np.sum(((forces+f0)*(u-u0))[top])
        result['u'],result['f']=u.copy(),forces.copy()

    nts.nts_friction=observe_friction
    FEM.contact_nts=observe_contact
    FEM.friction_commit=observe_commit
    FEM.output_terminal=observe_output
    try:
        with tempfile.TemporaryDirectory() as tmp:
            fn=os.path.join(tmp,'model.inp')
            with open(fn,'w') as f:
                f.write(text)
            with contextlib.redirect_stdout(io.StringIO()):
                res=FEM.fem(fn,tmp,return_all=True)
    finally:
        nts.nts_friction=nts_friction
        FEM.contact_nts=contact_nts
        FEM.friction_commit=commit
        FEM.output_terminal=terminal

    # elastic energy 1/2 u K u
    u=res['u']
    n=len(u)
    K=SparseAssembler(n)
    nel=len(res['elements'])
    uu=np.column_stack([u,u])
    assembly(2,2,res['nnp'],nel,res['elements'],np.zeros((nel,2)),uu,
             np.zeros(n),np.zeros(n),np.zeros(n),K)
    elastic=0.5*u.dot(K.tocsr().dot(u))
    c=res['contacts'][0]
    gap=np.where(np.isnan(c.gap),0.0,np.minimum(c.gap,0.0))
    penalty=0.5*c.penalty*np.sum(gap**2)+0.5*np.sum(c.tforce**2)/c.eps_T
    return (result['work'],elastic,penalty,result['diss'])


if __name__=='__main__':
    print('increments  ext. work    elastic    penalty   friction  '
          'imbalance')
    for ninc in [10,20,40]:
        (work,elastic,penalty,diss)=energies(ninc)
        print('%10i  %9.5f  %9.5f  %9.5f  %9.5f  %9.5f  (%.1f%% of the '
              'friction work)' %(ninc,work,elastic,penalty,diss,
              work-elastic-penalty-diss,
              100*(work-elastic-penalty-diss)/diss))
