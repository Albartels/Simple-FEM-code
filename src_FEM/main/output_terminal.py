#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Output of nodal displacements and forces to the terminal
#
# coded by abartels
###############################################################################

import numpy as np


def output_terminal(ndm,ndf,nnp,X1,u,forces):

    # header line: node, coordinates and the given quantity
    def header(quantity):
        text='  Node'
        for ii in range(ndm):
            text+='      %1i Coord' %(ii+1)
        for ii in range(ndm):
            text+='      %1i %s' %(ii+1,quantity)
        # thermomechanical models: temperature, heat flow
        if ndf>ndm:
            text+='  %11s' %('Temperature' if quantity=='Displ' else
                             'Heat flow')
        return text

    def table(title,quantity,values):
        print('\n'+'*'*72)
        print('*'*3+' '+title)
        print('*'*72)
        print(header(quantity))
        for inp in range(nnp):
            text='%6i' %(inp+1)
            for ii in range(ndm):
                text+='  %+8.4E' %X1[inp,ii]
            for ii in range(ndf):
                text+='  %+8.4E' %values[inp*ndf+ii]
            print(text)

    table('D I S P L A C E M E N T S','Displ',u)
    table('F O R C E S','Force',forces)
    print('\n')

    return 0


def output_springs(elements):

    # compression and force of the springs (material law *HERTZ)
    springs=[(ee,el) for ee,el in enumerate(elements)
             if el.mat.Element_type in [4,5]]
    if len(springs)==0:
        return 0
    print('*'*72)
    print('*'*3+' S P R I N G S  (force F: compression)')
    print('*'*72)
    print('  Elem.   Node 1   Node 2  Compression        Force  State')
    for ee,el in springs:
        print('%7i  %7i  %7i  %+8.4E  %+8.4E  %s'
              %(ee+1,el.cn[0],el.cn[1],el.statVar[11],-el.statVar[10],
                'closed' if el.statVar[11]>0.0 else 'open'))
    print('\n')

    return 0


def output_contact(ndm,ndf,contact,fcont):

    # gap and contact force of all slave nodes
    # (with friction: state open/stick/slip and tangential force)
    friction=getattr(contact,'mu',0.0)>0.0 and hasattr(contact,'state')
    # mortar contact: mean gap g_j/A_j and contact pressure of slave node j
    mortar=contact.type=='mortar' and hasattr(contact,'pressure')
    print('*'*72)
    print('*'*3+' C O N T A C T  (penalty, type: %s, pair: %s)'
          %(contact.type,getattr(contact,'name','-')))
    if friction:
        print('*'*3+'   Coulomb friction: mu = %g, tangential penalty = %g'
              %(contact.mu,contact.eps_T))
    print('*'*72)
    text='  Node          Gap'
    for ii in range(ndm):
        text+='    %1i F_contact' %(ii+1)
    if friction:
        # mortar: tangential traction (like the pressure), otherwise force
        text+='  State      |t_T|' if mortar else '  State      |F_T|'
    if mortar:
        text+='     Pressure'
    heat=getattr(contact,'heat',None) is not None
    if heat:
        # heat flow into the slave node
        text+='    Heat flow'
    print(text)
    for ii,node in enumerate(contact.slave_nodes):
        text='%6i  %+8.4E' %(node,contact.gap[ii])
        for jj in range(ndm):
            text+='  %+8.4E' %fcont[(node-1)*ndf+jj]
        if friction:
            text+='  %-5s  %8.4E' %(['open','stick','slip'][contact.state[ii]],
                                    np.linalg.norm(contact.tforce[ii]))
        if mortar:
            text+='  %+8.4E' %contact.pressure[ii]
        if heat:
            text+='  %+8.4E' %fcont[(node-1)*ndf+ndm]
        print(text)
    if friction and hasattr(contact,'work_trial'):
        print('  dissipated work of the friction (total): %8.4E'
              %contact.friction_work.sum())
    print('\n')

    return 0


def output_tie(ndf,nnp,tie,ftie):

    # constraint forces (ties, couplings) on the dependent and master nodes
    print('\n'+'*'*72)
    print('*'*3+' C O N S T R A I N T   F O R C E S  (tie / coupling nodes)')
    print('*'*72)
    text='  Node'
    for ii in range(ndf):
        text+='      %1i Force' %(ii+1)
    print(text)
    for inp in sorted(set(dof//ndf for dof in tie.tieDofs if dof<nnp*ndf)):
        text='%6i' %(inp+1)
        for ii in range(ndf):
            text+='  %+8.4E' %ftie[inp*ndf+ii]
        print(text)


def output_reference_nodes(ndm,ndf,couplings,rotdofs,u,forces,ftie):

    # displacements, rotations and forces/moments (load + reaction) of the
    # coupling reference nodes
    rot=[6] if ndm==2 else [4,5,6]
    print('\n'+'*'*72)
    print('*'*3+' R E F E R E N C E   N O D E S  (couplings)')
    print('*'*72)
    text='  Node  Coupling      Type        '
    for ii in range(ndm):
        text+='      %1i Displ' %(ii+1)
    for d in rot:
        text+='   %1i Rotation' %d
    for ii in range(ndm):
        text+='      %1i Force' %(ii+1)
    for d in rot:
        text+='     %1i Moment' %d
    print(text)
    for c in couplings:
        R=c['ref_node']
        text='%6i  %-12s  %-12s' %(R,c['name'][:12],c['type'])
        for ii in range(ndm):
            text+='  %+8.4E' %u[(R-1)*ndf+ii]
        for d in rot:
            text+=('  %+8.4E' %u[rotdofs[(R,d)]]) if (R,d) in rotdofs \
                else '          --'
        for ii in range(ndm):
            text+='  %+8.4E' %forces[(R-1)*ndf+ii]
        for d in rot:
            text+=('  %+8.4E' %forces[rotdofs[(R,d)]]) if (R,d) in rotdofs \
                else '          --'
        print(text)
    print('  (Force/Moment: applied load + reaction at the reference node)')
    print('\n')
