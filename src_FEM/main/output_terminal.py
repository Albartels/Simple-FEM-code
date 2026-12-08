#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Output of nodal displacements and forces to the terminal
#
# coded by abartels
###############################################################################


def output_terminal(ndm,ndf,nnp,X1,u,forces):

    # header line: node, coordinates and the given quantity
    def header(quantity):
        text='  Node'
        for ii in range(ndm):
            text+='      %1i Coord' %(ii+1)
        for ii in range(ndf):
            text+='      %1i %s' %(ii+1,quantity)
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


def output_contact(ndm,ndf,contact,fcont):

    # gap and contact force of all slave nodes
    print('*'*72)
    print('*'*3+' C O N T A C T  (penalty, type: %s)' %contact.type)
    print('*'*72)
    text='  Node          Gap'
    for ii in range(ndm):
        text+='    %1i F_contact' %(ii+1)
    print(text)
    for ii,node in enumerate(contact.slave_nodes):
        text='%6i  %+8.4E' %(node,contact.gap[ii])
        for jj in range(ndm):
            text+='  %+8.4E' %fcont[(node-1)*ndf+jj]
        print(text)
    print('\n')

    return 0


def output_tie(ndf,tie,ftie):

    # tie (constraint) forces on the slave and master nodes
    print('\n'+'*'*72)
    print('*'*3+' T I E   F O R C E S  (slave and master nodes)')
    print('*'*72)
    text='  Node'
    for ii in range(ndf):
        text+='      %1i Force' %(ii+1)
    print(text)
    for inp in sorted(set(dof//ndf for dof in tie.tieDofs)):
        text='%6i' %(inp+1)
        for ii in range(ndf):
            text+='  %+8.4E' %ftie[inp*ndf+ii]
        print(text)
