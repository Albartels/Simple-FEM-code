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
