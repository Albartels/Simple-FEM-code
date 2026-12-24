#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Generates examples/bolt_pretension_3d.inp: M10 through bolt with two
# clamped plates (quarter model), see docs/bolt_pretension.md
#
# usage: python docs/generate_bolt_pretension_3d.py [output file]
#
# coded by abartels
###############################################################################

import os
import sys

import numpy as np

# geometry [mm]
R_S=5.0                             # radius of the shank
R_H=5.5                             # radius of the hole
R_W=8.0                             # radius of the bearing surface (head)
R_P=20.0                            # outer radius of the plates
T_P=10.0                            # thickness of one plate
H_K=6.4                             # height of head and nut
# mesh
N=3                                 # core: N x N elements, 2N on 90 degrees
RINGS_HEAD=[R_H,6.75,R_W]
RINGS_PLATE=[R_H,6.75,R_W,10.5,14.5,R_P]
Z_SHANK=np.linspace(-T_P,T_P,9)
NZ_HEAD=3
NZ_PLATE=4
OVERLAP=1.0e-5                      # initial overlap of the contacts
# material [N/mm^2], loads [N] (full joint, the model gets 1/4)
E_BOLT,E_PLATE,NU=210000.0,70000.0,0.3
F_V,F_A=28000.0,16000.0
PENALTY=1.0e6                       # contact penalty [N/mm^3]

ANGLES=np.linspace(0.0,0.5*np.pi,2*N+1)


class Mesh():
    def __init__(self):
        self.X=[]
        self.elements={'BOLT':[],'PLATES':[]}
        self.nel=0

    def layer(self,xy,z):
        # adds nodes (x,y) at height z, returns the node numbers
        n0=len(self.X)
        self.X+=[[x,y,z] for (x,y) in xy]
        return list(range(n0+1,n0+1+len(xy)))

    def extrude(self,part,low,up,quads):
        # one layer of hexahedrons: S1 = lower face, S2 = upper face
        first=self.nel+1
        for q in quads:
            self.nel+=1
            self.elements[part].append([self.nel]+[low[ii] for ii in q]
                                       +[up[ii] for ii in q])
        return list(range(first,self.nel+1))


def ring(r):
    return [(r*np.cos(a),r*np.sin(a)) for a in ANGLES]


def ring_quads(inner,outer):
    return [[inner[i],outer[i],outer[i+1],inner[i+1]] for i in range(2*N)]


def core_section():
    # square core + ring of the shank: points and quads (index lists)
    a=0.6*R_S
    pts,idx=[],{}
    for j in range(N+1):
        for i in range(N+1):
            s,t=i/N,j/N
            f=1.0-0.12*s*t          # corner slightly moved inwards
            idx[(i,j)]=len(pts)
            pts.append((a*s*f,a*t*f))
    quads=[[idx[(i,j)],idx[(i+1,j)],idx[(i+1,j+1)],idx[(i,j+1)]]
           for j in range(N) for i in range(N)]
    edge=[idx[(N,j)] for j in range(N+1)]+[idx[(i,N)]
                                           for i in range(N-1,-1,-1)]
    n0=len(pts)
    pts+=ring(R_S)
    outer=list(range(n0,n0+2*N+1))
    return pts,quads+ring_quads(edge,outer),outer


def build():
    m=Mesh()
    pts,quads,outer=core_section()
    # head: core section + rings up to the bearing radius
    hpts,hrings=list(pts),[]
    last=outer
    for r in RINGS_HEAD:
        new=list(range(len(hpts),len(hpts)+2*N+1))
        hpts+=ring(r)
        hrings.append(ring_quads(last,new))
        last=new
    npts=len(pts)

    # shank
    layers=[m.layer(pts,z) for z in Z_SHANK]
    shank=[m.extrude('BOLT',layers[k],layers[k+1],quads)
           for k in range(len(layers)-1)]
    cut=shank[len(shank)//2-1]                        # faces S2 at z=0
    # head (z>0) and nut (z<0)
    hquads=quads+[q for rr in hrings for q in rr]
    nc=len(quads)                                     # elements below r=R_S
    zh=np.linspace(0.0,H_K,NZ_HEAD+1)
    first=layers[-1]+m.layer(hpts[npts:],T_P)
    low,head=first,[]
    for z in zh[1:]:
        up=m.layer(hpts,T_P+z)
        head.append(m.extrude('BOLT',low,up,hquads))
        low=up
    first=layers[0]+m.layer(hpts[npts:],-T_P)
    up,nut=first,[]
    for z in zh[1:]:
        low=m.layer(hpts,-T_P-z)
        nut.append(m.extrude('BOLT',low,up,hquads))
        up=low

    # plates
    ppts=[p for r in RINGS_PLATE for p in ring(r)]
    rid=lambda k: list(range(k*(2*N+1),(k+1)*(2*N+1)))
    pquads=[q for k in range(len(RINGS_PLATE)-1)
            for q in ring_quads(rid(k),rid(k+1))]
    plates=[]
    for (z0,z1) in [(-0.5*OVERLAP,T_P+0.5*OVERLAP),
                    (-T_P-0.5*OVERLAP,0.5*OVERLAP)]:
        zz=np.linspace(z0,z1,NZ_PLATE+1)
        lay=[m.layer(ppts,z) for z in zz]
        el=[m.extrude('PLATES',lay[k],lay[k+1],pquads)
            for k in range(NZ_PLATE)]
        plates.append((lay,el))
    nb=2*N*(len(RINGS_HEAD)-1)                        # faces below the head
    nb0=nc+2*N                          # first head element with r > R_H
    faces={'BOLT_CUT':(cut,'S2'),
           'HEAD_BEARING':(head[0][nb0:],'S1'),
           'NUT_BEARING':(nut[0][nb0:],'S2'),
           'INTERFACE':(plates[0][1][0],'S1'),
           'PLATE1_TOP':(plates[0][1][-1][:nb],'S2'),
           'PLATE2_TOP':(plates[1][1][-1],'S2'),
           'PLATE2_BOTTOM':(plates[1][1][0][:nb],'S1')}
    return m,faces,layers[len(layers)//2][0]


def centroid(m,faces):
    # area weighted average of the nodes (as in the distributing coupling)
    con={e[0]:e[1:] for part in m.elements.values() for e in part}
    X=np.array(m.X)
    (els,face)=faces
    loc=[0,1,2,3] if face=='S1' else [4,5,6,7]
    S,A=np.zeros(3),0.0
    for e in els:
        Xf=X[[con[e][ii]-1 for ii in loc]]
        a=0.5*np.linalg.norm(np.cross(Xf[2]-Xf[0],Xf[3]-Xf[1]))
        S+=a*Xf.mean(axis=0)
        A+=a
    return S/A


def rows(v,n=12):
    return '\n'.join(', '.join('%i' %i for i in v[k:k+n])
                     for k in range(0,len(v),n))


def write(filename):
    m,faces,center=build()
    X=np.array(m.X)
    nn=len(X)
    (rp1,rp2,pre)=(nn+1,nn+2,nn+3)
    c1,c2=centroid(m,faces['HEAD_BEARING']), \
        centroid(m,faces['NUT_BEARING'])
    out=['''*HEADING
bolt pretension (3d): M10 through bolt clamping two aluminium plates
** generated by docs/generate_bolt_pretension_3d.py, theory and comparison
** with VDI 2230: docs/bolt_pretension.md
** units: mm, N, N/mm^2. Quarter model (symmetry planes x=0 and y=0): all
** forces are 1/4 of the forces of the joint.
**
** t = 0..1: tightening with F_V = %g N (model: %g N)
** t = 1..2: bolt section locked, operating force F_A = %g N (model: %g N)
**           pulls at the bearing surfaces of head and nut (outwards)
**
*NODE''' %(F_V,F_V/4,F_A,F_A/4)]
    out+=['%i, %.8g, %.8g, %.8g' %(i+1,*np.where(np.abs(x)<1e-12,0,x))
          for i,x in enumerate(X)]
    out+=['** reference nodes: head, nut; pre-tension node',
          '%i, %.10g, %.10g, %.10g' %(rp1,*c1),
          '%i, %.10g, %.10g, %.10g' %(rp2,*c2),
          '%i, 0, 0, 0' %pre]
    for part in m.elements:
        out.append('*ELEMENT, TYPE=C3D8, ELSET=%s' %part)
        out+=[', '.join(map(str,e)) for e in m.elements[part]]
    sets={}
    sets['XSYM']=[i+1 for i in range(nn) if abs(X[i,0])<1e-9]
    sets['YSYM']=[i+1 for i in range(nn) if abs(X[i,1])<1e-9]
    for name in ['XSYM','YSYM']:
        out+=['*NSET, NSET=%s' %name,rows(sets[name])]
    for name,(els,face) in faces.items():
        out+=['*ELSET, ELSET=E_%s' %name,rows(els),
              '*SURFACE, NAME=%s, TYPE=ELEMENT' %name,
              'E_%s, %s' %(name,face)]
    out.append('''**
** cut through the shank at z=0
*PRE-TENSION SECTION, NAME=BOLT1, SURFACE=BOLT_CUT, NODE=%i
**
** head and nut on the plates, plate on plate
*CONTACT PAIR, PENALTY=%g, TYPE=SURFACE TO SURFACE
HEAD_BEARING, PLATE1_TOP
NUT_BEARING, PLATE2_BOTTOM
INTERFACE, PLATE2_TOP
**
** operating force: at the bearing surfaces of head and nut (n = 1)
*COUPLING, CONSTRAINT NAME=HEAD, REF NODE=%i, SURFACE=HEAD_BEARING
*DISTRIBUTING
3
*COUPLING, CONSTRAINT NAME=NUT, REF NODE=%i, SURFACE=NUT_BEARING
*DISTRIBUTING
3
**
*MATERIAL, NAME=STEEL
*ELASTIC
%g, %g
*MATERIAL, NAME=ALUMINIUM
*ELASTIC
%g, %g
*SOLID SECTION, ELSET=BOLT, MATERIAL=STEEL
*SOLID SECTION, ELSET=PLATES, MATERIAL=ALUMINIUM
**
** load curve of the operating force
*AMPLITUDE, NAME=OPERATION
0., 0., 1., 0., 2., 1.
*STEP
*STATIC
0.5, 2.0
*SOLVER CONTROLS
15, 1e-5
*BOUNDARY
XSYM, 1
YSYM, 2
** support in axial direction: no reaction force (loads in equilibrium)
%i, 3
%i, 1, 2
%i, 1, 2
*BOLT LOAD, TIGHTENING TIME=1.0
BOLT1, %g
*CLOAD, AMPLITUDE=OPERATION
%i, 3, %g
%i, 3, %g
*END STEP
''' %(pre,PENALTY,rp1,rp2,E_BOLT,NU,E_PLATE,NU,center,rp1,rp2,F_V/4,
      rp1,F_A/4,rp2,-F_A/4))
    with open(filename,'w') as f:
        f.write('\n'.join(out))
    print('%s: %i nodes, %i elements' %(filename,nn,m.nel))


if __name__=='__main__':
    write(sys.argv[1] if len(sys.argv)>1 else
          os.path.join(os.path.dirname(os.path.abspath(__file__)),'..',
                       'examples','bolt_pretension_3d.inp'))
