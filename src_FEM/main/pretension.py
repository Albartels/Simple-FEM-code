#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Bolt pretension with a pre-tension section, comparable to
# *PRE-TENSION SECTION in Abaqus (PRETS179 in Ansys), theory and example:
# docs/bolt_pretension.md
#
# The bolt shank is cut at an internal plane section. The section nodes are
# duplicated (side A: elements of the section surface, side B: elements
# behind it) and coupled by one additional unknown, the adjustment delta:
#
#       u_A = u_B + delta*n         n : unit normal from side A to side B
#
# delta>0: the two halves overlap, i.e. the bolt is shortened (tightened).
# delta is dof 1 of a pre-tension node, which is not part of the mesh. The
# constraint has the form u_s = C u_m and is eliminated together with ties
# and couplings (tie_constraint.py). The elimination gives the equation
#
#       n . sum_A fint_A + F_V = 0
#
# for delta, i.e. the force F_V at delta is the axial force of the bolt.
#
# Analysis:
#   1) tightening (t <= tightening time): delta is free, the force F_V acts
#      on it and is increased linearly from 0 to F_V
#   2) operation  (t >  tightening time): delta is locked (like a dirichlet
#      dof) and the bolt force F_S is the reaction at delta. It changes with
#      the operating load, which is scaled by the load curve as usual.
# The tightening time counts from the beginning of the step with *BOLT LOAD.
# Before this step delta is free without force (bolt without load), after it
# delta stays locked in all following steps.
#
# Input (see read_inp.py):
#   *PRE-TENSION SECTION, NAME=name, SURFACE=surface, NODE=node
#   *BOLT LOAD, TIGHTENING TIME=t       name of the section, F_V
#
# pretensions=[{'name':..,            # name of the section
#               'node':n,             # pre-tension node (delta: dof 1)
#               'pairs':[[a,b],..],   # nodes of side A and side B
#               'normal':n,           # unit normal from A to B
#               'force':F_V,'time':t, # tightening time (step time)
#               'step':k,             # step with *BOLT LOAD (0: first)
#               'start':t0}]          # total time at its beginning (None:
#                                     # not reached yet, set in FEM.py)
#
# Assumptions: small strains, the normal n does not rotate, plane section
#
# coded by abartels
###############################################################################

import numpy as np

from src_FEM.main.help_functions import facet_area_vector

# relative tolerance for time comparison and planarity
TOL=1.0e-6


###############################################################################
# preprocessing: cut the mesh at the section surface
# (works on the node/element labels of the input file, before the internal
#  numbering is created)
###############################################################################
def split_section(model,section,faces_of_type):
    # model        : Model of read_inp.py (nodes and elements are changed)
    # section      : dict with 'name','surface','node','block'
    # faces_of_type: element faces (local node numbers) per element type
    # returns node pairs [[a,b],...] (labels) and the normal n (A -> B)
    b=section['block']
    if section['surface'] not in model.element_surfaces:
        b.error('SURFACE %s has to be a surface with TYPE=ELEMENT'
                %section['surface'])
    (faces,bs)=model.element_surfaces[section['surface']]
    ndm=0
    facets=[]
    normal=np.zeros(3)

    def coor(labels):
        X=np.zeros((len(labels),3))
        for ii,n in enumerate(labels):
            X[ii,:ndm]=model.nodes[n][:ndm]
        return X

    for (e,face,ls) in faces:
        (etype,cn)=model.elements[e]
        if etype not in faces_of_type or face not in faces_of_type[etype]:
            bs.error('face %s of element type %s not supported for a '
                     'pre-tension section' %(face,etype),ls)
        loc=faces_of_type[etype][face]
        ndm=2 if len(loc)==2 else 3
        nodes=[cn[ii] for ii in loc]
        facets.append(nodes)
        # area weighted normal, pointing out of the element (side A)
        X=coor(nodes)
        if ndm==2:
            nf=np.array([X[1,1]-X[0,1],X[0,0]-X[1,0],0.0])
        else:
            nf=facet_area_vector(X)
        if np.dot(nf,X.mean(axis=0)-coor(cn).mean(axis=0))<0.0:
            nf=-nf
        normal+=nf
    if len(facets)==0 or np.linalg.norm(normal)==0.0:
        b.error('pre-tension surface %s is empty or has no unique normal'
                %section['surface'])
    normal=normal/np.linalg.norm(normal)

    snodes=list(dict.fromkeys(n for f in facets for n in f))
    X=coor(snodes)
    X0=X.mean(axis=0)
    size=np.max(np.linalg.norm(X-X0,axis=1))
    if np.max(np.abs((X-X0).dot(normal)))>TOL*size:
        b.error('the pre-tension surface %s has to be plane'
                %section['surface'])

    # elements at the section: side A or side B
    sset=set(snodes)
    side={}
    for e in model.element_order:
        (etype,cn)=model.elements[e]
        if sset.intersection(cn):
            if len(cn)>2 and etype not in faces_of_type:
                b.error('pre-tension surface %s: element %i (%s) at the '
                        'section is not supported' %(section['surface'],e,
                                                     etype))
            dist=(coor(cn).mean(axis=0)-X0).dot(normal)
            side[e]='A' if dist<0.0 else 'B'

    # the section has to cut the body completely: the faces between
    # elements of side A and B have to be exactly the section facets
    def faces_of(s):
        return {frozenset(model.elements[e][1][ii] for ii in loc)
                for e in side if side[e]==s
                for loc in faces_of_type.get(model.elements[e][0],
                                             {}).values()}
    interface=faces_of('A').intersection(faces_of('B'))
    section_faces={frozenset(f) for f in facets}
    if section_faces-interface:
        b.error('the pre-tension surface %s has to be inside of the body '
                '(elements with the same face on both sides of every face)'
                %section['surface'])
    if interface-section_faces:
        b.error('the pre-tension surface %s has to cut the body completely '
                '(%i element faces in the plane of the section are missing)'
                %(section['surface'],len(interface-section_faces)))
    # different faces on both sides (e.g. C3D8 and C3D4) are not found above:
    # after the cut both sides must not have any other common nodes
    def nodes_of(s):
        return {n for e in side if side[e]==s
                and len(model.elements[e][1])>2 for n in model.elements[e][1]}
    common=(nodes_of('A') & nodes_of('B'))-sset
    if common:
        b.error('the pre-tension surface %s has to cut the body completely '
                '(both sides are still connected, e.g. at node %i)'
                %(section['surface'],min(common)))

    # side A gets new nodes; side B keeps the original nodes, so boundary
    # conditions defined at section nodes (e.g. symmetry) act on the
    # independent nodes and are transferred to side A by the constraint
    new={}
    label=max(model.nodes)
    for n in snodes:
        label+=1
        new[n]=label
        model.nodes[label]=list(model.nodes[n])
        model.node_order.append(label)
    for e in side:
        if side[e]=='A':
            (etype,cn)=model.elements[e]
            model.elements[e]=(etype,[new.get(n,n) for n in cn])
    return [[new[n],n] for n in snodes],normal[:ndm]


###############################################################################
# constraints u_A = u_B + delta*n: [slave dof, [master dofs], [coeffs], info]
###############################################################################
def pretension_constraints(pretensions,ndf):
    constraints=[]
    for p in pretensions:
        for (a,b) in p['pairs']:
            for jj in range(ndf):
                mdofs=[(b-1)*ndf+jj]
                coeffs=[1.0]
                # (the temperature dof jj=ndm is continuous)
                if jj<len(p['normal']) and abs(p['normal'][jj])>1.0e-14:
                    mdofs.append(pretension_dof(p,ndf))
                    coeffs.append(p['normal'][jj])
                constraints.append([(a-1)*ndf+jj,mdofs,coeffs,
                    {'name':p['name'],'kind':'pre-tension section',
                     'node':a,'dof':jj+1}])
    return constraints


def pretension_dof(p,ndf):
    # global dof index of the adjustment delta
    return (p['node']-1)*ndf


def is_locked(p,time):
    # time: total time; p['start']: total time at the beginning of the step
    # with *BOLT LOAD (None: this step has not been reached yet)
    return p['start'] is not None and \
        time-p['start']>p['time']*(1.0+TOL)


def tightening_force(p,time):
    # force at delta: linear ramp during tightening, no force if locked or
    # before the step with *BOLT LOAD
    if p['start'] is None or is_locked(p,time):
        return 0.0
    return p['force']*min((time-p['start'])/p['time'],1.0)


def next_tightening(pretensions,t0,t1):
    # first end of tightening within the increment t0..t1 (None: no one)
    ends=[p['start']+p['time'] for p in pretensions if p['start'] is not None
          and t0<p['start']+p['time']*(1.0-TOL)
          and p['start']+p['time']*(1.0+TOL)<t1]
    return min(ends) if len(ends)>0 else None


###############################################################################
# results of a converged load step
###############################################################################
def pretension_results(pretensions,ndf,time,u,fsur,freac):
    # bolt force: applied force (tightening) or reaction at delta (locked)
    results=[]
    for p in pretensions:
        dof=pretension_dof(p,ndf)
        results.append({'name':p['name'],'time':time,
                        'locked':is_locked(p,time),
                        'force':fsur[dof]+freac[dof],
                        'adjustment':u[dof]})
    return results


def output_pretension(results):
    print('\n'+'*'*72)
    print('*'*3+' B O L T   P R E T E N S I O N')
    print('*'*72)
    print('  Section           State         Bolt force   Adjustment')
    for r in results:
        print('  %-16s  %-10s  %+12.6E  %+8.4E'
              %(r['name'][:16],'locked' if r['locked'] else 'tightening',
                r['force'],r['adjustment']))
    print('\n')
