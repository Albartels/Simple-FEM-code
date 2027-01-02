#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Reader for input files in (a subset of) the Abaqus input format (.inp).
#
# The file is read keyword by keyword and converted into the input quantities
# of the code:
#   (name,nparts,nmat,ndf,ndm,nst,nnp,nel,nen,nqp,X1,connectivity,
#    material_number,material,
#    drlt,drltLoad,neum,neumLoad,b_vec,loadcurve,
#    solveparameter,contactparameter,ties,couplings,pretensions,
#    steps)
# nst, nen, nqp and connectivity: lists with one entry per element, because
# different element types can be combined in one model
# b_vec: body force vector of every element [nel x ndm]
# the quantities up to couplings describe the first step, steps: all steps,
# see read_steps
#
# General rules (as in Abaqus):
#   - lines starting with ** are comments
#   - keyword lines start with *, parameters are separated by commas:
#       *KEYWORD, PARAM1=VALUE, PARAM2
#   - data lines are comma separated
#   - keywords and parameters are case insensitive, names (sets, materials,
#     surfaces) are case insensitive as well
#   - node and element numbers can be arbitrary (positive) integers, they are
#     renumbered internally in order of appearance (1,2,...,nnp)
#
# Supported keywords (model data):
#   *HEADING                    title (following data lines)
#   *INCLUDE, INPUT=file        include another file (path relative to file)
#   *NODE [, NSET=name]         node, x [, y [, z]]
#   *ELEMENT, TYPE=type [, ELSET=name]
#                               element, node_1, ..., node_nen
#       type: T1D2  2-node truss in 1d                  (no Abaqus type)
#             CPE4  4-node plane strain quadrilateral
#             T3D2  2-node truss in 3d
#             C3D8  8-node hexahedron
#             C3D4  4-node tetrahedron (linear)
#             C3D10 10-node tetrahedron (quadratic)
#       different element types can be combined in one model, if they have
#       the same dimension (T3D2, C3D8, C3D4 and C3D10)
#   *NSET, NSET=name [, GENERATE]       nodes / node sets  or  start,end,inc
#   *ELSET, ELSET=name [, GENERATE]     elements / el. sets or start,end,inc
#   *MATERIAL, NAME=name
#   *ELASTIC                    E [, nu]
#   *PLASTIC [, HARDENING=ISOTROPIC]
#                               sigma, eps_p [, theta]  (one line per point)
#                               J2 plasticity with multilinear isotropic
#                               hardening (together with *ELASTIC): yield
#                               stress and equivalent plastic strain, the
#                               first point has eps_p=0; linear between the
#                               points, constant behind the last one
#                               theta: temperature of the curve, one block of
#                               lines per temperature (thermoplasticity)
#   *INELASTIC HEAT FRACTION    eta (default 0.9): Taylor-Quinney coefficient,
#                               part of the plastic work converted to heat
#                               (without this keyword: no heat)
#   *HERTZ                      delta_0, k [, n]        (no Abaqus keyword)
#                               force law of a spring (T3D2), e.g. a ball:
#                               F = k (delta+delta_0)^n, compression only
#                               delta_0: >0 preload, <0 clearance
#                               n: exponent (default 1.5: Hertz)
#       TYPE=GROOVE             the nodes are the centres of curvature of the
#                               two grooves, the contact angle follows the
#                               displacements. Second data line: axis point
#                               (x, y, z), axis direction (x, y, z), lead
#   Thermomechanical models (temperature as additional dof, number 11 as in
#   Abaqus), active if the materials have *CONDUCTIVITY:
#   *CONDUCTIVITY               k        (isotropic heat conduction)
#   *EXPANSION                  alpha    (thermal expansion, optional)
#   *DENSITY                    rho      (both only for transient steps)
#   *SPECIFIC HEAT              c        (per mass)
#   *PHYSICAL CONSTANTS, ABSOLUTE ZERO=theta_Z
#                               activates the thermoelastic coupling in the
#                               first law of thermodynamics
#   *INITIAL CONDITIONS, TYPE=TEMPERATURE
#                               node|nset, temperature (default 0)
#   *SOLID SECTION, ELSET=name, MATERIAL=name [, FORMULATION=TENSOR|VOIGT]
#                               optional data line: cross section area
#                               (required for truss elements T1D2, T3D2,
#                               not used for springs with *HERTZ)
#                               FORMULATION (no Abaqus parameter, not for
#                               truss elements): element routine in tensor
#                               notation (default) or the faster one in
#                               Voigt notation, same results
#   *AMPLITUDE, NAME=name       t1, a1, t2, a2, ...  (load curve)
#
# Supported keywords (history data, one or several steps):
#   *STEP [, INC=n] [, NAME=name] [, EXTRAPOLATION=NO|LINEAR]
#                               n: maximum number of increments (maxstep,
#                               default max(100, period/dt)); when it is
#                               reached, the step ends (also before the end
#                               of the period)
#                               EXTRAPOLATION=LINEAR: the Newton iteration
#                               starts with the increment of the solution of
#                               the last increment, scaled with the time
#                               increment (default NO, unlike Abaqus)
#   *STATIC [, DIRECT]          dt, time period [, dt_min [, dt_max]]
#                               automatic incrementation: an increment
#                               without convergence is repeated with half
#                               the time increment (cutback), stop with an
#                               error below dt_min (default min(dt,
#                               1e-5*period)); after two increments with
#                               fast convergence the time increment is
#                               increased by 1.5 up to dt_max (default: dt,
#                               i.e. only after a cutback)
#                               DIRECT: fixed time increments dt, stop with
#                               an error without convergence
#   *COUPLED TEMPERATURE-DISPLACEMENT [, STEADY STATE] [, DIRECT]
#                               as *STATIC, for thermomechanical models: the
#                               time is the physical time of the heat
#                               conduction (STEADY STATE: no heat capacity)
#   *SOLVER CONTROLS            maxiter, tol            (no Abaqus keyword)
#                               (also for the following steps)
#   *BOUNDARY [, AMPLITUDE=name] [, OP=MOD|NEW]
#                               node|nset, first dof [, last dof [, value]]
#                               node|nset, ENCASTRE | PINNED
#                               rigid surface, first dof [, last dof [, value]]
#                               (translation of a rigid surface)
#   *CLOAD [, AMPLITUDE=name] [, OP=MOD|NEW]
#                               node|nset, dof, value
#                               (temperature: dof 11)
#   *CFLUX [, AMPLITUDE=name] [, OP=MOD|NEW]
#                               node|nset, 11, heat flow into the node
#   *DLOAD [, AMPLITUDE=name]   elset, BX|BY|BZ, value    (body force, only
#                               in the model data or the first step)
#   *END STEP
#   The prescribed values of a step are scaled with one load curve (step
#   time): the amplitude referenced in the step (value = a(t)*value),
#   otherwise (only one step) the only defined amplitude, otherwise a linear
#   ramp over the step from the value at the beginning of the step to the
#   new value (Abaqus default for *STATIC).
#   Several steps (as in Abaqus): boundary conditions, loads and rigid
#   surface translations remain active in the following steps with their
#   final values until they are redefined; OP=NEW removes the boundary
#   conditions (the dofs are free at once) or loads (ramped down to zero)
#   of the previous steps. A new boundary condition starts at the current
#   displacement. Boundary conditions of the model data hold in all steps.
#   Each step is solved with its own *STATIC (incrementation); it is not a
#   staggered scheme: every increment is solved monolithically.
#
# Contact (penalty, simplified, see contactparameter below):
#   *SURFACE, NAME=name, TYPE=NODE      node|nset           (slave surface)
#   (slave surface: node surface or element surface, master surface of a
#    deformable body: element surface; 2d: node-to-segment, 3d:
#    node-to-surface contact on bilinear faces or triangles, the faces of
#    C3D10 are divided into 4 triangles)
#   *SURFACE, NAME=name, TYPE=ELEMENT   element|elset, S1..S6
#                                       (element faces, CPE4: S1=n1-n2,
#                                        S2=n2-n3, S3=n3-n4, S4=n4-n1,
#                                        C3D8: S1=n1-n2-n3-n4,
#                                        S2=n5-n8-n7-n6, S3=n1-n5-n6-n2,
#                                        S4=n2-n6-n7-n3, S5=n3-n7-n8-n4,
#                                        S6=n4-n8-n5-n1,
#                                        C3D4: S1=n1-n2-n3, S2=n1-n4-n2,
#                                        S3=n2-n4-n3, S4=n3-n4-n1,
#                                        C3D10: with the mid-side nodes)
#   *RIGID SURFACE, NAME=name, TYPE=PLANE [, TEMPERATURE=theta_R]
#                               (no Abaqus keyword, theta_R: for *GAP
#                                CONDUCTANCE, also with TYPE=CIRCLE)
#                               point x, y [, z]
#                               outward normal nx, ny [, nz]
#   *RIGID SURFACE, NAME=name, TYPE=CIRCLE             (no Abaqus keyword)
#                               center x, y [, z]
#                               radius
#                               optional: direction of half circle dx, dy [,dz]
#   *CONTACT PAIR, PENALTY=eps [, TYPE=NODE TO SURFACE | SURFACE TO SURFACE]
#                               slave surface, master surface
#                               (SURFACE TO SURFACE: mortar contact, 3d,
#                                slave and master: element surfaces,
#                                eps: pressure per length of penetration)
#   *CONTACT PAIR, PENALTY=eps  slave surface, master surface
#                               (several pairs: several data lines or
#                                several *CONTACT PAIR blocks)
#   *SURFACE INTERACTION, NAME=name     (no data lines)
#   *FRICTION [, PENALTY=eps_T]         mu   (Coulomb friction coefficient,
#                                       eps_T: tangential penalty, default:
#                                       PENALTY of the contact pair)
#   *GAP HEAT GENERATION        eta, beta   (thermomechanical models: part of
#                               the frictional work converted to heat, default
#                               1, part of the heat flowing into the slave
#                               surface, default 0.5)
#   *GAP CONDUCTANCE            h_c (heat flow per area and temperature
#                               difference of the closed contact)
#                               (both after *SURFACE INTERACTION, not for
#                               3d contact between deformable bodies)
#   *CONTACT PAIR, PENALTY=eps [, INTERACTION=name]
#                               (without INTERACTION or *FRICTION:
#                                frictionless)
#   contactparameter: list with one entry [slave,master,parameter,friction]
#     per pair (slave/master: surface names, friction: None or
#     {'mu':mu,'penalty':eps_T}), parameter:
#     rigid plane : [penalty,slave_nodes,'plane',X_R,normal,u_R]
#     rigid circle: [penalty,slave_nodes,'circle',center,radius,u_R,half]
#     deformable  : [penalty,slave_nodes,'nts',master_segments]
#     mortar (3d) : [penalty,slave_nodes,'mortar',master_faces,slave_faces]
#                   (master segments: 2 nodes in 2d, 3 or 4 nodes in 3d,
#                    faces: 3, 4 or 6 nodes, outward normal)
#   (empty list if no contact pair is defined)
#
# Tie constraints (master-slave coupling, see tie_constraint.py):
#   *TIE, NAME=name [, POSITION TOLERANCE=x] [, ADJUST=YES|NO]
#         [, TYPE=SURFACE TO SURFACE | NODE TO SURFACE]
#                               slave surface, master surface
#       master: element surface (2d: line tie, 3d: surface tie)
#       slave : element surface or node surface (TYPE=NODE, always
#               node-to-surface)
#       defaults as in Abaqus: ADJUST=YES, TYPE=SURFACE TO SURFACE,
#       POSITION TOLERANCE: 5% of the typical master facet size
#   ties: list of tie definitions (empty list if no tie is defined)
#
# Coupling constraints (reference node <-> surface, see
# coupling_constraint.py):
#   *COUPLING, CONSTRAINT NAME=name, REF NODE=node|nset, SURFACE=surface
#              [, INFLUENCE RADIUS=r]
#   followed by
#   *KINEMATIC                  (RBE2: rigid coupling)
#   or
#   *DISTRIBUTING [, WEIGHTING METHOD=UNIFORM|LINEAR|QUADRATIC|CUBIC]
#                               (RBE3: weighted average)
#       data lines (optional): first dof [, last dof]   (default: all dofs)
#       2d: dofs 1,2 and 6 (rotation about z), 3d: dofs 1-6
#   The reference node gets rotational dofs (selected in the coupling), which
#   can be used in *BOUNDARY and *CLOAD (moments).
#   couplings: list of coupling definitions (empty list if none)
#
# Bolt pretension (see pretension.py):
#   *PRE-TENSION SECTION, NAME=name, SURFACE=surface, NODE=node|nset
#                               surface: element surface inside the bolt,
#                               which cuts the shank completely (the mesh is
#                               cut automatically)
#                               node: pre-tension node, not part of the mesh
#   *BOLT LOAD, TIGHTENING TIME=t                      (no Abaqus keyword)
#                               name of the section, pretension force F_V
#       t<=TIGHTENING TIME: the force is increased linearly to F_V,
#       afterwards the section is locked (independent of the load curve).
#       t is the time of the step with *BOLT LOAD; the section stays locked
#       in the following steps
#   pretensions: list of pre-tension sections (empty list if none)
#
# coded by abartels
###############################################################################

import os
import numpy as np

from src_FEM.main.coupling_constraint import rotation_dofs, valid_dofs
from src_FEM.main.pretension import split_section, TOL
from src_FEM.main.help_functions import facet_area_vector, local_dof, \
    TEMPERATURE
from src_FEM.contact.penalty_contact_nts3d import linear_triangles
from src_FEM.element.element_plastic import NHEAD, NHIST
from src_FEM.element.element_thermoplastic import NHEAD_TP
from src_FEM.element.element_thermoelastic import NST_THERMO


# element types: ndm, nen, nqp, nst, Element_type (see assembly.py)
ELEMENT_TYPES={
    'T1D2':{'ndm':1,'nen':2,'nqp':1,'nst':2,'Element_type':2},
    'T3D2':{'ndm':3,'nen':2,'nqp':1,'nst':15,'Element_type':3},
    'CPE4':{'ndm':2,'nen':4,'nqp':4,'nst':10,'Element_type':1},
    'C3D8':{'ndm':3,'nen':8,'nqp':8,'nst':10,'Element_type':1},
    'C3D4':{'ndm':3,'nen':4,'nqp':1,'nst':10,'Element_type':1},
    'C3D10':{'ndm':3,'nen':10,'nqp':4,'nst':10,'Element_type':1},
}

# truss elements: the section needs the cross section area
TRUSS_TYPES=['T1D2','T3D2']

# Element_type of T3D2 elements with the force law *HERTZ (springs)
SPRING_TYPE=4
# with *HERTZ, TYPE=GROOVE (contact angle follows the displacements)
GROOVE_TYPE=5

# Element_type of continuum elements with *SOLID SECTION, FORMULATION=VOIGT
VOIGT_TYPE=6

# Element_type of continuum elements with *PLASTIC (tensor, Voigt notation)
PLASTIC_TYPE=7
PLASTIC_VOIGT_TYPE=8
# *PLASTIC and *CONDUCTIVITY (thermoplasticity)
THERMOPLASTIC_TYPE=11
THERMOPLASTIC_VOIGT_TYPE=12
# Element_type of the thermomechanical continuum elements (*CONDUCTIVITY),
# tensor and Voigt notation
THERMO_TYPE=9
THERMO_VOIGT_TYPE=10

# element faces (local node numbers starting at 0) for element surfaces
ELEMENT_FACES={
    'CPE4':{'S1':(0,1),'S2':(1,2),'S3':(2,3),'S4':(3,0)},
    'C3D8':{'S1':(0,1,2,3),'S2':(4,7,6,5),'S3':(0,4,5,1),
            'S4':(1,5,6,2),'S5':(2,6,7,3),'S6':(3,7,4,0)},
    'C3D4':{'S1':(0,1,2),'S2':(0,3,1),'S3':(1,3,2),'S4':(2,3,0)},
    # corner nodes, mid-side nodes of the edges 1-2, 2-3, 3-1 of the face
    'C3D10':{'S1':(0,1,2,4,5,6),'S2':(0,3,1,7,8,4),
             'S3':(1,3,2,8,9,5),'S4':(2,3,0,9,7,6)},
}

# default solver controls
DEFAULT_MAXITER=10
DEFAULT_TOL=1.0e-7


class InputError(Exception):
    pass


###############################################################################
# step 1: split file into keyword blocks
###############################################################################

class Block():
    # one keyword with its parameters and data lines
    def __init__(self,keyword,params,filename,line):
        self.keyword=keyword
        self.params=params
        self.data=[]            # list of (list of strings, line number)
        self.filename=filename
        self.line=line

    def error(self,text,line=None):
        raise InputError('%s, line %i (*%s): %s'
                         %(self.filename,line or self.line,self.keyword,text))


def parse_keyword_line(text):
    # '*Solid Section, elset=All, material=Steel' -->>
    # ('SOLID SECTION', {'ELSET':'All','MATERIAL':'Steel'})
    parts=[p.strip() for p in text[1:].split(',')]
    keyword=' '.join(parts[0].upper().split())
    params={}
    for p in parts[1:]:
        if p=='':
            continue
        if '=' in p:
            key,value=p.split('=',1)
            params[key.strip().upper()]=value.strip()
        else:
            params[p.upper()]=None
    return (keyword,params)


def read_blocks(filename):
    blocks=[]
    with open(filename,'r') as f:
        lines=f.readlines()

    continued=False
    for ii,raw in enumerate(lines):
        line=raw.strip()
        lineno=ii+1
        if line=='' or line.startswith('**'):
            continue
        if line.startswith('*'):
            continued=False
            (keyword,params)=parse_keyword_line(line)
            if keyword=='INCLUDE':
                if 'INPUT' not in params:
                    raise InputError('%s, line %i: *INCLUDE without INPUT='
                                     %(filename,lineno))
                include=os.path.join(os.path.dirname(filename),
                                     params['INPUT'])
                blocks+=read_blocks(include)
            else:
                blocks.append(Block(keyword,params,filename,lineno))
            continue
        if len(blocks)==0:
            raise InputError('%s, line %i: data line before first keyword'
                             %(filename,lineno))
        values=[v.strip() for v in line.split(',')]
        # a trailing comma continues the data line (long element lines)
        if continued:
            prev,prevline=blocks[-1].data[-1]
            blocks[-1].data[-1]=(prev+[v for v in values if v!=''],prevline)
        else:
            blocks[-1].data.append(([v for v in values if v!=''],lineno))
        continued=line.endswith(',')
    return blocks


###############################################################################
# step 2: interpret keyword blocks
###############################################################################

def to_float(block,value,line):
    try:
        return float(value)
    except ValueError:
        block.error('"%s" is not a number' %value,line)


def to_int(block,value,line):
    try:
        return int(value)
    except ValueError:
        block.error('"%s" is not an integer' %value,line)


def first_data(block):
    if len(block.data)==0:
        block.error('data line missing')
    return block.data[0]


def require(block,param):
    if param not in block.params or block.params[param] is None:
        block.error('parameter %s= is required' %param)
    return block.params[param]


class Model():
    def __init__(self):
        self.heading=''
        self.nodes={}           # node label -->> coordinates (list)
        self.node_order=[]      # node labels in order of appearance
        self.elements={}        # element label -->> (type, node labels)
        self.element_order=[]
        self.nsets={}           # name -->> list of node labels
        self.elsets={}          # name -->> list of element labels
        self.materials={}       # name -->> {'E':..,'nu':..}
        self.sections=[]        # list of (elset, material, area)
        self.amplitudes={}      # name -->> array [[t...],[a...]]
        self.amplitude_used=set()
        self.steps=[]           # list of StepData
        self.current_step=None
        self.bc_new=False
        self.load_new=False
        self.maxiter=DEFAULT_MAXITER
        self.tol=DEFAULT_TOL
        self.boundary=[]        # (node label, dof, value)
        self.rigid_boundary=[]  # (rigid surface, dof, value)
        self.cload=[]           # (node label, dof, value)
        self.body_force=[]      # (element labels, component, value)
        self.node_surfaces={}   # name -->> node labels
        self.element_surfaces={}# name -->> list of (element label, face)
        self.rigid_surfaces={}  # name -->> dict
        self.contact_pairs=[]   # (penalty, slave, master, interaction, type)
        self.interactions={}    # name -->> {'mu':..,'penalty':..} or None
        self.current_interaction=None
        self.ties=[]            # (name, slave, master, params, block, line)
        self.couplings=[]       # dict per *COUPLING (+ *KINEMATIC/...)
        self.pretensions=[]     # dict per *PRE-TENSION SECTION
        self.temperature={}     # node label -->> initial temperature
        self.absolute_zero=None # *PHYSICAL CONSTANTS, ABSOLUTE ZERO


def node_list(model,block,entries,line):
    # entries: node labels or node set names -->> node labels
    labels=[]
    for e in entries:
        if e.upper() in model.nsets:
            labels+=model.nsets[e.upper()]
        else:
            try:
                n=int(e)
            except ValueError:
                block.error('node set "%s" not defined' %e,line)
            if n not in model.nodes:
                block.error('node %i not defined' %n,line)
            labels.append(n)
    return labels


def element_list(model,block,entries,line):
    labels=[]
    for e in entries:
        if e.upper() in model.elsets:
            labels+=model.elsets[e.upper()]
        else:
            try:
                n=int(e)
            except ValueError:
                block.error('element set "%s" not defined' %e,line)
            if n not in model.elements:
                block.error('element %i not defined' %n,line)
            labels.append(n)
    return labels


def generate(block,values,line):
    if len(values)<2:
        block.error('GENERATE needs start, end [, increment]',line)
    start=to_int(block,values[0],line)
    end=to_int(block,values[1],line)
    inc=to_int(block,values[2],line) if len(values)>2 else 1
    return list(range(start,end+1,inc))


class StepData():
    # history data of one *STEP
    def __init__(self,block,number):
        self.block=block
        self.number=number
        self.name=block.params.get('NAME') or 'Step-%i' %number
        self.maxstep=None
        self.extrapolate=False  # EXTRAPOLATION=LINEAR
        self.static=None        # (dt, time period, dt_min, dt_max)
        self.thermal=False      # *COUPLED TEMPERATURE-DISPLACEMENT
        self.steady=False       # STEADY STATE
        self.direct=False       # *STATIC, DIRECT: fixed time increments
        self.maxiter=None       # None: as in the previous step
        self.tol=None
        self.boundary=[]        # (node label, dof, value, full)
        self.rigid_boundary=[]  # (rigid surface, dof, value)
        self.cload=[]           # (node label, dof, value)
        self.bc_new=False       # *BOUNDARY, OP=NEW
        self.load_new=False     # *CLOAD, OP=NEW
        self.amplitude_used=set()


def read_model(blocks):
    model=Model()
    current_material=None

    previous=None
    for b in blocks:
        kw=b.keyword
        previous_kw=previous
        if previous=='COUPLING' and kw not in ['KINEMATIC','DISTRIBUTING']:
            model.couplings[-1]['block'].error('*COUPLING has to be followed '
                'by *KINEMATIC or *DISTRIBUTING')
        previous=kw

        if kw=='HEADING':
            model.heading=' '.join(','.join(d) for d,l in b.data)

        elif kw=='NODE':
            for d,l in b.data:
                n=to_int(b,d[0],l)
                if n in model.nodes:
                    b.error('node %i defined twice' %n,l)
                model.nodes[n]=[to_float(b,v,l) for v in d[1:]]
                model.node_order.append(n)
                if 'NSET' in b.params:
                    model.nsets.setdefault(b.params['NSET'].upper(),[]) \
                        .append(n)

        elif kw=='ELEMENT':
            etype=require(b,'TYPE').upper()
            if etype not in ELEMENT_TYPES:
                b.error('element type %s not implemented (available: %s)'
                        %(etype,', '.join(ELEMENT_TYPES)))
            nen=ELEMENT_TYPES[etype]['nen']
            for d,l in b.data:
                if len(d)!=nen+1:
                    b.error('%s needs %i nodes' %(etype,nen),l)
                e=to_int(b,d[0],l)
                if e in model.elements:
                    b.error('element %i defined twice' %e,l)
                cn=[to_int(b,v,l) for v in d[1:]]
                for n in cn:
                    if n not in model.nodes:
                        b.error('node %i of element %i not defined' %(n,e),l)
                model.elements[e]=(etype,cn)
                model.element_order.append(e)
                if 'ELSET' in b.params:
                    model.elsets.setdefault(b.params['ELSET'].upper(),[]) \
                        .append(e)

        elif kw=='NSET':
            name=require(b,'NSET').upper()
            labels=model.nsets.setdefault(name,[])
            for d,l in b.data:
                if 'GENERATE' in b.params:
                    new=generate(b,d,l)
                    for n in new:
                        if n not in model.nodes:
                            b.error('node %i not defined' %n,l)
                    labels+=new
                else:
                    labels+=node_list(model,b,d,l)

        elif kw=='ELSET':
            name=require(b,'ELSET').upper()
            labels=model.elsets.setdefault(name,[])
            for d,l in b.data:
                if 'GENERATE' in b.params:
                    new=generate(b,d,l)
                    for e in new:
                        if e not in model.elements:
                            b.error('element %i not defined' %e,l)
                    labels+=new
                else:
                    labels+=element_list(model,b,d,l)

        elif kw=='MATERIAL':
            current_material=require(b,'NAME').upper()
            model.materials[current_material]={}

        elif kw=='ELASTIC':
            if current_material is None:
                b.error('*ELASTIC outside of *MATERIAL')
            d,l=first_data(b)
            if len(d)>2:
                b.error('*ELASTIC needs: E [, nu]',l)
            model.materials[current_material]['E']=to_float(b,d[0],l)
            model.materials[current_material]['nu']= \
                to_float(b,d[1],l) if len(d)>1 else 0.0

        elif kw=='PLASTIC':
            if current_material is None:
                b.error('*PLASTIC outside of *MATERIAL')
            model.materials[current_material]['PLASTIC']=read_plastic(b)

        elif kw=='INELASTIC HEAT FRACTION':
            if current_material is None:
                b.error('*INELASTIC HEAT FRACTION outside of *MATERIAL')
            eta=0.9
            if len(b.data)>0:
                d,l=first_data(b)
                eta=to_float(b,d[0],l)
            if eta<0.0 or eta>1.0:
                b.error('the fraction has to be between 0 and 1')
            model.materials[current_material]['HEAT FRACTION']=eta
        elif kw in ['CONDUCTIVITY','EXPANSION','DENSITY','SPECIFIC HEAT']:
            if current_material is None:
                b.error('*%s outside of *MATERIAL' %kw)
            for p in b.params:
                b.error('parameter %s not supported (isotropic, constant '
                        'value%s)' %(p,'; the thermal strain is zero at the '
                        'initial temperature, see *INITIAL CONDITIONS'
                        if p=='ZERO' else ''))
            d,l=first_data(b)
            if len(b.data)!=1 or len(d)!=1:
                b.error('one data line with one value required (no '
                        'temperature dependence)',l)
            value=to_float(b,d[0],l)
            if value<0.0 and kw!='EXPANSION':
                b.error('the value has to be >= 0',l)
            model.materials[current_material][kw]=value

        elif kw=='PHYSICAL CONSTANTS':
            for p in b.params:
                if p!='ABSOLUTE ZERO':
                    b.error('parameter %s not supported (supported: ABSOLUTE '
                            'ZERO)' %p)
            model.absolute_zero=to_float(b,require(b,'ABSOLUTE ZERO'),b.line)

        elif kw=='INITIAL CONDITIONS':
            if require(b,'TYPE').upper()!='TEMPERATURE':
                b.error('only TYPE=TEMPERATURE is supported')
            for d,l in b.data:
                if len(d)!=2:
                    b.error('*INITIAL CONDITIONS needs: node|nset, '
                            'temperature',l)
                for n in node_list(model,b,[d[0]],l):
                    model.temperature[n]=to_float(b,d[1],l)

        elif kw=='HERTZ':
            if current_material is None:
                b.error('*HERTZ outside of *MATERIAL')
            d,l=first_data(b)
            typ=b.params.get('TYPE','FIXED')
            typ=str(typ).upper()
            if typ not in ['FIXED','GROOVE']:
                b.error('*HERTZ: TYPE=%s unknown (FIXED or GROOVE)' %typ)
            if len(b.data)!=(2 if typ=='GROOVE' else 1) or \
                    len(d) not in [2,3]:
                b.error('*HERTZ needs one data line: delta_0, k [, exponent '
                        'n], with TYPE=GROOVE a second one: axis point, '
                        'axis direction, lead',l)
            delta_0=to_float(b,d[0],l)
            k=to_float(b,d[1],l)
            n=to_float(b,d[2],l) if len(d)>2 else 1.5
            if k<=0.0:
                b.error('stiffness k has to be positive',l)
            if n<1.0:
                b.error('exponent n has to be >= 1',l)
            groove=[]
            if typ=='GROOVE':
                d,l=b.data[1]
                groove=[to_float(b,v,l) for v in d]
                if len(groove)!=7 or not any(groove[3:6]):
                    b.error('*HERTZ, TYPE=GROOVE: the second data line needs '
                            '7 values: axis point (3), axis direction (3), '
                            'lead',l)
            model.materials[current_material]['HERTZ']=[delta_0,k,n]+groove

        elif kw=='SOLID SECTION':
            elset=require(b,'ELSET').upper()
            material=require(b,'MATERIAL').upper()
            if elset not in model.elsets:
                b.error('element set %s not defined' %elset)
            if (b.params.get('FORMULATION') or 'TENSOR').upper() not in \
                    ['TENSOR','VOIGT']:
                b.error('FORMULATION=%s not supported (supported: TENSOR, '
                        'VOIGT)' %b.params['FORMULATION'])
            area=None
            if len(b.data)>0 and len(b.data[0][0])>0:
                area=to_float(b,b.data[0][0][0],b.data[0][1])
            model.sections.append((elset,material,area,b))

        elif kw=='AMPLITUDE':
            name=require(b,'NAME').upper()
            values=[to_float(b,v,l) for d,l in b.data for v in d]
            if len(values)<4 or len(values)%2!=0:
                b.error('amplitude needs pairs t,a (at least two)')
            model.amplitudes[name]=np.array([values[0::2],values[1::2]])

        elif kw=='STEP':
            if model.current_step is not None:
                b.error('*END STEP of the previous step is missing')
            for p in b.params:
                if p not in ['INC','NAME','EXTRAPOLATION']:
                    b.error('parameter %s not supported (supported: INC, '
                            'NAME, EXTRAPOLATION)' %p)
            st=StepData(b,len(model.steps)+1)
            extra=(b.params.get('EXTRAPOLATION') or 'NO').upper()
            if extra not in ['NO','LINEAR']:
                b.error('EXTRAPOLATION=%s not supported (NO, LINEAR)' %extra)
            st.extrapolate=extra=='LINEAR'
            if 'INC' in b.params:
                st.maxstep=to_int(b,b.params['INC'],b.line)
                if st.maxstep<1:
                    b.error('INC has to be >= 1')
            model.steps.append(st)
            model.current_step=st

        elif kw in ['STATIC','COUPLED TEMPERATURE-DISPLACEMENT']:
            st=in_step(model,b)
            if st.static is not None:
                b.error('only one *STATIC or *COUPLED '
                        'TEMPERATURE-DISPLACEMENT per step')
            st.thermal=kw!='STATIC'
            st.steady='STEADY STATE' in b.params
            for p in b.params:
                if p!='DIRECT' and not (st.thermal and p=='STEADY STATE'):
                    b.error('parameter %s not supported (supported: DIRECT '
                            '= fixed time increments without cutback)' %p)
            st.direct='DIRECT' in b.params
            d,l=first_data(b)
            if len(d)<2 or len(d)>4:
                b.error('needs: initial time increment, time period '
                        '[, minimum time increment [, maximum time '
                        'increment]]',l)
            vals=[to_float(b,v,l) for v in d]
            (dt,period)=vals[0:2]
            if dt<=0.0 or period<=0.0:
                b.error('time increment and time period have to be '
                        'positive',l)
            if dt>period*(1.0+1.0e-12):
                b.error('initial time increment larger than the time '
                        'period',l)
            # defaults: minimum min(dt,1e-5*period) (as in Abaqus), maximum
            # = initial time increment (Abaqus: time period, here the
            # increments are only enlarged again after a cutback)
            dt_min=vals[2] if len(vals)>2 else min(dt,1.0e-5*period)
            dt_max=vals[3] if len(vals)>3 else dt
            if dt_min<=0.0 or dt_min>dt*(1.0+1.0e-12):
                b.error('minimum time increment has to be positive and '
                        '<= initial time increment',l)
            if dt_max<dt*(1.0-1.0e-12):
                b.error('maximum time increment has to be >= initial time '
                        'increment',l)
            st.static=(dt,period,dt_min,min(dt_max,period))

        elif kw=='SOLVER CONTROLS':
            # in a step: for this and the following steps, otherwise
            # default of all steps
            st=model.current_step if model.current_step is not None \
                else model
            d,l=first_data(b)
            st.maxiter=to_int(b,d[0],l)
            if len(d)>1:
                st.tol=to_float(b,d[1],l)

        elif kw=='BOUNDARY':
            # model data: fixed in all steps; in a step: see read_steps
            st=model.current_step if model.current_step is not None \
                else model
            read_amplitude_param(model,b,st)
            if read_op(b,st is not model)=='NEW':
                st.bc_new=True
            for d,l in b.data:
                if d[0].upper() in model.rigid_surfaces:
                    (dof1,dof2,value)=boundary_dofs(b,d,l)
                    for dof in range(dof1,dof2+1):
                        st.rigid_boundary.append((d[0].upper(),dof,value))
                    continue
                labels=node_list(model,b,[d[0]],l)
                if len(d)>1 and d[1].upper() in ['ENCASTRE','PINNED']:
                    dofs=[1,2,3,4,5,6] if d[1].upper()=='ENCASTRE' \
                        else [1,2,3]
                    for n in labels:
                        for dof in dofs:
                            st.boundary.append((n,dof,0.0,True))
                    continue
                (dof1,dof2,value)=boundary_dofs(b,d,l)
                for n in labels:
                    for dof in range(dof1,dof2+1):
                        st.boundary.append((n,dof,value,False))

        elif kw in ['CLOAD','CFLUX']:
            st=model.current_step if model.current_step is not None \
                else model
            read_amplitude_param(model,b,st)
            if read_op(b,st is not model)=='NEW':
                st.load_new=True
            for d,l in b.data:
                if len(d)<3:
                    b.error('*%s needs: node|nset, dof, value' %kw,l)
                labels=node_list(model,b,[d[0]],l)
                dof=to_int(b,d[1],l)
                if (dof==TEMPERATURE)!=(kw=='CFLUX'):
                    b.error('dof %i is not possible (heat flow: *CFLUX with '
                            'dof %i, forces: *CLOAD)' %(dof,TEMPERATURE),l)
                value=to_float(b,d[2],l)
                for n in labels:
                    st.cload.append((n,dof,value))

        elif kw=='DLOAD':
            # body force: constant (not scaled with the load curve), acts in
            # all steps -->> only in the model data or in the first step
            if len(model.steps)>1:
                b.error('*DLOAD only in the model data or in the first step '
                        '(the body force acts constantly in all steps)')
            read_amplitude_param(model,b,model.current_step or model)
            for d,l in b.data:
                if len(d)<3 or d[1].upper() not in ['BX','BY','BZ']:
                    b.error('*DLOAD needs: elset, BX|BY|BZ, value',l)
                # the body force acts only on the given elements
                loaded=sorted(set(element_list(model,b,[d[0]],l)))
                comp=['BX','BY','BZ'].index(d[1].upper())
                model.body_force.append((loaded,comp,to_float(b,d[2],l)))

        elif kw=='END STEP':
            if model.current_step is None:
                b.error('*END STEP without *STEP')
            model.current_step=None

        elif kw=='SURFACE':
            name=require(b,'NAME').upper()
            stype=b.params.get('TYPE','ELEMENT').upper()
            if stype=='NODE':
                model.node_surfaces[name]=[n for d,l in b.data
                    for n in node_list(model,b,d,l)]
            elif stype=='ELEMENT':
                faces=[]
                for d,l in b.data:
                    if len(d)<2:
                        b.error('element surface needs: element|elset, face',
                                l)
                    for e in element_list(model,b,[d[0]],l):
                        faces.append((e,d[1].upper(),l))
                model.element_surfaces[name]=(faces,b)
            else:
                b.error('surface TYPE=%s not supported' %stype)

        elif kw=='RIGID SURFACE':
            name=require(b,'NAME').upper()
            rtype=require(b,'TYPE').upper()
            rtemp=b.params.get('TEMPERATURE')
            if rtemp is not None:
                rtemp=to_float(b,rtemp,b.line)
            rows=[[to_float(b,v,l) for v in d] for d,l in b.data]
            if rtype=='PLANE':
                if len(rows)!=2:
                    b.error('rigid plane needs two data lines: point, normal')
                model.rigid_surfaces[name]={'type':'plane',
                    'point':rows[0],'normal':rows[1]}
            elif rtype=='CIRCLE':
                if len(rows) not in [2,3]:
                    b.error('rigid circle needs: center, radius '
                            '[, direction of half circle]')
                model.rigid_surfaces[name]={'type':'circle',
                    'center':rows[0],'radius':rows[1][0],
                    'half':rows[2] if len(rows)==3 else None}
            else:
                b.error('rigid surface TYPE=%s not supported' %rtype)
            model.rigid_surfaces[name]['temperature']=rtemp

        elif kw=='CONTACT PAIR':
            for p in b.params:
                if p not in ['PENALTY','INTERACTION','TYPE']:
                    b.error('parameter %s not supported (supported: '
                            'PENALTY, INTERACTION, TYPE)' %p)
            ctype=b.params.get('TYPE','NODE TO SURFACE').upper()
            if ctype not in ['NODE TO SURFACE','SURFACE TO SURFACE']:
                b.error('TYPE=%s not supported (NODE TO SURFACE, SURFACE TO '
                        'SURFACE)' %ctype)
            penalty=to_float(b,require(b,'PENALTY'),b.line)
            if penalty<=0.0:
                b.error('PENALTY has to be positive')
            inter=b.params.get('INTERACTION',None)
            if inter is not None:
                inter=inter.upper()
                if inter not in model.interactions:
                    b.error('surface interaction %s not defined (define it '
                            'with *SURFACE INTERACTION before *CONTACT PAIR)'
                            %inter)
            for d,l in b.data:
                if len(d)!=2:
                    b.error('*CONTACT PAIR needs: slave, master',l)
                model.contact_pairs.append((penalty,d[0].upper(),
                                            d[1].upper(),b,l,inter,ctype))

        elif kw=='SURFACE INTERACTION':
            for p in b.params:
                if p!='NAME':
                    b.error('parameter %s not supported (supported: NAME)'
                            %p)
            name=require(b,'NAME').upper()
            if name in model.interactions:
                b.error('surface interaction %s is defined twice' %name)
            if len(b.data)>0:
                b.error('*SURFACE INTERACTION has no data lines (use '
                        '*FRICTION)')
            model.interactions[name]=None      # frictionless
            model.current_interaction=name

        elif kw=='FRICTION':
            if previous_kw not in ['SURFACE INTERACTION',
                                   'GAP HEAT GENERATION','GAP CONDUCTANCE']:
                b.error('*FRICTION has to follow directly a '
                        '*SURFACE INTERACTION')
            eps_T=None
            for p,v in b.params.items():
                if p=='PENALTY':
                    eps_T=to_float(b,v,b.line)
                    if eps_T<=0.0:
                        b.error('PENALTY (tangential penalty) has to be '
                                'positive')
                elif p=='ROUGH':
                    b.error('ROUGH (no slip) not supported: use a large '
                            'friction coefficient')
                else:
                    b.error('parameter %s not supported (supported: '
                            'PENALTY = tangential penalty parameter)' %p)
            if len(b.data)!=1 or len(b.data[0][0])!=1:
                b.error('one data line with the friction coefficient mu '
                        'required (no tables: slip rate, pressure or '
                        'temperature dependence not supported)')
            d,l=b.data[0]
            mu=to_float(b,d[0],l)
            if mu<0.0:
                b.error('friction coefficient has to be >= 0',l)
            old=model.interactions[model.current_interaction] or {}
            model.interactions[model.current_interaction]=dict(
                old,mu=mu,penalty=eps_T)

        elif kw in ['GAP HEAT GENERATION','GAP CONDUCTANCE']:
            if previous_kw not in ['SURFACE INTERACTION','FRICTION',
                                   'GAP HEAT GENERATION','GAP CONDUCTANCE']:
                b.error('*%s has to follow a *SURFACE INTERACTION' %kw)
            for p in b.params:
                b.error('parameter %s not supported' %p)
            if len(b.data)>1:
                b.error('only one data line possible (no tables)')
            d,l=b.data[0] if len(b.data)>0 else ([],b.line)
            v=[to_float(b,x,l) for x in d if x!='']
            inter=dict(model.interactions[model.current_interaction]
                       or {'mu':0.0,'penalty':None})
            heat=dict(inter.get('heat') or
                      {'eta':0.0,'beta':0.5,'conductance':0.0})
            if kw=='GAP CONDUCTANCE':
                if len(v)!=1 or v[0]<0.0:
                    b.error('one value h_c >= 0 required (dependence on '
                            'clearance or pressure not supported)',l)
                heat['conductance']=v[0]
            else:
                if len(v)>2:
                    b.error('data line: eta, beta',l)
                v=v+[1.0,0.5][len(v):]
                if min(v)<0.0 or max(v)>1.0:
                    b.error('eta and beta have to be between 0 and 1',l)
                heat['eta'],heat['beta']=v
            inter['heat']=heat
            model.interactions[model.current_interaction]=inter

        elif kw=='TIE':
            name=require(b,'NAME')
            for d,l in b.data:
                if len(d)!=2:
                    b.error('*TIE needs: slave surface, master surface',l)
                model.ties.append((name,d[0].upper(),d[1].upper(),b,l))

        elif kw=='COUPLING':
            for p in b.params:
                if p not in ['CONSTRAINT NAME','REF NODE','SURFACE',
                             'INFLUENCE RADIUS']:
                    b.error('parameter %s not supported (supported: '
                            'CONSTRAINT NAME, REF NODE, SURFACE, INFLUENCE '
                            'RADIUS)' %p)
            radius=b.params.get('INFLUENCE RADIUS',None)
            if radius is not None:
                radius=to_float(b,radius,b.line)
                if radius<=0.0:
                    b.error('INFLUENCE RADIUS has to be positive')
            model.couplings.append({
                'name':require(b,'CONSTRAINT NAME'),
                'ref':require(b,'REF NODE').upper(),
                'surface':require(b,'SURFACE').upper(),
                'influence_radius':radius,
                'type':None,'dofs':None,'weighting':'UNIFORM','block':b})

        elif kw in ['KINEMATIC','DISTRIBUTING']:
            if len(model.couplings)==0 or \
                    model.couplings[-1]['type'] is not None:
                b.error('*%s has to follow directly a *COUPLING' %kw)
            c=model.couplings[-1]
            c['type']=kw.lower()
            if kw=='KINEMATIC':
                for p in b.params:
                    b.error('parameter %s not supported for *KINEMATIC' %p)
            else:
                for p,v in b.params.items():
                    if p=='WEIGHTING METHOD':
                        c['weighting']=(v or '').upper()
                        if c['weighting'] not in ['UNIFORM','LINEAR',
                                                  'QUADRATIC','CUBIC']:
                            b.error('WEIGHTING METHOD=%s not supported '
                                    '(UNIFORM, LINEAR, QUADRATIC, CUBIC)' %v)
                    elif p=='COUPLING':
                        if (v or '').upper()!='CONTINUUM':
                            b.error('COUPLING=%s not supported (only '
                                    'CONTINUUM: the coupling nodes have no '
                                    'rotational dofs)' %v)
                    else:
                        b.error('parameter %s not supported for '
                                '*DISTRIBUTING' %p)
            dofs=[]
            for d,l in b.data:
                if len(d)<1 or len(d)>2:
                    b.error('data line: first dof [, last dof]',l)
                d1=to_int(b,d[0],l)
                d2=to_int(b,d[1],l) if len(d)>1 else d1
                if d2<d1 or d1<1 or d2>6:
                    b.error('dofs have to be in 1..6 with first <= last',l)
                dofs+=list(range(d1,d2+1))
            c['dofs']=dofs if dofs else None
            c['dofblock']=b

        elif kw=='PRE-TENSION SECTION':
            for p in b.params:
                if p not in ['NAME','SURFACE','NODE']:
                    b.error('parameter %s not supported (supported: NAME, '
                            'SURFACE, NODE)' %p)
            if len(b.data)>0:
                b.error('no data lines supported: the normal is computed '
                        'from the surface')
            name=require(b,'NAME')
            if name.upper() in [p['name'].upper() for p in model.pretensions]:
                b.error('pre-tension section %s is defined twice' %name)
            node=node_list(model,b,[require(b,'NODE')],b.line)
            if len(set(node))!=1:
                b.error('NODE has to be exactly one node')
            model.pretensions.append({'name':name,
                'surface':require(b,'SURFACE').upper(),'node':node[0],
                'force':None,'time':None,'block':b})

        elif kw=='BOLT LOAD':
            for p in b.params:
                if p!='TIGHTENING TIME':
                    b.error('parameter %s not supported (supported: '
                            'TIGHTENING TIME)' %p)
            st=in_step(model,b)
            time=to_float(b,require(b,'TIGHTENING TIME'),b.line)
            if time<=0.0:
                b.error('TIGHTENING TIME has to be positive')
            for d,l in b.data:
                if len(d)!=2:
                    b.error('*BOLT LOAD needs: name of the pre-tension '
                            'section, pretension force',l)
                sec=[p for p in model.pretensions
                     if p['name'].upper()==d[0].upper()]
                if len(sec)==0:
                    b.error('pre-tension section %s not defined' %d[0],l)
                if sec[0]['force'] is not None:
                    b.error('pre-tension section %s is loaded twice' %d[0],l)
                sec[0]['force']=to_float(b,d[1],l)
                sec[0]['time']=time
                sec[0]['step']=st.number-1
                if sec[0]['force']<0.0:
                    b.error('the pretension force has to be >= 0',l)

        else:
            b.error('keyword not supported')

    if previous=='COUPLING':
        model.couplings[-1]['block'].error('*COUPLING has to be followed '
            'by *KINEMATIC or *DISTRIBUTING')

    return model


def read_plastic(block):
    # table of the multilinear hardening: lines sigma, eps_p [, theta]
    # returns a list [(theta, curve),..] with one curve per temperature,
    # curve: array [2 x n]: eps_p, sigma (see hardening_curve.py)
    for p in block.params:
        if p!='HARDENING' or \
                (block.params[p] or '').upper()!='ISOTROPIC':
            block.error('parameter %s not supported (supported: '
                        'HARDENING=ISOTROPIC)' %p)
    ncol=len(first_data(block)[0])
    curves=[]
    for d,l in block.data:
        if len(d)!=ncol or ncol not in [2,3]:
            block.error('*PLASTIC needs: yield stress, equivalent plastic '
                        'strain [, temperature] (the same number of values '
                        'in all lines)',l)
        vals=[to_float(block,v,l) for v in d]
        (sig,epsp)=vals[0:2]
        theta=vals[2] if ncol==3 else 0.0
        if len(curves)==0 or theta!=curves[-1][0]:
            if len(curves)>0 and theta<curves[-1][0]:
                block.error('the temperatures have to increase, one block of '
                            'lines per temperature',l)
            curves.append((theta,[]))
        points=curves[-1][1]
        if sig<=0.0:
            block.error('the yield stress has to be positive',l)
        if len(points)==0 and epsp!=0.0:
            block.error('the equivalent plastic strain of the first point '
                        'has to be 0',l)
        if len(points)>0:
            if epsp<=points[-1][0]:
                block.error('the equivalent plastic strain has to increase '
                            'from point to point',l)
            if sig<points[-1][1]:
                block.error('the yield stress must not decrease with the '
                            'plastic strain (softening is not supported: '
                            'mesh dependent results)',l)
        points.append([epsp,sig])
    return [(theta,np.array(points).T) for (theta,points) in curves]


def read_amplitude_param(model,block,st):
    # amplitude referenced in *BOUNDARY/*CLOAD/*DLOAD of a step (st) or of
    # the model data (st=model, counts for the first step)
    for p in block.params:
        if p not in ['AMPLITUDE','OP']:
            block.error('parameter %s not supported (supported: AMPLITUDE, '
                        'OP)' %p)
    if 'AMPLITUDE' in block.params:
        name=block.params['AMPLITUDE'].upper()
        if name not in model.amplitudes:
            block.error('amplitude %s not defined' %name)
        st.amplitude_used.add(name)


def read_op(block,in_step):
    # OP=MOD (default): add/modify, OP=NEW: remove the definitions of the
    # previous steps (only in a step)
    op=(block.params.get('OP') or 'MOD').upper()
    if op not in ['MOD','NEW']:
        block.error('OP=%s not supported (MOD, NEW)' %op)
    if op=='NEW' and not in_step:
        block.error('OP=NEW only in a step')
    return op


def in_step(model,block):
    if model.current_step is None:
        block.error('*%s has to be defined within *STEP ... *END STEP'
                    %block.keyword)
    return model.current_step


def boundary_dofs(block,d,line):
    # node|nset, first dof [, last dof [, value]]
    if len(d)<2:
        block.error('*BOUNDARY needs: node|nset, first dof [, last dof '
                    '[, value]]',line)
    dof1=to_int(block,d[1],line)
    dof2=to_int(block,d[2],line) if len(d)>2 else dof1
    value=to_float(block,d[3],line) if len(d)>3 else 0.0
    if dof2<dof1:
        block.error('last dof smaller than first dof',line)
    return (dof1,dof2,value)


###############################################################################
# step 3: convert model into the input quantities of the code
###############################################################################

def read_inp(filename):

    blocks=read_blocks(filename)
    model=read_model(blocks)

    # name for output files: name of input file
    name=os.path.splitext(os.path.basename(filename))[0]+'_'

    if len(model.elements)==0:
        raise InputError('%s: no elements defined' %filename)

    # element types: several types per model are possible, if they have the
    # same dimension; nen, nqp, nst: one entry per element
    etypes=sorted(set(model.elements[e][0] for e in model.element_order))
    ndms=set(ELEMENT_TYPES[t]['ndm'] for t in etypes)
    if len(ndms)>1:
        raise InputError('%s: element types of different dimension can not be '
                         'combined: %s' %(filename,', '.join(
                         '%s (%id)' %(t,ELEMENT_TYPES[t]['ndm'])
                         for t in etypes)))
    ndm=ndms.pop()
    # thermomechanical models: the temperature is an additional dof
    thermal=check_thermal(filename,model)
    ndf=ndm+1 if thermal else ndm
    props=[ELEMENT_TYPES[model.elements[e][0]] for e in model.element_order]
    nen=[p['nen'] for p in props]
    nqp=[p['nqp'] for p in props]
    nst=[p['nst'] for p in props]

    check_conforming(model)

    # pre-tension sections: cut the mesh (new nodes at the section)
    pretensions=read_pretensions(model)

    # nodes: internal numbering 1..nnp in order of appearance
    node_id={n:ii+1 for ii,n in enumerate(model.node_order)}
    nnp=len(model.node_order)
    X1=np.zeros((nnp,ndm))
    for n in model.node_order:
        coor=model.nodes[n]
        if len(coor)<ndm:
            raise InputError('%s: node %i needs %i coordinates for %s'
                             %(filename,n,ndm,', '.join(etypes)))
        X1[node_id[n]-1,:]=coor[:ndm]

    # elements and connectivity
    el_id={e:ii+1 for ii,e in enumerate(model.element_order)}
    nel=len(model.element_order)
    connectivity=[[node_id[n] for n in model.elements[e][1]]
                  for e in model.element_order]

    theta_I=read_temperature(model,pretensions,node_id) if thermal else None

    # materials: one material entry per section and element formulation
    # (a section can contain different element types)
    # material[m]=[Mat_number,Element_type,parameter...]
    if len(model.sections)==0:
        raise InputError('%s: no *SOLID SECTION defined' %filename)
    nparts=len(model.sections)
    material=[]
    material_number=[0]*nel
    for m,(elset,matname,area,b) in enumerate(model.sections):
        mat=model.materials.get(matname,{})
        if 'E' not in mat and 'HERTZ' not in mat:
            b.error('material %s (with *ELASTIC or *HERTZ) not defined'
                    %matname)
        if 'E' in mat and 'HERTZ' in mat:
            b.error('material %s: only one of *ELASTIC and *HERTZ is '
                    'possible' %matname)
        if 'HEAT FRACTION' in mat and 'PLASTIC' not in mat:
            b.error('material %s: *INELASTIC HEAT FRACTION needs *PLASTIC'
                    %matname)
        if 'PLASTIC' in mat and 'E' not in mat:
            b.error('material %s: *PLASTIC needs *ELASTIC' %matname)
        entry={}    # Element_type -->> number of the material entry
        for e in model.elsets[elset]:
            if material_number[el_id[e]-1]!=0:
                b.error('element %i is assigned to two sections' %e)
            etype=model.elements[e][0]
            formulation=ELEMENT_TYPES[etype]['Element_type']
            if 'HERTZ' in mat:
                if etype!='T3D2':
                    b.error('material %s: *HERTZ is only possible for T3D2 '
                            'elements, element %i is %s' %(matname,e,etype))
                formulation=GROOVE_TYPE if len(mat['HERTZ'])>3 \
                    else SPRING_TYPE
            elif (b.params.get('FORMULATION') or '').upper()=='VOIGT':
                if formulation!=1:
                    b.error('FORMULATION=VOIGT is only possible for CPE4, '
                            'C3D8, C3D4 and C3D10 elements, element %i is %s'
                            %(e,etype))
                formulation=VOIGT_TYPE
            if thermal and formulation not in [1,VOIGT_TYPE]:
                b.error('thermomechanical models: only CPE4, C3D8, C3D4 and '
                        'C3D10 elements are possible, element %i is %s'
                        %(e,etype))
            if 'PLASTIC' in mat:
                if formulation not in [1,VOIGT_TYPE]:
                    b.error('material %s: *PLASTIC is only possible for '
                            'CPE4, C3D8, C3D4 and C3D10 elements, element '
                            '%i is %s' %(matname,e,etype))
                if not thermal and len(mat['PLASTIC'])>1:
                    b.error('material %s: temperature dependent *PLASTIC '
                            'needs *CONDUCTIVITY (thermomechanical model)'
                            %matname)
                # history variables at the Gauss points
                nst[el_id[e]-1]=(NHEAD_TP if thermal else NHEAD) \
                    +NHIST*nqp[el_id[e]-1]
            elif thermal:
                nst[el_id[e]-1]=NST_THERMO
            if thermal or 'PLASTIC' in mat:
                # (tensor, Voigt notation)
                types={(False,True):(PLASTIC_TYPE,PLASTIC_VOIGT_TYPE),
                       (True,False):(THERMO_TYPE,THERMO_VOIGT_TYPE),
                       (True,True):(THERMOPLASTIC_TYPE,
                                    THERMOPLASTIC_VOIGT_TYPE)}
                formulation=types[thermal,'PLASTIC' in mat][
                    0 if formulation==1 else 1]
            if formulation not in entry:
                if formulation in [SPRING_TYPE,GROOVE_TYPE]:
                    parameter=mat['HERTZ']
                elif etype in TRUSS_TYPES:
                    if area is None:
                        b.error('truss elements need the cross section area '
                                'as data line')
                    if area<=0.0:
                        b.error('the cross section area has to be positive')
                    parameter=[mat['E'],area]
                else:
                    parameter=[mat['E'],mat['nu']]
                    if thermal:
                        parameter.append(thermal_parameter(model,mat))
                    if 'PLASTIC' in mat:
                        # thermoplasticity: curves of all temperatures and
                        # Taylor-Quinney coefficient
                        parameter+=[mat['PLASTIC'],
                                    mat.get('HEAT FRACTION',0.0)] \
                            if thermal else [mat['PLASTIC'][0][1]]
                material.append([m+1,formulation]+parameter)
                entry[formulation]=len(material)
            material_number[el_id[e]-1]=entry[formulation]
    nmat=len(material)
    missing=[model.element_order[ii] for ii in range(nel)
             if material_number[ii]==0]
    if missing:
        raise InputError('%s: elements without section: %s'
                         %(filename,str(missing[:10])))

    # couplings: rotational dofs of the reference nodes
    couplings=read_couplings(model,node_id,ndm)
    rotdofs,nrot=rotation_dofs(couplings,ndm,ndf,nnp)

    def dof_exists(n,dof):
        return local_dof(dof,ndm,ndf) is not None or \
            (node_id[n],dof) in rotdofs

    def no_dof(n,dof):
        return InputError('%s: dof %i of node %i does not exist (ndf=%i; '
            'rotational dofs only exist at reference nodes of a *COUPLING '
            'with this dof)' %(filename,dof,n,ndf))

    # pre-tension nodes: only dof 1 (adjustment) is used, the others are
    # fixed in all steps
    for p in pretensions:
        for dof in range(2,ndm+1):
            model.boundary.append((p['node'],dof,0.0,False))
        p['node']=node_id[p['node']]
        p['pairs']=[[node_id[na],node_id[nb]] for (na,nb) in p['pairs']]

    # steps: boundary conditions, loads, rigid body translations, solution
    # parameter and load curve of every step (see read_steps)
    if model.current_step is not None:
        raise InputError('%s: *END STEP of step %s is missing'
                         %(filename,model.current_step.name))
    if len(model.steps)==0 or any(st.static is None for st in model.steps):
        raise InputError('%s: *STEP with *STATIC or *COUPLED TEMPERATURE-'
                         'DISPLACEMENT (dt, total time) required'
                         %filename)
    steps=read_steps(filename,model,node_id,dof_exists,no_dof,ndm)
    for st in steps:
        st['theta_I']=theta_I
    st1=steps[0]

    # first step in the format of the single step version (the dofs of the
    # first step are prescribed from 0: drltLoad, neumLoad = final values)
    drlt=np.array([[n,0,dof] for (n,dof,keep,v) in st1['bc']],
                  dtype=int).reshape(-1,3)
    drltLoad=np.array([v for (n,dof,keep,v) in st1['bc']],dtype=float)
    neum=np.array([[n,0,dof] for (n,dof,v0,v1) in st1['load']],
                  dtype=int).reshape(-1,3)
    neumLoad=np.array([v1 for (n,dof,v0,v1) in st1['load']],dtype=float)

    # body force vector of every element (several loads are summed up)
    b_vec=np.zeros((nel,ndm))
    for loaded,comp,value in model.body_force:
        if comp>=ndm:
            raise InputError('%s: body force component %s does not exist'
                             %(filename,['BX','BY','BZ'][comp]))
        for e in loaded:
            b_vec[el_id[e]-1,comp]+=value

    solveparameter=[st1['dt'],st1['period'],st1['maxiter'],st1['maxstep'],
                    st1['tol'],st1['dt_min'],st1['dt_max'],st1['direct']]
    loadcurve=st1['curve']
    for p in pretensions:
        # the full force has to be reached in an increment before locking
        ninc=p['time']/steps[p['step']]['dt']
        if round(ninc)<1 or abs(ninc-round(ninc))>TOL*ninc:
            raise InputError('%s: the tightening time %g of pre-tension '
                'section %s has to be a multiple of the time increment %g'
                %(filename,p['time'],p['name'],steps[p['step']]['dt']))

    contactparameter=read_contact(filename,model,node_id,ndm)

    ties=read_ties(model,node_id,ndm)

    return (name,nparts,nmat,ndf,ndm,nst,nnp,nel,nen,nqp,X1,connectivity,
            material_number,material,
            drlt,drltLoad,neum,neumLoad,b_vec,loadcurve,
            solveparameter,contactparameter,ties,couplings,pretensions,
            steps)


def check_thermal(filename,model):
    # thermomechanical model: all materials of the sections have *CONDUCTIVITY
    # returns True or False
    used=[(model.materials[matname],b,matname)
          for (elset,matname,area,b) in model.sections
          if matname in model.materials]
    if not any('CONDUCTIVITY' in mat for (mat,b,matname) in used):
        for (mat,b,matname) in used:
            for (key,kw) in [('EXPANSION','EXPANSION'),
                             ('HEAT FRACTION','INELASTIC HEAT FRACTION')]:
                if key in mat:
                    b.error('material %s: *%s needs *CONDUCTIVITY '
                            '(thermomechanical model)' %(matname,kw))
        for st in model.steps:
            if st.thermal:
                st.block.error('*COUPLED TEMPERATURE-DISPLACEMENT needs '
                               'materials with *CONDUCTIVITY')
        return False
    for st in model.steps:
        if st.static is not None and not st.thermal:
            st.block.error('thermomechanical model (*CONDUCTIVITY): use '
                           '*COUPLED TEMPERATURE-DISPLACEMENT [, STEADY '
                           'STATE] instead of *STATIC')
    transient=any(not st.steady for st in model.steps)
    for (mat,b,matname) in used:
        for kw in ['CONDUCTIVITY']+(['DENSITY','SPECIFIC HEAT']
                                    if transient else []):
            if kw not in mat:
                b.error('material %s: *%s is missing (thermomechanical model%s'
                        ')' %(matname,kw,', transient' if kw!='CONDUCTIVITY'
                              else ''))
    return True


def thermal_parameter(model,mat):
    # thermal parameters of a material, see thermal_expansion.py
    return {'alpha':mat.get('EXPANSION',0.0),'k':mat['CONDUCTIVITY'],
            'rho_c':mat.get('DENSITY',0.0)*mat.get('SPECIFIC HEAT',0.0),
            'zero':model.absolute_zero}


def read_temperature(model,pretensions,node_id):
    # initial temperature of all nodes [nnp]
    # new nodes of the pre-tension sections: as the original node
    for p in pretensions:
        for (na,nb) in p['pairs']:
            if nb in model.temperature:
                model.temperature[na]=model.temperature[nb]
    theta_I=np.zeros(len(node_id))
    for n,value in model.temperature.items():
        theta_I[node_id[n]-1]=value
    # nodes without element (reference nodes, pre-tension nodes) have no
    # temperature: dof fixed
    used={n for (etype,cn) in model.elements.values() for n in cn}
    for n in model.node_order:
        if n not in used:
            theta_I[node_id[n]-1]=0.0
            model.boundary.append((n,TEMPERATURE,0.0,False))
    return theta_I


def check_conforming(model):
    # C3D10 has quadratic, C3D8 and C3D4 linear edges: with common nodes the
    # displacements have gaps between the common corner nodes
    quad={n for (etype,cn) in model.elements.values() if etype=='C3D10'
          for n in cn}
    lin={n for (etype,cn) in model.elements.values()
         if etype in ['C3D8','C3D4'] for n in cn}
    common=quad & lin
    if len(common)>0:
        print('Warning: C3D10 elements share %i nodes with C3D8 or C3D4 '
              'elements: the quadratic and linear displacements do not fit '
              'together between the common nodes (gaps, wrong stresses at '
              'the interface). Separate nodes and a *TIE are recommended\n'
              %len(common))


def read_pretensions(model):
    # node numbers are still the labels of the input file
    pretensions=[]
    used={n for (etype,cn) in model.elements.values() for n in cn}
    loaded={v[0] for s in [model]+model.steps for v in s.boundary+s.cload}
    nodes=set()
    for c in model.pretensions:
        b=c['block']
        n=c['node']
        if c['force'] is None:
            b.error('no *BOLT LOAD for pre-tension section %s' %c['name'])
        if n in used:
            b.error('NODE %i must not belong to an element' %n)
        if n in nodes:
            b.error('NODE %i is used by two pre-tension sections' %n)
        if n in loaded:
            b.error('NODE %i: no *BOUNDARY or *CLOAD possible, use '
                    '*BOLT LOAD' %n)
        nodes.add(n)
        if c['surface'] in model.element_surfaces:
            check_faces(model,c['surface'])
        (pairs,normal)=split_section(model,c,ELEMENT_FACES)
        pretensions.append({'name':c['name'],'node':n,'pairs':pairs,
                            'normal':normal,'force':c['force'],
                            'time':c['time'],'step':c['step'],
                            'start':0.0 if c['step']==0 else None})
    return pretensions


def read_steps(filename,model,node_id,dof_exists,no_dof,ndm):
    # Conversion of the steps (internal node numbers). Rules (as in Abaqus):
    # - boundary conditions of the model data and of the first step are
    #   prescribed in the first step (from 0), the model data ones stay in
    #   all steps
    # - a boundary condition remains active in the following steps with its
    #   final value ('keep'), until it is redefined ('set': prescribed from
    #   the current value to the new value) or removed by *BOUNDARY, OP=NEW
    #   (all boundary conditions of previous steps, the dof is free at the
    #   beginning of the step)
    # - a nodal load remains active with its final value, until it is
    #   redefined (from the old to the new value; several *CLOAD of a node
    #   and dof in one step are summed up) or removed by *CLOAD, OP=NEW
    #   (all loads of previous steps are ramped down to zero)
    # - translations of rigid surfaces: as nodal loads (no OP=NEW)
    # - load curve of a step (step time): the amplitude referenced in the
    #   step, otherwise a ramp from 0 to 1 over the step (single step:
    #   otherwise the only defined amplitude, as before). With an
    #   amplitude the value is a(t) * value (as in Abaqus), without from
    #   the value at the beginning to the new value.
    # - maxiter, tol (*SOLVER CONTROLS): from the previous step, if not
    #   given; INC: default max(100, period/dt)
    # Result: list of dicts with
    #   'bc'   : [(node,dof,keep,value)]  keep=True: value at the beginning
    #   'load' : [(node,dof,v0,v1)]       from v0 to v1
    #   'rigid': [(surface,dof,v0,v1)]
    #   'name','dt','period','dt_min','dt_max','direct','maxiter','tol',
    #   'maxstep','curve' (2 x n array, step time), 'amplitude' (bool)
    steps=[]
    bc_model={}
    for (n,dof,value,full) in model.boundary:
        if not dof_exists(n,dof):
            if full:
                continue    # ENCASTRE/PINNED: only existing dofs
            raise no_dof(n,dof)
    bc_prev={}          # (node,dof) -->> True for active dofs
    load_prev={}        # (node,dof) -->> final value of the previous step
    rigid_prev={}       # (surface,dof) -->> final value
    maxiter,tol=model.maxiter,model.tol
    single=len(model.steps)==1

    for k,st in enumerate(model.steps):
        # boundary conditions defined in this step (first step: with model
        # data, later definition overwrites earlier)
        defined={}
        entries=st.boundary if k>0 else model.boundary+st.boundary
        for (n,dof,value,full) in entries:
            if not dof_exists(n,dof):
                if full:
                    continue
                raise no_dof(n,dof)
            defined[(node_id[n],dof)]=value
        if k==0:
            for (n,dof,value,full) in model.boundary:
                if dof_exists(n,dof):
                    bc_model[(node_id[n],dof)]=True
        bc=[]
        if k>0:
            # active dofs of previous steps, which are not redefined
            keep=bc_model if st.bc_new else bc_prev
            for key in keep:
                if key not in defined:
                    bc.append(key+(True,None))
        for key,value in defined.items():
            bc.append(key+(False,value))
        bc_prev={(n,dof):True for (n,dof,kp,v) in bc}

        # nodal loads
        defined={}
        entries=st.cload if k>0 else model.cload+st.cload
        for (n,dof,value) in entries:
            if not dof_exists(n,dof):
                raise no_dof(n,dof)
            key=(node_id[n],dof)
            defined[key]=defined.get(key,0.0)+value
        load=[]
        for key,v0 in load_prev.items():
            if key not in defined:
                load.append(key+(v0,0.0 if st.load_new else v0))
        for key,v1 in defined.items():
            load.append(key+(load_prev.get(key,0.0),v1))
        load_prev={(n,dof):v1 for (n,dof,v0,v1) in load}

        # rigid surfaces
        defined={}
        entries=st.rigid_boundary if k>0 else \
            model.rigid_boundary+st.rigid_boundary
        for (name,dof,value) in entries:
            if dof>ndm:
                raise InputError('%s: dof %i of rigid surface %s does not '
                                 'exist' %(filename,dof,name))
            defined[(name,dof)]=value
        rigid=[]
        for key,v0 in rigid_prev.items():
            if key not in defined:
                rigid.append(key+(v0,v0))
        for key,v1 in defined.items():
            rigid.append(key+(rigid_prev.get(key,0.0),v1))
        rigid_prev={(name,dof):v1 for (name,dof,v0,v1) in rigid}

        # load curve
        (dt,period,dt_min,dt_max)=st.static
        used=set(st.amplitude_used)
        if k==0:
            used|=model.amplitude_used
        if len(used)>1:
            st.block.error('only one amplitude per step supported')
        amplitude=True
        if len(used)==1:
            curve=model.amplitudes[used.pop()]
        elif single and len(model.amplitudes)==1:
            curve=list(model.amplitudes.values())[0]
        elif single and len(model.amplitudes)>1:
            raise InputError('%s: several amplitudes defined, but none is '
                             'referenced' %filename)
        else:
            curve=np.array([[0.0,period],[0.0,1.0]])
            amplitude=False

        if st.maxiter is not None:
            maxiter=st.maxiter
        if st.tol is not None:
            tol=st.tol
        maxstep=st.maxstep if st.maxstep is not None \
            else max(100,int(round(period/dt)))

        steps.append({'name':st.name,'bc':bc,'load':load,'rigid':rigid,
                      'dt':dt,'period':period,'dt_min':dt_min,
                      'dt_max':dt_max,'direct':st.direct,'maxiter':maxiter,
                      'tol':tol,'maxstep':maxstep,'curve':curve,
                      'amplitude':amplitude,'steady':st.steady,
                      'extrapolate':st.extrapolate})
    return steps


def read_couplings(model,node_id,ndm):
    couplings=[]
    names=set()
    for c in model.couplings:
        b=c['block']
        if c['name'].upper() in names:
            b.error('coupling %s defined twice' %c['name'])
        names.add(c['name'].upper())
        if ndm==1:
            b.error('couplings are not available in 1d')
        # reference node: node label or node set with exactly one node
        if c['ref'] in model.nsets:
            refs=model.nsets[c['ref']]
            if len(set(refs))!=1:
                b.error('REF NODE set %s has to contain exactly one node'
                        %c['ref'])
            ref=refs[0]
        else:
            try:
                ref=int(c['ref'])
            except ValueError:
                b.error('REF NODE %s is neither a node nor a node set'
                        %c['ref'])
            if ref not in model.nodes:
                b.error('REF NODE %i not defined' %ref)
        # coupling surface: element or node surface
        if c['surface'] in model.element_surfaces:
            facets=surface_facets(model,c['surface'],node_id,b,b.line)
            nodes=sorted({n for f in facets for n in f})
        elif c['surface'] in model.node_surfaces:
            facets=None
            nodes=list(dict.fromkeys(node_id[n] for n in
                                     model.node_surfaces[c['surface']]))
        else:
            b.error('surface %s not defined' %c['surface'])
        valid=valid_dofs(ndm)
        dofs=c['dofs'] if c['dofs'] is not None else valid
        for d in dofs:
            if d not in valid:
                c['dofblock'].error('dof %i does not exist in %id (possible '
                    'dofs: %s)' %(d,ndm,', '.join(map(str,valid))))
        couplings.append({'name':c['name'],'type':c['type'],
                          'ref_node':node_id[ref],'nodes':nodes,
                          'facets':facets,'dofs':sorted(set(dofs)),
                          'weighting':c['weighting'],
                          'influence_radius':c['influence_radius']})
    return couplings


def check_faces(model,name):
    # stop, if a used element surface has faces which are not available
    (faces,bs)=model.element_surfaces[name]
    for (e,face,ls) in faces:
        etype=model.elements[e][0]
        if etype not in ELEMENT_FACES or face not in ELEMENT_FACES[etype]:
            bs.error('face %s of element type %s not supported'
                     %(face,etype),ls)


def surface_facets(model,name,node_id,block,line):
    # element surface -->> list of facets (internal node numbers)
    check_faces(model,name)
    (faces,bs)=model.element_surfaces[name]
    facets=[]
    for (e,face,ls) in faces:
        etype,cn=model.elements[e]
        facets.append([node_id[cn[ii]] for ii in ELEMENT_FACES[etype][face]])
    return facets


def read_ties(model,node_id,ndm):
    ties=[]
    for (name,slave,master,b,l) in model.ties:
        if ndm==1:
            b.error('tie constraints are not available in 1d',l)
        if master not in model.element_surfaces:
            b.error('master surface %s has to be a surface with '
                    'TYPE=ELEMENT' %master,l)
        ttype=b.params.get('TYPE','SURFACE TO SURFACE')
        ttype=' '.join(ttype.upper().split()) if ttype else ''
        if ttype not in ['SURFACE TO SURFACE','NODE TO SURFACE']:
            b.error('TYPE=%s not supported (SURFACE TO SURFACE, '
                    'NODE TO SURFACE)' %ttype,l)
        formulation=ttype.lower().replace(' ','_')
        adjust=(b.params.get('ADJUST','YES') or 'YES').upper()
        if adjust not in ['YES','NO']:
            b.error('ADJUST=%s not supported (YES, NO)' %adjust,l)
        postol=b.params.get('POSITION TOLERANCE',None)
        postol=None if postol is None else to_float(b,postol,l)

        if slave in model.element_surfaces:
            slave_ent=surface_facets(model,slave,node_id,b,l)
        elif slave in model.node_surfaces:
            # node based slave surface: always node-to-surface
            slave_ent=[node_id[n] for n in model.node_surfaces[slave]]
            formulation='node_to_surface'
        else:
            b.error('slave surface %s not defined' %slave,l)

        ties.append({'name':name,
                     'type':'line' if ndm==2 else 'surface',
                     'formulation':formulation,
                     'master':surface_facets(model,master,node_id,b,l),
                     'slave':slave_ent,
                     'position_tolerance':postol,
                     'adjust':adjust=='YES',
                     'dofs':None})
    return ties


def read_contact(filename,model,node_id,ndm):
    # one entry [slave,master,contactparameter] per contact pair
    # (list, empty if no contact is defined)
    contacts=[]
    seen=set()
    for (penalty,slave,master,b,l,inter,ctype) in model.contact_pairs:
        if (slave,master) in seen:
            b.error('contact pair %s, %s is defined twice' %(slave,master),l)
        seen.add((slave,master))
        friction=model.interactions[inter] if inter is not None else None
        if friction is not None and friction['mu']>0.0 and ndm<2:
            b.error('friction is only possible in 2d and 3d',l)
        cp=read_contact_pair(filename,model,node_id,ndm,penalty,slave,
                             master,b,l,ctype)
        if friction is not None and friction.get('heat') is not None:
            # frictional heat and heat transfer of the contact surfaces
            if not check_thermal(filename,model):
                b.error('*GAP HEAT GENERATION and *GAP CONDUCTANCE need a '
                        'thermomechanical model (*CONDUCTIVITY)',l)
            if ndm!=2 and cp[2] in ['nts','mortar']:
                b.error('*GAP HEAT GENERATION and *GAP CONDUCTANCE are not '
                        'implemented for 3d contact between deformable '
                        'bodies',l)
            if friction['heat']['eta']>0.0 and friction['mu']==0.0:
                b.error('*GAP HEAT GENERATION needs *FRICTION',l)
            area=slave_areas(model,node_id,cp[1])
            if friction['heat']['conductance']>0.0 and min(area)==0.0:
                b.error('*GAP CONDUCTANCE: slave nodes without an edge on '
                        'the surface of the body',l)
            heat=dict(friction['heat'],area=area)
            if master in model.rigid_surfaces:
                # constant temperature of the rigid body
                theta_R=model.rigid_surfaces[master]['temperature']
                if theta_R is None and heat['conductance']>0.0:
                    b.error('*GAP CONDUCTANCE: the rigid surface %s needs '
                            'the parameter TEMPERATURE' %master,l)
                heat['theta_R']=0.0 if theta_R is None else theta_R
            friction=dict(friction,heat=heat)
        contacts.append([slave,master,cp,friction])

    # a node which is slave in several pairs is allowed (e.g. a corner),
    # but a node may not be slave and master of the same deformable pair
    master_nodes=lambda cp: {n for seg in cp[3] for n in seg}
    for (slave,master,cp,fr) in contacts:
        if cp[2] in ['nts','mortar']:
            common=sorted(master_nodes(cp).intersection(cp[1]))
            if len(common)>0:
                raise InputError('%s: contact pair %s, %s: nodes %s are slave '
                                 'and master nodes at the same time (self '
                                 'contact is not supported)'
                                 %(filename,slave,master,common))

    # two-sided contact (body 1 -> body 2 and body 2 -> body 1): possible,
    # but the contact is enforced twice (stiffer, the NTS contact can lock)
    nts=[(sl,ma,cp) for (sl,ma,cp,fr) in contacts
         if cp[2] in ['nts','mortar']]
    for i in range(len(nts)):
        for j in range(i+1,len(nts)):
            (sl1,ma1,cp1),(sl2,ma2,cp2)=nts[i],nts[j]
            if (set(cp1[1]) & master_nodes(cp2)) and \
               (set(cp2[1]) & master_nodes(cp1)):
                print('Warning: contact pairs (%s, %s) and (%s, %s) are '
                      'two-sided (each body is slave and master): the '
                      'contact is enforced twice and can lock'
                      %(sl1,ma1,sl2,ma2))
    return contacts


def slave_areas(model,node_id,slave_nodes):
    # area of every slave node: 2d (thickness 1): half of the adjacent edges,
    # 3d: 1/4 of the quadrilaterals, 1/3 of the triangles (C3D10: 4 triangles
    # per face) on the surface of the body whose nodes are all slave nodes
    faces={}
    for (etype,cn) in model.elements.values():
        for loc in ELEMENT_FACES.get(etype,{}).values():
            face=[cn[ii] for ii in loc]
            faces.setdefault(tuple(sorted(face)),[]).append(face)
    area=dict.fromkeys(slave_nodes,0.0)
    for same in faces.values():
        face=same[0]
        if len(same)>1 or not all(node_id[n] in area for n in face):
            continue
        for part in linear_triangles([face]):
            X=np.array([model.nodes[n] for n in part],dtype=float)
            a=np.linalg.norm(X[1]-X[0] if len(part)==2
                             else facet_area_vector(X[:,:3]))
            for n in part:
                area[node_id[n]]+=a/len(part)
    return [area[n] for n in slave_nodes]


def oriented_faces(model,name,node_id):
    # element surface -->> faces (internal node numbers); 3d faces are
    # ordered such that the normal (right-hand rule) points out of the element
    check_faces(model,name)
    (faces,bs)=model.element_surfaces[name]
    segments=[]
    for (e,face,ls) in faces:
        etype,cn=model.elements[e]
        loc=ELEMENT_FACES[etype][face]
        seg=[node_id[cn[i]] for i in loc]
        if len(loc)>2:
            Xe=np.array([model.nodes[n][:3] for n in cn],dtype=float)
            Xf=Xe[list(loc)]
            nf=facet_area_vector(Xf)
            if np.dot(nf,Xf.mean(axis=0)-Xe.mean(axis=0))<0.0:
                # reversed order, the first node remains
                order={3:[0,2,1],4:[0,3,2,1],6:[0,2,1,5,4,3]}[len(loc)]
                seg=[seg[ii] for ii in order]
        segments.append(seg)
    return segments


def read_contact_pair(filename,model,node_id,ndm,penalty,slave,master,b,l,
                      ctype='NODE TO SURFACE'):
    # slave: node surface, or element surface (its nodes are the slave nodes)
    if slave in model.node_surfaces:
        slave_nodes=[node_id[n] for n in model.node_surfaces[slave]]
    elif slave in model.element_surfaces:
        slave_nodes=sorted({n for f in surface_facets(model,slave,node_id,b,l)
                            for n in f})
    else:
        b.error('slave surface %s not defined (surface with TYPE=NODE or '
                'TYPE=ELEMENT)' %slave,l)

    if ctype=='SURFACE TO SURFACE':
        # mortar contact: slave and master are element surfaces (3d)
        if ndm!=3:
            b.error('TYPE=SURFACE TO SURFACE is only implemented in 3d',l)
        if master in model.rigid_surfaces:
            b.error('TYPE=SURFACE TO SURFACE: only for deformable bodies '
                    '(master surface %s is rigid)' %master,l)
        if slave not in model.element_surfaces:
            b.error('TYPE=SURFACE TO SURFACE: slave surface %s has to be a '
                    'surface with TYPE=ELEMENT' %slave,l)
        if master not in model.element_surfaces:
            b.error('TYPE=SURFACE TO SURFACE: master surface %s has to be a '
                    'surface with TYPE=ELEMENT' %master,l)
        return [penalty,slave_nodes,'mortar',
                oriented_faces(model,master,node_id),
                oriented_faces(model,slave,node_id)]

    if master in model.rigid_surfaces:
        rs=model.rigid_surfaces[master]
        u_R=[0.0]*ndm
        for (name,dof,value) in model.rigid_boundary+(
                model.steps[0].rigid_boundary if model.steps else []):
            if name==master:
                if dof>ndm:
                    b.error('dof %i of rigid surface does not exist' %dof)
                u_R[dof-1]=value
        if rs['type']=='plane':
            return [penalty,slave_nodes,'plane',rs['point'][:ndm],
                    rs['normal'][:ndm],u_R]
        else:
            half=None if rs['half'] is None else rs['half'][:ndm]
            return [penalty,slave_nodes,'circle',rs['center'][:ndm],
                    rs['radius'],u_R,half]

    if master in model.element_surfaces:
        return [penalty,slave_nodes,'nts',linear_triangles(
                oriented_faces(model,master,node_id))]

    b.error('master surface %s not defined' %master,l)
