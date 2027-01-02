#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Simple FE-code for developing material routines
# (optional: penalty contact with rigid body or between deformable bodies,
#  tie constraints and couplings = master-slave coupling of nodes,
#  bolt pretension)
# The code is written using free accessible python libaries
# (numpy,scipy,time,sys,vtk), where vtk is not default installed usually.
# For the output .vtu files are generated which can be viewed using paraview.
#
# The boundary value problem is defined in an input file in (a subset of)
# the Abaqus input format (.inp), see src_FEM/main/read_inp.py and the
# examples in the folder examples.
#
# usage:  python FEM.py <input file> [--output-dir <folder>]
#                       [--solver auto|superlu|pardiso] [--cores <n>]
#
# example calls (from the folder containing FEM.py):
#   python FEM.py examples/truss_1d.inp              # 1d truss (T1D2)
#   python FEM.py examples/L_shape_plane_strain.inp  # 2d plane strain (CPE4)
#   python FEM.py examples/beam_3d.inp               # 3d beam (C3D8)
#   python FEM.py examples/truss_3d.inp              # 3d truss (T3D2)
#   python FEM.py examples/reinforced_block_3d.inp   # T3D2 + C3D8
#   python FEM.py examples/ball_springs_3d.inp       # balls as springs
#   python FEM.py examples/plasticity_cylinder_2d.inp  # J2 plasticity
#   python FEM.py examples/thermo_bimetal_3d.inp     # thermomechanics
#   python FEM.py examples/contact_truss_1d.inp      # truss vs. rigid wall
#   python FEM.py examples/contact_block_2d.inp      # moving rigid plane
#   python FEM.py examples/contact_indenter_2d.inp   # rigid half circle
#   python FEM.py examples/contact_nts_2d.inp        # node-to-segment
#   python FEM.py examples/contact_nts_3d.inp        # node-to-surface 3d
#   python FEM.py examples/contact_mortar_3d.inp     # surface-to-surface 3d
#   python FEM.py examples/contact_friction_2d.inp   # NTS + friction
#   python FEM.py examples/contact_friction_3d.inp   # NTS 3d + friction
#   python FEM.py examples/contact_cutback_2d.inp    # cutback of dt
#   python FEM.py examples/contact_press_slide_2d.inp  # 2 steps: press, slide
#   python FEM.py examples/tie_2d.inp                # line tie (2d)
#   python FEM.py examples/tie_3d.inp                # surface tie (3d)
#   python FEM.py examples/coupling_2d.inp           # RBE2/RBE3 (2d)
#   python FEM.py examples/coupling_3d.inp           # RBE2/RBE3 (3d)
#   python FEM.py examples/tie_contact_coupling_2d.inp  # tie+contact+RBE3
#   python FEM.py examples/tie_contact_coupling_2pairs_2d.inp  # 2 pairs
#   python FEM.py examples/bolt_pretension_3d.inp    # bolted joint
#   python FEM.py examples/beam_3d.inp --output-dir beam_results
#   python FEM.py examples/beam_3d.inp --solver pardiso --cores 4
#   python FEM.py -h                                 # help
#
# in Anaconda-Spyder the input file is given as command line option:
#   Run -->> Configuration per file -->> Command line options:
#   examples/beam_3d.inp
#
# coded by abartels
###############################################################################

# for installation of vtk
#$ conda install -c anaconda vtk

import os
import sys
import time
import argparse
import numpy as np

# self defined routines and modules
from src_FEM.main.read_inp import read_inp
from src_FEM.main.get_input import input_data, input_contact
from src_FEM.main.help_functions import scale_factor, local_dof
from src_FEM.main.assembly import assembly
from src_FEM.main.sparse_matrix import SparseAssembler
from src_FEM.main.solve import solve, configure_solver
from src_FEM.main.output_vtk import output_vtk
from src_FEM.main.output_terminal import output_terminal, output_contact, \
    output_tie, output_reference_nodes, output_springs
from src_FEM.main.tie_constraint import tie_preprocessing, \
    tie_transformation, enforce_tie, tie_forces, constraint_reactions
from src_FEM.main.coupling_constraint import rotation_dofs, \
    coupling_preprocessing, dof_name
from src_FEM.main.pretension import pretension_constraints, pretension_dof, \
    is_locked, tightening_force, next_tightening, pretension_results, \
    output_pretension
from src_FEM.contact.penalty_contact_rigid import contact_rigid
from src_FEM.contact.penalty_contact_nts import contact_nts
from src_FEM.contact.penalty_contact_mortar3d import contact_mortar3d
from src_FEM.contact.output_rigid_vtk import output_rigid_vtk
from src_FEM.contact.friction import friction_commit, friction_step_length


# default folder for the .vtu output files
OUTPUT_DIR='results'


def fem(input_file,output_dir=OUTPUT_DIR,return_all=False,solver=None,
        cores=None):
    # return_all: return a dict with the results of the last step (tests)
    # solver, cores: sparse solver (see configure_solver in solve.py)

    start_time=time.time()

    ###########################################################################
    # reading input file
    ###########################################################################
    print('Input file: %s \n' %input_file)
    print('Linear solver: %s \n' %configure_solver(solver,cores))
    [io_file_name,nparts,nmat,ndf,ndm,nst,nnp,nel,nen,nqp,X1,connectivity,
        material_number,material,
        drlt,drltLoad,neum,neumLoad,b_vec,loadcurve,
        solveparameter,contactparameter,ties,couplings,
        pretensions,steps]=read_inp(input_file)

    # additional rotational dofs of the coupling reference nodes
    [rotdofs,nrot]=rotation_dofs(couplings,ndm,ndf,nnp)

    # tie constraints: coupling coefficients of the slave nodes
    # (before input_data, because slave nodes can be adjusted)
    [tie_constr,X1]=tie_preprocessing(ties,X1,ndm,ndf)

    # couplings (kinematic = RBE2, distributing = RBE3)
    cpl_constr=coupling_preprocessing(couplings,X1,ndm,ndf,rotdofs)

    [elements,solveParam,numallDofs,allDofs,numdrltDofs,drltDofs,
        numneumDofs,neumDofs,numfreeDofs,freeDofs] = input_data(nmat,nel,
        nen,ndm,ndf,nst,nqp,nnp,
        material,material_number,connectivity,X1,
        drlt,neum,
        solveparameter,rotdofs)
    nall=numallDofs

    # initial temperature (thermomechanical models: ndf=ndm+1, the temperature
    # is the last dof of every node)
    theta_I=steps[0]['theta_I']
    thermal=theta_I is not None
    if thermal:
        for el in elements:
            el.theta_I=theta_I[np.array(el.cn)-1]

    def name_of_dof(d):
        return dof_name(d,ndf,nnp,rotdofs,ndm)

    # all constraints (ties, couplings, pre-tension sections):
    # transformation u = T u_I  (None: no constraints)
    # lockedDofs: adjustments of tightened bolts, which are fixed at their
    # current value (in addition to the dirichlet dofs)
    constraints=tie_constr+cpl_constr+pretension_constraints(pretensions,ndf)
    def transformation(drltDofs,lockedDofs):
        tie=tie_transformation(constraints,ndf,nnp,drltDofs+lockedDofs,nall)
        if tie is not None:
            tie.dof_name=name_of_dof
        return tie
    lockedDofs=[]
    tie=transformation(list(drltDofs),lockedDofs)
    bolt_history=[]

    # contact definition: one contact object per contact pair (list)
    contacts=[]
    for (slave,master,cp,fric) in contactparameter:
        contact=input_contact(ndm,nnp,cp,fric)
        contact.name='%s, %s' %(slave,master)
        contact.master=master
        contact.fcont=np.zeros(nall)
        contacts.append(contact)
    friction=any(c.mu>0.0 for c in contacts)
    for contact in contacts:
        if thermal and contact.heat is None:
            print('Note: contact pair %s: no heat flow between the contact '
                  'surfaces and no frictional heat\n' %contact.name)

    os.makedirs(output_dir,exist_ok=True)
    io_file_name=os.path.join(output_dir,io_file_name)

    solve_time0=time.time()
    print('Preprocessing Time: %12.8fs \n' %(solve_time0-start_time))

    ###########################################################################
    # analysis: loop over the steps (*STEP) and their increments
    ###########################################################################

    # displacement vector: [:,0] current, [:,1] last converged increment
    u=np.zeros((nall,2))
    if thermal:
        u[ndm:nnp*ndf:ndf,:]=theta_I[:,None]

    def gdof(node,dof):
        ld=local_dof(dof,ndm,ndf)
        return (node-1)*ndf+ld if ld is not None else rotdofs[(node,dof)]

    def ramp(v0,v1,f):
        # value between the beginning (v0) and the end (v1) of the step
        return v0*(1.0-f)+v1*f

    inc=0              # increments of all steps (numbering of the output)
    total_time=0.0     # time at the beginning of the step
    ncut_all=0
    history=[]         # results at the end of every step
    freac=np.zeros(nall)
    ftie=None
    fsur=np.zeros(nall)
    fcont=np.zeros(nall)
    drlt_prev=list(drltDofs)

    for (kstep,stp) in enumerate(steps):
        solveParam.dt=stp['dt']
        solveParam.stopTime=stp['period']
        solveParam.dt_min=stp['dt_min']
        solveParam.dt_max=stp['dt_max']
        solveParam.direct=stp['direct']
        solveParam.maxiter=stp['maxiter']
        solveParam.tol=stp['tol']
        solveParam.maxstep=stp['maxstep']
        loadcurve=stp['curve']
        amplitude=stp['amplitude']
        if len(steps)>1:
            print('=== Step %i: %s (time period %g) ===\n'
                  %(kstep+1,stp['name'],stp['period']))

        # dirichlet dofs: values at the beginning (current displacement,
        # first step: 0) and at the end of the step; kept boundary
        # conditions are constant, with an amplitude: v = a(t)*v1
        drltDofs=[gdof(n,dof) for (n,dof,keep,v) in stp['bc']]
        drlt_v0=np.array([u[d,1] for d in drltDofs])
        drlt_v1=np.array([u[d,1] if keep else v
                          for (d,(n,dof,keep,v)) in zip(drltDofs,stp['bc'])])
        drlt_keep=np.array([keep for (n,dof,keep,v) in stp['bc']],dtype=bool)
        if amplitude:
            drlt_v0[~drlt_keep]=0.0
        drlt_v0=drlt_v0.reshape(-1); drlt_v1=drlt_v1.reshape(-1)

        # set of dirichlet dofs changed: free dofs and constraints
        if set(drltDofs)!=set(drlt_prev):
            freeDofs=list(set(allDofs)-set(drltDofs))
            numfreeDofs=len(freeDofs)
            tie=transformation(drltDofs,lockedDofs)
        drlt_prev=list(drltDofs)

        # bolts which are tightened in this step
        for p in pretensions:
            if p['step']==kstep:
                p['start']=total_time

        # nodal loads (from v0 to v1, with an amplitude: changed loads
        # a(t)*v1, removed loads linearly to zero, others constant)
        neumDofs=[gdof(n,dof) for (n,dof,v0,v1) in stp['load']]
        neum_v0=np.array([v0 for (n,dof,v0,v1) in stp['load']],dtype=float)
        neum_v1=np.array([v1 for (n,dof,v0,v1) in stp['load']],dtype=float)

        # rigid surfaces: translations at the beginning and the end
        rigid={}
        for (name,dof,v0,v1) in stp['rigid']:
            rigid.setdefault(name,[]).append((dof,v0,v1))

        def step_values(tstep):
            # load factor and prescribed values at step time tstep
            f=scale_factor(loadcurve,tstep)
            r=tstep/stp['period']       # linear (removed loads)
            if amplitude:
                ud=np.where(drlt_keep,drlt_v1,drlt_v1*f)
                change=neum_v0!=neum_v1
                fn=np.where(change,np.where(neum_v1==0.0,neum_v0*(1.0-r),
                                            neum_v1*f),neum_v1)
            else:
                ud=ramp(drlt_v0,drlt_v1,f)
                fn=ramp(neum_v0,neum_v1,f)
            for contact in contacts:
                if contact.type in ['nts','mortar']:
                    continue        # deformable master surface
                uR=np.zeros(ndm)
                for (dof,v0,v1) in rigid.get(contact.master,[]):
                    if amplitude:
                        uR[dof-1]=v1 if v0==v1 else v1*f
                    else:
                        uR[dof-1]=ramp(v0,v1,f)
                contact.u_R=uR
            return (f,ud,fn)

        # automatic incrementation (see *STATIC in read_inp.py):
        #   t: step time of the last converged increment, dt: current time
        #   increment, step: number of converged increments of the step
        #   no convergence (or a singular system with contact): the
        #   increment is repeated with dt/2 (cutback), error below dt_min;
        #   dt is increased by 1.5 (up to dt_max, default: initial dt)
        #   after two increments with fast convergence. As long as dt is
        #   not changed, the times are step*dt (as with fixed increments).
        T=solveParam.stopTime
        t=0.0
        dt=solveParam.dt
        step=0
        ncut=0           # number of cutbacks
        uniform=True     # dt not changed yet
        nfast=0          # consecutive increments with fast convergence
        du_last=None     # solution and time increment of the last increment
        dt_last=None

        while T-t>1.0e-12*T:
            if step>=solveParam.maxstep:
                # (intended in some examples: INC smaller than period/dt;
                #  after cutbacks: increase INC in *STEP)
                print('%s: maximum number of increments (%i) reached at '
                      'time %g (time period %g)%s'
                      %('Warning' if ncut>0 else 'Note',solveParam.maxstep,
                        t,T,', the step is not completed after %i cutbacks: '
                        'increase INC in *STEP' %ncut if ncut>0 else ''))
                break
            if uniform:
                tot_time=(step+1)*dt
            else:
                tot_time=t+dt
            if tot_time>T*(1.0-1.0e-9):
                tot_time=T
            # an increment has to end at the tightening time of a bolt
            # (after a cutback the times are not multiples of dt any more)
            t_v=next_tightening(pretensions,total_time+t,total_time+tot_time)
            if t_v is not None:
                tot_time=t_v-total_time
                uniform=False
            dt_inc=tot_time-t
            # time increment of the heat rates (None: steady state)
            dt_heat=None if stp['steady'] else dt_inc
            (load_factor,drlt_u,neum_f)=step_values(tot_time)
            print('Load Time: %6.4f   Step: %2i' %(tot_time,inc+1))
            print('Load Factor:',load_factor)

            # rhs: forces due to neumann load fsur
            fsur=np.zeros(nall)
            fsur[neumDofs]=neum_f

            # bolt pretension: force during tightening, afterwards locked
            for p in pretensions:
                fsur[pretension_dof(p,ndf)]=tightening_force(
                    p,total_time+tot_time)
            locked=[pretension_dof(p,ndf) for p in pretensions
                    if is_locked(p,total_time+tot_time)]
            if locked!=lockedDofs:
                lockedDofs=locked
                tie=transformation(drltDofs,lockedDofs)

            # start vector (*STEP, EXTRAPOLATION=LINEAR): last converged state
            # plus the scaled increment of the last increment (not in the
            # first increment of a step)
            if stp['extrapolate'] and du_last is not None:
                u[:,0]=u[:,1]+dt_inc/dt_last*du_last

            # dirichlet boundary: prescribed values for current time
            u[drltDofs,0]=drlt_u

            # slave dofs consistent with master dofs: u_s = C u_m
            enforce_tie(u,tie)

            # newton iteration
            # (with friction: step length control, see friction_step_length)
            rsn=1.0
            iter1=0
            failed=None      # error message of the linear solver
            while (rsn>solveParam.tol and iter1<=solveParam.maxiter):

                # assembly of force vectors (internal, volume, dynamic) and
                # stiffness matrix
                s_assembly_time=time.time()
                fint=np.zeros(nall)
                fvol=np.zeros(nall)
                fdyn=np.zeros(nall)
                # (sparse: element and contact matrices are collected as
                #  triplets and converted to a CSR matrix, see
                #  sparse_matrix.py)
                K=SparseAssembler(nall)
                assembly(ndm,ndf,nnp,nel,elements,b_vec,u,
                         fvol,fdyn,fint,K,
                         dt_heat)

                # penalty contact: contact forces and stiffness
                # (every pair adds its forces and stiffness, the forces of
                #  each pair are also stored separately for the output;
                #  rigid surfaces: current translation contact.u_R)
                fcont=np.zeros(nall)
                for contact in contacts:
                    contact.fcont=np.zeros(nall)
                    if contact.type=='nts':
                        contact_nts(ndm,ndf,nnp,X1,u,contact,contact.fcont,K,
                                    dt_heat)
                    elif contact.type=='mortar':
                        contact_mortar3d(ndm,ndf,nnp,X1,u,contact,
                                         contact.fcont,K,dt_heat)
                    else:
                        contact_rigid(ndm,ndf,nnp,X1,u,contact,1.0,
                                      contact.fcont,K,dt_heat)
                    fcont+=contact.fcont
                    if iter1==0:
                        # friction: the states of the predictor (iteration
                        # 0, old contact pressure) do not count as confirmed
                        # slip
                        contact.slipdir=[None]*len(contact.slave_nodes)
                K=K.tocsr()
                e_assembly_time=time.time()

                # residual and solution of the linearized system
                rsd=np.zeros(nall)
                rsd[freeDofs]=fint[freeDofs]+fvol[freeDofs] \
                    +fsur[freeDofs]+fdyn[freeDofs]+fcont[freeDofs]

                u_base=u[:,0].copy()

                try:
                    [rsn,u]=solve(ndf,nnp,iter1,numfreeDofs,freeDofs,
                                  solveParam.tol,rsd,K,u,tie,
                                  name_of_dof)
                except SystemExit as err:
                    # with contact the system can be singular for a wrong
                    # active set (e.g. contact not yet closed), with
                    # plasticity at a limit load: cutback, otherwise it is
                    # an error of the model
                    plastic=any(el.mat.Element_type in [7,8,11,12]
                                for el in elements)
                    if (len(contacts)==0 and not plastic) or \
                            solveParam.direct:
                        raise
                    failed=str(err)
                    break
                if not np.isfinite(rsn):
                    failed='residual not finite'
                    break

                # friction: the Newton step is shortened, if a slipping node
                # would jump over its stick region
                if friction and rsn>solveParam.tol:
                    alpha=min(friction_step_length(c,u[:,0]-u_base)
                              for c in contacts)
                    if alpha<1.0:
                        u[:,0]=u_base+alpha*(u[:,0]-u_base)
                        print('         # friction: step length %6.4f'
                              %alpha)
                e_solving_time=time.time()

                print('Iter.: %2i # Res. 2-norm: %+12.7E '
                      '# Ass. Time: %8.8fs # Sol. Time: %8.8fs'
                      %(iter1,rsn,e_assembly_time-s_assembly_time,
                        e_solving_time-e_assembly_time))
                for contact in contacts:
                    print('         # active contact nodes: %3i # min. gap: '
                          '%+12.7E%s' %(contact.nactive,
                                        np.nanmin(np.append(contact.gap,
                                                            np.inf)),
                                        ' # pair '+contact.name
                                        if len(contacts)>1 else ''))
                iter1+=1

            if failed is not None or rsn>solveParam.tol:
                reason=failed if failed is not None else \
                    'no convergence within %i iterations' %solveParam.maxiter
                if solveParam.direct:
                    sys.exit('Error: %s at time %g (*STATIC, DIRECT: fixed '
                             'time increments, no cutback)' %(reason,tot_time))
                # cutback: back to the last converged state (the state
                # variables and the friction history are taken from there)
                u[:,0]=u[:,1]
                for contact in contacts:
                    contact.slipdir=[None]*len(contact.slave_nodes)
                dt=0.5*dt_inc
                ncut+=1
                uniform=False
                nfast=0
                print('Cutback: %s, time increment %g -->> %g'
                      %(reason,dt_inc,dt))
                if dt<solveParam.dt_min*(1.0-1.0e-12):
                    sys.exit('Error: %s at time %g, the time increment %g is '
                             'smaller than the minimum time increment %g'
                             %(reason,tot_time,dt,solveParam.dt_min))
                continue

            t=tot_time
            step+=1
            inc+=1

            # larger time increments after two increments with fast
            # convergence (up to dt_max)
            nfast=nfast+1 if iter1<=max(solveParam.maxiter//2,2) else 0
            if nfast>=2 and dt<solveParam.dt_max*(1.0-1.0e-12):
                dt=min(1.5*dt,solveParam.dt_max)
                nfast=0
                uniform=False
                print('Time increment increased to %g' %dt)

            # update for new time step: displacements and state variables
            # (contact friction: anchor points, rigid body translation)
            du_last=u[:,0]-u[:,1]
            dt_last=dt_inc
            u[:,1]=u[:,0]
            for contact in contacts:
                friction_commit(contact,1.0)
            for ee in range(nel):
                elements[ee].statVar0=list(elements[ee].statVar)

            # reaction forces: equilibrium at dirichlet dofs
            # (with constraints: forces of the dependent dofs are included)
            freac=np.zeros(nall)
            if tie is None:
                freac[drltDofs]=-(fint[drltDofs]+fvol[drltDofs]
                                  +fsur[drltDofs]+fdyn[drltDofs]
                                  +fcont[drltDofs])
            elif len(drltDofs+lockedDofs)>0:
                freac[drltDofs+lockedDofs]=constraint_reactions(
                    fint+fvol+fsur+fdyn+fcont,tie,drltDofs+lockedDofs)

            # constraint forces (ties, couplings) on dependent and master
            # nodes
            ftie=tie_forces(rsd,tie,nall) if tie is not None else None

            # rotations of the reference nodes (for the output)
            rot=None
            if nrot>0:
                rot=np.zeros((nnp,3))
                for (node,dof),gd in rotdofs.items():
                    rot[node-1,dof-4]=u[gd,0]

            solve_time=time.time()
            print('Solution time for %2i. step: %12.8fs'
                  %(inc,solve_time-solve_time0))
            solve_time0=solve_time

            ###################################################################
            # output: .vtu file and terminal (time: total time)
            ###################################################################
            output_vtk(io_file_name,ndm,ndf,nel,nnp,inc,
                total_time+tot_time,X1,elements,fsur,fvol,fdyn,freac,u,
                fcont,ftie,rot)

            output_terminal(ndm,ndf,nnp,X1,u[:,0],fsur+fvol+fdyn+freac+fcont)

            output_springs(elements)

            if tie is not None:
                output_tie(ndf,nnp,tie,ftie)

            if len(couplings)>0:
                output_reference_nodes(ndm,ndf,couplings,rotdofs,u[:,0],
                                       fsur+freac,ftie)

            if len(pretensions)>0:
                bolt_history.append(pretension_results(pretensions,ndf,
                    total_time+tot_time,u[:,0],fsur,freac))
                output_pretension(bolt_history[-1])

            # rigid bodies: one .vtp file per rigid surface (with several
            # contact pairs the name of the rigid surface is added)
            written=set()
            for contact in contacts:
                tag='' if len(contacts)==1 else contact.master.lower()+'_'
                if contact.master not in written:
                    output_rigid_vtk(io_file_name,ndm,inc,X1,contact,1.0,tag)
                    written.add(contact.master)
                output_contact(ndm,ndf,contact,contact.fcont)

            post_time=time.time()
            print('Postprocessing time for %2i. step: %12.8fs \n'
                  %(inc,post_time-solve_time0))

        total_time+=t
        ncut_all+=ncut
        history.append({'name':stp['name'],'time':t,'increments':step,
                        'cutbacks':ncut,'u':u[:,0].copy(),
                        'freac':freac.copy(),'fsur':fsur.copy(),
                        'fcont':fcont.copy(),
                        'pretension':bolt_history[-1] if bolt_history else [],
                        'contacts':[{'state':np.copy(getattr(c,'state',[])),
                                     'tforce':np.copy(getattr(c,'tforce',[])),
                                     'gap':np.copy(c.gap)}
                                    for c in contacts]})
        if T-t>1.0e-12*T and len(steps)>1:
            print('Warning: step %s is not completed, the following steps '
                  'start from time %g of this step' %(stp['name'],t))

    print('Total computation Time: %12.8fs' %(time.time()-start_time))

    if return_all:
        return {'u':u[:,0],'X1':X1,'ndf':ndf,'ndm':ndm,'nnp':nnp,'rotdofs':rotdofs,
                'freac':freac,'fsur':fsur,'fconstraint':ftie,
                'elements':elements,'couplings':couplings,'ties':ties,
                'constraints':tie,'contacts':contacts,'fcont':fcont,
                'time':total_time,'increments':inc,'cutbacks':ncut_all,
                'steps':history,'pretension':bolt_history}
    return u[:,0]


def parse_arguments():
    parser=argparse.ArgumentParser(
        description='Simple FE-code: solves the boundary value problem '
                    'defined in an Abaqus style input file (.inp)',
        epilog='example: python FEM.py examples/beam_3d.inp')
    parser.add_argument('input_file',
        help='input file in Abaqus format (.inp), e.g. examples/beam_3d.inp')
    parser.add_argument('--output-dir',default=OUTPUT_DIR,
        help='folder for the .vtu output files (default: %(default)s)')
    parser.add_argument('--solver',choices=['auto','superlu','pardiso'],
        help='sparse solver: superlu (one core), pardiso (several cores, '
             'needs the module pypardiso), auto: pardiso if installed '
             '(default: environment variable FEM_SOLVER or auto)')
    parser.add_argument('--cores',type=int,
        help='number of cores for pardiso (default: all)')
    args=parser.parse_args()

    # relative paths are also searched relative to the location of FEM.py
    input_file=args.input_file
    if not os.path.isfile(input_file):
        input_file=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                args.input_file)
    if not os.path.isfile(input_file):
        parser.error('input file %s not found' %args.input_file)
    return (input_file,args.output_dir,args.solver,args.cores)


if __name__=='__main__':
    (input_file,output_dir,solver,cores)=parse_arguments()
    fem(input_file,output_dir,solver=solver,cores=cores)
