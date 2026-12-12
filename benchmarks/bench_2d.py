#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Benchmark: computation time of the FE code for growing 2d problems
#
# Model: plane strain block (CPE4, n x n elements, 2 x 1) pushed by a rigid
# plane (penalty contact), top edge clamped, one load step. For every mesh
# size the times of the phases are measured (from the terminal output of
# FEM.py): preprocessing, assembly (elements + contact) and solution per
# Newton iteration, output, total.
#
# usage:  python benchmarks/bench_2d.py [n1 n2 ...] [--profile n]
#   e.g.  python benchmarks/bench_2d.py 10 20 40 60 80
#         python benchmarks/bench_2d.py --profile 40   (cProfile, top 25)
#
# Note: the stiffness matrix is stored dense (nall x nall), memory grows with
# (2 (n+1)^2)^2 * 8 bytes, e.g. n=80: 1.4 GB per copy (K and KFF).
#
# coded by abartels
###############################################################################

import os
import io
import re
import sys
import time
import argparse
import tempfile
import contextlib

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from FEM import fem
from src_FEM.main.structured_mesh import block_2d


def write_model(fn, n, steps=1):
    # block [0,2] x [0,1] with 2n x n elements
    X, conn, node = block_2d(0.0, 2.0, 0.0, 1.0, 2*n, n)
    bottom = [node(i, 0) for i in range(2*n+1)]
    top = [node(i, n) for i in range(2*n+1)]
    L = []
    L.append('*HEADING\nbenchmark 2d block %i x %i, rigid plane contact'
             % (2*n, n))
    L.append('*NODE')
    L += ['%i, %.12g, %.12g' % (k+1, x, y) for k, (x, y) in enumerate(X)]
    L.append('*ELEMENT, TYPE=CPE4, ELSET=BLOCK')
    L += ['%i, %i, %i, %i, %i' % ((e+1,)+tuple(c)) for e, c in enumerate(conn)]
    L.append('*NSET, NSET=BOTTOM')
    L += [', '.join(str(v) for v in bottom[i:i+16])
          for i in range(0, len(bottom), 16)]
    L.append('*NSET, NSET=TOP')
    L += [', '.join(str(v) for v in top[i:i+16])
          for i in range(0, len(top), 16)]
    L.append('*MATERIAL, NAME=MAT_1\n*ELASTIC\n1000, 0.3')
    L.append('*SOLID SECTION, ELSET=BLOCK, MATERIAL=MAT_1')
    L.append('*SURFACE, NAME=SLAVE, TYPE=NODE\nBOTTOM')
    L.append('*RIGID SURFACE, NAME=PLANE, TYPE=PLANE\n0., -0.05\n0., 1.')
    L.append('*CONTACT PAIR, PENALTY=100000\nSLAVE, PLANE')
    L.append('*AMPLITUDE, NAME=RAMP\n0, 0, 1, 1')
    L.append('*BOUNDARY\nTOP, ENCASTRE')
    L.append('*STEP, INC=%i\n*STATIC\n%g, 1\n*SOLVER CONTROLS\n10, 1e-07'
             % (steps, 1.0/steps))
    L.append('*BOUNDARY, AMPLITUDE=RAMP\nPLANE, 2, 2, 0.15\n*END STEP')
    with open(fn, 'w') as f:
        f.write('\n'.join(L)+'\n')
    return len(X)


def run(n, tmp):
    fn = os.path.join(tmp, 'bench_%i.inp' % n)
    nnp = write_model(fn, n)
    buf = io.StringIO()
    t0 = time.perf_counter()
    with contextlib.redirect_stdout(buf):
        fem(fn, output_dir=os.path.join(tmp, 'results'))
    total = time.perf_counter()-t0
    out = buf.getvalue()
    it = re.findall(r'Iter\.: *(\d+) # Res\. 2-norm: *(\S+) # Ass\. Time: '
                    r'*(\S+)s # Sol\. Time: *(\S+)s', out)
    pre = float(re.search(r'Preprocessing Time: *(\S+)s', out).group(1))
    post = sum(float(v) for v in
               re.findall(r'Postprocessing time for .*: *(\S+)s', out))
    ass = [float(i[2]) for i in it]
    sol = [float(i[3]) for i in it]
    return dict(n=n, nel=2*n*n, nnp=nnp, ndof=2*nnp, nit=len(it),
                pre=pre, ass=sum(ass), sol=sum(sol), post=post, total=total,
                ass_it=np.mean(ass), sol_it=np.mean(sol),
                res=float(it[-1][1]))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('sizes', nargs='*', type=int, default=[10, 20, 40, 60, 80])
    p.add_argument('--profile', type=int, default=None,
                   help='run cProfile for this mesh size')
    args = p.parse_args()

    with tempfile.TemporaryDirectory() as tmp:
        if args.profile is not None:
            import cProfile
            import pstats
            fn = os.path.join(tmp, 'bench.inp')
            write_model(fn, args.profile)
            pr = cProfile.Profile()
            with contextlib.redirect_stdout(io.StringIO()):
                pr.enable()
                fem(fn, output_dir=os.path.join(tmp, 'results'))
                pr.disable()
            pstats.Stats(pr).sort_stats('tottime').print_stats(25)
            return

        print('%5s %8s %8s %9s %4s %8s %9s %9s %9s %9s %9s %8s'
              % ('n', 'elem', 'nodes', 'dofs', 'it', 'pre[s]', 'ass[s]',
                 'sol[s]', 'ass/it', 'sol/it', 'post[s]', 'total'))
        for n in args.sizes:
            r = run(n, tmp)
            print('%5i %8i %8i %9i %4i %8.2f %9.2f %9.2f %9.3f %9.3f %9.2f '
                  '%8.2f' % (r['n'], r['nel'], r['nnp'], r['ndof'], r['nit'],
                             r['pre'], r['ass'], r['sol'], r['ass_it'],
                             r['sol_it'], r['post'], r['total']),
                  flush=True)


if __name__ == '__main__':
    main()
