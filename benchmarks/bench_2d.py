#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Benchmark: computation time of the FE code for growing 2d problems,
# comparison of the element routines in tensor and in Voigt notation
#
# Model: plane strain block (CPE4, 2n x n elements, 2 x 1) pushed by a rigid
# plane (penalty contact), top edge clamped, one load step. For every mesh
# size the times of the phases are measured (from the terminal output of
# FEM.py): preprocessing, assembly (elements + contact, sum and per Newton
# iteration), solution (sum and one solution), output, total. Last column:
# largest difference of the displacements to the first variant of the same
# mesh (relative).
#
# usage:  python benchmarks/bench_2d.py [n1 n2 ...] [options]
#   e.g.  python benchmarks/bench_2d.py 10 20 40
#         python benchmarks/bench_2d.py 80 --formulation VOIGT
#         python benchmarks/bench_2d.py 40 --dense     (also dense matrix)
#         python benchmarks/bench_2d.py --element      (one element: CPE4, C3D8)
#         python benchmarks/bench_2d.py --profile 40   (cProfile, top 25)
#
# The stiffness matrix is stored sparse. --dense additionally stores it as a
# numpy array for comparison (tensor notation), the memory grows with
# (2 (2n+1)(n+1))^2 * 8 bytes, e.g. n=40: 0.35 GB per copy (K and KFF).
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

import FEM
from src_FEM.main.structured_mesh import block_2d
from src_FEM.element.element_linear_elastic import element_linear_elastic
from src_FEM.element.element_linear_elastic_voigt import \
    element_linear_elastic_voigt


class DenseMatrix(np.ndarray):
    # dense matrix in place of the SparseAssembler (only for comparison)
    def __new__(cls, n):
        return np.zeros((n, n)).view(cls)

    def tocsr(self):
        return self.view(np.ndarray)


def write_model(fn, n, formulation='TENSOR', steps=1):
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
    L.append('*SOLID SECTION, ELSET=BLOCK, MATERIAL=MAT_1, FORMULATION=%s'
             % formulation)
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


def run(n, formulation, dense, tmp):
    fn = os.path.join(tmp, 'bench_%i.inp' % n)
    nnp = write_model(fn, n, formulation)
    buf = io.StringIO()
    t0 = time.perf_counter()
    assembler = FEM.SparseAssembler
    if dense:
        FEM.SparseAssembler = DenseMatrix
    try:
        with contextlib.redirect_stdout(buf):
            u = FEM.fem(fn, output_dir=os.path.join(tmp, 'results'),
                        return_all=True)['u']
    finally:
        FEM.SparseAssembler = assembler
    total = time.perf_counter()-t0
    out = buf.getvalue()
    it = re.findall(r'Iter\.: *(\d+) # Res\. 2-norm: *(\S+) # Ass\. Time: '
                    r'*(\S+)s # Sol\. Time: *(\S+)s', out)
    pre = float(re.search(r'Preprocessing Time: *(\S+)s', out).group(1))
    post = sum(float(v) for v in
               re.findall(r'Postprocessing time for .*: *(\S+)s', out))
    ass = [float(i[2]) for i in it]
    # the last (converged) iteration only checks the residual, no solution
    sol = [float(i[3]) for i in it]
    return dict(n=n, nel=2*n*n, nnp=nnp, ndof=2*nnp, nit=len(it),
                pre=pre, ass=sum(ass), sol=sum(sol), post=post, total=total,
                ass_it=np.mean(ass), sol_it=sum(sol)/max(len(sol)-1, 1),
                u=np.array(u))


def time_element(t_min=0.5):
    # time of one call of the element routine, distorted element
    class Mat:
        Parameter = [206000.0, 0.3]
    square = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], dtype=float)
    cube = np.vstack([np.c_[square, np.zeros(4)], np.c_[square, np.ones(4)]])
    rng = np.random.default_rng(0)
    print('%8s %12s %12s %8s %12s' % ('element', 'tensor[ms]', 'Voigt[ms]',
                                      'factor', 'diff Ke'))
    for name, X in (('CPE4', square), ('C3D8', cube)):
        nen, ndm = X.shape
        Xe = (X+0.1*rng.random(X.shape)).T.tolist()
        ue = 1e-3*rng.random((ndm, nen))
        t, Ke = [], []
        for routine in (element_linear_elastic, element_linear_elastic_voigt):
            n = 0
            t0 = time.perf_counter()
            while time.perf_counter()-t0 < t_min:
                r = routine(0, ndm, ndm, nen, nen, 10, Mat, np.zeros(ndm), Xe,
                            ue, [0]*10, [0]*10)
                n += 1
            t.append(1e3*(time.perf_counter()-t0)/n)
            Ke.append(np.array(r[3]))
        print('%8s %12.3f %12.3f %8.1f %12.1e'
              % (name, t[0], t[1], t[0]/t[1],
                 abs(Ke[1]-Ke[0]).max()/abs(Ke[0]).max()))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('sizes', nargs='*', type=int, default=[10, 20, 40])
    p.add_argument('--formulation', choices=['TENSOR', 'VOIGT', 'BOTH'],
                   default='BOTH', type=str.upper)
    p.add_argument('--dense', action='store_true',
                   help='also with a dense stiffness matrix')
    p.add_argument('--element', action='store_true',
                   help='only the time of one element (CPE4, C3D8)')
    p.add_argument('--profile', type=int, default=None,
                   help='run cProfile for this mesh size')
    args = p.parse_args()
    if args.element:
        time_element()
        return
    # variants: name, formulation, dense matrix
    variants = [(f.lower(), f, False) for f in ('TENSOR', 'VOIGT')
                if args.formulation in (f, 'BOTH')]
    if args.dense:
        variants.insert(0, ('dense', 'TENSOR', True))

    with tempfile.TemporaryDirectory() as tmp:
        if args.profile is not None:
            import cProfile
            import pstats
            fn = os.path.join(tmp, 'bench.inp')
            write_model(fn, args.profile, 'VOIGT' if args.formulation ==
                        'VOIGT' else 'TENSOR')
            pr = cProfile.Profile()
            with contextlib.redirect_stdout(io.StringIO()):
                pr.enable()
                FEM.fem(fn, output_dir=os.path.join(tmp, 'results'))
                pr.disable()
            pstats.Stats(pr).sort_stats('tottime').print_stats(25)
            return

        print('%5s %8s %9s %7s %3s %7s %8s %8s %8s %8s %8s %8s %8s'
              % ('n', 'elem', 'dofs', 'variant', 'it', 'pre[s]', 'ass[s]',
                 'sol[s]', 'ass/it', '1 sol', 'post[s]', 'total', 'diff u'))
        for n in args.sizes:
            u0 = None
            for name, formulation, dense in variants:
                r = run(n, formulation, dense, tmp)
                if u0 is None:
                    u0 = r['u']
                diff = abs(r['u']-u0).max()/abs(u0).max()
                print('%5i %8i %9i %7s %3i %7.2f %8.2f %8.2f %8.3f %8.3f '
                      '%8.2f %8.2f %8.0e'
                      % (n, r['nel'], r['ndof'], name, r['nit'], r['pre'],
                         r['ass'], r['sol'], r['ass_it'], r['sol_it'],
                         r['post'], r['total'], diff), flush=True)


if __name__ == '__main__':
    main()
