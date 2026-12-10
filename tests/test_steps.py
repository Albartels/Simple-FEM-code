###############################################################################
# Tests for several steps (*STEP ... *END STEP, Abaqus semantics)
#   - press-then-slide: node-to-segment (examples/contact_press_slide_2d.inp)
#     and rigid floor with Coulomb friction
#   - boundary conditions and loads: kept, redefined, OP=NEW, new
#     boundary conditions start from the current displacement, amplitudes
#     per step, *SOLVER CONTROLS carried over
#   - linear model: two steps give the same result as one step
#   - input errors
###############################################################################
import contextlib
import io
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)

from FEM import fem
from src_FEM.main.read_inp import read_inp, InputError
from src_FEM.main.structured_mesh import block_2d
from src_FEM.contact.friction import STICK, SLIP, OPEN

EXAMPLES = os.path.join(ROOT, 'examples')


def run(fn, out):
    with contextlib.redirect_stdout(io.StringIO()) as text:
        res = fem(fn, str(out), return_all=True)
    return res, text.getvalue()


def write(tmp_path, text, name='model.inp'):
    fn = tmp_path/name
    fn.write_text(text)
    return str(fn)


###############################################################################
# press-then-slide, node-to-segment contact with friction
###############################################################################
@pytest.fixture(scope='module')
def press_slide(tmp_path_factory):
    out = tmp_path_factory.mktemp('press_slide')
    res, text = run(os.path.join(EXAMPLES, 'contact_press_slide_2d.inp'),
                    out)
    return res, text, out


def block_top_nodes(res):
    # nodes of the block top (y = max)
    X = res['X1']
    return [i+1 for i in range(res['nnp']) if X[i, 1] > X[:, 1].max()-1e-9]


def test_press_slide_steps(press_slide):
    res, text, out = press_slide
    assert [h['name'] for h in res['steps']] == ['PRESS', 'SLIDE']
    assert [h['increments'] for h in res['steps']] == [4, 10]
    assert res['cutbacks'] == 0 and 'Cutback' not in text
    assert res['increments'] == 14
    assert res['time'] == pytest.approx(2.0)
    # output files are numbered over all steps
    files = sorted(f for f in os.listdir(out) if f.endswith('.vtu'))
    assert len(files) == 14


def test_press_slide_boundary_conditions(press_slide):
    res, _, _ = press_slide
    ndf = res['ndf']
    top = block_top_nodes(res)
    for h, ux in zip(res['steps'], [0.0, 0.10]):
        u = h['u']
        for n in top:
            # u_y = -0.06 of step PRESS is kept in step SLIDE
            assert u[(n-1)*ndf+1] == pytest.approx(-0.06, abs=1e-14)
            assert u[(n-1)*ndf] == pytest.approx(ux, abs=1e-14)


def test_press_stick_then_slide_coulomb(press_slide):
    res, _, _ = press_slide
    c, = res['contacts']
    ndf = res['ndf']
    top = block_top_nodes(res)
    press, slide = res['steps']
    # step PRESS: closed contact, all nodes stick, no resulting lateral
    # force (symmetric)
    cs = press['contacts'][0]
    p = -c.penalty*cs['gap']
    assert np.all(cs['state'] == STICK)
    assert np.all(np.abs(cs['tforce']) < c.mu*p)
    Fx = sum(press['freac'][(n-1)*ndf] for n in top)
    assert abs(Fx) < 1e-9
    # step SLIDE: all nodes slip, |t| = mu p
    cs = slide['contacts'][0]
    p = -c.penalty*cs['gap']
    assert np.all(cs['state'] == SLIP)
    assert np.allclose(np.abs(cs['tforce']), c.mu*p, rtol=1e-10)
    # resulting forces on the block top: F_x = mu F_y
    Fx = sum(slide['freac'][(n-1)*ndf] for n in top)
    Fy = sum(slide['freac'][(n-1)*ndf+1] for n in top)
    # (pushed down and in +x, friction resists the sliding; the deformed
    # foundation surface is slightly inclined -->> 1 %)
    assert Fy < 0 and Fx == pytest.approx(-c.mu*Fy, rel=1e-2)
    # the normal forces are those of the pressed state (up to the
    # change of the geometry): the total is the same within 1 %
    assert np.sum(-c.penalty*slide['contacts'][0]['gap']) == pytest.approx(
        np.sum(-c.penalty*press['contacts'][0]['gap']), rel=1e-2)


###############################################################################
# press-then-slide on a rigid floor
###############################################################################
P = 10.0


def floor_model(mu, d, steps=True):
    # unit block (4x4 CPE4) on a rigid floor, top: u_x = 0, pressed by
    # nodal loads (total P); the floor is moved by d in x
    X, C, node = block_2d(0, 1, 0, 1, 4, 4)
    bottom = [node(i, 0) for i in range(5)]
    top = [node(i, 4) for i in range(5)]
    w = np.array([1, 2, 2, 2, 1])/8.0
    cload = '\n'.join('%i, 2, %.15g' % (n, -P*wi) for n, wi in zip(top, w))
    nodes = '\n'.join('%i, %.15g, %.15g' % (i+1, x[0], x[1])
                      for i, x in enumerate(X))
    elems = '\n'.join('%i, ' % (e+1)+', '.join(map(str, c))
                      for e, c in enumerate(C))
    head = """*NODE
%s
*ELEMENT, TYPE=CPE4, ELSET=BLOCK
%s
*NSET, NSET=BOTTOM
%s
*NSET, NSET=TOP
%s
*MATERIAL, NAME=MAT
*ELASTIC
1000, 0.3
*SOLID SECTION, ELSET=BLOCK, MATERIAL=MAT
*SURFACE, NAME=S_BOTTOM, TYPE=NODE
BOTTOM
*RIGID SURFACE, NAME=FLOOR, TYPE=PLANE
0, 1e-6
0, 1
*SURFACE INTERACTION, NAME=ROUGH
*FRICTION
%.15g
*CONTACT PAIR, PENALTY=1e5, INTERACTION=ROUGH
S_BOTTOM, FLOOR
*BOUNDARY
TOP, 1, 1, 0.
""" % (nodes, elems, ', '.join(map(str, bottom)), ', '.join(map(str, top)),
       mu)
    if steps:
        text = head+"""*STEP, NAME=PRESS
*STATIC
0.5, 1
*SOLVER CONTROLS
20, 1e-9
*CLOAD
%s
*END STEP
*STEP, NAME=SLIDE
*STATIC
0.25, 1
*BOUNDARY
FLOOR, 1, 1, %.15g
*END STEP
""" % (cload, d)
    else:
        text = head+"""*STEP
*STATIC
0.25, 1
*SOLVER CONTROLS
20, 1e-9
*BOUNDARY
FLOOR, 1, 1, %.15g
*CLOAD
%s
*END STEP
""" % (d, cload)
    return text, bottom, top


def test_rigid_press_then_slide(tmp_path):
    mu = 0.1
    text, bottom, top = floor_model(mu, 0.05)
    res, out = run(write(tmp_path, text), tmp_path)
    assert res['cutbacks'] == 0
    c, = res['contacts']
    press, slide = res['steps']
    # pressed: closed contact; the Poisson expansion lets the outer nodes
    # slip outwards (mu = 0.1), but the floor did not move yet: symmetric,
    # no resulting lateral force
    cs = press['contacts'][0]
    assert np.all(cs['state'] != OPEN) and cs['state'][2] == STICK
    t = cs['tforce'][:, 0]
    assert np.allclose(t, -t[::-1], rtol=0, atol=1e-9)
    assert abs(np.sum(t)) < 1e-9
    # slide: the floor drags all nodes (full slip), sum F_T = mu P
    assert np.all(slide['contacts'][0]['state'] == SLIP)
    f = np.array([[res['fcont'][(n-1)*2+k] for k in range(2)]
                  for n in bottom])
    assert np.allclose(np.abs(f[:, 0]), mu*f[:, 1], rtol=1e-10)
    assert np.sum(f[:, 0]) == pytest.approx(mu*P, rel=1e-10)
    assert c.u_R[0] == pytest.approx(0.05)
    # full slip at the end: the same state as with one step (press and
    # slide at the same time)
    text1, _, _ = floor_model(mu, 0.05, steps=False)
    res1, _ = run(write(tmp_path, text1, 'one.inp'), tmp_path/'one')
    assert np.allclose(res['u'], res1['u'], rtol=0, atol=1e-9)
    assert np.allclose(res['fcont'], res1['fcont'], rtol=0, atol=1e-8)


def test_rigid_translation_kept_in_next_step(tmp_path):
    # third step without a definition: the floor stays at d, the load is
    # kept -->> no change
    mu = 0.1
    text, bottom, top = floor_model(mu, 0.05)
    text += "*STEP, NAME=HOLD\n*STATIC\n0.5, 1\n*END STEP\n"
    res, _ = run(write(tmp_path, text), tmp_path)
    slide, hold = res['steps'][1:]
    assert res['contacts'][0].u_R[0] == pytest.approx(0.05)
    assert np.allclose(hold['u'], slide['u'], rtol=0, atol=1e-10)
    assert np.all(hold['contacts'][0]['state'] != OPEN)


###############################################################################
# boundary conditions and loads in several steps (linear elastic block)
###############################################################################
def elastic_block(steps):
    # 2x2 CPE4 unit block, bottom fixed (model data), node 9 = top right
    X, C, node = block_2d(0, 1, 0, 1, 2, 2)
    nodes = '\n'.join('%i, %.15g, %.15g' % (i+1, x[0], x[1])
                      for i, x in enumerate(X))
    elems = '\n'.join('%i, ' % (e+1)+', '.join(map(str, c))
                      for e, c in enumerate(C))
    return """*NODE
%s
*ELEMENT, TYPE=CPE4, ELSET=BLOCK
%s
*NSET, NSET=BOTTOM
1, 2, 3
*NSET, NSET=TOP
7, 8, 9
*MATERIAL, NAME=MAT
*ELASTIC
1000, 0.3
*SOLID SECTION, ELSET=BLOCK, MATERIAL=MAT
*BOUNDARY
BOTTOM, ENCASTRE
%s""" % (nodes, elems, steps)


def dof(n, d):
    return (n-1)*2+d-1


def solve_block(tmp_path, steps, name='model.inp'):
    res, text = run(write(tmp_path, elastic_block(steps), name),
                    tmp_path/name.replace('.inp', ''))
    return res, text


STEP = "*STEP%s\n*STATIC\n%s\n%s*END STEP\n"


def test_two_steps_linear_equals_one_step(tmp_path):
    one, _ = solve_block(tmp_path, STEP % (
        '', '0.5, 1', '*CLOAD\n9, 1, 3.\n*BOUNDARY\n7, 2, 2, -0.01\n'),
        'one.inp')
    two, _ = solve_block(tmp_path, STEP % (
        '', '0.5, 1', '*CLOAD\n9, 1, 1.\n*BOUNDARY\n7, 2, 2, -0.004\n') +
        STEP % ('', '1, 1', '*CLOAD\n9, 1, 3.\n*BOUNDARY\n7, 2, 2, -0.01\n'),
        'two.inp')
    assert np.allclose(one['u'], two['u'], rtol=1e-12, atol=1e-15)
    assert np.allclose(one['freac'], two['freac'], rtol=1e-12, atol=1e-12)
    # step 1 of the two step model: the intermediate state
    half, _ = solve_block(tmp_path, STEP % (
        '', '0.5, 1', '*CLOAD\n9, 1, 1.\n*BOUNDARY\n7, 2, 2, -0.004\n'),
        'half.inp')
    assert np.allclose(two['steps'][0]['u'], half['u'], rtol=0, atol=1e-15)
    assert two['time'] == pytest.approx(2.0)


def test_load_kept_and_op_new(tmp_path):
    # step 2: nothing defined -->> load kept, step 3: OP=NEW -->> removed
    ref, _ = solve_block(tmp_path, STEP % ('', '1, 1', '*CLOAD\n9, 1, 2.\n'),
                         'ref.inp')
    res, _ = solve_block(tmp_path,
                         STEP % ('', '1, 1', '*CLOAD\n9, 1, 2.\n') +
                         STEP % ('', '1, 1', '') +
                         STEP % ('', '0.5, 1', '*CLOAD, OP=NEW\n'), 'op.inp')
    s1, s2, s3 = res['steps']
    assert np.array_equal(s1['u'], ref['u'])
    assert np.allclose(s2['u'], ref['u'], rtol=0, atol=1e-15)
    assert s2['fsur'][dof(9, 1)] == 2.0
    assert np.allclose(s3['u'], 0.0, atol=1e-15)
    assert np.all(s3['fsur'] == 0.0)


def test_load_redefined_and_summed(tmp_path):
    # redefinition: from the old to the new value; two *CLOAD of the same
    # dof in one step are summed up
    ref, _ = solve_block(tmp_path, STEP % ('', '1, 1', '*CLOAD\n9, 1, 5.\n'),
                         'ref.inp')
    res, _ = solve_block(tmp_path,
                         STEP % ('', '1, 1', '*CLOAD\n9, 1, 2.\n') +
                         STEP % ('', '0.25, 1',
                                 '*CLOAD\n9, 1, 3.\n*CLOAD\n9, 1, 2.\n'),
                         'mod.inp')
    assert res['fsur'][dof(9, 1)] == 5.0
    assert np.allclose(res['u'], ref['u'], rtol=1e-12, atol=1e-15)


def test_boundary_kept_redefined_and_op_new(tmp_path):
    steps = (STEP % ('', '1, 1', '*BOUNDARY\n9, 1, 1, 0.01\n9, 2, 2, 0.\n') +
             STEP % ('', '1, 1', '*BOUNDARY\n9, 2, 2, 0.005\n') +
             STEP % ('', '1, 1', '*BOUNDARY, OP=NEW\n9, 2, 2, 0.005\n'))
    res, _ = solve_block(tmp_path, steps)
    s1, s2, s3 = res['steps']
    # step 2: u_x kept, u_y redefined
    assert s2['u'][dof(9, 1)] == pytest.approx(0.01, abs=1e-16)
    assert s2['u'][dof(9, 2)] == pytest.approx(0.005, abs=1e-16)
    # step 3: OP=NEW releases u_x (u_y redefined, model data stays)
    assert s3['freac'][dof(9, 1)] == 0.0
    assert s3['u'][dof(9, 2)] == pytest.approx(0.005, abs=1e-16)
    assert np.all(s3['u'][[dof(n, d) for n in (1, 2, 3) for d in (1, 2)]]
                  == 0.0)
    assert s3['u'][dof(9, 1)] != pytest.approx(0.01)
    # step 3 = one step with only u_y of node 9 (linear, path independent)
    ref, _ = solve_block(tmp_path, STEP % ('', '1, 1',
                         '*BOUNDARY\n9, 2, 2, 0.005\n'), 'ref.inp')
    assert np.allclose(s3['u'], ref['u'], rtol=1e-10, atol=1e-15)


def test_new_boundary_starts_at_current_displacement(tmp_path):
    # step 2 constrains the loaded dof (u_x of node 9) to w: the value is
    # ramped from the current displacement u1 to w (INC=1, dt=0.5: the
    # step ends at the half -->> (u1+w)/2)
    w = 0.02
    res, text = solve_block(tmp_path,
                            STEP % ('', '1, 1', '*CLOAD\n9, 1, 2.\n') +
                            STEP % (', INC=1', '0.5, 1',
                                    '*BOUNDARY\n9, 1, 1, %g\n' % w))
    u1 = res['steps'][0]['u'][dof(9, 1)]
    assert u1 > 0
    assert res['steps'][1]['u'][dof(9, 1)] == pytest.approx(0.5*(u1+w),
                                                           rel=1e-14)
    assert 'is not completed' in text
    assert res['steps'][1]['time'] == pytest.approx(0.5)


def test_amplitude_per_step(tmp_path):
    # amplitude in step 2 (step time): v = a(t)*v1, as in Abaqus
    # (not from the value at the beginning of the step)
    amp = '*AMPLITUDE, NAME=HALF\n0, 0, 1, 0.5\n'
    res, _ = solve_block(tmp_path, amp +
                         STEP % ('', '1, 1', '*BOUNDARY\n9, 1, 1, 0.01\n') +
                         STEP % ('', '0.5, 1',
                                 '*BOUNDARY, AMPLITUDE=HALF\n9, 1, 1, 0.03\n'))
    assert res['steps'][0]['u'][dof(9, 1)] == pytest.approx(0.01, abs=1e-16)
    assert res['steps'][1]['u'][dof(9, 1)] == pytest.approx(0.015,
                                                            abs=1e-16)
    # without the amplitude reference: ramp from 0.01 to 0.03 (the defined
    # amplitude is not used in a model with several steps)
    res, _ = solve_block(tmp_path, amp +
                         STEP % ('', '1, 1', '*BOUNDARY\n9, 1, 1, 0.01\n') +
                         STEP % ('', '0.5, 1', '*BOUNDARY\n9, 1, 1, 0.03\n'),
                         'ramp.inp')
    assert res['steps'][1]['u'][dof(9, 1)] == pytest.approx(0.03, abs=1e-16)


def test_step_parameters(tmp_path):
    # names, INC, DIRECT; *SOLVER CONTROLS carried over to later steps
    fn = write(tmp_path, elastic_block(
        "*STEP, NAME=FIRST, INC=7\n*STATIC\n0.5, 1\n*SOLVER CONTROLS\n"
        "11, 1e-6\n*END STEP\n"
        "*STEP\n*STATIC, DIRECT\n0.2, 2\n*END STEP\n"
        "*STEP\n*STATIC\n0.1, 1\n*SOLVER CONTROLS\n5\n*END STEP\n"))
    steps = read_inp(fn)[-1]
    assert [s['name'] for s in steps] == ['FIRST', 'Step-2', 'Step-3']
    assert [s['maxiter'] for s in steps] == [11, 11, 5]
    assert [s['tol'] for s in steps] == [1e-6, 1e-6, 1e-6]
    assert [s['maxstep'] for s in steps] == [7, 100, 100]
    assert [s['direct'] for s in steps] == [False, True, False]
    assert [s['period'] for s in steps] == [1.0, 2.0, 1.0]


###############################################################################
# input errors
###############################################################################
@pytest.mark.parametrize('steps,msg', [
    ("*STEP\n*STATIC\n1, 1\n", '*END STEP of step Step-1 is missing'),
    ("*STEP\n*STATIC\n1, 1\n*STEP\n*STATIC\n1, 1\n*END STEP\n",
     '*END STEP of the previous step is missing'),
    ("*END STEP\n", '*END STEP without *STEP'),
    ("*STEP\n*STATIC\n1, 1\n*END STEP\n*STEP\n*END STEP\n", '*STATIC'),
    ("*CLOAD, OP=NEW\n9, 1, 1.\n*STEP\n*STATIC\n1, 1\n*END STEP\n",
     'OP=NEW only in a step'),
    ("*STEP\n*STATIC\n1, 1\n*END STEP\n*STEP\n*STATIC\n1, 1\n*DLOAD\n"
     "BLOCK, BY, -1.\n*END STEP\n", '*DLOAD only in the model data'),
    ("*STEP\n*STATIC\n1, 1\n*END STEP\n*STEP\n*STATIC\n1, 1\n*BOUNDARY, "
     "OP=DELETE\n9, 1, 1, 0.\n*END STEP\n", 'OP=DELETE not supported'),
])
def test_step_input_errors(tmp_path, steps, msg):
    fn = write(tmp_path, elastic_block(steps))
    with pytest.raises((InputError, SystemExit)) as err:
        read_inp(fn)
    assert msg in str(err.value)
