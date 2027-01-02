#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Coulomb friction for the penalty contact (small strain setting, contact
# kinematics in the current configuration x = X + u)
#
# Regularized Coulomb law (elastic stick, analogous to elasto-plasticity):
#   normal pressure      p   = -eps_N g_N   (> 0 in contact)
#   tangential gap       g_T = tangential distance of the slave node to its
#                              anchor point (stick point) on the master
#   trial force          t_tr = eps_T g_T
#   slip function        f    = |t_tr| - mu p
#   stick (f <= 0):      t = t_tr
#   slip  (f >  0):      t = mu p t_tr/|t_tr|   (return mapping), the anchor
#                        point is moved such that eps_T g_T = t
# The anchor point is a history variable: it is taken from the last
# converged increment and only updated after convergence (commit). A node
# which was not in contact at the end of the last increment gets the anchor
# point at its position at the beginning of the increment.
#
# Sign convention of the code: rsd = fint + fvol + fsur + fcont and
# K = -d(rsd)/du. The friction force acts against the relative motion:
# fcont += -t dg_T/du,  K += d(t dg_T/du)/du  (in general non-symmetric).
#
# 1) node-to-segment (2d): slave x_s, master segment x_1 -->> x_2
#    l = |x_2-x_1|, a = (x_2-x_1)/l, n = (a_2,-a_1) (see penalty_contact_nts)
#    anchor: convective coordinate xi_0 on the segment (material point of
#    the master surface)
#      g_T  = (x_s - x_1).a - xi_0 l          (= l (xi - xi_0))
#      dg_T = T0 . du,  T0 = [a, -(1-xi_0) a, -xi_0 a] + g_N/l N0
#    with N0 = [0,-n,n], N = [n,-(1-xi)n,-xi n] (dg_N = N.du), A1 = [0,-a,a]
#    (dl = A1.du), B = [n,-(1-xi_0)n,-xi_0 n]:
#      dT0/du = 1/l B x N0 + N0 x (N/l - g_N/l^2 A1) - g_N/l^2 A1 x N0
#    stick: K = eps_T T0 x T0 + t dT0/du
#    slip : K = -mu eps_N s T0 x N + t dT0/du      (s = sign(t_tr))
#
# 2) rigid plane / circle (2d, 3d): anchor point X_0 fixed to the rigid
#    body (current position x_0 = X_0 + u_R(t)), d = x - x_0
#      P = I - n x n,  C = dn/dx (plane: 0, circle: P/|x-c|)
#      g_T  = P d                                (vector)
#      dg_T = G du,  G = P - (n.d) C - n x (C d)
#    stick: K = eps_T G
#    slip : e = t_tr/|t_tr|,
#           K = -mu eps_N e x n + mu p/|t_tr| eps_T (I - e x e) G
#
# 3) node-to-surface (3d): see penalty_contact_nts3d.py (nts3d_friction),
#    anchor: convective coordinates xi_0 on the master face, tangential gap
#    g_T = (I - n x n)(x_s - x_m(xi_0)) (vector), same return mapping and
#    stabilization as for the rigid body
#
# Newton iteration (non-smooth stick/slip switch):
# - the slip tangent has no tangential stiffness. It is only used for a
#   node which slipped in the same direction already in the last Newton
#   iteration. Otherwise (first two iterations of an increment, i.e. the
#   predictor with the old contact pressure does not count, change
#   stick -->> slip, reversal of the slip direction) the stick tangent is
#   used for this node (TANGENT='previous'; 'consistent': always the slip
#   tangent). The residual (return mapping) is not changed, i.e. the
#   solution is the same; when the states do not change any more, the
#   tangent is consistent (quadratic convergence).
# - step length control: a node with slip tangent which moves back to its
#   anchor point (rate of the tangential gap in slip direction < 0) would
#   jump over the narrow stick region (width 2 mu p/eps_T) into the
#   opposite slip direction. The Newton step is shortened such that the
#   node just reaches the boundary of the stick region (linearized:
#   g_s + alpha dg_s = mu p/eps_T, alpha >= ALPHA_MIN).
#
# coded by abartels
###############################################################################

import numpy as np

OPEN, STICK, SLIP = 0, 1, 2

# step length control: smallest step length of a Newton step
ALPHA_MIN = 0.001
# tangent of slipping nodes: 'previous' (slip tangent only after slip in
# the same direction in the last iteration) or 'consistent'
TANGENT = 'previous'


def nts_friction(xs, x1, x2, xi0, eps_N, eps_T, mu, s_prev=0.0):
    # friction force (residual contribution, 6 components [u_s,u_1,u_2]),
    # tangent, state, tangential force t and new anchor xi_0
    # s_prev: slip direction of the last iteration (0: none)
    d = x2-x1
    l = np.linalg.norm(d)
    a = d/l
    n = np.array([a[1], -a[0]])
    xi = np.dot(xs-x1, a)/l
    gN = np.dot(xs-x1, n)
    p = -eps_N*gN

    gT = np.dot(xs-x1, a)-xi0*l
    t_tr = eps_T*gT

    z = np.zeros(2)
    N = np.concatenate([n, -(1.0-xi)*n, -xi*n])
    N0 = np.concatenate([z, -n, n])
    A1 = np.concatenate([z, -a, a])
    B = np.concatenate([n, -(1.0-xi0)*n, -xi0*n])
    T0 = np.concatenate([a, -(1.0-xi0)*a, -xi0*a])+gN/l*N0
    dT0 = (np.outer(B, N0)/l+np.outer(N0, N/l-gN/l**2*A1)
           - gN/l**2*np.outer(A1, N0))

    if abs(t_tr) <= mu*p:
        state = STICK
        t = t_tr
        K = eps_T*np.outer(T0, T0)+t*dT0
    else:
        state = SLIP
        s = np.sign(t_tr)
        t = mu*p*s
        slip_tangent = not (TANGENT == 'previous' and s*s_prev <= 0.0)
        if not slip_tangent:
            # no slip in this direction in the last iteration: stick tangent
            # (stabilization)
            K = eps_T*np.outer(T0, T0)+t*dT0
        else:
            K = -mu*eps_N*s*np.outer(T0, N)+t*dT0

    f = -t*T0
    # anchor after the return mapping: eps_T l (xi - xi_0) = t
    xi0_new = xi-t/(eps_T*l)
    # step length control (slip): tangential gap in slip direction, its
    # gradient and the radius of the stick region
    # (only for the slip tangent, the stick tangent has the stiffness)
    limit = None
    if state == SLIP and slip_tangent:
        limit = (s*T0, s*gT, mu*p/eps_T)
    return (f, K, state, t, xi0_new, limit)


def rigid_friction(x, n, dndx, x0, gN, eps_N, eps_T, mu, e_prev=None):
    # friction force on the slave node (residual contribution), tangent,
    # state, tangential force vector t and new anchor point (current
    # configuration)
    # e_prev: slip direction of the last iteration (None: none)
    ndm = len(x)
    p = -eps_N*gN
    P = np.eye(ndm)-np.outer(n, n)
    C = np.zeros((ndm, ndm)) if dndx is None else dndx
    d = x-x0
    gT = P@d
    G = P-np.dot(n, d)*C-np.outer(n, C@d)
    t_tr = eps_T*gT
    nt = np.linalg.norm(t_tr)

    if nt <= mu*p:
        state = STICK
        t = t_tr
        K = eps_T*G
    else:
        state = SLIP
        e = t_tr/nt
        t = mu*p*e
        slip_tangent = not (TANGENT == 'previous' and
                            (e_prev is None or np.dot(e, e_prev) <= 0.0))
        if not slip_tangent:
            # no slip in this direction in the last iteration: stick tangent
            # (stabilization)
            K = eps_T*G
        else:
            K = -mu*eps_N*np.outer(e, n) \
                + mu*p/nt*eps_T*(np.eye(ndm)-np.outer(e, e))@G

    # anchor after the return mapping: eps_T P (x - x0_new) = t
    x0_new = x-t/eps_T
    limit = None
    if state == SLIP and slip_tangent:
        limit = (e@G, nt/eps_T, mu*p/eps_T)
    return (-t, K, state, t, x0_new, limit)


def friction_commit(contact, load_factor):
    # after convergence of an increment: the trial anchor points become the
    # history of the next increment
    if getattr(contact, 'mu', 0.0) > 0.0 and hasattr(contact, 'hist_trial'):
        contact.hist = list(contact.hist_trial)
        # dissipated work of the slave nodes (2d node-to-segment contact)
        if hasattr(contact, 'work_trial'):
            contact.friction_work = contact.friction_work+contact.work_trial
    contact.lambda_n = load_factor
    # rigid surface: translation of the converged increment
    if hasattr(contact, 'u_R'):
        contact.uR_n = contact.u_R*load_factor
    # mortar contact: D, M rows at the beginning of the increment (cache)
    contact.rows_cache = {}
    # slip directions of the iterations: start again in the next increment
    contact.slipdir = [None]*len(contact.slave_nodes)


def friction_step_length(contact, du):
    # step length alpha (<=1) of the Newton step du for the slipping nodes
    alpha = 1.0
    for (dofs, grad, gs, r) in getattr(contact, 'limiter', []):
        rate = np.dot(grad, du[dofs])
        if rate < 0.0 and gs+rate < r:
            alpha = min(alpha, max((gs-r)/(-rate), ALPHA_MIN))
    return alpha
