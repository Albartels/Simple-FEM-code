#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###############################################################################
# Thermal part of the material laws of the thermomechanical elements
# (isotropic), used in tensor and in Voigt notation.
#
#   thermal strain : eps_th = alpha (theta-theta_I) I
#                    theta_I: initial temperature (stress free, as in Abaqus
#                    for a constant alpha)
#   stress         : sig = C:(eps-eps_th) = C:eps - b (theta-theta_I) I
#                    with b = 3 K alpha,  K: bulk modulus
#   Fourier's law  : q = -k grad(theta)
#   first law of thermodynamics (local form, small strains):
#       rho c dtheta/dt = -div q - b theta_abs tr(deps/dt) [+ dissipation]
#     The second term is the thermoelastic coupling (Gough-Joule effect,
#     = theta_abs dsig/dtheta : deps_e/dt). It needs the absolute temperature
#     theta_abs = theta-theta_Z and is only active with *PHYSICAL CONSTANTS,
#     ABSOLUTE ZERO=theta_Z.
#
# material parameter of the elements: [E, nu, THERMAL] with
#   THERMAL={'alpha','k','rho_c','zero'}, zero: theta_Z or None
#
# coded by abartels
###############################################################################


def stress_coefficient(mat_parameter):
    # b = 3 K alpha = E alpha/(1-2 nu) = -dsig_ii/dtheta
    return mat_parameter[0]*mat_parameter[2]['alpha'] \
        /(1.0-2.0*mat_parameter[1])


def heat_rate(mat_parameter,theta,dtheta,dvol,dt):
    # heat per volume and time, which is stored or used by the thermoelastic
    # coupling:  h = (rho c dtheta + b theta_abs dvol)/dt
    # dtheta, dvol: increments of the temperature and of tr(eps)
    # dt: time increment, None: steady state, h=0
    # returns h, dh/dtheta, dh/dtr(eps)
    if dt is None:
        return (0.0,0.0,0.0)
    th=mat_parameter[2]
    h=th['rho_c']*dtheta/dt
    dh_dtheta=th['rho_c']/dt
    dh_dvol=0.0
    if th['zero'] is not None:
        b=stress_coefficient(mat_parameter)
        h+=b*(theta-th['zero'])*dvol/dt
        dh_dtheta+=b*dvol/dt
        dh_dvol=b*(theta-th['zero'])/dt
    return (h,dh_dtheta,dh_dvol)
