import numpy as np
from math import sin, cos
from minv import Minv_twolinkrobot


def numerical_check(bolddotx, tol):
    """clamping"""
    bolddotx = np.where(np.abs(bolddotx) > tol,  np.sign(bolddotx) * tol, bolddotx)
    return bolddotx


def f_twolinkrobot_springdampgrav(x, robot):
    """
    bolddotx : state derivative [dq1, dq2, ddq1, ddq2]
    """
    m1 = robot.m1
    m2 = robot.m2
    grav = robot.grav
    Iz1 = robot.Iz1
    Iz2 = robot.Iz2
    k1 = robot.k1
    k2 = robot.k2
    q1bar = robot.q1bar
    q2bar = robot.q2bar
    a1 = robot.a1
    #a2 = robot.a2
    ell1 = robot.ell1
    ell2 = robot.ell2
    damping = robot.damping
    tol = robot.tol

    q1 = x[0]
    q2 = x[1]
    dq1 = x[2]
    dq2 = x[3]

    bolddotx = np.zeros_like(x)

    bolddotx[0] = dq1
    bolddotx[1] = dq2

    # coriolis matrix
    C_mat = -m2 * a1 * ell2 * sin(q2) * np.array([
        [ dq2,       dq1 + dq2],
        [-dq1,       0        ]
    ])
    dq_vec = np.array([dq1, dq2])
    C = C_mat @ dq_vec                     

    # spring forces
    Fs = np.array([
        k1 * (q1 - q1bar),
        k2 * (q2 - q2bar)
    ])

    # damping forces
    Fd = np.array([
        damping * dq1,
        damping * dq2
    ])

    # gravity forces
    G = grav * np.array([
        (m1 * ell1 + m2 * a1) * cos(q1) + m2 * ell2 * cos(q1 + q2),
        m2 * ell2 * cos(q1 + q2)
    ])

    Minv = Minv_twolinkrobot(x[0:2], m1, m2, Iz1, Iz2, a1, ell1, ell2)

    # accelerations
    ddotq = Minv @ (-C - Fs - Fd - G)
    bolddotx[2:4] = ddotq

    # prevent blow-up
    bolddotx = numerical_check(bolddotx, tol)

    return bolddotx