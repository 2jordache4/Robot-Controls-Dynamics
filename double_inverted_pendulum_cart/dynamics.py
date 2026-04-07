import numpy as np
from math import sin, cos
from minv_cart import Minv_cart


def numerical_check(bolddotx, tol):
    """clamping"""
    bolddotx = np.where(np.abs(bolddotx) > tol,  np.sign(bolddotx) * tol, bolddotx)
    return bolddotx


def cartPendulum(x, robot, K=None):
    """
    bolddotx : state derivative [dq1, dq2, ddq1, ddq2]
    """
    m1 = robot.m1
    m2 = robot.m2
    grav = robot.grav
    Iz1 = robot.iz1
    Iz2 = robot.iz2
    k1 = robot.k1
    k2 = robot.k2
    a1 = robot.a1
    a2 = robot.a2
    ell1 = robot.ell1
    ell2 = robot.ell2
    damping = robot.damp
    tol = robot.tol
    xbar = robot.xbar = 0 
    theta1bar = robot.theta1bar = 0
    theta2bar = robot.theta2bar = 0 

    q1 = x[0]
    q2 = x[1]
    q3 = x[2]
    dq1 = x[3]
    dq2 = x[4]
    dq3 = x[5]
    # unpack state

    bolddotx = np.zeros_like(x)

    bolddotx[0] = dq1
    bolddotx[1] = dq2
    bolddotx[2] = dq3

    s1  = np.sin(q2)
    s12 = np.sin(q2 + q3)
    s2  = np.sin(q3)

    dq = np.array([dq1, dq2, dq3])

    Cqdot = np.array([
        -(m1*ell1 + m2*a1)*s1 * dq2**2
        - m2*ell2*s12 * (dq2 + dq3)**2,

        (m1*ell1 + m2*a1)*s1 * dq1*dq2
        + m2*ell2*s12 * dq1*(dq2 + dq3)
        - m2*a1*ell2*s2 * dq3*(2*dq2 + dq3),

        m2*ell2*s12 * dq1*(dq2 + dq3)
        + m2*a1*ell2*s2 * dq2**2
    ])            

    C = Cqdot @ dq    

    # spring forces
    Fs = np.array([
        k1 * (q1 - xbar),
        k2 * (q2 - theta1bar),
        k2 * (q3 - theta2bar)
    ])

    # damping forces
    Fd = np.array([
        damping * dq1,
        damping * dq2,
        damping * dq3
    ])

    # gravity forces
    # G = grav * np.array([ 
    #     0,
    #     (.5*m1 + m2)*ell1 * robot.grav * sin(q2),
    #     .5*m2 * ell2 * robot.grav *sin(q3)
    # ])    

    G = np.array([
        0.0,
        (m1*ell1 + m2*a1) * grav * sin(q2) + m2*ell2 * grav * sin(q2 + q3),
        m2 * ell2 * grav * sin(q2 + q3)    # Bug fix: was robot.grav * robot.grav
    ])

    x_ref = np.array([xbar, theta1bar, theta2bar, 0.0, 0.0, 0.0])
    if K is not None:
        K = np.atleast_1d(K).flatten()
        u = float(-K @ (x - x_ref))
    else:
        u = 0.0
 
    # Control enters only the cart generalised coordinate (input matrix B)
    tau = np.array([u, 0.0, 0.0])

    Minv = Minv_cart(x[0:3], robot)

    # accelerations
    ddotq = Minv @ (-Cqdot - Fs - Fd - G + tau)
    bolddotx[3:6] = ddotq

    # prevent blow-up
    bolddotx = numerical_check(bolddotx, tol)

    return bolddotx