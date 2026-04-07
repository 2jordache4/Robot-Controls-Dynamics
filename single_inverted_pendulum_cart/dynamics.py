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
    grav = robot.grav
    Iz1 = robot.iz1
    k1 = robot.k1
    a1 = robot.a1
    ell1 = robot.ell1
    damp = robot.damp
    tol = robot.tol
    xbar = robot.xbar = 0 
    theta1bar = robot.theta1bar = 0

    q = x[0]
    theta = x[1]
    qdot = x[2]
    thetadot = x[3]
    # unpack state

    xdot = np.zeros(4)
    xdot[0] = qdot
    xdot[1] = thetadot


    C = np.array([
        -(m1*ell1*sin(theta)*thetadot**2),
        0.0
    ])             

    Fs = np.array([robot.kx * (q - robot.xbar),
                   robot.k1 * (theta - robot.theta1bar)])
    
    Fd = np.array([robot.damp * qdot,
                   robot.damp * thetadot])


    G = np.array([
        0.0,
        m1*ell1*grav*sin(theta)
    ])

    x_ref = np.array([xbar, theta1bar, 0.0, 0.0])
    if K is not None:
        K = np.atleast_1d(K).flatten()
        u = float(-K @ (x - x_ref))
    else:
        u = 0.0
 
    # Control enters only the cart generalised coordinate (input matrix B)
    tau = np.array([u, 0.0])

    Minv = Minv_cart(x[0:2], robot)

    # accelerations
    ddotq = Minv @ (-C - Fs - Fd - G + tau)
    # bolddotx[3:6] = ddotq
    xdot[2:4] = ddotq

    # prevent blow-up
    xdot = numerical_check(xdot, tol)

    return xdot