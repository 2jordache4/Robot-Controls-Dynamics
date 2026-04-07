"""
lqr.py
------
Linearize the cart–double-inverted-pendulum about the upright equilibrium
and compute an LQR gain matrix K via scipy.

Linearized model:  Xdot = A*X + B*u
LQR cost:          J = integral( X'QX + u'Ru ) dt
Control law:       u = -K*X   where K = R^{-1} B' P, P solves the CARE.
"""

import numpy as np
from scipy.linalg import solve_continuous_are
from minv_cart import Minv_cart


def linearize(robot):
    """
    Return (A, B) for the linearized system about the upright equilibrium.

    State: [x, theta1, theta2, dx, dtheta1, dtheta2]
    Equilibrium: all zeros (angles measured from upright/inverted position).

    The linearization of D(q)*ddq + C(q,dq)*dq + G(q) = B_in * u  about
    the equilibrium q_eq=[0,0,0], dq_eq=[0,0,0] gives:

        D0 * ddq + K_lin * q = B_in * u   (C vanishes at rest, G linearized)

    So:  A = [0_{3x3}  I_{3x3}]      B_mat = [0_{3x1}        ]
             [-D0^{-1}*K_lin  0]              [D0^{-1}*b_vec  ]

    where b_vec = [1, 0, 0]' (force acts on cart only).
    """
    m1   = robot.m1
    m2   = robot.m2
    g    = robot.grav
    a1   = robot.a1
    ell1 = robot.ell1
    ell2 = robot.ell2
    iz1  = robot.iz1
    iz2  = robot.iz2
    M_c  = robot.cartMass

    # --- Mass matrix at equilibrium (theta1=theta2=0, cos=1, sin=0) ---
    q_eq = np.zeros(3)
    D0 = np.linalg.inv(Minv_cart(q_eq, robot))   # 3x3

    # --- Linearized gravity stiffness  dG/dq  at equilibrium ---
    # G = [0,
    #      (m1*ell1+m2*a1)*g*sin(q2) + m2*ell2*g*sin(q2+q3),
    #      m2*ell2*g*sin(q2+q3)]
    # dG/dq1 = 0, dG/dq2, dG/dq3 evaluated at q=0 with cos(0)=1:
    dGdq = np.array([
        [0,  0,  0],
        [0,  -(m1*ell1 + m2*a1)*g - m2*ell2*g,  -m2*ell2*g],
        [0,  -m2*ell2*g,                          -m2*ell2*g]
    ])
    # Note: negative because for inverted pendulum G is a *restoring*-negative term

    # Spring stiffness (usually zero for LQR demo)
    K_spring = np.diag([robot.kx, robot.k1, robot.k2])

    K_lin = dGdq + K_spring   # total position stiffness

    D0inv = np.linalg.inv(D0)

    # --- Build 6x6 A matrix ---
    A = np.zeros((6, 6))
    A[0:3, 3:6] = np.eye(3)
    A[3:6, 0:3] = -D0inv @ K_lin

    # Damping block (optional, usually small)
    damp = robot.damp
    A[3:6, 3:6] = -D0inv * damp   # scalar damping on each DoF

    # --- Build 6x1 B matrix (force on cart only) ---
    b_vec = np.array([1.0, 0.0, 0.0])
    B = np.zeros((6, 1))
    B[3:6, 0] = D0inv @ b_vec

    return A, B


def lqr(robot, Q=None, R=None):
    """
    Compute LQR gain K for the cart-double-inverted-pendulum.

    Parameters
    ----------
    robot : RobotCart instance
    Q     : (6,6) state cost matrix  (default: identity-based diagonal)
    R     : (1,1) input cost matrix  (default: [[0.01]])

    Returns
    -------
    K : (1,6) gain matrix such that u = -K @ (x - x_ref)
    A, B : linearized system matrices
    """
    A, B = linearize(robot)

    if Q is None:
        # Penalize position and angles heavily, velocities lightly
        Q = np.diag([5003.0,   # cart position
                     1450.0,  # theta1
                     1350.0,  # theta2, these are the tightness of upright
                     50.25,    # cart velocity
                     1.5,   # dtheta1
                     1.0])  # dtheta2

    if R is None:
        R = np.array([[1.0]])

    # Solve continuous-time algebraic Riccati equation
    P = solve_continuous_are(A, B, Q, R)
    K = np.linalg.inv(R) @ B.T @ P   # (1,6)

    print("LQR gain K:", K)
    eigvals = np.linalg.eigvals(A - B @ K)
    print("Closed-loop eigenvalues:", np.sort(eigvals.real))

    return K, A, B


if __name__ == "__main__":
    import sys, os
    sys.path.insert(0, os.path.dirname(__file__))
    from robot import RobotCart
    r = RobotCart()
    K, A, B = lqr(r)