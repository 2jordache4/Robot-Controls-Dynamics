import numpy as np
from scipy.linalg import solve_continuous_are
from minv_cart import Minv_cart
from math import cos


def linearize(robot):
    """
    Return (A, B) for the linearized system about the upright equilibrium.

    State: [x, theta1, dx, dtheta1]

    Equilibrium: all zeros (angles measured from upright/inverted position).
    """
    m1   = robot.m1
    g    = robot.grav
    a1   = robot.a1
    ell1 = robot.ell1
    iz1  = robot.iz1
    M_c  = robot.cartMass
    damp = robot.damp

    q_eq = np.zeros(2)
    M0 = np.linalg.inv(Minv_cart(q_eq, robot))   # 2x2
    M0inv = Minv_cart(q_eq, robot)

    dGdq = np.array([
        [0,  0],
        [0,  m1*ell1*g],
        [0,  0],
        [0, m1*ell1*g]
    ])
    k_grav = m1 *ell1 *g
    k_lin = np.array([[robot.kx, 0],
                      [0, k_grav]])
    
    A = np.zeros((4, 4))
    A[0:2, 2:4] = np.eye(2)
    A[2:4, 0:2] = -M0inv @ k_lin
    A[2:4, 2:4] = -M0inv * damp

    b_vec = np.array([1.0, 0.0])
    B = np.zeros((4, 1))
    B[2:4, 0] = M0inv @ b_vec

    return A, B


def lqr(robot, Q=None, R=None):
    """
    Compute LQR gain K for the cart-double-inverted-pendulum.

    Parameters
    ----------
    robot : RobotCart instance
    Q     : (4,4) state cost matrix  (default: identity-based diagonal)
    R     : (1,1) input cost matrix  (default: [[0.01]])

    Returns
    -------
    K : (1,4) gain matrix such that u = -K @ (x - x_ref)
    A, B : linearized system matrices
    """
    A, B = linearize(robot)

    if Q is None:
        Q = np.diag([10000.0,   # cart position, bumped this up to stay on the screen
                     100.0,  # theta1
                     1.0,  # cart velo
                     10.25])  # angular velo

    if R is None:
        R = np.array([[1.0]])

    # continuous-time algebraic Riccati equation
    P = solve_continuous_are(A, B, Q, R)
    K = np.linalg.inv(R) @ B.T @ P   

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