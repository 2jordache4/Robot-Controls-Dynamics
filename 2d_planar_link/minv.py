import numpy as np
from math import cos

def Minv_twolinkrobot(q, m1, m2, Iz1, Iz2, a1, ell1, ell2):
    """
        Minv : 2x2 inverse mass matrix
    """
    q2 = q[1]

    # mass matrix entries
    M11 = m1 * ell1**2 + m2 * (a1**2 + 2 * a1 * ell2 * cos(q2) + ell2**2) + Iz1 + Iz2
    M12 = m2 * (ell2**2 + a1 * ell2 * cos(q2)) + Iz2
    M21 = M12
    M22 = m2 * ell2**2 + Iz2

    M = np.array([[M11, M12],
                  [M21, M22]])

    return np.linalg.inv(M)