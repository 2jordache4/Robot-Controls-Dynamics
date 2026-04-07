import numpy as np
from math import cos

def Minv_cart(q, cart):
    """
        Minv : 3x3 inverse mass matrix
    """
    # q is the state vector
    theta1 = q[1]
    theta2 = q[2]

    cart_M = cart.cartMass   

    M00 = cart_M + cart.m1 + cart.m2
    
    M01 = (cart.m1*cart.ell1 + cart.m2*cart.a1)*cos(theta1) + cart.m2*cart.ell2*cos(theta1 + theta2)
    
    M02 = cart.m2 * cart.ell2 * cos(theta1 + theta2)
    
    M11 = (cart.m1*cart.ell1**2 + cart.m2*cart.a1**2 + cart.iz1
           + cart.m2*(cart.a1**2 + 2*cart.a1*cart.ell2*cos(theta2) + cart.ell2**2)  # Bug 2 & 3 fix
           + cart.iz2)
    
    M12 = cart.m2*(cart.ell2**2 + cart.a1*cart.ell2*cos(theta2)) + cart.iz2
    
    M22 = cart.m2 * cart.ell2**2 + cart.iz2

    M = np.array([[M00, M01, M02],
                  [M01, M11, M12],
                  [M02, M12, M22]]) 

    return np.linalg.inv(M)