import numpy as np
from math import cos

def Minv_cart(q, cart):
    """
        Minv : 3x3 inverse mass matrix
    """
    # q is the state vector
    theta1 = q[1]

    cart_M = cart.cartMass   

    M00 = cart_M + cart.m1
    
    M01 = M10 = (cart.m1*cart.ell1)*cos(theta1)
    
    M11 = (cart.m1*cart.ell1**2 + cart.iz1)
  

    M = np.array([[M00, M01],
                  [M10, M11]]) 

    return np.linalg.inv(M)