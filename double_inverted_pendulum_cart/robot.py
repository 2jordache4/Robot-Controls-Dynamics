from math import pi
import numpy as np

class RobotCart:
  def __init__(self):
    # defines properties of the robot arm
    self.grav = 9.81
    self.cartMass = 1.2 # kg
    self.m1 = .01 # kg of bar 1
    self.m2 = .015 # kg of bar 2
    self.a1 = .8 # bar 1 length
    self.a2 = .6 # bar 2 length
    self.ell1 = self.a1 / 2 # joint 1 to com of link 1
    self.ell2 = self.a2 / 2 # joint 2 to com of link 2
    self.iz1 = (1/12) * self.m1 * (self.a1**2)
    self.iz2 = (1/12) * self.m2 * (self.a2**2) # rotational interia of link2 
    self.kx = 0 # cart spring constant
    self.k1 = 0
    self.k2 = 0 # lqr will handle
    self.xbar = 0 # rest position
    self.theta1bar = pi
    self.theta2bar = pi # rest angle
    self.damp = 0.0 
    self.tol = 10**4
