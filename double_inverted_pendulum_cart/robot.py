from math import pi
import numpy as np

class RobotCart:
  def __init__(self):
    # defines properties of the robot arm
    grav = 9.81
    
    self.cartMass = grav
    self.massP1 = 2 # mass of first pendulum
    self.massP2 = 5 # mass of second pendulum
    self.lengthP1 = 5
    self.lengthP2 = 5
    self.x = 0
    self.theta1 = 0
    self.theta2 = 0
    self.force = 0
    self.q1bar = pi/6
    self.q2bar = pi/12 # apparently this needs to be q as well, not sure what that means yet.
    # self.stateVec = np.array([q,self.theta1, self.theta2, q_dot, theta_dot1, theta_dot2])