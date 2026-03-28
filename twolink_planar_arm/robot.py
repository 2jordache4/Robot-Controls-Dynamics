from math import pi
class RobotArm:
  def __init__(self):
    # defines properties of the robot arm
    
    self.m1 = 2 #kg
    self.m2 = 5
    self.damping = 10
    self.k1 = 100 
    self.k2 = 10
    self.q1bar = pi/6
    self.q2bar = pi/12
    self.grav = 9.81
    self.tol = 10^4
    self.a1 = 1.0
    self.a2 = 0.6
    self.ell1 = self.a1/2 # com is in the middle of the bar
    self.ell2 = self.a2/2
    self.w1 = 0.1; # width of the bar
    self.w2 = 0.1
    self.Iz1 = (1/12)*self.m1*(self.a1**2 + self.w1**2)
    self.Iz2 = (1/12)*self.m2*(self.a2**2 + self.w2**2)