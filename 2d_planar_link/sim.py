import numpy as np
from math import pi
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.animation as animation
from robot import RobotArm
from dynamics import f_twolinkrobot_springdampgrav


class Simulation:
    def __init__(self):
        self.tmax = 8
        self.dt   = 0.0001
        self.n    = round(self.tmax / self.dt)

    def initial_condition(self):
        theta1_0    = pi / 2
        theta2_0    = pi / 6
        dottheta1_0 = 2.0
        dottheta2_0 = 0.0

        x0 = np.array([theta1_0, theta2_0, dottheta1_0, dottheta2_0])

        self.x_traj = np.zeros((len(x0), self.n + 1))
        self.x_traj[:, 0] = x0

    def step(self, robot):
        """
        Forward-Euler integration
        """
        for i in range(self.n):
            x_current = self.x_traj[:, i]
            xdot = f_twolinkrobot_springdampgrav(x_current, robot)
            self.x_traj[:, i + 1] = x_current + self.dt * xdot

    def run(self, robot):
        self.initial_condition()
        self.step(robot)
        return self.x_traj


def Rz(theta):
    """Rotation matrix over z axis"""
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s, 0],
                     [s,  c, 0],
                     [0,  0, 1]])


def get_proximal_joints(q, a1):
    q1 = q[0]
    origin1 = np.array([0.0, 0.0, 0.0])
    origin2 = origin1 + a1 * np.array([np.cos(q1), np.sin(q1), 0.0])
    return np.column_stack([origin1, origin2]) 


def get_bar_corners(R, origin, length, width):
    """
    the x-y corners of a rectangle (bar) in world coordinates.
    """
    hw = width / 2.0
    local = np.array([
        [0,      hw,  0],
        [length, hw,  0],
        [length, -hw, 0],
        [0,      -hw, 0],
    ]).T                               
    world = R @ local + origin[:, None]  
    return world[:2, :]                   


def animate_robot(traj, robot, speedup=100, save_gif=False):
    a1, a2 = robot.a1, robot.a2
    w1, w2 = robot.w1, robot.w2
    maxcoord = (a1 + a2) * 1.2

    fig, ax = plt.subplots(figsize=(6, 6))
    ax.set_xlim(-maxcoord, maxcoord)
    ax.set_ylim(-maxcoord, maxcoord)
    ax.set_aspect('equal')
    ax.grid(True)
    ax.set_title('Planar Two-Link Robot')
    ax.set_xlabel('E1')
    ax.set_ylabel('E2')

    ax.axhline(0, color='k', linewidth=0.5)
    ax.axvline(0, color='k', linewidth=0.5)
    ax.annotate('', xy=(0.5, 0), xytext=(0, 0),
                arrowprops=dict(arrowstyle='->', color='red', lw=2))
    ax.annotate('', xy=(0, 0.5), xytext=(0, 0),
                arrowprops=dict(arrowstyle='->', color='green', lw=2))

    bar1_patch = plt.Polygon(np.zeros((4, 2)), closed=True,
                             facecolor='green', edgecolor='black', alpha=0.85)
    bar2_patch = plt.Polygon(np.zeros((4, 2)), closed=True,
                             facecolor='green', edgecolor='black', alpha=0.85)
    joint0_dot, = ax.plot([], [], 'ko', markersize=8, zorder=5)
    joint1_dot, = ax.plot([], [], 'ko', markersize=8, zorder=5)
    joint2_dot, = ax.plot([], [], 'ko', markersize=6, zorder=5)
    ax.add_patch(bar1_patch)
    ax.add_patch(bar2_patch)

    indices = np.arange(0, traj.shape[1], speedup)

    def update(frame_idx):
        i = indices[frame_idx]
        q1 = traj[0, i]
        q2 = traj[1, i]

        joint_pos = get_proximal_joints(traj[0:2, i], a1)
        origin1 = joint_pos[:, 0]   # [0, 0, 0]
        origin2 = joint_pos[:, 1]   # [x, y, 0]

        corners1 = get_bar_corners(Rz(q1), origin1, a1, w1)
        bar1_patch.set_xy(corners1.T)

        # total angle = q1 + q2
        q2_total = q1 + q2
        corners2 = get_bar_corners(Rz(q2_total), origin2, a2, w2)  
        bar2_patch.set_xy(corners2.T)

        # end effector position
        ee = origin2[:2] + a2 * np.array([np.cos(q2_total), np.sin(q2_total)])

        joint0_dot.set_data([origin1[0]], [origin1[1]])
        joint1_dot.set_data([origin2[0]], [origin2[1]])
        joint2_dot.set_data([ee[0]], [ee[1]])

        return bar1_patch, bar2_patch, joint0_dot, joint1_dot, joint2_dot

    ani = animation.FuncAnimation(
        fig, 
        update,
        frames=len(indices),
        interval=20,      
        blit=True
    )

    if save_gif:
        ani.save('twolink.gif', writer='pillow', fps=50)

    print("SAVED")

    plt.tight_layout()
    plt.show()
    return ani

def main():
  robot = RobotArm()
  sim   = Simulation()
  traj  = sim.run(robot)

  print(f"Trajectory shape: {traj.shape}")
  print(f"Final state: q1={traj[0,-1]:.4f}, q2={traj[1,-1]:.4f}, "
        f"dq1={traj[2,-1]:.4f}, dq2={traj[3,-1]:.4f}")

  animate_robot(traj, robot, speedup=100, save_gif=False) # Will just go forever
  print("DONE")
  return 0



if __name__ == "__main__":
    main()
    