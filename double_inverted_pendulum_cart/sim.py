import numpy as np
from math import pi
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.animation as animation
from dynamics import cartPendulum
from robot import RobotCart
from lqr import lqr



class Simulation:
    def __init__(self, tmax = 10.0, dt = .001):
        self.tmax = tmax
        self.dt   = dt
        self.n    = round(self.tmax / self.dt)

    def initial_condition(self, x0):
        self.x_traj = np.zeros((len(x0), self.n + 1))
        self.x_traj[:, 0] = x0

    def step(self, robot, K = None):
        """

        """
        for i in range(self.n):
            x_current = self.x_traj[:, i]
            xdot = cartPendulum(x_current, robot, K=K)
            self.x_traj[:, i + 1] = x_current + self.dt * xdot

    def run(self, robot, x0, K=None):
        self.initial_condition(x0)
        self.step(robot, K=K)
        return self.x_traj


def Rz(theta):
    """Rotation matrix over z axis"""
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s, 0],
                     [s,  c, 0],
                     [0,  0, 1]])
    


def get_cart_joints(x, a1):
    theta1  = x[1]
    cart_x  = x[0]
    origin1 = np.array([cart_x, .2, 0.0])
    origin2 = (origin1 + a1) * np.array([np.cos(theta1), np.sin(theta1)+.2, 0.0])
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

def fwd_kinematics(x_cart, theta1, theta2, a1, a2):
    """
    Return joint positions for the inverted pendulum.
    Angles are measured from vertical (upright), so:
      link1 points in direction (sin(theta1), cos(theta1)) from cart top.
    """
    cart_top = np.array([x_cart, 0.0])
 
    # Joint 1 (base of link 1) sits on top of cart
    joint1 = cart_top
 
    # Joint 2 (tip of link 1 = base of link 2)
    joint2 = joint1 + a1 * np.array([np.sin(theta1), np.cos(theta1)])
 
    # End-effector (tip of link 2)
    theta12 = theta1 + theta2
    ee = joint2 + a2 * np.array([np.sin(theta12), np.cos(theta12)])
 
    return cart_top, joint1, joint2, ee          


# def animate_robot(traj, robot, speedup=100, save_gif=False):
#     a1, a2 = robot.a1, robot.a2
#     #w1, w2 = robot.w1, robot.w2 # our cart robot has no w's
#     maxcoord = (a1 + a2) * 1.2
#     cart_w, cart_h= .5, .2

#     fig, ax = plt.subplots(figsize=(6, 6))
#     ax.set_xlim(-1*maxcoord, 1*maxcoord)
#     ax.set_ylim(-maxcoord, maxcoord)
#     ax.set_aspect('equal')
#     ax.grid(True)
#     ax.set_title('Cart Robot')
#     ax.set_xlabel('E1')
#     ax.set_ylabel('E2')

#     ax.axhline(0, color='k', linewidth=0.5)
#     ax.axvline(0, color='k', linewidth=0.5)
#     ax.annotate('', xy=(0.5, 0), xytext=(0, 0),
#                 arrowprops=dict(arrowstyle='->', color='red', lw=2))
#     ax.annotate('', xy=(0, 0.5), xytext=(0, 0),
#                 arrowprops=dict(arrowstyle='->', color='green', lw=2))
    
#     cart = plt.Polygon(np.zeros((4, 2)), closed=True,
#                              facecolor='red', edgecolor='black', alpha=0.85)
    
#     bar1_patch = plt.Polygon(np.zeros((4, 2)), closed=True,
#                              facecolor='green', edgecolor='black', alpha=0.05)
#     bar2_patch = plt.Polygon(np.zeros((4, 2)), closed=True,
#                              facecolor='green', edgecolor='black', alpha=0.05)
#     joint0_dot, = ax.plot([], [], 'ko', markersize=8, zorder=5)
#     joint1_dot, = ax.plot([], [], 'ko', markersize=8, zorder=5)
#     joint2_dot, = ax.plot([], [], 'ko', markersize=6, zorder=5)
#     ax.add_patch(cart)
#     ax.add_patch(bar1_patch)
#     ax.add_patch(bar2_patch)

#     indices = np.arange(0, traj.shape[1], speedup)

#     def update(frame_idx):
#         i = indices[frame_idx]
#         x_cart = traj[0, i]
#         theta1 = traj[1, i]
#         theta2 = traj[2, i]
#         theta12 = theta1 + theta2

#         cart.set_xy([[x_cart-.25, .2],[x_cart+.25, .2],
#                     [x_cart+.25,-.2],[x_cart-.25,-.2]])

#         joint_pos = get_cart_joints(traj[0:3, i], a1)
#         origin1   = joint_pos[:, 0]
#         origin2   = joint_pos[:, 1]

#         corners1 = get_bar_corners(Rz(theta1),  origin1, a1, 0.05)
#         corners2 = get_bar_corners(Rz(theta12), origin2, a2, 0.05)
#         bar1_patch.set_xy(corners1.T)
#         bar2_patch.set_xy(corners2.T)

#         ee = origin2[:2] + a2 * np.array([np.cos(theta12), np.sin(theta12)])

#         joint0_dot.set_data([origin1[0]], [origin1[1]])
#         joint1_dot.set_data([origin2[0]], [origin2[1]])
#         joint2_dot.set_data([ee[0]],      [ee[1]])

#         return cart, bar1_patch, bar2_patch, joint0_dot, joint1_dot, joint2_dot

#     ani = animation.FuncAnimation(
#         fig, 
#         update,
#         frames=len(indices),
#         interval=20,      
#         blit=True
#     )

#     if save_gif:
#         ani.save('cart.gif', writer='pillow', fps=50)

#     print("SAVED")

#     plt.tight_layout()
#     plt.show()
#     return ani

# def main():
#   robot = RobotCart()
#   sim   = Simulation()
#   traj  = sim.run(robot, pi/12, pi/6)

#   print(f"Trajectory shape: {traj.shape}")
#   print(f"Final state: q1={traj[0,-1]:.4f}, q2={traj[1,-1]:.4f}, "
#         f"q3={traj[2,-1]:.4f}, dq1={traj[3,-1]:.4f} "
#         f"dq2={traj[4,-1]:.4f}, dq3={traj[5,-1]:.4f}")

#   animate_robot(traj, robot, speedup=100, save_gif=False) # Will just go forever
#   print("DONE")
#   return 0



# if __name__ == "__main__":
#     main()
    

    # ---------------------------------------------------------------------------
# Animation
# ---------------------------------------------------------------------------
 
def animate_robot(traj, robot, speedup=5, save_gif=False):
    a1, a2 = robot.a1, robot.a2
    maxcoord = (a1 + a2) * 1.5
    cart_w, cart_h = 0.5, 0.2
 
    fig, axes = plt.subplots(1, 2, figsize=(12, 6),
                             gridspec_kw={'width_ratios': [2, 1]})
    ax = axes[0]
    ax_plot = axes[1]
 
    ax.set_xlim(-maxcoord, maxcoord)
    ax.set_ylim(-0.5, maxcoord * 1.3)
    ax.set_aspect('equal')
    ax.grid(True, alpha=0.3)
    ax.set_title('Double Inverted Pendulum on Cart (LQR)', fontsize=11)
    ax.set_xlabel('x [m]')
    ax.set_ylabel('y [m]')
 
    # Ground line
    ax.axhline(-cart_h, color='k', linewidth=1.5)
 
    # Cart patch
    cart_patch = patches.FancyBboxPatch(
        (-cart_w/2, -cart_h), cart_w, cart_h,
        boxstyle="round,pad=0.02", facecolor='#4a90d9', edgecolor='black', linewidth=1.5)
    ax.add_patch(cart_patch)
 
    # Link patches
    bar1_patch = plt.Polygon(np.zeros((4, 2)), closed=True,
                             facecolor='#e84545', edgecolor='black', alpha=0.9, linewidth=1.5)
    bar2_patch = plt.Polygon(np.zeros((4, 2)), closed=True,
                             facecolor='#f5a623', edgecolor='black', alpha=0.9, linewidth=1.5)
    ax.add_patch(bar1_patch)
    ax.add_patch(bar2_patch)
 
    # Joint dots
    joint1_dot, = ax.plot([], [], 'ko', markersize=9, zorder=6)
    joint2_dot, = ax.plot([], [], 'ko', markersize=7, zorder=6)
    ee_dot,     = ax.plot([], [], 'o', color='white', markersize=5,
                          markeredgecolor='black', zorder=7)
 
    # Time text
    time_text = ax.text(0.02, 0.96, '', transform=ax.transAxes,
                        fontsize=10, verticalalignment='top',
                        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.7))
 
    # Right panel: angle traces
    t_arr = np.linspace(0, traj.shape[1]*1e-3, traj.shape[1])  # rough time axis
    ax_plot.set_xlim(0, t_arr[-1])
    ax_plot.set_xlabel('time [s]')
    ax_plot.set_ylabel('angle [deg]')
    ax_plot.set_title('Joint Angles')
    ax_plot.grid(True, alpha=0.3)
    line_th1, = ax_plot.plot(t_arr, np.degrees(traj[1, :]), '#e84545', lw=1.2, label='θ₁')
    line_th2, = ax_plot.plot(t_arr, np.degrees(traj[2, :]), '#f5a623', lw=1.2, label='θ₂')
    cursor_line = ax_plot.axvline(0, color='k', lw=0.8, linestyle='--')
    ax_plot.legend(fontsize=9)
 
    indices = np.arange(0, traj.shape[1], speedup)
    dt_sim  = 0.001  # must match Simulation.dt
 
    def update(frame_idx):
        i = indices[frame_idx]
        t = i * dt_sim
 
        x_cart = traj[0, i]
        theta1 = traj[1, i]
        theta2 = traj[2, i]
 
        # Cart
        cart_patch.set_x(x_cart - cart_w/2)
        cart_patch.set_y(-cart_h)
 
        # Forward kinematics (angles from vertical/upright)
        _, j1, j2, ee = fwd_kinematics(x_cart, theta1, theta2, a1, a2)
 
        origin1_3d = np.array([j1[0], j1[1], 0.0])
        origin2_3d = np.array([j2[0], j2[1], 0.0])
 
        # Rotation: upright = theta=0 means link points along +y, so rotation from +y
        # Use pi/2 - theta to convert from "from vertical" to standard Rz convention
        corners1 = get_bar_corners(Rz(pi/2 - theta1),        origin1_3d, a1, 0.06)
        corners2 = get_bar_corners(Rz(pi/2 - (theta1+theta2)), origin2_3d, a2, 0.05)
        bar1_patch.set_xy(corners1.T)
        bar2_patch.set_xy(corners2.T)
 
        joint1_dot.set_data([j1[0]], [j1[1]])
        joint2_dot.set_data([j2[0]], [j2[1]])
        ee_dot.set_data([ee[0]], [ee[1]])
 
        time_text.set_text(f't = {t:.2f}s')
        cursor_line.set_xdata([t, t])
 
        return (cart_patch, bar1_patch, bar2_patch,
                joint1_dot, joint2_dot, ee_dot, time_text, cursor_line)
 
    ani = animation.FuncAnimation(
        fig, update,
        frames=len(indices),
        interval=20,
        blit=True
    )
 
    if save_gif:
        print("Saving GIF…")
        ani.save('cart_lqr.gif', writer='pillow', fps=50)
        print("Saved cart_lqr.gif")
 
    plt.tight_layout()
    plt.show()
    return ani
 
 
# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
 
def main():
    robot = RobotCart()
 
    # Compute LQR gain
    print("Computing LQR gain…")
    K, A, B = lqr(robot)
 
    sim = Simulation(tmax=10.0, dt=0.001)
 
    # Small perturbation from upright (theta1=0, theta2=0 = upright in our convention)
    theta1_0 = 0.15   # ~8.6 deg tilt
    theta2_0 = -0.10  # ~-5.7 deg
    x0 = np.array([0.0, theta1_0, theta2_0, 0.0, 0.0, 0.0])
 
    print(f"Running simulation for {sim.tmax}s with LQR control…")
    traj = sim.run(robot, x0, K=K)
 
    print(f"Trajectory shape: {traj.shape}")
    print(f"Final state: x={traj[0,-1]:.4f}, θ1={np.degrees(traj[1,-1]):.2f}°, "
          f"θ2={np.degrees(traj[2,-1]):.2f}°")
 
    animate_robot(traj, robot, speedup=5, save_gif=False)
    print("DONE")
 
 
if __name__ == "__main__":
    main()