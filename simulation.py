import numpy as np
import matplotlib.pyplot as plt
import math
import itertools

pi = np.pi
P_atm = 103.1 #kPa
g = 9.81 #m/s^2

# Bernoulli calculator for pressure at desired point:
def bernoulli(rho ,P1, V1, z1, V2, z2):
    """
    Inputs: density of fluid, initial pressure, initial velocity, initial height, final velocity, final height
    Output: final pressure
    """

    P2 = P1 + .5*rho*( V1**2 - V2**2) + rho*g*(z1 - z2)
    return P2

# Differential equation for pressure as a function of time. 
def differential_flow_eq(t_max, dt, rho, C, Q_in, Q_out, Q_leek, D_in, D_out, D_leek, A):

    """
    Inputs: Dimensions of setup, density of fluid, maximum time for running simulation, pressure coefficient, timestep duration
    Output: The pressure derivative as a function of time at all time points within the maximum time required. 
    """

    nt = np.floor(t_max/dt) # I'll put a better way to get the number of timesteps later
    P_prime = np.zeros(nt)
    const = (pi/ (4*A*rho*C))*(Q_in*D_in**2 - Q_out*D_out**2 - Q_leek*D_leek**2)

    for n in range(nt-1):
        P_prime[n] = const * (n * dt) # n*dt is the time
    return P_prime

def create_mesh_downstream(nx, theta, L, L0 = 0):
    mesh_points = np.linspace(L0, L, nx)
    z_values_downstream = np.sin(theta*pi/180)*(L-mesh_points)
    return mesh_points, z_values_downstream

def create_mesh_upstream(nx, theta, L, L0 = 0):
    mesh_points = np.linspace(L0, L, nx)
    z_values_upstream = np.sin(theta*pi/180)*(mesh_points-L0)
    return mesh_points, z_values_upstream

def create_mesh(nx, theta, L_down, L_up):
    mesh_points_down , z_values_downstream = create_mesh_downstream(nx, theta, L_down)
    mesh_points_up, z_values_upstream = create_mesh_upstream(nx, theta, L_up+L_down, L_down)
    mesh_points = np.concatenate((mesh_points_down, mesh_points_up[1:]))
    z_values = np.concatenate((z_values_downstream, z_values_upstream[1:]))
    return mesh_points, z_values

def initials(initial_pressure, initial_velocity, mesh):
    P1 = np.zeros(len(mesh))
    P1[0] = initial_pressure

    V1 = np.zeros(len(mesh))
    V1[0] = initial_velocity
    return P1, V1

def pressure_loss(dL, mew, D):
    return 128*mew*dL/(np.pi * D**4)

def downstream(P1, V1, Z1, rho, mew, D, theta):
    points = len(P1)
    P2 = np.zeros(points)

    for i in range(len(P1)-1):
        dL = (Z1[i] - Z1[i+1]) / np.sin(theta*np.pi/180)
        V1[i+1] = V1[i]
        P2[i+1] = bernoulli(rho, P1[i], V1[i], Z1[i], V1[i+1], Z1[i+1]) + pressure_loss(dL, mew, D)

    P2[0] = P1[0]
    return P2

def leakage_pressure(Q_in, Q_out, D_leak, rho):
    return rho *( Q_in - Q_out)**2 / ( (pi/4) * D_leak**2)

def upstream(P1, V1, Z1, rho, mew, D, theta, P_leak):
    points = len(P1)
    P2 = np.zeros(points)
    P1[0] += P_leak
    for i in range(len(P1) - 1):
        dL = (Z1[i] - Z1[i+1]) / np.sin(theta*np.pi/180)
        V1[i+1] = V1[i]
        P2[i+1] = bernoulli(rho, P1[i], V1[i], Z1[i], V1[i+1], Z1[i+1]) + pressure_loss(dL, mew, D)

    P2[0] = P1[0]
    return P2

#function to definte the concentration model
def Concentration_Function(D_in, D_out, L_in, L_out, D_icp, L_icp, Q_in, Q_out, C_in, C_out):


  #status message
  print("\nRunning concentration analysis...\n")

  n_source = float(input("Input total species generation (+) or consumption (-) in mol: "))
  print()

  Vol_tot = (math.pi*D_in**2 / 4) * L_in + (math.pi*D_out**2 / 4) * L_out #mm^3
  Vol_path = (math.pi*D_icp**2 / 4) * L_icp #mm^3

  t_fill = Vol_tot / Q_out #seconds
  tau = Vol_path / Q_out #seconds

  def check_cin_cout(C_in, C_out):
    #confirming continuity
    if Q_in*C_in + n_source == Q_out*C_out:
      print("Species concentration continuity at steady state confirmed. \n(Based on user inputs for flowrate and concentration at the flow cell inlet and outlet)")
    else:
      print("WARNING: Species concentration continuity at steady state not confirmed. This model is evaluated under the steady state assumption, \nand outlet concentrations are calculated based on the given input concentration, so treat results with caution. \n(Based on user inputs for flowrate and concentration at the flow cell inlet and outlet)")

  #calling the checking function
  check_cin_cout(C_in, C_out)


  def C_out_eqn(t): #solves for an array, returns array
    return [0 if x <= t_fill else (Q_in*C_in + n_source)/Q_out for x in t]

  def C_out_eqn_single(t_single): #used in icp concentration equation when input is a single value, returns a single value
    if t_single <= t_fill:
      return 0
    else:
      return (Q_in*C_in + n_source)/Q_out

  def C_icp_eqn(t): #solves for an array, returns array
    return [0 if x <= t_fill + tau else C_out_eqn_single(x) for x in t]

  t_max = 1.5 * (t_fill + tau) # max time for graphing, 150% of time required for concentration to reach icp inlet

  t = np.linspace(0, t_max, 1000) # timestep, seconds
  y1 = C_in * np.ones(1000) #concentration is in moles
  y2 = C_out_eqn(t)
  y3 = C_icp_eqn(t)

  c_max = 1.05 * max(itertools.chain(y1, y2, y3))

  #beginning to output from function

  #listing assumptions
  print("\nAssumptions:\n1. This model assumes steady state")
  print("2. This graph and analysis represent the system operating when all of the tubing is completely full\n")

  #notes/model explanation
  print("This plot shows selected species concentration at the inlent and outlet of the flow cell and at the inlet of the downstream component (ICP/reservoir).")

  if C_in != y2[-1]:
    print("A gap between the concentration at the inlet and concentration at the outlet represents generation or consumption of the selected species at the electrode.\n")
  else:
    print()


  plt.plot(t, y1, label="C_in")
  plt.plot(t, y2, label="C_out")
  plt.plot(t, y3, label="C_icp or C_reservoir")
  plt.plot(t_fill, 0, 'ro')
  plt.plot(t_fill + tau, 0, 'ro')
  plt.text(1.05*t_fill, 0.02*c_max, "t_fill")
  plt.text(1.02*(t_fill + tau), 0.02*c_max, "t_fill + tau")
  plt.xlabel("Time (seconds)")
  plt.ylabel("Concentration (mols)")
  plt.title("Species Concentration at Specificed Points (inlet, outlet, icp/reservoir inlet)")
  plt.grid()
  plt.axis([0, t_max, 0, c_max])
  plt.legend();

  print("End of concentration analysis.\n")

#end of concentration model function

