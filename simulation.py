import numpy as np
import matplotlib.pyplot as plt
import math
import itertools

pi = np.pi
P_atm = 103.1 #kPa
g = 9.81 #m/s^2


#plotting function
def plotting(Xarray, Yarray, Title="Title", Xlabel="Xlabel", Ylabel="Ylabel"):
  plt.plot(Xarray, Yarray, marker = "o")
  plt.title(Title)
  plt.xlabel(Xlabel)
  plt.ylabel(Ylabel)
  plt.legend()
  plt.grid(True)
  plt.show()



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

def pump_sinusoidal(t, f_bar, f_a, w, phi):
    return f_bar + f_a * np.sin(w*t + phi)

def leakage_pressure_time(t, Q_in, Q_out, D_leak, Q_a, f, phi, rho):
    Q_leak = pump_sinusoidal(t, Q_in, Q_a, f, phi) - Q_out
    A_leak = (pi/4)*(D_leak**2)
    return rho * Q_leak**2 / (A_leak**2)

def downstream_time(t, x, P0, P_a, D, h, L, rho, mew, f, phi):
    P = pump_sinusoidal(t, P0, P_a, f, phi) - pressure_loss(x, mew, D) + rho*g*(h/L)*x
    return P

def upstream_time(t, x, P, Q, D, h, L, rho, mew, f, phi):
    """
    Inputs for this function are different from the inputs for downstream_time.

    P is a two dimensional tuple with inputs P0 (initial pressure) and P_a (amplitude pressure from pump)
    Q is a two dimensional tuple with inputs Q0 (initial flow rate in), Q_out (flow rate out,) and Q_a (amplitude flow rate from pump)
    D is a two dimensional tuple with inputs D_pipe and D_leak, both self explanatory

    All other inputs are the same as the inputs for downstream_time.
    """
    P = pump_sinusoidal(t, P[0], P[1], f, phi) + \
        leakage_pressure_time(t, Q[0], Q[1], D[1], Q[2], f, phi, rho) - \
        pressure_loss(x, mew, D[0]) - rho*g*(h/L)*x

    return P

#function to define the concentration model
def Concentration_Function(D_in, D_out, L_in, L_out, D_icp, L_icp, Q_in, Q_out, C_in, C_out):


  #status message
  print("\nRunning concentration analysis...\n")

  n_dot_source = float(input("Input timed rate of species generation (+) or consumption (-) in mol/s: "))
  print()

  Vol_tot = (math.pi*D_in**2 / 4) * L_in + (math.pi*D_out**2 / 4) * L_out #mm^3
  Vol_path = (math.pi*D_icp**2 / 4) * L_icp #mm^3

  t_fill = Vol_tot / Q_out #seconds
  tau = Vol_path / Q_out #seconds

  def check_cin_cout(C_in, C_out):
    #confirming continuity
    if Q_in*C_in + n_dot_source == Q_out*C_out:
      print("Species concentration continuity at steady state confirmed. \n(Based on user inputs for flowrate and concentration at the flow cell inlet and outlet)")
    else:
      print("WARNING: Species concentration continuity at steady state not confirmed. This model is evaluated under the steady state assumption, \nand outlet concentrations are calculated based on the given input concentration, so treat results with caution. \n(Based on user inputs for flowrate and concentration at the flow cell inlet and outlet)")

  #calling the checking function
  check_cin_cout(C_in, C_out)


  def C_out_eqn(t): #solves for an array, returns array
    return [0 if x <= t_fill else (Q_in*C_in + n_dot_source)/Q_out for x in t]

  def C_out_eqn_single(t_single): #used in icp concentration equation when input is a single value, returns a single value
    if t_single <= t_fill:
      return 0
    else:
      return (Q_in*C_in + n_dot_source)/Q_out

  def C_icp_eqn(t): #solves for an array, returns array
    return [0 if x <= t_fill + tau else C_out_eqn_single(x) for x in t]

  t_max = 1.5 * (t_fill + tau) # max time for graphing, 150% of time required for concentration to reach icp inlet

  t = np.linspace(0, t_max, 1000) # timestep, seconds
  y1 = C_in * np.ones(1000) #concentration is in moles
  y2 = C_out_eqn(t)
  y3 = C_icp_eqn(t)

  c_max = 1.05 * max(itertools.chain(y1, y2, y3)) #max concentration for graphing, 105% of overall max value

  #beginning to output from function

  #listing assumptions
  print("\nAssumptions and Notes:\nThis model is evaluated as steady state with constant flowrate as a simplified analysis for more complex flows.")
  print("This model is meant to simulate a simple case of species delivery that may not fully capture species behavior with a varying flowrate.")

  #notes/model explanation
  print("This plot shows selected species concentration at the inlet and outlet of the flow cell and at the inlet of the downstream component (ICP/reservoir).")

  if C_in != y2[-1]:
    print("A gap between the concentration at the inlet and concentration at the outlet represents generation or consumption of the selected species at the electrode.\n")
  else:
    print()

  #important values to display
  print(f"Predicted residence time, tau = {tau:.2E} seconds")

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

# Imports
from dataclasses import dataclass

import numpy as np


# Unit conv to SI
MM_TO_M = 1e-3
MM3_TO_M3 = 1e-9


# Inputs: gamma (N/m), Do (mm), angles (deg); checks for bad values
@dataclass
class CapillaryInputs:
    gamma: float = 0.070
    Do_mm: float = 2.38
    theta_air_deg: float = 70.0
    theta_leak_deg: float = 120.0

    def validate(self):
        if self.Do_mm <= 0:
            raise ValueError("Do must be > 0 mm.")
        if self.gamma <= 0:
            raise ValueError("gamma must be > 0 N/m.")
        for name in ("theta_air_deg", "theta_leak_deg"):
            if not (0.0 <= getattr(self, name) <= 180.0):
                raise ValueError(f"{name} must be within [0, 180] deg.")

    @property
    def Do(self):
        return self.Do_mm * MM_TO_M


# Cap. press. = -4*gamma*cos(theta)/Do (Pa) (Sec. 7)
def capillary_pressure(gamma, Do, theta_deg):
    return -4.0 * gamma * np.cos(np.radians(theta_deg)) / Do


# Limits (P_air, P_leak) in Pa; safe if P_air < P < P_leak
def capillary_limits(p: CapillaryInputs):
    p.validate()
    P_air = capillary_pressure(p.gamma, p.Do, p.theta_air_deg)
    P_leak = capillary_pressure(p.gamma, p.Do, p.theta_leak_deg)
    if P_air >= P_leak:
        raise ValueError("No safe window: P_air >= P_leak. Check that theta_air < theta_leak.")
    return P_air, P_leak


# Pump flow Q_bar + Q_a*sin(2*pi*f*t + phi); in: mm^3/s, out: m^3/s (Sec. 5.3)
def pump_flow(t, Q_bar, Q_a=0.0, f=0.0, phi=0.0):
    t = np.asarray(t, dtype=float)
    return (Q_bar + Q_a * np.sin(2 * np.pi * f * t + phi)) * MM3_TO_M3


# Cell press. (Pa) from Ch*dP/dt = Q_in - Q_out, no leak (Sec. 5.1); Q in m^3/s, Ch in m^3/Pa
def opening_pressure_compliance(t, Q_in, Q_out, P0=0.0, Ch=1e-12):
    t = np.asarray(t, dtype=float)
    q = np.broadcast_to(np.asarray(Q_in, dtype=float) - np.asarray(Q_out, dtype=float), t.shape)
    dV = np.concatenate(([0.0], np.cumsum(0.5 * (q[1:] + q[:-1]) * np.diff(t))))
    return P0 + dV / Ch


# Lift seq.: stop, withdraw, isolate, lift, reseal, restart; in: mm^3/s, s; out: Q_in, Q_out (m^3/s), lifted mask
def lifting_sequence(t, Q_flow, Q_withdraw, t_stop, t_withdraw_end, t_lift, t_reseal, t_restart):
    if not (t_stop <= t_withdraw_end <= t_lift <= t_reseal <= t_restart):
        raise ValueError("Sequence times must satisfy t_stop <= t_withdraw_end <= t_lift <= t_reseal <= t_restart.")
    t = np.asarray(t, dtype=float)
    running = (t < t_stop) | (t >= t_restart)
    withdrawing = (t >= t_stop) & (t < t_withdraw_end)
    Q_in = np.where(running, Q_flow, 0.0) * MM3_TO_M3
    Q_out = np.where(running, Q_flow, np.where(withdrawing, Q_withdraw, 0.0)) * MM3_TO_M3
    lifted = (t >= t_lift) & (t < t_reseal)
    return Q_in, Q_out, lifted


# Per step: [state, P - P_air, P_leak - P]; state -1 air, 0 safe/sealed, +1 leak
def check_opening_pressure(P_open, p: CapillaryInputs, *, lifted=None):
    P_air, P_leak = capillary_limits(p)
    P_open = np.asarray(P_open, dtype=float)
    out = np.empty((P_open.size, 3))
    out[:, 0] = (P_open >= P_leak).astype(float) - (P_open <= P_air)
    if lifted is not None:
        out[:, 0] *= np.asarray(lifted, dtype=bool)
    out[:, 1] = P_open - P_air
    out[:, 2] = P_leak - P_open
    return out


# Warnings: leak, air entry, or trend toward a limit
def capillary_warnings(t, P_open, p: CapillaryInputs, *, lifted=None):
    t = np.asarray(t, dtype=float)
    P_open = np.asarray(P_open, dtype=float)
    P_air, P_leak = capillary_limits(p)
    mask = np.ones(t.shape, bool) if lifted is None else np.asarray(lifted, dtype=bool)
    warnings = []

    leak = mask & (P_open >= P_leak)
    air = mask & (P_open <= P_air)
    if leak.any():
        warnings.append(f"LEAKAGE predicted: P_opening >= P_leak = {P_leak:.1f} Pa first at t = {t[leak.argmax()]:.3g} s "
                        f"(max P = {P_open[mask].max():.1f} Pa).")
    if air.any():
        warnings.append(f"AIR ASPIRATION predicted: P_opening <= P_air = {P_air:.1f} Pa first at t = {t[air.argmax()]:.3g} s "
                        f"(min P = {P_open[mask].min():.1f} Pa).")

    if not warnings and lifted is None and t.size > 2:
        dt = t - t.mean()
        slope = dt @ (P_open - P_open.mean()) / (dt @ dt)
        if abs(slope) * (t[-1] - t[0]) > 0.01 * (P_leak - P_air):
            limit, name = (P_leak, "leakage") if slope > 0 else (P_air, "air aspiration")
            warnings.append(f"Pressure trending toward {name} at {slope:.3g} Pa/s; reaches {limit:.1f} Pa "
                            f"about {(limit - P_open[-1]) / slope:.3g} s after the end of the run.")
    return warnings


# Plot 4: open. press. vs t w/ safe, leak, air, sealed zones
def plot_operating_window(t, P_open, p: CapillaryInputs, *, lifted=None, title="", ax=None):
    

    P_air, P_leak = capillary_limits(p)
    t = np.asarray(t, dtype=float)
    P_open = np.asarray(P_open, dtype=float)

    if ax is None:
        _, ax = plt.subplots(figsize=(7, 4.2))

    pad = 0.25 * (P_leak - P_air)
    lo = min(P_open.min(), P_air) - pad
    hi = max(P_open.max(), P_leak) + pad

    ax.axhspan(P_air, P_leak, color="tab:green", alpha=0.15, label="Safe window")
    ax.axhspan(P_leak, hi, color="tab:red", alpha=0.15, label="Leakage region")
    ax.axhspan(lo, P_air, color="tab:blue", alpha=0.15, label="Air-aspiration region")
    if lifted is not None:
        ax.fill_between(t, lo, hi, where=~np.asarray(lifted, dtype=bool), color="gray", alpha=0.3,
                        step="mid", label="Sealed (limits not active)")
    ax.axhline(P_leak, color="tab:red", ls="--", lw=1.2, label=f"P_leak = {P_leak:.1f} Pa")
    ax.axhline(P_air, color="tab:blue", ls="--", lw=1.2, label=f"P_air = {P_air:.1f} Pa")
    ax.plot(t, P_open, color="k", lw=1.8, label="Opening gauge pressure")

    ax.set_xlim(t[0], t[-1])
    ax.set_ylim(lo, hi)
    ax.set_xlabel("Time, t (s)")
    ax.set_ylabel("Opening gauge pressure (Pa)")
    if title:
        ax.set_title(title, fontsize=10)
    ax.legend(fontsize=8, loc="best")
    ax.grid(alpha=0.3)
    return ax

#Upstream/Downstream
def intake_values(value_writing): #only for the numerical values
    value = input(value_writing)

    while True:
        try:
            value = float(value)
            break
        except ValueError:
            input_words = 'Your input was not recognized, please try again;', value_writing
            value = input(input_words)

    return value  

def Upstream_A(Q_in, rho, mu, P_atm, D_tube_in, V_liq_initial, time_max, Pump_freq, Pump_phase, Q_amp, K_loss):
  L_tank = intake_values("What is the length of the tank [m] ? ")
  w_tank = intake_values("What is the width of the tank [m] ? ")
  h_tank = intake_values("What is the height of the tank [m] ? ")
  L_tube_in = intake_values("What is the length of the tube between the outlet of the tank and the inlet of the flow cell [m] ? ")
  Where_tube = input("Is the tube located at the very bottom of the tank ['Yes' or 'No' answer]? ")

  def where_is_tube(Where_tube):
    if Where_tube == 'Yes' or Where_tube == 'yes':
      Tube_depth = D_tube_in/2
      return float(Tube_depth)
    if Where_tube == 'No' or Where_tube == 'no':
      height_of_tube = intake_values("At what height above the bottom of the tank (in m) is the bottom of the tube located? ")
      Tube_depth = float(height_of_tube + (D_tube_in/2))
      return Tube_depth
    else:
      where_tube = input("Your answer was not 'Yes' or 'No', please try again: Is the tube located at the very bottom of the tank? ")
      where_is_tube(where_tube)
  
  tube_depth = where_is_tube(Where_tube)

  def flow_rate_to_pressure_rise(velocity, rho): #where velocity is a dictionary; solve for the pressure rise, specifically delta p from the prescribed flow rate that we intake
    Pressure_rise = {}
    for t,v in velocity.items():
      P_rise = 0.5*rho*(v**2)
      Pressure_rise[t] = P_rise
    return Pressure_rise

  #calculations
  Volume_tank = L_tank*w_tank*h_tank
  Area_tank = L_tank*w_tank
  h_liq_initial = V_liq_inital/Area_tank
  area_tube_in = (pi/4) * (D_tube_in**2)
  
  def Volume_liquid_in_tank(Q_in, volume_liquid_initial, time, Area_tank):
    time_empty = Volume_liquid_initial / Q_in
    volume_liquid_current = volume_liquid_initial - time*Q_in
    Height_liquid_current = Volume_liquid_current/Area_tank
    return volume_liquid_current, Height_liquid_current, time_empty
  t = time_max
  Volume_resorvoir = Volume_liquid_in_tank(Q_in,V_liq_initial, t, Area_tank)

  #constant flow rate
  Q_pump_in_const = Q_in
  V_pump_in_const = Q_pump_in_const / area_tube_in

  #for n in Pressure_nodes:
  #Pressure_at_nodes = {"Pressure at free surface of tank":P_atm_upstream}

  #hydrostatic node info:
  v_hydro = 0
  z_hydro = h_liq_initial - tube_depth #why is this line such a problem???
  P_hydro = rho * g * z_hydro

  #use sinusoidal to calculate pressure throughout in tube and before entrance
  #sinusoidal : Q_p = Q_bar + Q_a * sin(2*pi*f*t + phase
  time = range(0, time_max, 1)

  Q_pump_in_sin = []
  V_average_t_for_sin = []
  for t in time:
    sin_info = (2 * pi * Pump_freq * t) + Pump_phase
    Q_pump_in_sin_t = Q_in  + Q_a * (np.sin(sin_info))
    Q_pump_in_sin[t] = Q_pump_in_sin_t

    for t,q in Q_pump_in_sin.items():
      V_at_t = q/area_tube_in
      V_average_t_for_sin[t] = V_at_t

  P_rise = flow_rate_to_pressure_rise(V_average_t_for_sin, rho)
  
  def calc_upstream_a(tube_friction, minor_losses, z1, z2): #the calculator for all upstream a configurations -- from no losses, to some, to all -- use zeros as input for no losses, etc.
    P_node_initial = P_hydro
    v_node_initial = v_hydro
    z_node_initial = z_hydro

    Pressure_nodes_tube_in = {}

    for t,v in V_average_t_for_sin.items():
      v_tube_now = v

      dyn_visc = rho*mu
      P_loss_tube = ((128 * mu * L_tube_in)/(pi *(D_tube_in**4))) * L_tube_in
      P_node_tube = P_node_initial - ((rho/2) * (v_node_initial**2)) - (rho*g*(z2-z1) - K_loss*(1/(2*g))*(v2**2))

      Pressure_nodes_tube_in[v] = P_node_tube

      P_node_initial = P_node_tube
      v_node_initial = v_tube_now

    return Pressure_nodes_tube_in

      #print(Pressure_nodes_tube_in)

#  z_change = (h_liq_initial - (d_tube_in/2)) - z_tube_in #ADD VARIABLE HERE
  
  def no_losses():
    no_loss_pressures = calc_upstream(0,0,0)
    return no_loss_pressures

  def tube_friction(mu):
    tube_friction_pressures = calc_upstream(mu, 0,0)
    return tube_friction_pressures
  
  def minor_losses(mu, k, z_change):
    minor_losses_pressures = calc_upstream(mu, k, z_change)
    return minor_losses_pressures

result = {"flow rate - constant":Q_in, "flow rate - sinusoidal":Q_pump_in_sin, "Average Velocity - constant":V_pump_in_const, "Average Velocity - sinusoidal":V_average_t_for_sin, "Pressure at nodes":Pressure_nodes_tube_in, "Volume resorvoir":Volume_resorvoir}
return result

y = Upstream_A(Q_in, rho, mu, P_atm, D_tube_in, volume_liquid_initial, time_max)

def Upstream_B(Q_in, D_in, V_liq_initial, P_boundary, rho, mu):
  rho_gas = intake_values("What is the density of the gas [kg/m^3] ? ")
  L_tank = intake_values("What is the length of the tank [m] ? ")
  w_tank = intake_values("What is the width of the tank [m] ? ")
  h_tank = intake_values("What is the height of the tank [m] ? ")
  L_tube_in = intake_values("What is the length of the tube between the outlet of the tank and the inlet of the flow cell [m] ? ")
  Where_tube = input("Is the tube located at the very bottom of the tank ['Yes' or 'No' answer]? ")
  T = 273 #Kelvin
  R = 8.314 #J/mol*K

  def where_is_tube(Where_tube):
    if Where_tube == 'Yes' or Where_tube == 'yes':
      Tube_depth = D_tube_in/2
      return float(Tube_depth)
    if Where_tube == 'No' or Where_tube == 'no':
      height_of_tube = intake_values("At what height above the bottom of the tank (in m) is the bottom of the tube located? ")
      Tube_depth = float(height_of_tube + (D_tube_in/2))
      return Tube_depth
    else:
      where_tube = input("Your answer was not 'Yes' or 'No', please try again: Is the tube located at the very bottom of the tank? ")
      where_is_tube(where_tube)
  
  tube_depth = where_is_tube(where_tube)

  A_tank = tank_length * tank_width
  V_tank = A_tank * tank_height
  A_tube_in = (pi/4) * (d_in**2)

  #pump calculations
  Q_pump_in_const = Q_pump_in
  V_pump_in_const = Q_pump_in_const / area_tube_in

  #begin calculations -- find outlet pressure
  A_in = (pi/4) * (d_in**2)
  V_in = Q_in / A_in

  P_in  = rho*(V_in**2)
  P_outlet_tank = P_boundary

  #P_static = rho * g * h_liq_initial + P_gas
  P_static = P_in - 0.5*rho*(V_in**2)
  P_gas = P_in - P_static

  V_out_term = P_static - P_out
  #P_outlet_tank = P_static - V_out_term
  #P_outlet_tank = P_in + 0.5*rho*( (V_in**2) - (V_out**2) )

  #gas calculations
  h_gas_initial = tank_height - h_liq_initial
  V_gas_initial = V_tank - (h_gas_initial*A_tank)

  V_out = np.sqrt(V_out_term /(0.5*rho))
  Q_out = V_out * A_tube_in

  n = P_gas / (R*T) #mol/m^3
  V_gas = n*R*T/P_gas

  Velocity_gas = np.sqrt(P_gas / ( 0.5*rho))
  Q_gas_in = (pi/4) * (d_gas_tube**2) * Velocity_gas
  Q_gas_out = Q_gas_in

  result = [Q_gas_in, P_boundary, P_guauge]
  return result

def Downstream_A(P_atm, Elevation_head, Q_out, D_tube_out, L_tube_out, rho, mu):
  L_tank = intake_values("What is the length of the tank [m] ? ")
  w_tank = intake_values("What is the width of the tank [m] ? ")
  h_tank = intake_values("What is the height of the tank [m] ? ")
  
  Area_tank = L_tank*w_tank

  P_outlet = 0
  h_liq_initial = 0

  #concentration and arrival time in the collection resorvoir as functions of downstream tubing volume and flow rate
  A_tube_out = (pi/4) * (D_tube_out**2)
  V_tube_out = A_tube_out * L_tube_out
  Arrival_time = Q_out * V_tube #in seconds
  Arrival_time_minutes = Arrival_time /60 #in minutes

  V_tank = Area_tank*h_tank
  V_liq_current = Q_out * time
  
  return V_liq_current

def Downstream_B():
  print("Please refer to concentration calculations")
break
#end of Upstream/Downstream


def simulator():
  Q_in = float(input("Input inlet flowrate (mm^3/s):"))
  P_in = float(input("Input inlet pressure (Pa):"))
  C_in = float(input("Input inlet ion concentration (mol/mm^3):"))
  D_in = float(input("Input inlet tube diameter (mm):"))
  theta_in = float(input("Input inlet tube angle (rad):"))
  L_in = float(input("Input inlet tube length (mm):"))
  Q_out = float(input("Input outlet flowrate (mm^3/s):"))
  P_out = float(input("Input outlet pressure (Pa):"))
  C_out = float(input("Input outlet ion concentration (mol/mm^3):"))
  D_out = float(input("Input outlet tube diameter (mm):"))
  theta_out = float(input("Input outlet tube angle (rad):"))
  L_out = float(input("Input outlet tube length (mm):"))
  D_downstream = float(input("Input tube length from outlet to downstream component (mm):"))
  L_downstream = float(input("Input tube diameter from outlet to downstream component (mm):"))
  D_leak = float(input("Input leakage area diameter (mm): "))

  #Fluid values
  rho = float(input("Input fluid density (mg/mm^3)"))
  mu = float(input("Input fluid dynamic viscosity (Pa*s):"))
  gamma = float(input("Input surface tension (mN/mm)"))

  #Wetting
  contact_theta = float(input("Input nominal contact angle (rad):"))

  #Pumps
  pump_rise = float(input("Input pump pressure rise (Pa):"))
  amp = float(input("Input pump sinusoidal amplitude (Pa):"))
  freq = float(input("Input pump frequency (hz):"))
  phase = float(input("Input pump phase (rad):"))
  duration = float(input("Input pump operating duration (s):"))

  #Reservoir values
  init_V = float(input("Input initial reservoir volume (mm^3):"))
  init_conc = float(input("Input initial reservoir ion concentration(mol/mm^3)"))
  head_V = float(input("Input reservoir headspace volume (mm^3):"))
  boundary_p = float(input("Input boundary pressure (Pa):"))

  #Loss model switch + inputs
  loss_y/n = input("Should this model be a loss model? (y/n)")
  if loss_y/n == 'y' or loss_y/n == 'yes' or loss_y/n == 'Y':
    Loss_model = True
    dist_fric = input("Input distributed friction (m):")#also not certain on this unit
    K = input("Input minor-loss coefficient K:")
    elev_change = input("Input elevation changes(mm):")
  else:
    Loss_model = False

  #numerical controls
  duration = float(input("Input simulation duration (s):"))
  delta_t = float(input("Input time step (s):"))
  num_p_nodes = float(input("Input desired number of pressure nodes:"))
  out_interval = float(input("Input output sampling interval (s):"))
  
  #Config Set
  
  Upstream_Config = input("Set Upstream Configuration: (A or B)(default is A)")
  Downstream_Config = input("Set Upstream Configuration: (A or B)(default is A)")
  if Upstream_Config != 'A' or Upstream_Config != 'B' or Upstream_Config != 'a' or Upstream_Config != 'b':
    Upstream_Config = 'A'
    Upstream_A(Q_in, rho, mu, P_atm, D_tube_in, V_liq_initial, time_max, Pump_freq, Pump_phase, Q_amp, K_loss)
    
  if Downstream_Config != 'A' or Downstream_Config != 'B' or Downstream_Config != 'A' or Downstream_Config != 'B':
    Downstream_Config = 'A'
    Downstream_A(P_atm, Elevation_head, Q_out, D_tube_out, L_tube_out, rho, mu)
    

  Concentration_Function(D_in, D_out, L_in, L_out, D_downstream, L_downstream, Q_in, Q_out, C_in, C_out)

  P_downstream = np.zeros(math.floor(num_p_nodes/2))
  x_downstream = np.zeros(math.floor(num_p_nodes/2))
  for i in range(len(x_downstream)-1):
    x_downstream[i] = i*L_in/(len(x_downstream)*1000)
  P_downstream[0] = P_in
  for i in range(len(P_downstream)-2):
    P_downstream[i+1] = downstream_time(duration, x_downstream[i], P_in, amp, D_in/1000, L_in*np.sin(theta_in)/1000, L_in/1000, 1000*rho, 1000*rho*mu, freq, phase)
  plotting(x_downstream, P_downstream, "Downstream pressure distribution", "location downstream (mm)", "Pressure (Pa)")
    
  P_upstream = np.zeros(num_p_nodes - len(P_downstream))
  x_upstream = np.zeros(num_p_nodes - len(P_downstream))
  for i in range(len(x_upstream)-1):
    x_upstream[i] = i*L_out/(len(x_downstream)*1000)
  P_upstream[0] = P_downstream[-1]
  P_inputs_upstream = (P_upstream[0], amp)
  Q_inputs_upstream = (Q_in/(10**9), Q_out/(10**9), np.sqrt(amp/(1000*rho))*(pi/4)*(D_out/1000)**2)
  D_inputs_upstream = (D_out/1000, D_leak/1000)
  for i in range(len(P_upstream)-2):
    P_upstream[i+1] = upstream_time(duration, x_upstream[i], P_inputs_upstream, Q_inputs_upstream, D_inputs_upstream, L_out*np.sin(theta_out)/1000, L_out/1000, 1000*rho, 1000*rho*mu, freq, phase)
  plotting(x_upstream, P_upstream, "Upstream pressure distrubtion", "location upstream (mm)", "Pressure (Pa)")
  
  #Capillary check (Sec. 6, 7)
  cap = CapillaryInputs(gamma=gamma, Do_mm=D_leak)
  P_air, P_leak = capillary_limits(cap)
  print(f"P_air = {P_air:.1f} Pa, P_leak = {P_leak:.1f} Pa (max allowable opening press.)")

  t_cap = np.arange(0, duration + delta_t, delta_t)
  Q_amp_in = float(input("Input supply pump flow amplitude (mm^3/s):"))
  Q_amp_out = float(input("Input withdrawal pump flow amplitude (mm^3/s):"))
  phase_out = float(input("Input withdrawal pump phase (rad):"))
  P_open = opening_pressure_compliance(t_cap, pump_flow(t_cap, Q_in, Q_amp_in, freq, phase), pump_flow(t_cap, Q_out, Q_amp_out, freq, phase_out))
  for w in capillary_warnings(t_cap, P_open, cap):
    print("WARNING:", w)
  plot_operating_window(t_cap, P_open, cap, title=f"Up {Upstream_Config} / Down {Downstream_Config}")
  plt.show()

  #Lifting seq. (Sec. 7)
  Q_wd_lift = float(input("Input withdrawal flow before lift (mm^3/s):"))
  t_seq = [float(input(f"Input time {s} (s):")) for s in ("supply stops", "withdrawal ends", "cell lifted", "cell resealed", "flow restarts")]
  Q_sup_l, Q_wd_l, lifted = lifting_sequence(t_cap, Q_in, Q_wd_lift, *t_seq)
  P_lift = opening_pressure_compliance(t_cap, Q_sup_l, Q_wd_l)
  for w in capillary_warnings(t_cap, P_lift, cap, lifted=lifted):
    print("WARNING:", w)
  plot_operating_window(t_cap, P_lift, cap, lifted=lifted, title="Lifting sequence")
  plt.show()


  
  

