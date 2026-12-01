#imports
import math
import numpy as np
import matplotlib.pyplot as plt
import itertools

'''Q_in = float(input("Input Qin(t): ")) #m^3/s
C_in = float(input("Input Cin(t): "))
D_in = float(input("Input tube diameter in: ")) #meters
L_in = float(input("Input tube length in: ")) #meters

Q_out = float(input("Input Qout(t): ")) #m^3/s
C_out = float(input("Input Cout(t): "))
D_out = float(input("Input tube diameter out: ")) #meters
L_out = float(input("Input tube length out: ")) #meters'''


##data to test function
Q_in = 25
C_in = 15
D_in = 0.005
L_in = 0.1

Q_out = 25
C_out = 11
D_out = 0.005
L_out = 0.1

D_icp = 0.005
L_icp = 0.2


#function to definte the concentration model
def Concentration_Function(D_in, D_out, L_in, L_out, D_icp, L_icp, Q_in, Q_out, C_in, C_out):


  #status message
  print("\nRunning concentration analysis...\n")

  n_source = float(input("Input total species generation (+) or consumption (-) in mol: "))
  print()

  Vol_tot = (math.pi*D_in**2/4) * L_in + (math.pi*D_out**2.4) * L_out
  Vol_path = (math.pi*D_icp**2/4) * L_icp

  t_fill = Vol_tot / Q_out
  tau = Vol_path / Q_out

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
  y1 = C_in * np.ones(1000)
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
    print("A gap between the concentration at the inlet and concentration at the outlet represents consumption of the selected species at the electrode.\n")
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
  plt.ylabel("Concentration [unit?]")
  plt.title("Species Concentration at Specificed Points (inlet, outlet, icp/reservoir inlet)")
  plt.grid()
  plt.axis([0, t_max, 0, c_max])
  plt.legend();

  print("End of concentration analysis.\n")

#end of concentration model function



Concentration_Function(D_in, D_out, L_in, L_out, D_icp, L_icp, Q_in, Q_out, C_in, C_out)

