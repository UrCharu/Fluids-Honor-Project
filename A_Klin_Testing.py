#imports
import math
import numpy as np
import matplotlib.pyplot as plt
import itertools

##temporary data to test function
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


#function to define the concentration model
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
    #checking function for confirming continuity
    if Q_in*C_in + n_source == Q_out*C_out:
      print("Species concentration continuity at steady state confirmed. \n(Based on user inputs for flowrate and concentration at the flow cell inlet and outlet)")
    else:
      print("WARNING: Species concentration continuity at steady state not confirmed. This model is evaluated under the steady state assumption, \nand outlet concentrations are calculated based on the given input concentration, so treat results with caution. \n(Based on user inputs for flowrate and concentration at the flow cell inlet and outlet)")

  #calling the checking function
  check_cin_cout(C_in, C_out)


  def C_out_eqn(t): #solves for an array input, returns array
    return [0 if x <= t_fill else (Q_in*C_in + n_source)/Q_out for x in t]

  def C_out_eqn_single(t_single): #used in icp concentration equation when input is a single value, returns a single value
    if t_single <= t_fill:
      return 0
    else:
      return (Q_in*C_in + n_source)/Q_out

  def C_icp_eqn(t): #solves for an array input, returns array
    return [0 if x <= t_fill + tau else C_out_eqn_single(x) for x in t]

  t_max = 1.5 * (t_fill + tau) # max time for graphing bounds, 150% of time required for concentration to reach icp inlet

  t = np.linspace(0, t_max, 1000) # timestep array for concentration functions and plotting, in seconds
  y1 = C_in * np.ones(1000) #concentration is in moles
  y2 = C_out_eqn(t)
  y3 = C_icp_eqn(t)

  c_max = 1.05 * max(itertools.chain(y1, y2, y3)) #sets maximum value for graphing bounds, 105% of maximum concentration value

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
  plt.plot(t_fill, 0, 'ro') #points to label t_fill and t_fill + tau
  plt.plot(t_fill + tau, 0, 'ro')
  plt.text(1.05*t_fill, 0.02*c_max, "t_fill") #labels for points created above
  plt.text(1.02*(t_fill + tau), 0.02*c_max, "t_fill + tau")
  plt.xlabel("Time (seconds)")
  plt.ylabel("Concentration (mols)")
  plt.title("Species Concentration at Specificed Points (inlet, outlet, icp/reservoir inlet)")
  plt.grid()
  plt.axis([0, t_max, 0, c_max])
  plt.legend();

  print("End of concentration analysis.\n")

#end of concentration model function



Concentration_Function(D_in, D_out, L_in, L_out, D_icp, L_icp, Q_in, Q_out, C_in, C_out)

