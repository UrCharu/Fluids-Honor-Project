#Input code, all units in SI
#feel free to change varibles to something more convenient if you want to, just make sure it doesn't mess up anyone else's code
import matplotlib.pyplot as plt

#Geometry
Q_in = input("Input inlet flowrate (mm^3/s):")
P_in = input("Input inlet pressure (Pa):")
C_in = input("Input inlet ion concentration (mol/mm^3):")
D_in = input("Input inlet tube diameter (mm):")
theta_in = input("Input inlet tube angle (rad):")
L_in = input("Input inlet tube length (mm):")
Q_out = input("Input outlet flowrate (mm^3/s):")
P_out = input("Input outlet pressure (Pa):")
C_out = input("Input outlet ion concentration (mol/mm^3):")
D_out = input("Input outlet tube diameter (mm):")
theta_out = input("Input outlet tube angle (rad):")
L_out = input("Input outlet tube length (mm):")

#Fluid values
rho = input("Input fluid density (mg/mm^3)")
mu = input("Input fluid dynamic viscosity (Pa*s):")
gamma = input("Input surface tension (mN/mm)")

#Wetting
contact_theta = input("Input nominal contact angle (rad):")

#Pumps
pump_rise = input("Input pump pressure rise (Pa):")
amp = input("Input pump sinusoidal amplitude (mm):") #not really sure on the unit used here
freq = input("Input pump frequency (hz):")
phase = input("Input pump phase (rad):")
duration = input("Input pump operating duration (s):")

#Reservoir values
init_V = input("Input initial reservoir volume (mm^3):")
init_conc = input("Input initial reservoir ion concentration(mol/mm^3)")
head_V = input("Input reservoir headspace volume (mm^3):")
boundary_p = input("Input boundary pressure (Pa):")

#Loss model switch + inputs
loss_y/n = input("Should this model be a loss model? (y/n)")
if loss_y/n == y or loss_y/n == yes or loss_y/n == Y:
  Loss_model = True
  dist_fric = input("Input distributed friction (m):")#also not certain on this unit
  K = input("Input minor-loss coefficient K:")
  elev_change = input("Input elevation changes(mm):")
else:
  Loss_model = False

#numerical controls
duration = input("Input simulation duration (s):")
delta_t = input("Input time step (s):")
num_p_nodes = input("Input desired number of pressure nodes:")
out_interval = input("Input output sampling interval (s):")



#plotting function
def plotting(Xarray, Yarray, Title="Title", Xlabel="Xlabel", Ylabel="Ylabel"):
  plt.plot(Xarray, Yarray, marker = "o")
  plt.title(Title)
  plt.xlabel(Xlabel)
  plt.ylabel(Ylabel)
  plt.show()


#function call, might move around later
PLACEHOLDER NAME(PLACEHOLDER INPUT 1, PLACEHOLDER INPUT 2, ....):


#Simulator graphing/plot (INCOMPLETE, only framework)

#configuration set
while True
  Upstream_Config = input("Set Upstream Configuration: (Upstream A, Upstream B)(enter desired config EXACTLY as written)")
  Downstream_Config = input("Set Upstream Configuration: (Downstream A, Downstream B)(enter desired config EXACTLY as written)")
  if Upstream_Config == "Upstream A" and Downstream_Config == "Downstream A" 
  #Do I lowkey need any of this?
  
  #add a break and remove last elif if it cannot run multiple configs in sequence
  elif Upstream_Config == "Upstream A" and Downstream_Config == "Downstream B":
  #more config code


  elif Upstream_Config == "Upstream B" and Downstream_Config == "Downstream A":
  #yet more code


  elif Upstream_Config == "Upstream B" and Downstream_Config == "Downstream B":
  #guess

  else:
    print("Invalid input, try again")
