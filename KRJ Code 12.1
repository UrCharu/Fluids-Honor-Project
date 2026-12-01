#imports
import numpy as np
import matplotlib as plt
pi = np.pi
g = 9.81 #m/s^2
P_atm = 101 #kPa

#definitions of functions

def Bernoulli(P1, v1, z1, v2, z2): #where goal is to find P2 bernoulli: P1 + 1/2 rho v^2 + rho g z
    P2 = P1 - ((rho/2) * (v2**2)) - (rho * g * z2)
    return P2

value = 0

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


print("Liquid information")
rho = 1
#float(input("What is the density of the liquid in kg/m^3 ? "))

#Inlet information
print("Upstream Info")
print()
print("Please select your upstream setup:")
print("Upstream A : An atmospheric fee resorvoir with a liquid suply pump")
print("Upstream B : A gas-pressurized feed resorvoir")
Upstream_choice = input("Input Upstream selection here: ")

P_atm_up = 0

def Upstream_setup(upstream_choice):
    if upstream_choice == 'A' or upstream_choice == 'a':        
        tank_length = intake_values("What is the length of the tank in m? ")
        tank_width = intake_values("What is the width of the tank? (in m) ")
        tank_height = intake_values("What is the height of the tank? (in m) ")
        D_tube_in = intake_values("What is the diameter of the tube fom the tank to the electrode opening? ")
        L_tube_in = intake_values("What is the length of the tube from the tank to the electrode opening? ")
        #assuming the pump is located at half the length of the tube: x_tube_1 = tube_length/4 and x_tube_2 = 3/4 tube length
        #is the tube located at the very bottom of the tank?
        where_tube = input("Is the tube located at the very bottom of the tank ['Yes' or 'No' answer]? ")
        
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
        
        P_atm_upstream = intake_values("What is the atmospheric pressure in kPa on the free surface of the tank? ")
        h_liq_initial = intake_values("what is the initial depth of the liquid in the tank? (in m) ")
        #should we intake the mean flow or pressure rise?
        Q_pump_in = intake_values("What is the mean flow in m^3/2 of the pump? ") #Q_pump_in = Q_bar
        #is the pump constant or sinusoidally varying -- it is both.        
        Q_a = intake_values("What is the sinusoidal amplitude of the pump? (in m^3/s) ") # = Q_a
        Pump_freq = intake_values("What is the frequency of the pump? ")
        Pump_phase = intake_values("What is the phase of the pump [the height at time t=0]? ")
        Op_duration = intake_values("What is the operating duration of the pump? (in min) ")
        time_max = int(Op_duration * 60) #in seconds
        
        #calculations
        Volume_tank = tank_length * tank_width * tank_height
        area_tube_in = (pi/4) * (D_tube_in**2)
        
        #constant flow rate
        Q_pump_in_const = Q_pump_in
        
        V_pump_in_const = Q_pump_in_const / area_tube_in
        
        #for n in Pressure_nodes:
        Pressure_at_notes = {"Pressure at free surface of tank":P_atm_upstream}
        
         #hydrostatic node info:
        v_hydro = 0
        z_hydro = h_liq_initial - tube_depth #why is this line such a problem???
        P_hydro = rho * g * z_hydro
        
        #use sinusoidal to calculate pressure throughout in tube and before entrance
        #sinusoidal : Q_p = Q_bar + Q_a * sin(2*pi*f*t + phase
        time = range(0, time_max, 1)
        
        Q_pump_in_sin = {}
        
        for t in time:
               sin_info = (2 * pi * Pump_freq * t) + Pump_phase
               Q_pump_in_sin_t = Q_pump_in  + Q_a * (np.sin(sin_info))
               Q_pump_in_sin[t] = Q_pump_in_sin_t
        
        V_average_t_for_sin = {}

        for t,q in Q_pump_in_sin.items():
            V_at_t = q/area_tube_in
            V_average_t_for_sin[t] = V_at_t
        
        
        def calc_upstream_a(tube_friction, minor_losses, elevation_changes): #the calculator for all upstream a configurations -- from no losses, to some, to all -- use zeros as input for no losses, etc.
            P_node_initial = P_hydro
            v_node_initial = v_hydro
            z_node_initial = z_hydro
        
            Pressure_nodes_tube_in = {}
            
            for t,v in V_average_t_for_sin.items():
            v_tube_now = v
            z_tube_now = z_node_initial
            P_node_tube = Bernoulli(P_node_initial, v_node_initial, z_node_initial, v_tube_now, z_tube_now)
            
            Pressure_nodes_tube_in[v] = P_node_tube
            
            P_node_initial = P_node_tube
            v_node_initial = v_tube_now
        
        #should plot the dictionary values        
    
        result = {"Q_pump_in_constant":Q_pump_in_const, "P_atm_up":P_atm_upstream, "tank height":tank_height, "tank volume":Volume_tank, "V_pump_in_const":V_pump_in_const}
        
        return result
    
    if upstream_choice == 'B' or upstream_choice == 'b':
        tank_length = intake_values("What is the length of the tank? (in m) ")
        tank_width = intake_values("What is the width of the tank? (in m) ")
        tank_height = intake_values("What is the height of the tank? (in m) ")
        P_atm_upstream = intake_values("What is the atmospheric pressure in kPa on the free surface of the tank? ")
        #should we intake the mean flow or pressure rise?
        Q_pump_in = intake_values("What is the mean flow in m^3/2 of the pump? ")
        Q_a = intake_values("What is the sinusoidal amplitude of the pump? (in m^3/s) ")
        Pump_freq = intake_values("What is the frequency of the pump? ")
        Pump_phase = intake_values("What is the phase of the pump [the height at time t=0]? ")
        Op_duration = intake_values("What is the operating duration of the pump? (in min) ")
        Volume_tank = tank_length * tank_width * tank_height
        
        
        
        return [P_atm_upstream, Q_pump_in, tank_height, Volume_tank]
    
    else:
        Upstream_choice = input("Your upstream selection was not recognized, please input an upstream option: ")
        Upstream_setup(Upstream_choice)


y = Upstream_setup(Upstream_choice)

