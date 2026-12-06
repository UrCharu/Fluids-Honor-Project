#imports
import numpy as np
import matplotlib as plt
pi = np.pi
g = 9.81 #m/s^2
P_atm = 101 #kPa

#definitions of functions

def Bernoulli(P1, v1, z1, v2, z2, P_loss, Length_tube, mu, diameter, K_loss): #where goal is to find P2 bernoulli: P1 + 1/2 rho v^2 + rho g z
    P2 = P1 - ((rho/2) * (v2**2)) - (rho * g * z2) - K_loss*(1/(2*g))*(v2**2)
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
Q_in = intake_values("What is Q_in at the inlet of the electrolyte thing? ")
#float(input("What is the density of the liquid in kg/m^3 ? "))

#Inlet information
print("Upstream Info")
print()
print("Please select your upstream setup:")
print("Upstream A : An atmospheric fee resorvoir with a liquid suply pump")
print("Upstream B : A gas-pressurized feed resorvoir")
Upstream_choice = 'b' #input("Input Upstream selection here: ")

P_atm_up = 0

def Upstream_setup(upstream_choice):
    def Bernoulli(P1, v1, z1, v2, z2, P_loss, Length_tube, mu, diameter, K_loss): #where goal is to find P2 bernoulli: P1 + 1/2 rho v^2 + rho g z
        P2 = P1 - ((rho/2) * (v2**2)) - (rho * g * z2) - K_loss*(1/(2*g))*(v2**2)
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
    
    if upstream_choice == 'A' or upstream_choice == 'a':        
        tank_length = 1 #intake_values("What is the length of the tank in m? ")
        tank_width = 1 #intake_values("What is the width of the tank? (in m) ")
        tank_height = 1 #intake_values("What is the height of the tank? (in m) ")
        D_tube_in = 1 #intake_values("What is the diameter of the tube fom the tank to the electrode opening? ")
        L_tube_in = 1 #intake_values("What is the length of the tube from the tank to the electrode opening? ")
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
        
        def flow_rate_to_pressure_rise(velocity): #where velocity is a dictionary; solve for the pressure rise, specifically delta p from the prescribed flow rate that we intake
            Pressure_rise = {}
            for t,v in velocity.items():
                P_rise = 0.5*rho*(v**2)
                Pressure_rise[v] = P_rise
        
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
        
        def Volume_liquid_in_tank(Q_in, Volume_liquid_initial, time, Area_tank):
            time_empty = Volume_liquid_initial / Q_in
            Volume_liquid_current = volume_tank_initial - time*Q_in
            Height_liquid_current = Volume_liquit_current/Area_tank
            
            return Volume_tank_current, Height_liquid_current, time_empty
            
        
        #constant flow rate
        Q_pump_in_const = Q_pump_in
        
        V_pump_in_const = Q_pump_in_const / area_tube_in
        
        #for n in Pressure_nodes:
        Pressure_at_nodes = {"Pressure at free surface of tank":P_atm_upstream}
        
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
            
                dyn_visc = 1
                P_loss_tube = ((128 * mu * Length_tube)/(pi *(D_tube**4))) * L_tube_in
                P_node_tube = Bernoulli(P_node_initial, v_node_initial, z_node_initial, v_tube_now, z_tube_now, P_loss_tube, L_tube_in, dyn_visc, D_tube_in, K_loss)
            
                Pressure_nodes_tube_in[v] = P_node_tube
            
                P_node_initial = P_node_tube
                v_node_initial = v_tube_now
                
                print(Pressure_nodes_tube_in)
        
        z_change = 1
            
        def What_losses():
            Loss_answer = input("Would you like to neglect all losses? ")
            
            if Loss_answer == 'Yes' or Loss_answer == 'yes':
                calc_upstream(0, 0, 0)
            if Loss_answer == 'No' or Loss_answer == 'no':
                more_loss = input("Would you like to include friction in the length of the tube? ")
                if more_loss== 'Yes':
                    minor_loss = input("Would you like to include minor losses and elevation change? ")
                    if minor_loss == 'Yes':
                        calc_upstream(mu, k, z_change)
                    else:
                        What_losses()
                    calc_upstream(mu, 0, 0)
                else:
                    What_losses()
            else:
                What_losses()
                
                    
        #should plot the dictionary values        
    
        result = {"Q_pump_in_constant":Q_pump_in_const, "P_atm_up":P_atm_upstream, "tank height":tank_height, "tank volume":Volume_tank, "V_pump_in_const":V_pump_in_const}
        
        return result
    
    
    
    #Upstream B
    
    if upstream_choice == 'B' or upstream_choice == 'b':
        tank_length = intake_values("What is the length of the tank? (in m) ")
        tank_width = intake_values("What is the width of the tank? (in m) ")
        tank_height = intake_values("What is the height of the tank? (in m) ")
        #Q_in = intake_values("What is the flow rate into the electrode setup in m^3/s? ")
        d_in = intake_values("What is the diameter of the tube into the electric thing (in m)? ")
        #P_atm_upstream = intake_values("What is the atmospheric pressure in kPa on the free surface of the tank? ")
        #should we intake the mean flow or pressure rise?
        Q_pump_in = intake_values("What is the mean flow in m^3/2 of the pump? ")
        Q_a = intake_values("What is the sinusoidal amplitude of the pump? (in m^3/s) ")
        Pump_freq = intake_values("What is the frequency of the pump? ")
        Pump_phase = intake_values("What is the phase of the pump [the height at time t=0]? ")
        Op_duration = intake_values("What is the operating duration of the pump? (in min) ")
        Volume_tank = tank_length * tank_width * tank_height
        rho_gas = intake_values("What is the density of the gas in kg/m^3?")
        h_liq_initial = intake_values("What is the initial height of the liquid in the tank (in m) ? ")
        d_gas_tube = 0.1 #m
        #Pressure_out_tank = Bernoulli
        #intake_values("What should the pressure at the outlet of the tank be?")
        #using Argon gas
        T = 273 #Kelvin
        R = 8.314 #J/mol*K
        #PV = nRT
        #tank + tube calculations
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

        #P_static = rho * g * h_liq_initial + P_gas

        P_static = P_in - 0.5*rho*(V_in**2)

        P_gas = P_in - P_static

        V_out_term = P_static - P_out

        P_outlet_tank = P_static - V_out_term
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

        return [P_atm_upstream, Q_pump_in, tank_height, Volume_tank, P_outlet_tank, Q_gas_in]
    
    else:
        Upstream_choice = input("Your upstream selection was not recognized, please input an upstream option: ")
        Upstream_setup(Upstream_choice)


y = Upstream_setup(Upstream_choice)


#Downstream Configurations
def Downstream_setup(downstream_choice):
    if downstream_choice == 'A' or downstream_choice == 'a':
        tank_length = 1 #intake_values("What is the length of the tank in m? ")
        tank_width = 1 #intake_values("What is the width of the tank? (in m) ")
        tank_height = 1 #intake_values("What is the height of the tank? (in m) ")
        D_tube_out = 1 #intake_values("What is the diameter of the tube fom the tank to the electrode opening? ")
        L_tube_out = 1 #intake_values("What is the length of the tube from the tank to the electrode opening? ")
        where_tube = input("Is the tube located at the very bottom of the tank ['Yes' or 'No' answer]? ")
        downstream_atm_p = input("Is the atmospheric pressue the same downstream? ")
        Elevation_head = intake_values("What is the elevation head? ")
        
        if downstream_atm_p == 'Yes' or downstream_atm_p == 'yes':
            P_atm_downstream = P_atm_upstream
        else:
            P_atm_downstream = intake_values("What is the atmospheric pressure downstream? ")
            
        P_outlet = 0

        liq_initial = 0
        
        Q_out = intake_values("What is the flow rate out of the system towards the tank? ")
        #time_max = intake_values("What is the duration of the experiment? ")
        
        #concentration and arrival time in the collection resorvoir as functions of downstream tubing volume and flow rate
        A_tube_out = (pi/4) * (D_tube_out**2)
        V_tube_out = A_tube_out * L_tube_out
        Arrival_time = Q_out * V_tube #in seconds
        Arrival_time_minutes = Arrival_time /60 #in minutes

        #concentration
        

        def Volume_liquid_in_resorvoir(height_liq_initial, volume_tank, height_tank, width_tank, length_tank, Q_out)
          break

        return Arrival_time_minutes    
    if downstream_choice == 'B' or downstream_choice == 'b':
