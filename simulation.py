import numpy as np
import matplotlib.pyplot as plt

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
