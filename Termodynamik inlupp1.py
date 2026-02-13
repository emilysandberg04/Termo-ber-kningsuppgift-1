import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import root_scalar

T_cr = 126.2  # K
P_cr = 3.39*10**6  # Pa
R = 0.2968*10**3  # J/(kg*K)

a = 27*R**2*T_cr**2/(64*P_cr)
b = R*T_cr/(8*P_cr)

T = float(input('The systems temperature (C): '))+273.15  # K
k = int(input('The compressibility factor (%): '))*1/100  # decimal
P_start = int(input('Initial pressure (kPa): '))*10**3  # Pa


def spec_vol_I(R, T, P_start):
    """Calculating specific volume with initial pressure using the ideal gas law"""
    v_I = R*T/P_start
    return v_I


def spec_vol_v(R, T, P_start, b):
    """Calculating specific volume with initial pressure using van der Waals"""
    def equation(v):
        return (P_start+a/v**2)*(v-b)-R*T

    # Guess interval
    v1 = b*1.001  
    v2 = 10

    result = root_scalar(equation, bracket=[v1, v2], method='brentq')
    v_v = result.root
    return v_v


def func_ideal_gas_law(R, T, v):
    """Returns the pressure as a function of v - ideal gas law"""
    P_I = R*T/v
    return P_I


def func_van_der_Waals(R, T, v):
    """Returns the pressure as a function of v - van der Waals"""
    P_v = R*T/(v-b)-a/(v**2)  
    return P_v


def W(P, v):
    """Integrating to find the work"""
    W = np.trapezoid(P, v)
    return W


# start and end points for integral with the ideal gas law
xl_I = spec_vol_I(R, T, P_start)
xr_I = k*xl_I

# start and end points for integral with van der Waals
xl_v = spec_vol_v(R, T, P_start, b)
xr_v = k*xl_v

# Specific volumes
v_I_array = np.linspace(xl_I, xr_I, 201)
v_v_array = np.linspace(xl_v, xr_v, 201)

# Pressure
P_I = func_ideal_gas_law(R, T, v_I_array)
P_v = func_van_der_Waals(R, T, v_v_array)

# Work done
W_I = W(P_I, v_I_array)
W_v = W(P_v, v_v_array)

print(f'Calculated work using the ideal gas law: {W_I:.3f} J')
print(f'Calculated work using van der Waals: {W_v:.3f} J')

# Extracting values from mättnadskurva
data_sat_curve = np.loadtxt('mättnadskurva_kväve.txt', skiprows=1)
col1 = data_sat_curve[:, 0]*10**3  # Pressure in Pa
col3 = data_sat_curve[:, 2]  # specific volume

# Interpolation to get the pressure on the saturation curve for every volume in v_v_array
P_sat_curve = np.interp(v_v_array, col3, col1)  

# Plotting 
plt.plot(v_I_array, P_I, label='Ideal gas law')  
plt.plot(v_v_array, P_v, label='van der Waals')
plt.plot(v_v_array, P_sat_curve, label='Saturation curve') 
plt.legend()
plt.title('')
plt.xlabel('Specific volume (m^3/kg)')
plt.ylabel('Pressure (Pa)')
plt.show()
