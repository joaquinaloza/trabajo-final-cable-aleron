######################################################
######################################################
#     diccionario de parametros / parametros.py      #
######################################################
######################################################

import numpy as np

def diccionario_parametros(b_theta=1.0):

    ############ PARAMETROS MECANICOS ###########
    L = 5.0      #Longitud equivalente [m]
    A = 5E-6     #Seccion equivalente [m^2]
    E = 2E11     #Modulo elastico tangente [Pa]
    T_0 = 150.0  #Pretension de equilibrio [N]
    d_c = 0.02   #Amortiguamiento distribuido [Ns/m^2]
    rho_s = 7800.0 #Densidad del solido equivalente [kg/m^3]
    r = 0.05     #Brazo efectivo [m]
    J = 0.20     #Inercia del aleron y mecanismo [kgm^2]
    k_theta = 20.0 #Rigidez rotacional adicional [Nm/rad]


    ############ PARAMETROS AERODINAMICOS ###########
    rho_a = 1.225   #Densidad del aire [kg/m^3]
    V = 50.0        #Velocidad de vuelo [m/s]
    S_a = 0.20      #Area aerodinamica referencia [m^2]
    l_a = 0.15      #Cuerda aerodinamica de referencia [m]
    C_h_alfa = 0.05 #Derivada del coef. de momento [rad^-1]

    ########### MAGNITUDES DERIVADAS ##########
    mu = rho_s * A
    EA = E*A
    k_cable = (EA * r**2)/L
    k = k_theta + k_cable
    K_g = 0.5 * rho_a * V * S_a * l_a * C_h_alfa
    c = np.sqrt(EA / mu)
    tau_A = 2.0 * J / b_theta

    #Para revision: UMBRALES Y COTAS
    dT_umbral = 20.0 #Umbra de fuerza incremental Delta T* [N]
    theta_max = 0.05 #Cota de giro pequeño theta [rad]

    #Para verificacion: FRECUENCIA NATURAL Y AMORTIGUAMIENTO RELATIVO
    omega_0 = np.sqrt(k/J)
    f_0 = omega_0/(2.0* np.pi)
    zeta = b_theta/(2.0 * np.sqrt(k*J))

    return {"L": L, "A": A, "E": E, "rho_s": rho_s, "mu": mu,
        "EA": EA, "T_0": T_0, "d_c": d_c, "r": r,
        "J": J, "k_theta": k_theta, "b_theta": b_theta,
        "rho_a": rho_a, "V": V, "S_a": S_a, "l_a": l_a,
        "C_h_alpha": C_h_alfa,
        "dT_umbral": dT_umbral, "theta_max": theta_max,
        "k": k, "K_g": K_g, "c": c, "tau_A": tau_A,
        "omega_0": omega_0, "f_0": f_0, "zeta": zeta,
    }

####### LISTAS DE BARRIDO ######
w_ensayos = [0.1, 0.5, 1.0]       #Amplitudes de rafaga [m/s]
b_theta_ensayos = [0.5, 1.0, 2.0] #Amortiguamientos [Nms/rad]
ht_ensayos = [0.001, 0.0005, 0.00025] #Pasos temporales [s]
tau_pulsos = [0.02, 0.1, 0.5]     #Duraciones de pulso [s]
