#########################################################
#########################################################
#       ecuaciones del metodo numerico / modelo.py      #
#########################################################
#########################################################


import numpy as np

    #Rampa suave que enciende la señal periodica por t_r
def rampa_encendido(t,f):
    t_r = 3.0/f
    return np.where(t<t_r, 0.5*(1.0 - np.cos(np.pi*t /t_r)), 1.0 )

    #Velocidad de rafaga periodica [m/s]
def rafaga_periodica(t, f, W):
    return W * rampa_encendido(t,f) * np.sin(2.0*np.pi*f*t)

    #Pulso aislado de viento de duracion tau [m/s]
def rafaga_pulso(t, tau, W):
    return np.where((t >= 0.0) & (t <= tau), 0.5 * W * (1.0 - np.cos(2.0 * np.pi * t / tau)), 0.0)

    #Devuelve F(t,y) para el oscilador reducido.
def sistema_edo(t, y, params, funcion_wg):
    theta, omega = y[0], y[1]
    w_g = funcion_wg(t) #es una funcion que recibe un tiempo y devuelve w_g(t) [s]

    dtheta_dt = omega
    domega_dt = (params["K_g"] * w_g
        - params["b_theta"] * omega
        - params["k"] * theta
    ) / params["J"]

    return np.array([dtheta_dt, domega_dt], dtype=float)

#Fuerza axial incremental [N]
def calcular_fuerza_axial(theta, params):
    return (params["EA"] * params["r"] / params["L"]) * theta

#Energia mecanica del oscilador [J]
def calcular_energia(theta, omega, params):
    return 0.5 * params["J"] * omega**2 + 0.5 * params["k"] * theta**2

#Solucion analitica estacionaria del oscilador forzado (devuelve un array)
def respuesta_analitica(f, W, params):
    omega_exc = 2.0*np.pi*f
    denominador = np.sqrt((params["k"] - params["J"] * omega_exc**2)**2 + (params["b_theta"] * omega_exc)**2)

    A_theta = abs(params["K_g"]) * W/denominador
    A_T_ref = calcular_fuerza_axial(A_theta, params)
    G_T_ref = A_T_ref / W

    return A_theta, A_T_ref, G_T_ref













