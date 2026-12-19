#######################################################
#######################################################
#              resoluciones  / solver.py              #
# (RK4, ensayo estatico/pulso, barrido de resonancia, #
#           pulso y verificacion de cotas)            #
#######################################################
#######################################################

import numpy as np

from modelo import(rafaga_periodica, rafaga_pulso, sistema_edo, calcular_fuerza_axial, calcular_energia)

#RUNGE-KUTTA DE CUARTO ORDEN (EXPLICITO)
def RK4(t, y, h_t, params, funcion_wg):
    k1 = h_t * sistema_edo(t, y, params, funcion_wg)
    k2 = h_t * sistema_edo(t + 0.5 * h_t, y + 0.5 * k1, params, funcion_wg)
    k3 = h_t * sistema_edo(t + 0.5 * h_t, y + 0.5 * k2, params, funcion_wg)
    k4 = h_t * sistema_edo(t + h_t, y + k3, params, funcion_wg)
    return y + (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0

#INTEGRADOR DE PASOS PARA EL OSCILADOR
def integrar_RK4(t_final, h_t, params, funcion_wg, y0=None):

    if y0 is None:
        y0 = np.array([0.0, 0.0], dtype=float)

        n_pasos = int(np.ceil(t_final/h_t))
        t = np.arange(n_pasos+1, dtype=float) * h_t
        y = np.zeros((n_pasos+1, 2), dtype=float)
        y[0] = y0

        for n in range(n_pasos):
            y[n+1] = RK4(t[n], y[n], h_t, params, funcion_wg)

        theta = y[:, 0]
        omega = y[:, 1]

        w_g = np.asarray(funcion_wg(t), dtype=float)
        dT = calcular_fuerza_axial(theta, params)
        E = calcular_energia(theta, omega, params)
        T_total = params["T_0"]+dT

        return {
        "t": t,
        "w_g": w_g,
        "theta": theta,
        "omega": omega,
        "dT": dT,
        "E": E,
        "T_total": T_total}

#VERIFICAR COTAS DE VALIDEZ FISICA
def verificar_criterios(res, W, params, f=None):

    max_theta = float(np.max(np.abs(res['theta'])))
    max_deformacion = max_theta * params['r']/params['L']
    radio_W_V = W/params['V']
    min_traccion = float(np.min(res['T_total']))
    k_g = (np.pi * f * params['l_a']/params["V"]) if f is not None else None

    cumple = (
    max_theta < params["theta_max"]
    and max_deformacion < 1e-3
    and radio_W_V < 0.1
    and min_traccion > 0.0
    and (k_g is None or k_g <= 0.1))

    return {
        "max_theta": max_theta,
        "max_deformacion": max_deformacion,
        "W_sobre_V": radio_W_V,
        "min_traccion": min_traccion,
        "k_g": k_g,
        "cumple": cumple}



#COMPROBAR EL LIMITE ESTATICO CON MOMENTO CONSTANTE
def ensayo_estatico(M_0, params, h_t = 0.001, t_final=5.0):
    w_constante = M_0/params["K_g"]
    res = integrar_RK4(t_final, h_t, params, lambda t: np.full_like(t, w_constante, dtype=float) if np.ndim(t) > 0 else w_constante)

    theta_teorico = M_0/params["k"]
    theta_num = res["theta"][-1]
    omega_num = res["omega"][-1]
    error_rel = abs(theta_num-theta_teorico) / abs(theta_teorico)

    return {
        "theta_teorico": theta_teorico,
        "theta_num": theta_num,
        "omega_num": omega_num,
        "error_rel": error_rel,
        "trayectoria": res}

#INTEGRAR UNA FRECUENCIA
def simular_frecuencia(f, W, params, h_t=0.001, n_ciclos=10, guardar_trayectoria=False):

    t_r = 3.0/f
    t_d = t_r + 7.0*params["tau_A"]
    T_periodo = 1.0/f
    funcion_wg = lambda t: rafaga_periodica(t, f, W)

    for intento in range(3): # Se limita a 3 por si el amortiguamiento es muy bajo/falta estabilizar
        t_f = t_d + (n_ciclos + 5*intento)*T_periodo
        res = integrar_RK4(t_f, h_t, params, funcion_wg)

        mask_est = res["t"] >= t_d
        dT_est = res["dT"][mask_est]
        A_T = 0.5 * (np.max(dT_est) - np.min(dT_est))

        #Comparacion entre ultimo y penultimo ciclo
        t_fin = res["t"][-1]
        dT_c1 = res["dT"][(res["t"] >= t_fin - 2*T_periodo) & (res["t"] < t_fin-T_periodo)]
        dT_c2 = res["dT"][res["t"] >= t_fin-T_periodo]

        A1 = 0.5 * (np.max(dT_c1) - np.min(dT_c1))
        A2 = 0.5 * (np.max(dT_c2) - np.min(dT_c2))
        diff_rel = abs(A2-A1) / max(A2, 1e-12)

        if diff_rel < 0.001:  #CONDICION: MENOR AL 0.1%
            break

    G_T = A_T / W
    W_asterisco = params["dT_umbral"] / G_T
    criterios = verificar_criterios(res, W, params, f=f)

    salida = {
        "f": f,
        "A_T": A_T,
        "G_T": G_T,
        "W_asterisco": W_asterisco,
        "diff_ciclos_rel": diff_rel,
        "criterios": criterios}

    if guardar_trayectoria:
        salida["trayectoria"] = res

    return salida

#HACE EL BARRIDO DE RESONANCIA EN UN ARREGLO DE FRECUENCIAS
def barrido_resonancia(frecuencias, W, params, h_t=0.001):

    frecuencias = np.asarray(frecuencias, dtype=float)
    A_T = np.zeros_like(frecuencias)
    G_T = np.zeros_like(frecuencias)
    W_asterisco = np.zeros_like(frecuencias)
    max_diff_ciclos = 0.0
    todos_cumplen = True
    max_theta_global = 0.0
    min_traccion_global = np.inf

    for i, f in enumerate(frecuencias):
        r = simular_frecuencia(f, W, params, h_t=h_t)
        A_T[i] = r["A_T"]
        G_T[i] = r["G_T"]
        W_asterisco[i] = r["W_asterisco"]
        max_diff_ciclos = max(max_diff_ciclos, r["diff_ciclos_rel"])
        todos_cumplen = todos_cumplen and r["criterios"]["cumple"]
        max_theta_global = max(max_theta_global, r["criterios"]["max_theta"])
        min_traccion_global = min(min_traccion_global, r["criterios"]["min_traccion"])

    i_pico = int(np.argmax(G_T))

    return {
        "f": frecuencias,
        "A_T": A_T,
        "G_T": G_T,
        "W_asterisco": W_asterisco,
        "f_pico": float(frecuencias[i_pico]),
        "G_T_pico": float(G_T[i_pico]),
        "W_asterisco_pico": float(W_asterisco[i_pico]),
        "max_diff_ciclos": max_diff_ciclos,
        "todos_cumplen": todos_cumplen,
        "max_theta_global": max_theta_global,
        "min_traccion_global": min_traccion_global}


#SIMULADOR DE PULSO AISLADO DE DURACION TAU (encuentra fuerza axial maxima y tiempo de relajacion)
def simular_pulso(tau, W, params, h_t=0.00025):
    funcion_wg = lambda t: rafaga_pulso(t, tau, W)
    factor_tiempo = 4.0 #Verificar que la energia baje al 1% de E(tau)

    while True:
        t_final = tau + factor_tiempo *params["tau_A"]
        res = integrar_RK4(t_final, h_t, params, funcion_wg)

        i_tau = int(np.argmin(np.abs(res["t"] - tau)))
        E_tau = res["E"][i_tau]
        umbral_E = 0.01*E_tau

        t_post = res["t"][i_tau:]
        E_post = res["E"][i_tau:]
        indices_bajo = np.where(E_post <= umbral_E)[0]

        if len(indices_bajo)>0:
            t_relaj = float(t_post[indices_bajo[0]] - res["t"][i_tau])
            break
        factor_tiempo += 3.0

    max_dT = float(np.max(np.abs(res["dT"])))
    criterios = verificar_criterios(res, W, params, f=None)

    #balance de energia!!! (por REGLA DEL TRAPECIO)
    p_ext = params["K_g"] * res["w_g"] * res["omega"]
    p_dis = params["b_theta"] * res["omega"]**2
    trabajo_ext = 0.5 * h_t * np.sum(p_ext[:-1] + p_ext[1:])
    energia_dis = 0.5 * h_t * np.sum(p_dis[:-1] + p_dis[1:])
    delta_E = res["E"][-1] - res["E"][0]
    err_energia = abs(delta_E - (trabajo_ext - energia_dis))
    err_energia_rel = err_energia / max(trabajo_ext, 1e-15) * 100.0
    energia_decrece = bool(np.all(np.diff(res["E"][res["t"] > tau]) <= 1e-15))

    return {
        "tau": tau,
        "max_dT": max_dT,
        "E_tau": float(E_tau),
        "t_relajacion": t_relaj,
        "criterios": criterios,
        "trayectoria": res,
        "trabajo_ext": trabajo_ext,
        "energia_dis": energia_dis,
        "err_energia_rel": err_energia_rel,
        "energia_decrece": energia_decrece}












