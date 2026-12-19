import numpy as np

from parametros import (diccionario_parametros, w_ensayos, b_theta_ensayos, ht_ensayos, tau_pulsos)
from modelo import respuesta_analitica
from solver import (ensayo_estatico, simular_frecuencia, barrido_resonancia, simular_pulso)
from graficas import (trayectoria, resonancia, intensidad_umbral, amortiguamiento, pulsos)


def main():
    p = diccionario_parametros(b_theta=1.0)
    print("=" * 65)
    print("SIMULACION MODELO CABLE-ALERON (OSCILADOR REDUCIDO - RK4)")
    print("=" * 65)

    #COMPROBACION DEL CASO ESTATICO
    est = ensayo_estatico(M_0=1.0, params=p, h_t=0.001, t_final=5.0)
    print("\n[1] CASO ESTATICO (M_0 = 1.0 N m)")
    print(f"    theta teorico = {est['theta_teorico']:.8f} rad")
    print(f"    theta numerico= {est['theta_num']:.8f} rad (error rel = {est['error_rel']:.2e})")
    print(f"    omega final   = {est['omega_num']:.2e} rad/s")

    #BARRIDO GRUESO DE RESONANCIA (0.5 a 10 Hz, paso 0.1 Hz)
    f_grueso = np.round(np.arange(0.5, 10.01, 0.1), 4)
    res_grueso = barrido_resonancia(f_grueso, W=0.1, params=p, h_t=0.001)
    print("\n[2] BARRIDO GRUESO (0.5 a 10 Hz, paso 0.1 Hz, W = 0.1 m/s)")
    print(f"    Pico grueso: f_p = {res_grueso['f_pico']:.3f} Hz | G_T = {res_grueso['G_T_pico']:.4f} N/(m/s)")
    print(f"    Max diff ciclos consecutivos = {res_grueso['max_diff_ciclos']*100:.4f}%")
    print(f"    Criterios cumplidos: {res_grueso['todos_cumplen']} "
          f"(max|theta|={res_grueso['max_theta_global']:.5f} rad, min T={res_grueso['min_traccion_global']:.2f} N)")

    #BARRIDO CERCA DEL PICO (0.005 Hz, 0.001 Hz)
    f_centro = res_grueso["f_pico"]
    f_medio = np.round(np.arange(f_centro - 0.15, f_centro + 0.151, 0.005), 5)
    res_medio = barrido_resonancia(f_medio, W=0.1, params=p, h_t=0.001)

    f_centro2 = res_medio["f_pico"]
    f_fino = np.round(np.arange(f_centro2 - 0.02, f_centro2 + 0.0201, 0.001), 5)
    res_fino = barrido_resonancia(f_fino, W=0.1, params=p, h_t=0.001)

    _, _, G_ref_pico = respuesta_analitica(res_fino["f_pico"], 0.1, p)
    err_G = abs(res_fino["G_T_pico"] - G_ref_pico) / G_ref_pico * 100
    print("\n[3] BARRIDO FINO EN TORNO AL PICO (paso 0.001 Hz)")
    print(f"    f_p numerico  = {res_fino['f_pico']:.4f} Hz")
    print(f"    G_T numerico  = {res_fino['G_T_pico']:.4f} N/(m/s) | Analitico = {G_ref_pico:.4f} (err = {err_G:.4f}%)")
    print(f"    W* (20 N)     = {res_fino['W_asterisco_pico']:.4f} m/s")

    #CONVERGENCIA EN PASO TEMPORAL h_t (en la frecuencia del pico)
    print("\n[4] CONVERGENCIA EN PASO TEMPORAL h_t (en f_p)")
    for ht in ht_ensayos:
        r_ht = simular_frecuencia(res_fino["f_pico"], W=0.1, params=p, h_t=ht)
        err_ht = abs(r_ht["G_T"] - G_ref_pico) / G_ref_pico * 100
        print(f"    h_t = {ht:.5f} s -> G_T = {r_ht['G_T']:.6f} N/(m/s) | error vs analitico = {err_ht:.5f}%")

    #LINEALIDAD
    print("\n[5] LINEALIDAD VARIANDO INTENSIDAD W (en f_p)")
    for W_val in w_ensayos:
        r_w = simular_frecuencia(res_fino["f_pico"], W=W_val, params=p, h_t=0.001)
        c = r_w["criterios"]
        print(f"    W = {W_val:.1f} m/s -> A_T = {r_w['A_T']:.4f} N | G_T = {r_w['G_T']:.5f} N/(m/s) | "
              f"max|theta| = {c['max_theta']:.5f} rad | cumple A.1 = {c['cumple']}")

    #SENSIBILIDAD AL AMORTIGUAMIENTO b_theta
    print("\n[6] VARIACION DE AMORTIGUAMIENTO b_theta")
    resultados_b = {}
    for b_val in b_theta_ensayos:
        p_b = diccionario_parametros(b_theta=b_val)
        res_b = barrido_resonancia(f_grueso, W=0.1, params=p_b, h_t=0.001)
        resultados_b[b_val] = res_b
        print(f"    b_theta = {b_val:.1f} -> f_p = {res_b['f_pico']:.2f} Hz | "
              f"G_T_pico = {res_b['G_T_pico']:.4f} N/(m/s) | W* = {res_b['W_asterisco_pico']:.4f} m/s")

    #ENSAYO DE PULSO AISLADO Y RELAJ. ENERGETICA\
    print("\n[7] ENSAYO DE PULSO AISLADO (W = 1.0 m/s, h_t = 0.00025 s)")
    resultados_pulsos = []
    for tau in tau_pulsos:
        r_p = simular_pulso(tau=tau, W=1.0, params=p, h_t=0.00025)
        resultados_pulsos.append(r_p)
        c = r_p["criterios"]
        print(f"    tau = {tau:.2f} s -> max|Delta T| = {r_p['max_dT']:.4f} N | "
              f"t_relaj(1%) = {r_p['t_relajacion']:.4f} s | cumple A.1 = {c['cumple']}")
        print(f"  -> Balance E: W_ext={r_p['trabajo_ext']:.3e} J | "
            f"E_dis={r_p['energia_dis']:.3e} J | "
            f"err={r_p['err_energia_rel']:.4f}% | "
            f"decrece(t>tau)={r_p['energia_decrece']}")

    #VERIFICACION DE REFINAMIENTO PARA EL PULSO MAS CORTO
    r_p_ref = simular_pulso(tau=0.02, W=1.0, params=p, h_t=0.000125)
    print(f"    Refinamiento (tau=0.02 s, h_t=0.000125 s): max|Delta T| = {r_p_ref['max_dT']:.4f} N | "
          f"t_relaj(1%) = {r_p_ref['t_relajacion']:.4f} s")

    #GRAFICAS
    tray_pico = simular_frecuencia(res_fino["f_pico"], W=0.1, params=p, h_t=0.001, guardar_trayectoria=True)
    trayectoria(tray_pico, res_fino["f_pico"], p)
    resonancia(res_grueso, res_fino["f_pico"], res_fino["G_T_pico"], p)
    intensidad_umbral(res_grueso, res_fino["f_pico"], res_fino["W_asterisco_pico"], p)
    amortiguamiento(resultados_b)
    pulsos(resultados_pulsos)
    print("Se han generado las graficas.")


if __name__ == "__main__":
    main()
