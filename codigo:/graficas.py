#######################################################
#######################################################
#              graficas  / graficas.py                #
#      carpeta conteniendo figuras formato .png       #
#######################################################
#######################################################

import numpy as np
import matplotlib.pyplot as plt
from modelo import respuesta_analitica

#INTENSIDAD DE RAFAGA W* PARA DELTA T*= 20N
def intensidad_umbral(barrido_grueso, f_pico, W_asterisco_pico, params):
    f_ref = np.linspace(0.5, 10.0, 1000)
    _, _, G_ref = respuesta_analitica(f_ref, 0.1, params)
    W_asterisco_ref = params["dT_umbral"] / G_ref

    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    ax.plot(f_ref, W_asterisco_ref, color="#174C70", lw=1.8, label="Referencia analitica")
    ax.plot(barrido_grueso["f"], barrido_grueso["W_asterisco"], "o", color="#A33D32", ms=3.5, label="RK4 numerico")
    ax.axvline(f_pico, color="#555555", ls="--", lw=1.0,
               label=rf"Mínimo: $W_*({f_pico:.3f}\,\mathrm{{Hz}})={W_asterisco_pico:.3f}$ m/s")
    ax.axhline(0.1 * params["V"], color="#2E7D32", ls=":", lw=1.3,
               label=r"Límite hipótesis $W/V = 0.1$ ($5.0$ m/s)")
    ax.set_xlabel(r"Frecuencia $f$ [Hz]")
    ax.set_ylabel(r"Intensidad umbral $W_*$ [m/s]")
    ax.set_xlim(0.5, 10.0)
    ax.set_ylim(0, 26)
    ax.legend(loc="upper right", fontsize=8.5)
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig("intensidad_umbral.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

#GRAFICA DE TRAYECTORIA TEMPORAL (con rampa, transitorio y estacionario)
def trayectoria(res_freq, f, params):

    tray = res_freq["trayectoria"]
    t = tray["t"]
    t_r = 3.0 / f
    t_d = t_r + 7.0 * params["tau_A"]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.5, 4.8), sharex=True)

    ax1.plot(t, tray["w_g"], color="#2E7D32", lw=0.9)
    ax1.axvline(t_r, color="#555555", ls="--", lw=1.0, label=rf"Fin rampa $t_r={t_r:.2f}$ s")
    ax1.axvline(t_d, color="#A33D32", ls="--", lw=1.0, label=rf"Inicio estacionario $t_d={t_d:.2f}$ s")
    ax1.set_ylabel(r"$w_g(t)$ [m/s]")
    ax1.legend(loc="upper right", fontsize=8.5)
    ax1.set_title(rf"Respuesta temporal en resonancia ($f = {f:.3f}$ Hz, $W = 0.1$ m/s)")
    ax1.grid(True, alpha=0.3)

    ax2.plot(t, tray["dT"], color="#A33D32", lw=0.9)
    ax2.axvline(t_r, color="#555555", ls="--", lw=1.0)
    ax2.axvline(t_d, color="#A33D32", ls="--", lw=1.0)
    ax2.set_xlabel(r"$t$ [s]")
    ax2.set_ylabel(r"$\Delta T(t)$ [N]")
    ax2.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig("trayectoria_temporal.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

#CURVA DE RESONANCIA (ganancia vs solucion analitica)
def resonancia(barrido_grueso, f_pico, G_pico, params, W=0.1):
    f_ref = np.linspace(0.5, 10.0, 1000)
    _, _, G_ref = respuesta_analitica(f_ref, W, params)

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.plot(f_ref, G_ref, color="#2E7D32", lw=1.8, label="Referencia analitica")
    ax.plot(
        barrido_grueso["f"], barrido_grueso["G_T"],
        "o", color="#A33D32", ms=3.5, alpha=0.85, label="RK4 numerico"
    )
    ax.axvline(f_pico, color="#555555", ls="--", lw=1.0,
               label=rf"Pico: $f_p={f_pico:.3f}$ Hz, $G_T={G_pico:.3f}$ N/(m/s)")

    ax.set_xlabel(r"Frecuencia $f$ [Hz]")
    ax.set_ylabel(r"Ganancia $G_T$ [N/(m/s)]")
    ax.set_xlim(0.5, 10.0)
    ax.set_ylim(0, None)
    ax.legend(loc="upper left", fontsize=8.5)
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig("curva_resonancia.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

#COMPARACION DE CURVAS DE RESONANCIA
def amortiguamiento(resultados_b):
    colores = ["#A33D32", "#174C70", "#2E7D32"]

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    for (b_val, res), col in zip(resultados_b.items(), colores):
        ax.plot(
            res["f"], res["G_T"], "-o", color=col, lw=1.5, ms=2.8,
            label=rf"$b_\theta = {b_val:.1f}$ N$\cdot$m$\cdot$s/rad (pico: {res['G_T_pico']:.2f} N/(m/s))"
        )

    ax.set_xlabel(r"Frecuencia $f$ [Hz]")
    ax.set_ylabel(r"Ganancia $G_T$ [N/(m/s)]")
    ax.set_xlim(0.5, 10.0)
    ax.set_ylim(0, None)
    ax.legend(loc="upper left", fontsize=8.5)
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig("efecto_amortiguamiento.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


#COMPARACION DE FUERZA AXIAL/DELTA T/DECAIMIENTO ENERGETICO PARA 3 PULSOS
def pulsos(resultados_pulsos):
    colores = ["#A33D32", "#174C70", "#2E7D32"]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.5, 5.2), sharex=True)

    for res, col in zip(resultados_pulsos, colores):
        tray = res["trayectoria"]
        lbl = rf"$\tau = {res['tau']}$ s ($\max|\Delta T|={res['max_dT']:.2f}$ N, $t_{{1\%}}={res['t_relajacion']:.2f}$ s)"
        ax1.plot(tray["t"], tray["dT"], color=col, lw=1.3, label=lbl)
        ax2.semilogy(tray["t"], np.maximum(tray["E"], 1e-12), color=col, lw=1.3)

    ax1.set_ylabel(r"$\Delta T(t)$ [N]")
    ax1.set_xlim(0, 1.8)
    ax1.legend(loc="upper right", fontsize=8)
    ax1.set_title(r"Respuesta ante pulso aislado ($W = 1.0$ m/s)")
    ax1.grid(True, alpha=0.3)

    ax2.set_xlabel(r"$t$ [s]")
    ax2.set_ylabel(r"Energía $\mathcal{E}(t)$ [J] (escala log)")
    ax2.set_ylim(1e-10, 1E-5)
    ax2.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig("pulso_relajacion.png", dpi=300, bbox_inches="tight")
    plt.close(fig)











