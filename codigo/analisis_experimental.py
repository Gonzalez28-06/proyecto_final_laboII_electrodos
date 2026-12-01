import os
import csv
import numpy as np
import matplotlib.pyplot as plt

# Parametros experimentales medidos en laboratorio
V0_INI = 15.69       # [V] diferencia de potencial aplicada al diseno inicial
V0_OPT = 15.62       # [V] diferencia de potencial aplicada al diseno optimizado
L_ESC_M = 0.10       # [m] longitud caracteristica de normalizacion (10.0 cm)
E0_OBJ = 0.750       # [adim] campo vertical adimensional objetivo
SIGMA_PHI = 0.02     # [V] incertidumbre instrumental del multimetro
SIGMA_Z_M = 0.0015   # [m] incertidumbre de posicionamiento por punzonado (1.5 mm)


def cargar_datos_csv(ruta_csv):
    filas = []
    with open(ruta_csv, "r", encoding="utf-8") as f:
        lector = csv.DictReader(f)
        for row in lector:
            filas.append({
                "id": int(row["id_punto"]),
                "zona": row["zona"],
                "x_cm": float(row["x_cm"]),
                "z_cm": float(row["z_cm"]),
                "u_ini": float(row["u_sim_inicial"]),
                "u_opt": float(row["u_sim_opt"]),
                "ez_ini_sim": float(row["Ez_sim_inicial_Vm"]) * 0.10 / 15.69,
                "ez_opt_sim": float(row["Ez_sim_opt_Vm"]) * 0.10 / 15.62,
                "phi_ini": float(row["phi_medido_inicial_V"]),
                "phi_opt": float(row["phi_medido_opt_V"]),
            })
    return filas


def ajuste_lineal_potencial(u_sim, phi_med):
    A = np.vstack([np.ones_like(u_sim), u_sim]).T
    coef, _, _, _ = np.linalg.lstsq(A, phi_med, rcond=None)
    phi_off, v_eff = coef[0], coef[1]
    pred = phi_off + v_eff * u_sim
    ss_res = np.sum((phi_med - pred) ** 2)
    ss_tot = np.sum((phi_med - np.mean(phi_med)) ** 2)
    r2 = 1.0 - ss_res / ss_tot
    rmse = np.sqrt(np.mean((phi_med - pred) ** 2))
    return phi_off, v_eff, r2, rmse


def propagar_incertidumbre_ez(ez_adim, delta_z_m, v0):
    err_phi = (L_ESC_M / (v0 * delta_z_m)) * np.sqrt(2.0) * SIGMA_PHI
    err_pos = abs(ez_adim) * (np.sqrt(2.0) * SIGMA_Z_M / delta_z_m)
    return np.sqrt(err_phi ** 2 + err_pos ** 2)


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    ruta_csv = os.path.join(base_dir, "..", "datos", "procesados", "puntos_medicion_lab.csv")
    if not os.path.exists(ruta_csv):
        ruta_csv = os.path.join(base_dir, "puntos_medicion_lab.csv")

    dir_salida = os.path.join(base_dir, "..", "resultados")
    os.makedirs(dir_salida, exist_ok=True)

    datos = cargar_datos_csv(ruta_csv)
    u_ini = np.array([d["u_ini"] for d in datos])
    u_opt = np.array([d["u_opt"] for d in datos])
    phi_ini = np.array([d["phi_ini"] for d in datos])
    phi_opt = np.array([d["phi_opt"] for d in datos])

    off_i, veff_i, r2_i, rmse_i = ajuste_lineal_potencial(u_ini, phi_ini)
    off_o, veff_o, r2_o, rmse_o = ajuste_lineal_potencial(u_opt, phi_opt)

    print(f"Inicial    -> phi = {off_i:.2f} + {veff_i:.2f}*u | R2 = {r2_i:.4f} | RMSE = {rmse_i:.2f} V")
    print(f"Optimizado -> phi = {off_o:.2f} + {veff_o:.2f}*u | R2 = {r2_o:.4f} | RMSE = {rmse_o:.2f} V")

    # Figura 6: Validacion lineal de potencial en los 33 puntos
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), dpi=250)
    zonas_unicas = [
        ("region_util", "Región útil", "tab:blue"),
        ("corredor_lateral", "Corredor lateral", "tab:orange"),
        ("exterior_control", "Exterior control", "tab:green"),
        ("stencil_centro", "Cruz centro", "tab:purple"),
        ("stencil_boca_corredor", "Cruz boca", "tab:red"),
    ]

    for ax, u_arr, p_arr, off, veff, r2, rmse, titulo in [
        (axes[0], u_ini, phi_ini, off_i, veff_i, r2_i, rmse_i, f"Diseño Inicial (V0 = {V0_INI:.2f} V)"),
        (axes[1], u_opt, phi_opt, off_o, veff_o, r2_o, rmse_o, f"Diseño Curvo Optimizado (V0 = {V0_OPT:.2f} V)"),
    ]:
        u_grid = np.linspace(np.min(u_arr) - 0.03, np.max(u_arr) + 0.03, 100)
        ax.plot(u_grid, off + veff * u_grid, "k--", lw=1.5, label=f"Ajuste: {off:.2f} + {veff:.2f} u")
        for z_cod, z_nom, color in zonas_unicas:
            mask = np.array([d["zona"] == z_cod for d in datos])
            ax.errorbar(u_arr[mask], p_arr[mask], yerr=SIGMA_PHI, fmt="o", color=color, label=z_nom, capsize=2)
        ax.set_title(f"{titulo}\nR² = {r2:.4f} | RMSE = {rmse:.2f} V")
        ax.set_xlabel("Potencial adimensional simulado u_sim")
        ax.set_ylabel("Potencial medido phi_med [V]")
        ax.grid(True, ls="--", alpha=0.4)
        ax.legend(fontsize=8.5, loc="upper left")

    fig.tight_layout()
    fig.savefig(os.path.join(dir_salida, "fig6_validacion_potencial_exp.png"), dpi=250)
    plt.close(fig)

    # Figura 7: Perfil horizontal de e_z en la region util (Delta z = 3.0 cm)
    xs_cols = [-3.0, -1.5, 0.0, 1.5, 3.0]
    ez_exp_i, err_exp_i, ez_sim_i = [], [], []
    ez_exp_o, err_exp_o, ez_sim_o = [], [], []
    dz_m = 0.030

    for x_val in xs_cols:
        p_ab_i = next(d["phi_ini"] for d in datos if d["zona"] == "region_util" and d["x_cm"] == x_val and d["z_cm"] == -1.5)
        p_ar_i = next(d["phi_ini"] for d in datos if d["zona"] == "region_util" and d["x_cm"] == x_val and d["z_cm"] == 1.5)
        p_ab_o = next(d["phi_opt"] for d in datos if d["zona"] == "region_util" and d["x_cm"] == x_val and d["z_cm"] == -1.5)
        p_ar_o = next(d["phi_opt"] for d in datos if d["zona"] == "region_util" and d["x_cm"] == x_val and d["z_cm"] == 1.5)

        val_i = -(p_ar_i - p_ab_i) / dz_m * (L_ESC_M / V0_INI)
        val_o = -(p_ar_o - p_ab_o) / dz_m * (L_ESC_M / V0_OPT)
        ez_exp_i.append(val_i)
        ez_exp_o.append(val_o)
        err_exp_i.append(propagar_incertidumbre_ez(val_i, dz_m, V0_INI))
        err_exp_o.append(propagar_incertidumbre_ez(val_o, dz_m, V0_OPT))

        ez_sim_i.append(np.mean([d["ez_ini_sim"] for d in datos if d["zona"] == "region_util" and d["x_cm"] == x_val]))
        ez_sim_o.append(np.mean([d["ez_opt_sim"] for d in datos if d["zona"] == "region_util" and d["x_cm"] == x_val]))

    xs_arr = np.array(xs_cols)
    fig, ax = plt.subplots(figsize=(9.5, 4.8), dpi=250)
    ax.axhline(E0_OBJ, color="k", lw=1.8, label=f"Campo objetivo e_0 = {E0_OBJ:.3f}")
    ax.plot(xs_arr, ez_sim_i, "r--", lw=1.6, label="Simulación Inicial")
    ax.plot(xs_arr, ez_sim_o, "b-", lw=1.8, label="Simulación Optimizada")
    ax.errorbar(
        xs_arr - 0.06, ez_exp_i, yerr=err_exp_i, fmt="s", color="tab:red", capsize=4,
        label=f"Experimental Inicial ({np.mean(ez_exp_i):.2f} ± {np.std(ez_exp_i, ddof=1):.2f})"
    )
    ax.errorbar(
        xs_arr + 0.06, ez_exp_o, yerr=err_exp_o, fmt="o", color="tab:blue", capsize=4,
        label=f"Experimental Optimizado ({np.mean(ez_exp_o):.2f} ± {np.std(ez_exp_o, ddof=1):.2f})"
    )
    ax.set_title("Validación experimental del campo vertical adimensional e_z en la región útil")
    ax.set_xlabel("Posición horizontal x [cm]")
    ax.set_ylabel("Campo vertical adimensional e_z = l·E_z / V_0")
    ax.set_ylim(0.55, 1.20)
    ax.grid(True, ls="--", alpha=0.4)
    ax.legend(ncol=2, fontsize=8.5, loc="upper right")

    fig.tight_layout()
    fig.savefig(os.path.join(dir_salida, "fig7_campo_experimental_region_util.png"), dpi=250)
    plt.close(fig)
    print("Figuras fig6 y fig7 generadas correctamente.")


if __name__ == "__main__":
    main()