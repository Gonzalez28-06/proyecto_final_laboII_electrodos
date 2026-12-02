import os
import csv
import numpy as np
import matplotlib.pyplot as plt

# Parametros experimentales medidos en banco (Laboratorio II - UNSa 2026)
V0_INI = 15.69   # Diferencia de potencial medida entre electrodos - diseno inicial [V]
V0_OPT = 15.62   # Diferencia de potencial medida entre electrodos - diseno optimizado [V]
L_ESC = 0.10     # Escala de longitud de normalizacion [m] (10.0 cm)
E0_OBJ = 0.750   # Campo vertical adimensional objetivo e_z = l_esc * E_z / V0

SIGMA_PHI = 0.02    # Incertidumbre instrumental de lectura del multimetro [V]
SIGMA_POS = 0.0015  # Incertidumbre de posicionamiento por punzonado [m] (1.5 mm)


def buscar_csv(nombre_archivo):
    rutas = [
        nombre_archivo,
        os.path.join("datos", "procesados", nombre_archivo),
        os.path.join("..", "datos", "procesados", nombre_archivo),
        os.path.join("resultados", nombre_archivo),
    ]
    for r in rutas:
        if os.path.exists(r):
            return r
    raise FileNotFoundError(f"No se encontro {nombre_archivo} en las rutas esperadas.")


def cargar_datos(ruta_csv):
    zonas, xs, zs = [], [], []
    u_ini, u_opt, phi_ini, phi_opt = [], [], [], []
    with open(ruta_csv, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            zonas.append(row["zona"])
            xs.append(float(row["x_cm"]))
            zs.append(float(row["z_cm"]))
            u_ini.append(float(row["u_sim_inicial"]))
            u_opt.append(float(row["u_sim_opt"]))
            phi_ini.append(float(row["phi_medido_inicial_V"]))
            phi_opt.append(float(row["phi_medido_opt_V"]))
    return (
        np.array(zonas),
        np.array(xs),
        np.array(zs),
        np.array(u_ini),
        np.array(u_opt),
        np.array(phi_ini),
        np.array(phi_opt),
    )


def analizar_experimento():
    ruta_csv = buscar_csv("puntos_medicion_lab.csv")
    zonas, xs, zs, u_ini, u_opt, phi_ini, phi_opt = cargar_datos(ruta_csv)

    # 1A. Comparacion directa con tensiones aplicadas (sin reajuste de escala ni desplazamiento)
    # COM fijo en electrodo superior (0 V) e inferior a +V0 -> phi_dir = V0 * (u_sim + 0.5)
    phi_dir_ini = V0_INI * (u_ini + 0.5)
    phi_dir_opt = V0_OPT * (u_opt + 0.5)
    res_dir_ini = phi_ini - phi_dir_ini
    res_dir_opt = phi_opt - phi_dir_opt

    rmse_dir_ini = np.sqrt(np.mean(res_dir_ini**2))
    rmse_dir_opt = np.sqrt(np.mean(res_dir_opt**2))
    mae_dir_ini = np.mean(np.abs(res_dir_ini))
    mae_dir_opt = np.mean(np.abs(res_dir_opt))

    print("=== 1A. COMPARACION DIRECTA DE POTENCIAL (SIN REAJUSTE) ===")
    print(f"Inicial    : RMSE_dir = {rmse_dir_ini:.2f} V ({rmse_dir_ini/V0_INI*100:.1f}% V0) | MAE = {mae_dir_ini:.2f} V | Sesgo = {np.mean(res_dir_ini):+.2f} V")
    print(f"Optimizado : RMSE_dir = {rmse_dir_opt:.2f} V ({rmse_dir_opt/V0_OPT*100:.1f}% V0) | MAE = {mae_dir_opt:.2f} V | Sesgo = {np.mean(res_dir_opt):+.2f} V")

    # 1B. Ajuste diagnostico lineal phi_med = phi_off + V_eff * u_sim
    Veff_ini, phioff_ini = np.polyfit(u_ini, phi_ini, 1)
    Veff_opt, phioff_opt = np.polyfit(u_opt, phi_opt, 1)

    rmse_fit_ini = np.sqrt(np.mean((phi_ini - (phioff_ini + Veff_ini * u_ini))**2))
    rmse_fit_opt = np.sqrt(np.mean((phi_opt - (phioff_opt + Veff_opt * u_opt))**2))
    r2_ini = np.corrcoef(u_ini, phi_ini)[0, 1]**2
    r2_opt = np.corrcoef(u_opt, phi_opt)[0, 1]**2

    print("\n=== 1B. AJUSTE DIAGNOSTICO LINEAL (CORRIMIENTO GLOBAL Y ESCALA EFECTIVA) ===")
    print(f"Inicial    : phi_med = {phioff_ini:.2f} + {Veff_ini:.2f} * u_sim | R2 = {r2_ini:.4f} | RMSE_fit = {rmse_fit_ini:.2f} V")
    print(f"Optimizado : phi_med = {phioff_opt:.2f} + {Veff_opt:.2f} * u_sim | R2 = {r2_opt:.4f} | RMSE_fit = {rmse_fit_opt:.2f} V")

    # 2. Campo vertical adimensional e_z en las 5 columnas centrales (delta_z = 3.0 cm)
    xs_cols = np.array([-3.0, -1.5, 0.0, 1.5, 3.0])
    delta_z_col = 0.030  # m
    ez_cols_ini = np.array([-(phi_ini[3 * c + 2] - phi_ini[3 * c]) / delta_z_col * L_ESC / V0_INI for c in range(5)])
    ez_cols_opt = np.array([-(phi_opt[3 * c + 2] - phi_opt[3 * c]) / delta_z_col * L_ESC / V0_OPT for c in range(5)])

    # Propagacion individual de incertidumbre por columna (tension + posicion)
    sigma_delta = np.sqrt(2.0) * SIGMA_POS
    sig_col_ini = np.hypot(np.sqrt(2.0) * SIGMA_PHI / delta_z_col, np.mean(np.abs(ez_cols_ini)) * V0_INI / L_ESC * (sigma_delta / delta_z_col)) * L_ESC / V0_INI
    sig_col_opt = np.hypot(np.sqrt(2.0) * SIGMA_PHI / delta_z_col, np.mean(np.abs(ez_cols_opt)) * V0_OPT / L_ESC * (sigma_delta / delta_z_col)) * L_ESC / V0_OPT

    # Dispersion espacial entre las 5 columnas (desviacion estandar muestral)
    s_esp_ini = np.std(ez_cols_ini, ddof=1)
    s_esp_opt = np.std(ez_cols_opt, ddof=1)

    # Error estandar combinado de la media espacial de 5 columnas
    sem_ini = np.hypot(s_esp_ini / np.sqrt(5.0), sig_col_ini / np.sqrt(5.0))
    sem_opt = np.hypot(s_esp_opt / np.sqrt(5.0), sig_col_opt / np.sqrt(5.0))
    diff_medias = np.mean(ez_cols_ini) - np.mean(ez_cols_opt)
    sig_diff_sem = np.hypot(sem_ini, sem_opt)
    sig_diff_col = np.hypot(sig_col_ini, sig_col_opt)

    print("\n=== 2. CAMPO VERTICAL ADIMENSIONAL e_z EN SUBGRILLA CENTRAL (delta_z = 3.0 cm) ===")
    for x_c, ei, eo in zip(xs_cols, ez_cols_ini, ez_cols_opt):
        print(f"x = {x_c:+4.1f} cm | Inicial: {ei:.3f} +/- {sig_col_ini:.2f} | Optimizado: {eo:.3f} +/- {sig_col_opt:.2f}")
    print(f"Media Inicial    : {np.mean(ez_cols_ini):.3f} (s_esp = {s_esp_ini:.2f}, sig_col = {sig_col_ini:.2f}, SEM_tot = {sem_ini:.2f})")
    print(f"Media Optimizado : {np.mean(ez_cols_opt):.3f} (s_esp = {s_esp_opt:.2f}, sig_col = {sig_col_opt:.2f}, SEM_tot = {sem_opt:.2f})")
    print(f"Diferencia (Ini - Opt) = {diff_medias:.3f} +/- {sig_diff_sem:.2f} (SEM medias) | +/- {sig_diff_col:.2f} (propagada por columna)")

    # 3. Cruces locales de 4 vecinos (delta = 1.0 cm) en centro (0,0) y boca (3.0,0)
    delta_cruz = 0.010
    sig_cruz_ini = np.hypot(np.sqrt(2.0) * SIGMA_PHI / delta_cruz, 120.0 * (sigma_delta / delta_cruz)) * L_ESC / V0_INI
    sig_cruz_opt = np.hypot(np.sqrt(2.0) * SIGMA_PHI / delta_cruz, 120.0 * (sigma_delta / delta_cruz)) * L_ESC / V0_OPT

    def eval_cruz(phi, V0, i_der, i_izq, i_arr, i_ab):
        ex = -(phi[i_der] - phi[i_izq]) / delta_cruz * L_ESC / V0
        ez = -(phi[i_arr] - phi[i_ab]) / delta_cruz * L_ESC / V0
        return ex, ez

    print(f"\n=== 3. CRUCES LOCALES (delta = 1.0 cm, incertidumbre propagada +/- {sig_cruz_opt:.2f}) ===")
    for nombre, phi, V0 in [("Inicial", phi_ini, V0_INI), ("Optimizado", phi_opt, V0_OPT)]:
        exc, ezc = eval_cruz(phi, V0, 25, 26, 27, 28)
        exb, ezb = eval_cruz(phi, V0, 29, 30, 31, 32)
        print(f"{nombre:10s} | Centro (0,0): ({exc:+.2f}, {ezc:+.2f}) | Boca (3,0): ({exb:+.2f}, {ezb:+.2f})")

    # 4. Figura 6: Comparacion directa vs ajuste diagnostico de potencial
    os.makedirs("resultados", exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9), dpi=220)
    etiquetas_zona = [
        ("region_util", "Region util", "#1f77b4"),
        ("corredor_lateral", "Corredor lateral", "#ff7f0e"),
        ("exterior_control", "Exterior control", "#2ca02c"),
        ("stencil_centro", "Cruz centro", "#9467bd"),
        ("stencil_boca_corredor", "Cruz boca", "#d62728"),
    ]

    for ax, titulo, u_s, phi_m, V0_nom, a_fit, b_fit, rmse_d, rmse_f in [
        (axes[0], f"Diseno Inicial (V0 = {V0_INI:.2f} V)", u_ini, phi_ini, V0_INI, phioff_ini, Veff_ini, rmse_dir_ini, rmse_fit_ini),
        (axes[1], f"Diseno Curvo Optimizado (V0 = {V0_OPT:.2f} V)", u_opt, phi_opt, V0_OPT, phioff_opt, Veff_opt, rmse_dir_opt, rmse_fit_opt),
    ]:
        u_line = np.linspace(-0.42, 0.42, 100)
        ax.plot(u_line, V0_nom * (u_line + 0.5), "-", color="#333333", lw=1.4, label=f"Modelo directo: V0(u+0.5) (RMSE={rmse_d:.2f} V)")
        ax.plot(u_line, a_fit + b_fit * u_line, "--", color="#666666", lw=1.2, label=f"Ajuste diag.: {a_fit:.2f}+{b_fit:.2f}u (RMSE={rmse_f:.2f} V)")
        for clave, nombre_leg, col in etiquetas_zona:
            mask = zonas == clave
            ax.errorbar(u_s[mask], phi_m[mask], yerr=SIGMA_PHI, fmt="o", color=col, markersize=5.2, label=nombre_leg, alpha=0.9)
        ax.set_title(titulo, fontsize=11)
        ax.set_xlabel("Potencial adimensional simulado u_sim", fontsize=10)
        ax.set_ylabel("Potencial medido phi_med [V]", fontsize=10)
        ax.grid(True, linestyle="--", alpha=0.4)
        ax.legend(fontsize=7.6, loc="upper left")

    plt.tight_layout()
    plt.savefig(os.path.join("resultados", "fig6_validacion_potencial_exp.png"), dpi=220)
    plt.savefig("fig6_validacion_potencial_exp.png", dpi=220)
    plt.close(fig)

    # 5. Figura 7: Perfil de campo vertical adimensional e_z (barras = incertidumbre propagada por columna)
    fig, ax = plt.subplots(figsize=(8.6, 4.7), dpi=220)
    ax.axhline(E0_OBJ, color="black", linestyle="-", linewidth=1.6, label=f"Campo objetivo e_0 = {E0_OBJ:.3f}")
    ax.errorbar(
        xs_cols - 0.06, ez_cols_ini, yerr=sig_col_ini, fmt="s", color="#d62728",
        capsize=4, markersize=6, label=f"Exp. Inicial: media {np.mean(ez_cols_ini):.2f} (s_esp={s_esp_ini:.2f}, bar=±{sig_col_ini:.2f})"
    )
    ax.errorbar(
        xs_cols + 0.06, ez_cols_opt, yerr=sig_col_opt, fmt="o", color="#1f77b4",
        capsize=4, markersize=6, label=f"Exp. Optimizado: media {np.mean(ez_cols_opt):.2f} (s_esp={s_esp_opt:.2f}, bar=±{sig_col_opt:.2f})"
    )
    ax.set_title("Componente vertical adimensional e_z en la subgrilla central (Δz = 3.0 cm)", fontsize=11)
    ax.set_xlabel("Posicion horizontal x [cm]", fontsize=10.5)
    ax.set_ylabel("Campo vertical adimensional e_z = l*E_z / V_0", fontsize=10.5)
    ax.set_xlim(-3.8, 3.8)
    ax.set_ylim(0.55, 1.22)
    ax.grid(True, linestyle="--", alpha=0.45)
    ax.legend(fontsize=8.2, loc="upper right")

    plt.tight_layout()
    plt.savefig(os.path.join("resultados", "fig7_campo_experimental_region_util.png"), dpi=220)
    plt.savefig("fig7_campo_experimental_region_util.png", dpi=220)
    plt.close(fig)
    print("\nFiguras experimentales guardadas en resultados/ y en el directorio actual.")


if __name__ == "__main__":
    analizar_experimento()
