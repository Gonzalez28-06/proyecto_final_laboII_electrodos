# Diseño inverso de electrodos bidimensionales con acceso lateral

**Autor:** Agustín González  
**Asignatura:** Laboratorio II — Facultad de Ciencias Exactas, Universidad Nacional de Salta (UNSa)  
**Año:** 2026  

---

## Descripción del problema físico

Este repositorio contiene el informe científico, el código de simulación numérica, las plantillas constructivas a escala $1:1$ y los datos experimentales correspondientes al trabajo final sobre **diseño inverso de electrodos bidimensionales**.

El objetivo es determinar la geometría óptima de dos electrodos abiertos sobre una lámina conductora rectangular homogénea de formato A4 ($29.7\,\mathrm{cm} \times 21.0\,\mathrm{cm}$) para generar un campo electrostático vertical uniforme $\mathbf{e}_{\mathrm{obj}} = (0,\, 0.750)$ en una región útil central de $8.0\,\mathrm{cm} \times 5.0\,\mathrm{cm}$, manteniendo libre de trazos un corredor lateral derecho de ancho $w_{\mathrm{corr}} \in \{4.0\,\mathrm{cm},\, 8.0\,\mathrm{cm}\}$ que comunica la región útil con el borde exterior. Los resultados numéricos se contrastan con mediciones experimentales en $33$ posiciones sobre papel conductor pintado con tinta metálica.

* **Informe completo:** [`informe_proyecto_final_labo_II.pdf`](informe/informe_proyecto_final_labo_II.pdf) (fuente en [`informe_proyecto_final_labo_II.tex`](informe/informe_proyecto_final_labo_II.tex)).

---

## Estructura del repositorio

```text
proyecto_final_laboII_electrodos/
├── README.md
├── requirements.txt
├── informe/
│   ├── informe_proyecto_final_labo_II.pdf
│   ├── informe_proyecto_final_labo_II.tex
│   └── fig*.png / .jpg
├── codigo/
│   ├── parametros.py
│   ├── geometria_electrodos.py
│   ├── solver_laplace.py
│   ├── optimizador_electrodos.py
│   ├── graficos_y_exportacion.py
│   ├── main.py
│   └── analisis_experimental.py
├── datos/
│   ├── originales/
│   │   └── mediciones_crudas_lab.csv
│   └── procesados/
│       └── puntos_medicion_lab.csv
├── resultados/
│   ├── resultados_optimizacion.csv
│   └── fig1_verificacion_analitica.png ... fig7_campo_experimental_region_util.png
└── documentacion/
    ├── plantilla_1a1_inicial.pdf
    ├── plantilla_1a1_recta.pdf
    └── plantilla_1a1_optimizada.pdf
```

---

## Requisitos e instalación

El proyecto requiere **Python 3.10+** y las bibliotecas estándar del ecosistema científico (`numpy`, `scipy` y `matplotlib`). Para instalar las dependencias:

```bash
pip install -r requirements.txt
```

---

## Instrucciones de ejecución

### 1. Reproducir la simulación, optimización y plantillas 1:1

Desde la carpeta `codigo/`, ejecutar:

```bash
python main.py
```

Este script realiza en secuencia:
1. La verificación analítica del solucionador SOR frente a la solución lineal exacta en malla base ($59 \times 42$) y malla fina ($118 \times 84$).
2. La optimización multi-arranque por búsqueda de coordenadas de los 5 parámetros geométricos $(d,\, b_{\mathrm{izq}},\, b_{\mathrm{der}},\, c_{\mathrm{izq}},\, c_{\mathrm{der}})$ para $w_{\mathrm{corr}} = 4.0\,\mathrm{cm}$ y $w_{\mathrm{corr}} = 8.0\,\mathrm{cm}$, comparando electrodos rectos y curvos.
3. La reevaluación en malla fina y la exportación de las figuras `fig1` a `fig5`, las plantillas vectoriales PDF a escala $1:1$ y la tabla `resultados_optimizacion.csv`.

### 2. Reproducir el procesamiento experimental y las figuras de validación

Desde la carpeta `codigo/`, ejecutar:

```bash
python analisis_experimental.py
```

Lee los datos de `../datos/procesados/puntos_medicion_lab.csv`, realiza los ajustes lineales de contacto ($\varphi_{\mathrm{med}} = \varphi_{\mathrm{off}} + V_{\mathrm{eff}}\,u_{\mathrm{sim}}$), estima las componentes del campo experimental por diferencias finitas con propagación de incertidumbres y genera `fig6_validacion_potencial_exp.png` y `fig7_campo_experimental_region_util.png`.

---

## Descripción de archivos de datos y unidades

* **`resultados_optimizacion.csv`**: parámetros geométricos óptimos (`d_cm`, `b_izq_cm`, `b_der_cm`, `c_izq_cm`, `c_der_cm` en centímetros), error cuadrático medio adimensional (`RMS_e`), error máximo (`Max_e`) y desviación angular máxima (`Ang_max_deg` en grados) en malla base y fina.
* **`puntos_medicion_lab.csv`**: coordenadas de los $33$ puntos relevados (`x_cm`, `z_cm` en centímetros desde el centro de la hoja A4), potencial adimensional simulado (`u_sim_inicial`, `u_sim_opt`), componentes simuladas normalizadas y lecturas experimentales (`phi_medido_inicial_V`, `phi_medido_opt_V` en voltios, medidas respecto del electrodo superior conectado a $0\,\mathrm{V}$).

---

## Limitaciones conocidas y versión de entrega

* **Rasterización de trazos:** En la malla base ($\Delta x \approx \Delta z \approx 5.0\,\mathrm{mm}$), el trazo conductor de $6.0\,\mathrm{mm}$ de ancho se discretiza como una banda de un único nodo de espesor, generando un perfil escalonado frente al trazo continuo pintado en laboratorio.
* **Caídas de contacto e incertidumbre posicional:** Las pinzas de alimentación introducen caídas óhmicas de $\sim 0.5\text{--}0.8\,\mathrm{V}$ y la transferencia manual de puntos por punzonado introduce $\sigma_x = \sigma_z \approx 0.15\,\mathrm{cm}$, que domina sobre el ruido instrumental del multímetro ($\sigma_\varphi = 0.02\,\mathrm{V}$).
* **Versión de entrega:** Corresponde al commit final registrado en la rama `main` al momento de la entrega del informe PDF.
