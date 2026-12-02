# Diseño inverso de electrodos bidimensionales con acceso lateral

**Autor:** Agustín González  
**Asignatura:** Laboratorio II — Facultad de Ciencias Exactas, Universidad Nacional de Salta (UNSa)  
**Año:** 2026  

---

## Descripción del problema físico

Este repositorio contiene el informe científico, el código de simulación numérica, las plantillas constructivas a escala 1:1 y los datos experimentales correspondientes al trabajo final sobre **diseño inverso de electrodos bidimensionales**.

El objetivo es determinar la geometría óptima de dos electrodos abiertos sobre una lámina conductora rectangular homogénea de formato A4 (29.7 cm × 21.0 cm) para generar un campo electrostático vertical uniforme **e**<sub>obj</sub> = (0, 0.750) en una región útil central de 10.0 cm × 6.0 cm, manteniendo libre de trazos un corredor lateral derecho de ancho *w*<sub>corr</sub> ∈ {4.0 cm, 8.0 cm} que comunica la región útil con el borde exterior. Los resultados numéricos se contrastan con mediciones experimentales en 33 posiciones sobre papel conductor pintado con tinta metálica.

* **Informe completo:** [`informe/informe_proyecto_final_labo_II.pdf`](informe/informe_proyecto_final_labo_II.pdf) (fuente en [`informe/informe_proyecto_final_labo_II.tex`](informe/informe_proyecto_final_labo_II.tex)).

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

El proyecto requiere **Python 3.10+** y las bibliotecas científicas `numpy`, `scipy` y `matplotlib`. Desde la carpeta raíz del repositorio, instalar dependencias con:

```bash
pip install -r requirements.txt
```
*(Si se ejecuta desde adentro de `codigo/`, utilizar `pip install -r ../requirements.txt`).*

---

## Instrucciones de ejecución

### 1. Reproducir la simulación, optimización y plantillas 1:1

Desde la carpeta `codigo/`, ejecutar:

```bash
python main.py
```

Este script realiza en secuencia:
1. La verificación analítica del solucionador SOR frente a la solución lineal exacta en malla base (59 × 42 celdas) y malla fina (118 × 84 celdas).
2. La optimización multi-arranque por búsqueda de coordenadas de los 5 parámetros geométricos (*d*, *b*<sub>izq</sub>, *b*<sub>der</sub>, *c*<sub>izq</sub>, *c*<sub>der</sub>) para *w*<sub>corr</sub> = 4.0 cm y *w*<sub>corr</sub> = 8.0 cm sobre la región útil de 10.0 cm × 6.0 cm, comparando electrodos rectos y curvos.
3. La reevaluación en malla fina y la exportación de las figuras `fig1` a `fig5`, las plantillas vectoriales PDF a escala 1:1 y la tabla `resultados_optimizacion.csv`.

### 2. Reproducir el procesamiento experimental y las figuras de validación

Desde la carpeta `codigo/`, ejecutar:

```bash
python analisis_experimental.py
```

Lee los datos de `../datos/procesados/puntos_medicion_lab.csv`, realiza tanto la comparación directa sin parámetros libres (`V0 * (u_sim + 0.5)`) como el ajuste diagnóstico lineal, separa la dispersión espacial entre columnas de la incertidumbre propagada por columna y genera `fig6_validacion_potencial_exp.png` y `fig7_campo_experimental_region_util.png` en `resultados/`.

---

## Descripción de archivos de datos y unidades

* **`resultados_optimizacion.csv`**: parámetros geométricos óptimos (`d_cm`, `b_izq_cm`, `b_der_cm`, `c_izq_cm`, `c_der_cm` en centímetros), error cuadrático medio adimensional (`RMS_e`), error máximo (`Max_e`) y desviación angular máxima (`Ang_max_deg` en grados) en malla base y fina.
* **`puntos_medicion_lab.csv`**: coordenadas de los 33 puntos relevados (`x_cm`, `z_cm` en centímetros desde el centro de la hoja A4), potencial adimensional simulado (`u_sim_inicial`, `u_sim_opt`), componentes simuladas normalizadas y lecturas experimentales (`phi_medido_inicial_V`, `phi_medido_opt_V` en voltios, medidas respecto del electrodo superior conectado a 0 V).

---

## Limitaciones conocidas y versión de entrega

* **Rasterización de trazos:** En la malla base (Δ*x* ≈ Δ*z* ≈ 5.0 mm), el trazo conductor de 6.0 mm de ancho se discretiza como una banda de un único nodo de espesor, generando un perfil escalonado frente al trazo continuo pintado en laboratorio.
* **Alcance experimental:** Las mediciones confirman el acercamiento de la amplitud media de *e*<sub>*z*</sub> hacia el objetivo 0.750, pero la dispersión espacial del papel pintado y la incertidumbre posicional por punzonado (σ<sub>*z*</sub> ≈ 0.15 cm) impiden resolver experimentalmente la mejora fina en uniformidad vectorial completa o la anulación de *e*<sub>*x*</sub> en cruces de 1.0 cm.
* **Versión de entrega:** Commit final registrado en la rama `main` al momento de la entrega del informe PDF.