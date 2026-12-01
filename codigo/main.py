import os
import csv
import numpy as np
import parametros as prm
import solver_laplace as slv
import geometria_electrodos as geom
import optimizador as opt
import graficos_y_exportacion as gfx

def ejecutar_proyecto():
    dir_base=os.path.dirname(os.path.abspath(__file__))
    dir_salida=os.path.join(dir_base,prm.carpeta_salida)
    os.makedirs(dir_salida,exist_ok=True)

    print("=================================================================")
    print("1. VERIFICACION ANALITICA DEL SOLVER LAPLACE 2D (CASO LINEAL)")
    print("=================================================================")
    ver_base=slv.verificar_solver_analitico(prm.Lx,prm.Lz,prm.l_esc,prm.Nx_base,prm.Nz_base,tol=1e-10)
    ver_fino=slv.verificar_solver_analitico(prm.Lx,prm.Lz,prm.l_esc,prm.Nx_fino,prm.Nz_fino,tol=1e-10)
    print(f"Malla base ({prm.Nx_base}x{prm.Nz_base}): max|u - u_ex| = {ver_base['err_u_max']:.3e}, max|ez - ez_ex| = {ver_base['err_ez_max']:.3e} (it={ver_base['it']})")
    print(f"Malla fina ({prm.Nx_fino}x{prm.Nz_fino}): max|u - u_ex| = {ver_fino['err_u_max']:.3e}, max|ez - ez_ex| = {ver_fino['err_ez_max']:.3e} (it={ver_fino['it']})")
    gfx.graficar_verificacion_analitica(ver_base,ver_fino,os.path.join(dir_salida,"fig1_verificacion_analitica.png"))

    resumen_corredores=[]
    corridas_graf=[]
    filas_csv=[]

    for idx_c,w_corr in enumerate(prm.w_corr_lista):
        print("\n=================================================================")
        print(f"2-4. OPTIMIZACION PARA ANCHO DE CORREDOR w_corr = {w_corr*100:.1f} cm")
        print("=================================================================")

        #evaluacion de referencia inicial (primera propuesta de electrodos rectos)
        p_inicial=prm.inits_curvos[0]
        res_inicial=geom.evaluar_geometria(p_inicial,w_corr,prm.Nx_base,prm.Nz_base)

        #optimizacion de electrodos rectos (3 parametros activos: d, b_izq, b_der)
        corridas_rect=[]
        for ini in prm.inits_rectos:
            c_r=opt.busqueda_coordenadas(ini,w_corr,[True,True,True,False,False],prm.Nx_base,prm.Nz_base)
            corridas_rect.append(c_r)
        mejor_rect=min(corridas_rect,key=lambda c:c["resultado"]["J"])

        #optimizacion de electrodos curvos desde 3 puntos iniciales (5 parametros activos)
        corridas_curv=[]
        for k_i,ini in enumerate(prm.inits_curvos,start=1):
            c_c=opt.busqueda_coordenadas(ini,w_corr,[True,True,True,True,True],prm.Nx_base,prm.Nz_base)
            corridas_curv.append(c_c)
            r_c=c_c["resultado"]
            print(f"  Curvos init {k_i} -> p={np.round(c_c['p_opt'],4)} | RMS_e={r_c['rms_e']:.5f} | Max_e={r_c['err_max_e']:.5f} | Ang_max={r_c['ang_max']:.3f} deg | evals={c_c['n_eval']}")

        mejor_curv=min(corridas_curv,key=lambda c:c["resultado"]["J"])
        res_rect=mejor_rect["resultado"]
        res_curv=mejor_curv["resultado"]

        #reevaluacion en malla fina (control de rasterizacion y error de discretizacion)
        res_rect_fino=geom.evaluar_geometria(mejor_rect["p_opt"],w_corr,prm.Nx_fino,prm.Nz_fino)
        res_curv_fino=geom.evaluar_geometria(mejor_curv["p_opt"],w_corr,prm.Nx_fino,prm.Nz_fino)

        print(f"  [Inicial]     p={np.round(p_inicial,4)} | RMS_e={res_inicial['rms_e']:.5f} | Max_e={res_inicial['err_max_e']:.5f} | Ang_max={res_inicial['ang_max']:.3f} deg")
        print(f"  [Rectos opt]  p={np.round(mejor_rect['p_opt'],4)} | RMS_e={res_rect['rms_e']:.5f} (fino: {res_rect_fino['rms_e']:.5f}) | Ang_max={res_rect['ang_max']:.3f} deg")
        print(f"  [Curvos opt]  p={np.round(mejor_curv['p_opt'],4)} | RMS_e={res_curv['rms_e']:.5f} (fino: {res_curv_fino['rms_e']:.5f}) | Ang_max={res_curv['ang_max']:.3f} deg")

        resumen_corredores.append({
            "w_corr":w_corr,"inicial":res_inicial,"recto":res_rect,"curvo":res_curv,
            "recto_fino":res_rect_fino,"curvo_fino":res_curv_fino
        })
        corridas_graf.append((w_corr,corridas_curv))

        nombre_fig=f"fig{idx_c+2}_comparacion_corredor_{int(round(w_corr*100))}cm.png"
        gfx.graficar_comparacion_disenos(res_inicial,res_rect,res_curv,w_corr,os.path.join(dir_salida,nombre_fig))

        for nombre_caso,r_base,r_fino in [
            ("Inicial",res_inicial,geom.evaluar_geometria(p_inicial,w_corr,prm.Nx_fino,prm.Nz_fino)),
            ("Rectos_Opt",res_rect,res_rect_fino),
            ("Curvos_Opt",res_curv,res_curv_fino)
        ]:
            p=r_base["params"]
            filas_csv.append([
                f"{w_corr*100:.1f}",nombre_caso,
                f"{p[0]*100:.2f}",f"{p[1]*100:.2f}",f"{p[2]*100:.2f}",f"{p[3]*100:.2f}",f"{p[4]*100:.2f}",
                f"{r_base['rms_e']:.5f}",f"{r_base['err_max_e']:.5f}",f"{r_base['ang_max']:.3f}",
                f"{r_fino['rms_e']:.5f}",f"{r_fino['err_max_e']:.5f}",f"{r_fino['ang_max']:.3f}"
            ])

    gfx.graficar_convergencia_objetivo(corridas_graf,os.path.join(dir_salida,"fig4_evolucion_objetivo.png"))
    gfx.graficar_costo_acceso(resumen_corredores,os.path.join(dir_salida,"fig5_costo_acceso_lateral.png"))

    #guardar tabla resumen en CSV
    ruta_res_csv=os.path.join(dir_salida,"resultados_optimizacion.csv")
    with open(ruta_res_csv,"w",newline="",encoding="utf-8") as f:
        w=csv.writer(f)
        w.writerow([
            "w_corr_cm","Caso","d_cm","b_izq_cm","b_der_cm","c_izq_cm","c_der_cm",
            "RMS_e_base","Max_e_base","Ang_max_base_deg","RMS_e_fino","Max_e_fino","Ang_max_fino_deg"
        ])
        w.writerows(filas_csv)

   #exportar plantillas a escala real 1:1 en PDF (inicial, recta y optimizada) y planilla de medicion
    caso_lab=resumen_corredores[0]
    gfx.exportar_plantilla_escala_1a1(
        caso_lab["inicial"]["params"],caso_lab["w_corr"],
        "Diseno Inicial (Curvo Suave)",os.path.join(dir_salida,"plantilla_1a1_inicial.pdf")
    )
    gfx.exportar_plantilla_escala_1a1(
        caso_lab["recto"]["params"],caso_lab["w_corr"],
        "Electrodos Rectos Optimizados",os.path.join(dir_salida,"plantilla_1a1_recta.pdf")
    )
    gfx.exportar_plantilla_escala_1a1(
        caso_lab["curvo"]["params"],caso_lab["w_corr"],
        "Electrodos Curvos Optimizados",os.path.join(dir_salida,"plantilla_1a1_optimizada.pdf")
    )
    gfx.exportar_puntos_medicion(
        caso_lab["inicial"],caso_lab["recto"],caso_lab["curvo"],
        os.path.join(dir_salida,"puntos_medicion_lab.csv")
    )
    print("\nArchivos generados correctamente en la carpeta:",dir_salida)

if __name__=="__main__":
    ejecutar_proyecto()