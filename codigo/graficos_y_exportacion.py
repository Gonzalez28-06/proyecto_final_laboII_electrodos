import io
import os
import csv
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import parametros as prm
import geometria_electrodos as geom

#guarda figuras PNG en buffer de memoria antes de escribir a disco (evita bloqueo de OneDrive)
def guardar_figura(fig,ruta_salida,dpi=250):
    buf=io.BytesIO()
    fig.savefig(buf,format="png",dpi=dpi)
    plt.close(fig)
    with open(ruta_salida,"wb") as f:
        f.write(buf.getvalue())

#guarda plantillas PDF en buffer de memoria antes de escribir a disco
def guardar_pdf(fig,ruta_salida):
    buf=io.BytesIO()
    fig.savefig(buf,format="pdf")
    plt.close(fig)
    with open(ruta_salida,"wb") as f:
        f.write(buf.getvalue())

def dibujar_regiones_sobre_ejes(ax,w_corr):
    #region util central
    rect_util=patches.Rectangle(
        (-0.5*prm.w_util*100,-0.5*prm.h_util*100),
        prm.w_util*100,prm.h_util*100,
        linewidth=1.4,edgecolor="black",facecolor="none",linestyle="--",label="Region util"
    )
    ax.add_patch(rect_util)
    #corredor lateral derecho
    rect_corr=patches.Rectangle(
        (0.5*prm.w_util*100,-0.5*w_corr*100),
        (0.5*prm.Lx-0.5*prm.w_util)*100,w_corr*100,
        linewidth=1.2,edgecolor="darkgreen",facecolor="none",linestyle=":",label="Corredor acceso"
    )
    ax.add_patch(rect_corr)

def graficar_verificacion_analitica(ver_base,ver_fino,ruta_salida):
    fig,(ax1,ax2)=plt.subplots(1,2,figsize=(10.5,4.2),constrained_layout=True)
    z_cm=ver_base["z"]*100.0
    ix_mid=ver_base["Nx"]//2
    ax1.plot(z_cm,ver_base["u_exact"][:,ix_mid]*prm.V0,"k-",linewidth=1.8,label="Solucion analitica")
    ax1.plot(z_cm,ver_base["u_num"][:,ix_mid]*prm.V0,"ro",markersize=3.5,label="SOR numerico (malla base)")
    ax1.set_xlabel("Coordenada vertical z [cm]")
    ax1.set_ylabel("Potencial electrico phi [V]")
    ax1.set_title("Perfil lineal entre bordes fijos (x = 0)")
    ax1.grid(True,linestyle="--",alpha=0.5)
    ax1.legend()

    err_b=np.abs(ver_base["u_num"][:,ix_mid]-ver_base["u_exact"][:,ix_mid])*prm.V0
    z_f_cm=ver_fino["z"]*100.0
    err_f=np.abs(ver_fino["u_num"][:,ver_fino["Nx"]//2]-ver_fino["u_exact"][:,ver_fino["Nx"]//2])*prm.V0
    ax2.semilogy(z_cm,np.maximum(err_b,1e-16),label=f"Malla base ({ver_base['Nx']}x{ver_base['Nz']})")
    ax2.semilogy(z_f_cm,np.maximum(err_f,1e-16),label=f"Malla fina ({ver_fino['Nx']}x{ver_fino['Nz']})")
    ax2.set_xlabel("Coordenada vertical z [cm]")
    ax2.set_ylabel("Error absoluto |phi_num - phi_exact| [V]")
    ax2.set_title("Error numerico frente a referencia analitica")
    ax2.grid(True,which="both",linestyle="--",alpha=0.5)
    ax2.legend()

    guardar_figura(fig,ruta_salida,dpi=250)

def graficar_comparacion_disenos(res_ini,res_rect,res_curv,w_corr,ruta_salida):
    casos=[
        ("Geometria inicial",res_ini),
        ("Electrodos rectos opt.",res_rect),
        ("Electrodos curvos opt.",res_curv)
    ]
    fig,axes=plt.subplots(2,3,figsize=(13.2,7.0),constrained_layout=True)

    for col,(titulo,res) in enumerate(casos):
        X_cm=res["X"]*100.0
        Z_cm=res["Z"]*100.0
        phi=res["u"]*prm.V0

        #fila superior: mapa de potencial, equipotenciales y electrodos
        ax_top=axes[0,col]
        im=ax_top.pcolormesh(X_cm,Z_cm,phi,shading="auto",cmap="RdBu_r",vmin=-0.5*prm.V0,vmax=0.5*prm.V0)
        ax_top.contour(X_cm,Z_cm,phi,levels=np.linspace(-4.0,4.0,9),colors="gray",linewidths=0.6)
        ax_top.contour(X_cm,Z_cm,res["sup"].astype(float),levels=[0.5],colors="black",linewidths=1.5)
        ax_top.contour(X_cm,Z_cm,res["inf"].astype(float),levels=[0.5],colors="black",linewidths=1.5)
        dibujar_regiones_sobre_ejes(ax_top,w_corr)
        ax_top.set_title(f"{titulo}\nRMS_e = {res['rms_e']:.4f} | Ang_max = {res['ang_max']:.2f} deg")
        ax_top.set_xlabel("x [cm]")
        if col==0:
            ax_top.set_ylabel("z [cm]")
        ax_top.set_aspect("equal")

        #fila inferior: mapa de error local |e - e_obj| en toda la hoja con vectores
        ax_bot=axes[1,col]
        err_campo=np.sqrt((res["ex"]-0.0)**2+(res["ez"]-prm.e0_obj)**2)
        im_e=ax_bot.pcolormesh(X_cm,Z_cm,err_campo,shading="auto",cmap="viridis",vmin=0.0,vmax=0.25)
        step=5
        ax_bot.quiver(X_cm[::step,::step],Z_cm[::step,::step],
                      res["ex"][::step,::step],res["ez"][::step,::step],
                      color="white",alpha=0.65,scale=18)
        dibujar_regiones_sobre_ejes(ax_bot,w_corr)
        ax_bot.set_title(f"Error |e - e_obj| (Max util = {res['err_max_e']:.4f})")
        ax_bot.set_xlabel("x [cm]")
        if col==0:
            ax_bot.set_ylabel("z [cm]")
        ax_bot.set_aspect("equal")

    cbar1=fig.colorbar(im,ax=axes[0,:],shrink=0.85,pad=0.02)
    cbar1.set_label("Potencial phi [V]")
    cbar2=fig.colorbar(im_e,ax=axes[1,:],shrink=0.85,pad=0.02)
    cbar2.set_label("Error adimensional |e - e_obj|")

    fig.suptitle(f"Diseno inverso con corredor lateral w_corr = {w_corr*100:.1f} cm (e_obj = {prm.e0_obj})",fontsize=12)
    guardar_figura(fig,ruta_salida,dpi=250)

def graficar_convergencia_objetivo(corridas_por_corredor,ruta_salida):
    fig,axes=plt.subplots(1,len(corridas_por_corredor),figsize=(11.0,4.2),sharey=True,constrained_layout=True)
    if len(corridas_por_corredor)==1:
        axes=[axes]
    for ax,(w_corr,lista_corridas) in zip(axes,corridas_por_corredor):
        for idx,c in enumerate(lista_corridas):
            evs=[h[0] for h in c["historial"]]
            Js=[h[1] for h in c["historial"]]
            ax.step(evs,Js,where="post",linewidth=1.6,label=f"Inicializacion {idx+1}")
        ax.set_yscale("log")
        ax.set_xlabel("Evaluaciones del problema directo")
        ax.set_title(f"Corredor lateral w_corr = {w_corr*100:.1f} cm")
        ax.grid(True,which="both",linestyle="--",alpha=0.5)
        ax.legend()
    axes[0].set_ylabel("Funcion objetivo J (error cuadratico medio)")
    guardar_figura(fig,ruta_salida,dpi=250)

def graficar_costo_acceso(resumen_corredores,ruta_salida):
    etiquetas=[f"Corredor {r['w_corr']*100:.0f} cm" for r in resumen_corredores]
    rms_rect=[r["recto"]["rms_e"] for r in resumen_corredores]
    rms_curv=[r["curvo"]["rms_e"] for r in resumen_corredores]
    ang_rect=[r["recto"]["ang_max"] for r in resumen_corredores]
    ang_curv=[r["curvo"]["ang_max"] for r in resumen_corredores]

    x=np.arange(len(etiquetas))
    ancho=0.34
    fig,(ax1,ax2)=plt.subplots(1,2,figsize=(10.0,4.0),constrained_layout=True)

    ax1.bar(x-0.5*ancho,rms_rect,width=ancho,label="Rectos optimizados")
    ax1.bar(x+0.5*ancho,rms_curv,width=ancho,label="Curvos optimizados")
    ax1.set_xticks(x)
    ax1.set_xticklabels(etiquetas)
    ax1.set_ylabel("Error RMS adimensional en region util")
    ax1.set_title("Costo de acceso lateral en uniformidad")
    ax1.grid(True,axis="y",linestyle="--",alpha=0.5)
    ax1.legend()

    ax2.bar(x-0.5*ancho,ang_rect,width=ancho,label="Rectos optimizados")
    ax2.bar(x+0.5*ancho,ang_curv,width=ancho,label="Curvos optimizados")
    ax2.set_xticks(x)
    ax2.set_xticklabels(etiquetas)
    ax2.set_ylabel("Desviacion angular maxima [grados]")
    ax2.set_title("Costo de acceso lateral en direccion de campo")
    ax2.grid(True,axis="y",linestyle="--",alpha=0.5)
    ax2.legend()

    guardar_figura(fig,ruta_salida,dpi=250)

#exporta plantilla a escala real 1:1 en PDF con grilla cada 1 cm y subdivision cada 0.5 cm (5 mm)
def exportar_plantilla_escala_1a1(params,w_corr,titulo,ruta_pdf):
    d,b_izq,b_der,c_izq,c_der=params
    semi=0.5*prm.ancho_trazo
    Lx_cm=prm.Lx*100.0
    Lz_cm=prm.Lz*100.0

    fig=plt.figure(figsize=(prm.Lx/0.0254,prm.Lz/0.0254))
    ax=fig.add_axes([0.0,0.0,1.0,1.0])

    xticks=np.arange(-int(np.floor(0.5*Lx_cm)),int(np.floor(0.5*Lx_cm))+1,1)
    yticks=np.arange(-int(np.floor(0.5*Lz_cm)),int(np.floor(0.5*Lz_cm))+1,1)
    ax.set_xticks(xticks)
    ax.set_yticks(yticks)
    ax.set_xticks(np.arange(-np.floor(0.5*Lx_cm),np.floor(0.5*Lx_cm)+0.5,0.5),minor=True)
    ax.set_yticks(np.arange(-np.floor(0.5*Lz_cm),np.floor(0.5*Lz_cm)+0.5,0.5),minor=True)
    ax.set_xlim(-0.5*Lx_cm,0.5*Lx_cm)
    ax.set_ylim(-0.5*Lz_cm,0.5*Lz_cm)

    ax.grid(True,which="major",color="gray",linestyle="-",linewidth=0.6,alpha=0.65)
    ax.grid(True,which="minor",color="lightgray",linestyle=":",linewidth=0.45,alpha=0.65)

    ax.add_patch(patches.Rectangle((-0.5*Lx_cm,-0.5*Lz_cm),Lx_cm,Lz_cm,fill=False,edgecolor="black",linewidth=2.0))
    dibujar_regiones_sobre_ejes(ax,w_corr)

    xs=np.linspace(-b_izq,b_der,400)
    zs=geom.linea_central_sup(xs,d,b_izq,b_der,c_izq,c_der)
    ax.fill_between(xs*100.0,(zs-semi)*100.0,(zs+semi)*100.0,color="black",alpha=0.85)
    ax.fill_between(xs*100.0,(-zs-semi)*100.0,(-zs+semi)*100.0,color="black",alpha=0.85)

    ax.text(-0.5*Lx_cm+1.0,0.5*Lz_cm-1.5,
            f"{titulo} | Escala 1:1 ({Lx_cm:.1f} cm x {Lz_cm:.1f} cm) | Trazo={prm.ancho_trazo*100:.1f} cm | "
            f"d={d*100:.2f} cm, b_izq={b_izq*100:.2f} cm, b_der={b_der*100:.2f} cm, c_izq={c_izq*100:.2f} cm, c_der={c_der*100:.2f} cm",
            fontsize=9,bbox=dict(facecolor="white",alpha=0.85))
    guardar_pdf(fig,ruta_pdf)

#genera CSV con 33 puntos y valores simulados de los tres disenos (inicial, recta y optimizada)
def exportar_puntos_medicion(res_ini,res_rect,res_opt,ruta_csv):
    Lx_cm=prm.Lx*100.0
    Lz_cm=prm.Lz*100.0
    wu_cm=prm.w_util*100.0
    hu_cm=prm.h_util*100.0
    puntos=[]

    #15 puntos en region util (grilla 5x3)
    for x_cm in np.linspace(-0.4*wu_cm,0.4*wu_cm,5):
        for z_cm in np.linspace(-0.35*hu_cm,0.35*hu_cm,3):
            puntos.append(("region_util",round(float(x_cm),2),round(float(z_cm),2)))

    #6 puntos en el corredor lateral derecho
    x_corr_ini=0.5*wu_cm+1.5
    x_corr_fin=0.5*Lx_cm-2.0
    for x_cm in np.linspace(x_corr_ini,max(x_corr_ini+2.0,x_corr_fin),3):
        for z_cm in [-1.0,1.0]:
            puntos.append(("corredor_lateral",round(float(x_cm),2),round(float(z_cm),2)))

    #4 puntos exteriores de control (fuera de region util y corredor)
    z_ext=min(0.5*Lz_cm-2.5,0.5*hu_cm+1.5)
    x_ext_izq=max(-0.5*Lx_cm+3.0,-0.5*wu_cm-2.5)
    for x_cm,z_cm in [(x_ext_izq,0.0),(-0.4*wu_cm,z_ext),(0.0,z_ext),(0.4*wu_cm,-z_ext)]:
        puntos.append(("exterior_control",round(float(x_cm),2),round(float(z_cm),2)))

    #4 vecinos alrededor del centro (0,0) a +-0.5 cm para diferencias finitas
    for dx_cm,dz_cm in [(0.5,0.0),(-0.5,0.0),(0.0,0.5),(0.0,-0.5)]:
        puntos.append(("stencil_centro",dx_cm,dz_cm))

    #4 vecinos cerca de la boca del corredor (0.4*wu_cm, 0) a +-0.5 cm
    x_boca=round(float(0.4*wu_cm),2)
    for dx_cm,dz_cm in [(0.5,0.0),(-0.5,0.0),(0.0,0.5),(0.0,-0.5)]:
        puntos.append(("stencil_boca_corredor",round(x_boca+dx_cm,2),dz_cm))

    def interp_phi(res,x_m,z_m):
        ix=int(np.argmin(np.abs(res["X"][0,:]-x_m)))
        iz=int(np.argmin(np.abs(res["Z"][:,0]-z_m)))
        return float(res["u"][iz,ix]*prm.V0),float(res["ex"][iz,ix]*prm.V0/prm.l_esc),float(res["ez"][iz,ix]*prm.V0/prm.l_esc)

    with open(ruta_csv,"w",newline="",encoding="utf-8") as f:
        writer=csv.writer(f)
        writer.writerow([
            "id_punto","zona","x_cm","z_cm",
            "phi_sim_inicial_V","Ex_sim_inicial_Vm","Ez_sim_inicial_Vm",
            "phi_sim_recta_V","Ex_sim_recta_Vm","Ez_sim_recta_Vm",
            "phi_sim_opt_V","Ex_sim_opt_Vm","Ez_sim_opt_Vm",
            "phi_medido_inicial_V","phi_medido_opt_V"
        ])
        for idx,(zona,x_cm,z_cm) in enumerate(puntos,start=1):
            p_i,ex_i,ez_i=interp_phi(res_ini,x_cm/100.0,z_cm/100.0)
            p_r,ex_r,ez_r=interp_phi(res_rect,x_cm/100.0,z_cm/100.0)
            p_o,ex_o,ez_o=interp_phi(res_opt,x_cm/100.0,z_cm/100.0)
            writer.writerow([
                idx,zona,f"{x_cm:.2f}",f"{z_cm:.2f}",
                f"{p_i:.4f}",f"{ex_i:.3f}",f"{ez_i:.3f}",
                f"{p_r:.4f}",f"{ex_r:.3f}",f"{ez_r:.3f}",
                f"{p_o:.4f}",f"{ex_o:.3f}",f"{ez_o:.3f}",
                "",""
            ])