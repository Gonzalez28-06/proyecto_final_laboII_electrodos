#parametros fisicos, geometricos y numericos del problema inverso de electrodos 2D
#todas las magnitudes fisicas estan expresadas en el Sistema Internacional (m, V, V/m)

#1. Dimensiones de la hoja conductora y propiedades del trazo (editables)
Lx=0.297              #ancho horizontal de la hoja [m] (ej. 0.46 o 0.297)
Lz=0.210              #alto vertical de la hoja [m] (ej. 0.305 o 0.210)
ancho_trazo=0.006     #ancho real del trazo de tinta conductora [m]
V0=10.0               #diferencia de potencial total entre electrodos [V]
l_esc=0.10            #longitud caracteristica de normalizacion [m]

#2. Region util central y corredor lateral derecho (editables)
w_util=0.10           #ancho horizontal de la region util central [m]
h_util=0.06           #alto vertical de la region util central [m]
w_corr_lista=[0.04,0.08] #dos anchos de corredor lateral a comparar [m]

#3. Margenes y envolvente calculados automaticamente segun Lx y Lz
margen_borde_x=0.04   #margen libre respecto a bordes izquierdo y derecho [m]
margen_borde_z=0.02   #margen libre respecto a bordes superior e inferior [m]
x_env_min=-0.5*Lx+margen_borde_x
x_env_max=0.5*Lx-margen_borde_x
z_env_max=0.5*Lz-margen_borde_z
sep_min_electrodos=0.02
margen_seguridad=0.002

#4. Campo objetivo adimensional: e_obj = (0, e0), donde e = (l_esc / V0) * E
e0_obj=0.75

#5. Cotas automaticas de los 5 parametros: [d, b_izq, b_der, c_izq, c_der] en [m]
d_max=2.0*(z_env_max-0.5*ancho_trazo)
b_max=x_env_max
c_max=min(0.045,0.35*z_env_max)
d_min_corr=max(h_util,max(w_corr_lista))+ancho_trazo+2.0*margen_seguridad

if d_max<=(d_min_corr+0.015) or b_max<=(0.5*w_util+0.02):
    raise ValueError(f"La hoja ({Lx*100:.1f}x{Lz*100:.1f} cm) es demasiado pequena para w_corr={max(w_corr_lista)*100:.1f} cm.")

lim_inf=[0.05,0.04,0.04,-c_max,-c_max]
lim_sup=[d_max,b_max,b_max,c_max,c_max]

#6. Puntos iniciales garantizados dentro de [d_min_corr, d_max] y la envolvente
d_base=max(d_min_corr+0.004,0.50*d_max)
d_1=min(d_max-0.010,d_base+0.15*(d_max-d_base))
d_2=min(d_max-0.006,d_base+0.55*(d_max-d_base))
d_3=min(d_max-0.012,d_base+0.05*(d_max-d_base))

c_0=min(0.25*c_max,0.45*(z_env_max-0.5*ancho_trazo-0.5*d_1))
c_1=min(0.20*c_max,0.5*(z_env_max-0.5*ancho_trazo-0.5*d_2))
c_2=min(0.10*c_max,0.5*(z_env_max-0.5*ancho_trazo-0.5*d_3))

inits_curvos=[
    [d_1,0.62*b_max,0.65*b_max,c_0,1.2*c_0],
    [d_2,0.75*b_max,0.72*b_max,c_1,-0.5*c_1],
    [d_3,0.52*b_max,0.78*b_max,-0.5*c_2,c_2]
]

inits_rectos=[
    [d_1,0.62*b_max,0.62*b_max,0.0,0.0],
    [d_2,0.52*b_max,0.72*b_max,0.0,0.0],
    [d_3,0.72*b_max,0.52*b_max,0.0,0.0]
]

#7. Discretizacion espacial automatica (paso objetivo 5 mm base y 2.5 mm fino)
dx_objetivo=0.005
Nx_base=max(40,int(round(Lx/dx_objetivo)))
Nz_base=max(30,int(round(Lz/dx_objetivo)))
Nx_fino=2*Nx_base
Nz_fino=2*Nz_base
tol_sor=1e-8
max_iter_sor=20000

#8. Parametros de busqueda por coordenadas
paso_init_opt=0.16
paso_min_opt=0.005
max_eval_opt=450

#9. Carpeta de salida
carpeta_salida="resultados"