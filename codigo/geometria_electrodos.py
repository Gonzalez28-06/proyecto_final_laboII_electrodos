import numpy as np
import parametros as prm
import solver_laplace as slv

#curva central del electrodo superior z_sup(x) continua y C1 en x=0
def linea_central_sup(x,d,b_izq,b_der,c_izq,c_der):
    z=np.empty_like(x,dtype=float)
    izq=x<0.0
    z[izq]=0.5*d+c_izq*(x[izq]/b_izq)**2
    z[~izq]=0.5*d+c_der*(x[~izq]/b_der)**2
    return z

#validacion estricta de restricciones geometricas antes de rasterizar o resolver Laplace
def verificar_restricciones(params,w_corr):
    d,b_izq,b_der,c_izq,c_der=params
    semi=0.5*prm.ancho_trazo
    tol_geom=1e-9

    if b_izq<=0.02 or b_der<=0.02:
        return False
    if (-b_izq)<(prm.x_env_min-tol_geom) or b_der>(prm.x_env_max+tol_geom):
        return False

    xs=np.linspace(-b_izq,b_der,251)
    zs=linea_central_sup(xs,d,b_izq,b_der,c_izq,c_der)
    z_ext=zs+semi
    z_int=zs-semi

    #dentro de envolvente vertical y separacion minima entre electrodos
    if np.max(z_ext)>(prm.z_env_max+tol_geom):
        return False
    if np.min(z_int)<(0.5*prm.sep_min_electrodos-tol_geom):
        return False

    #prohibido colocar tinta conductora dentro de la region util central
    en_x_util=np.abs(xs)<=(0.5*prm.w_util+semi)
    if np.any(z_int[en_x_util]<(0.5*prm.h_util+prm.margen_seguridad-tol_geom)):
        return False

    #prohibido colocar tinta conductora dentro del corredor lateral derecho
    en_x_corr=xs>=(0.5*prm.w_util-semi)
    if np.any(z_int[en_x_corr]<(0.5*w_corr+prm.margen_seguridad-tol_geom)):
        return False

    return True

#evaluacion completa del problema directo para un candidato geometrico
def evaluar_geometria(params,w_corr,Nx,Nz,tol=None):
    if tol is None:
        tol=prm.tol_sor
    if not verificar_restricciones(params,w_corr):
        return {"valido":False,"J":1e9}

    d,b_izq,b_der,c_izq,c_der=params
    semi=0.5*prm.ancho_trazo
    dx=prm.Lx/Nx
    dz=prm.Lz/Nz
    x=(np.arange(Nx)+0.5)*dx-0.5*prm.Lx
    z=(np.arange(Nz)+0.5)*dz-0.5*prm.Lz
    X,Z=np.meshgrid(x,z)

    dentro_x=(X>=-b_izq)&(X<=b_der)
    z_sup=linea_central_sup(X,d,b_izq,b_der,c_izq,c_der)
    sup=dentro_x&(np.abs(Z-z_sup)<=semi)
    inf=dentro_x&(np.abs(Z+z_sup)<=semi)

    if np.sum(sup)==0 or np.sum(inf)==0 or np.any(sup&inf):
        return {"valido":False,"J":1e9}

    #inicializacion lineal aproximada para acelerar convergencia de SOR
    fijo=sup|inf
    u0=np.clip(-Z/max(d,0.05),-0.5,0.5)
    u0[sup]=-0.5
    u0[inf]=0.5

    u,it,res=slv.resolver_laplace_rb_sor(Nx,Nz,dx,dz,fijo,u0,tol=tol,max_iter=prm.max_iter_sor)
    ex,ez=slv.calcular_campo_adimensional(u,dx,dz,prm.l_esc)

    #evaluacion en puntos de control dentro de omega_util
    en_util=(np.abs(X)<=0.5*prm.w_util)&(np.abs(Z)<=0.5*prm.h_util)
    ex_u=ex[en_util]
    ez_u=ez[en_util]

    diff_ex=ex_u-0.0
    diff_ez=ez_u-prm.e0_obj
    err2=diff_ex**2+diff_ez**2

    J=float(np.mean(err2))
    rms_e=float(np.sqrt(J))
    err_max_e=float(np.max(np.sqrt(err2)))

    #desviacion angular respecto de +z en grados
    ang_deg=np.degrees(np.arctan2(np.abs(ex_u),np.maximum(1e-12,ez_u)))
    ang_max=float(np.max(ang_deg))
    ang_rms=float(np.sqrt(np.mean(ang_deg**2)))

    #area efectiva de tinta rasterizada [cm^2]
    area_tinta_cm2=float((np.sum(sup)+np.sum(inf))*dx*dz*1e4)

    return {
        "valido":True,"params":np.array(params,dtype=float),"w_corr":w_corr,
        "Nx":Nx,"Nz":Nz,"dx":dx,"dz":dz,"it":it,"res":res,
        "J":J,"rms_e":rms_e,"err_max_e":err_max_e,
        "ang_max":ang_max,"ang_rms":ang_rms,"area_tinta_cm2":area_tinta_cm2,
        "X":X,"Z":Z,"u":u,"ex":ex,"ez":ez,"sup":sup,"inf":inf,"en_util":en_util
    }