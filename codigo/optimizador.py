import numpy as np
import parametros as prm
import geometria_electrodos as geom

#busqueda por coordenadas con reduccion adaptativa de paso
#apropiada para objetivos escalonados por rasterizacion de electrodos en malla cartesiana
def busqueda_coordenadas(p_init,w_corr,activo_mask,Nx,Nz):
    p=np.array(p_init,dtype=float)
    lim_inf=np.array(prm.lim_inf,dtype=float)
    lim_sup=np.array(prm.lim_sup,dtype=float)
    escala=np.where((lim_sup-lim_inf)>0.0,lim_sup-lim_inf,1.0)

    mejor=geom.evaluar_geometria(p,w_corr,Nx,Nz)
    if not mejor["valido"]:
        raise ValueError(f"El punto inicial {p_init} viola las restricciones geometricas para w_corr={w_corr} m.")

    n_eval=1
    paso=prm.paso_init_opt
    historial=[(n_eval,mejor["J"],mejor["rms_e"],p.copy())]

    while paso>=prm.paso_min_opt and n_eval<prm.max_eval_opt:
        mejoro_ciclo=False
        for idx in range(len(p)):
            if not activo_mask[idx]:
                continue
            delta=paso*escala[idx]
            for signo in (1.0,-1.0):
                cand=p.copy()
                cand[idx]=np.clip(cand[idx]+signo*delta,lim_inf[idx],lim_sup[idx])
                if np.allclose(cand,p,atol=1e-12):
                    continue
                res=geom.evaluar_geometria(cand,w_corr,Nx,Nz)
                n_eval+=1
                if res["valido"] and res["J"]<(mejor["J"]-1e-12):
                    p=cand
                    mejor=res
                    mejoro_ciclo=True
                    historial.append((n_eval,mejor["J"],mejor["rms_e"],p.copy()))
                    break
        if not mejoro_ciclo:
            paso*=0.5

    return {
        "p_opt":p,"resultado":mejor,"historial":historial,
        "n_eval":n_eval,"paso_final":paso
    }