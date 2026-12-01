import numpy as np

#solver iterativo Red-Black SOR para la ecuacion de Laplace 2D en dominio rectangular
#con condiciones de Neumann homogeneas (flujo normal nulo) en los 4 bordes exteriores
#y potenciales prescritos en los nodos marcados por mascara_fijo
def resolver_laplace_rb_sor(Nx,Nz,dx,dz,mascara_fijo,u_init,tol=1e-8,max_iter=20000):
    u=u_init.copy()
    rx2=1.0/(dx*dx)
    rz2=1.0/(dz*dz)
    denom=2.0*(rx2+rz2)
    wx=rx2/denom
    wz=rz2/denom

    #factor de sobrerrelajacion optimo aproximado
    rho_j=0.5*(np.cos(np.pi/Nx)+np.cos(np.pi/Nz))
    omega=min(2.0/(1.0+np.sqrt(max(1e-6,1.0-rho_j**2))),1.93)

    ii,jj=np.meshgrid(np.arange(Nz),np.arange(Nx),indexing="ij")
    red=((ii+jj)%2==0)&(~mascara_fijo)
    black=((ii+jj)%2==1)&(~mascara_fijo)
    u_pad=np.empty((Nz+2,Nx+2),dtype=float)

    res_max=0.0
    for it in range(1,max_iter+1):
        #semipaso rojo
        u_pad[1:-1,1:-1]=u
        u_pad[0,1:-1]=u[0,:]
        u_pad[-1,1:-1]=u[-1,:]
        u_pad[1:-1,0]=u[:,0]
        u_pad[1:-1,-1]=u[:,-1]
        gs_red=wx*(u_pad[1:-1,2:]+u_pad[1:-1,:-2])+wz*(u_pad[2:,1:-1]+u_pad[:-2,1:-1])
        u[red]=(1.0-omega)*u[red]+omega*gs_red[red]

        #semipaso negro
        u_pad[1:-1,1:-1]=u
        u_pad[0,1:-1]=u[0,:]
        u_pad[-1,1:-1]=u[-1,:]
        u_pad[1:-1,0]=u[:,0]
        u_pad[1:-1,-1]=u[:,-1]
        gs_black=wx*(u_pad[1:-1,2:]+u_pad[1:-1,:-2])+wz*(u_pad[2:,1:-1]+u_pad[:-2,1:-1])
        u[black]=(1.0-omega)*u[black]+omega*gs_black[black]

        if it%20==0:
            u_pad[1:-1,1:-1]=u
            u_pad[0,1:-1]=u[0,:]
            u_pad[-1,1:-1]=u[-1,:]
            u_pad[1:-1,0]=u[:,0]
            u_pad[1:-1,-1]=u[:,-1]
            gs_all=wx*(u_pad[1:-1,2:]+u_pad[1:-1,:-2])+wz*(u_pad[2:,1:-1]+u_pad[:-2,1:-1])
            diff=np.abs(gs_all-u)
            diff[mascara_fijo]=0.0
            res_max=float(np.max(diff))
            if res_max<tol:
                return u,it,res_max

    return u,max_iter,res_max

#calculo del campo electrico adimensional e = -l_esc * grad_{x,z} u
def calcular_campo_adimensional(u,dx,dz,l_esc):
    ex=np.zeros_like(u)
    ez=np.zeros_like(u)
    ex[:,1:-1]=-l_esc*(u[:,2:]-u[:,:-2])/(2.0*dx)
    ex[:,0]=-l_esc*(u[:,1]-u[:,0])/dx
    ex[:,-1]=-l_esc*(u[:,-1]-u[:,-2])/dx

    ez[1:-1,:]=-l_esc*(u[2:,:]-u[:-2,:])/(2.0*dz)
    ez[0,:]=-l_esc*(u[1,:]-u[0,:])/dz
    ez[-1,:]=-l_esc*(u[-1,:]-u[-2,:])/dz
    return ex,ez

#punto 1 de la consigna: verificacion contra solucion analitica lineal entre bordes sup/inf
def verificar_solver_analitico(Lx,Lz,l_esc,Nx,Nz,tol=1e-10):
    dx=Lx/Nx
    dz=Lz/Nz
    x=(np.arange(Nx)+0.5)*dx-0.5*Lx
    z=(np.arange(Nz)+0.5)*dz-0.5*Lz
    X,Z=np.meshgrid(x,z)

    fijo=np.zeros((Nz,Nx),dtype=bool)
    fijo[0,:]=True
    fijo[-1,:]=True

    u0=np.zeros((Nz,Nx),dtype=float)
    u0[0,:]=0.5
    u0[-1,:]=-0.5

    u_num,it,res=resolver_laplace_rb_sor(Nx,Nz,dx,dz,fijo,u0,tol=tol)
    ex_num,ez_num=calcular_campo_adimensional(u_num,dx,dz,l_esc)

    dist_z=z[-1]-z[0]
    u_exact=-Z/dist_z
    ez_exact=l_esc/dist_z

    err_u_max=float(np.max(np.abs(u_num-u_exact)))
    err_ez_max=float(np.max(np.abs(ez_num[1:-1,:]-ez_exact)))
    err_ex_max=float(np.max(np.abs(ex_num)))

    return {
        "Nx":Nx,"Nz":Nz,"dx":dx,"dz":dz,"it":it,"res":res,
        "err_u_max":err_u_max,"err_ez_max":err_ez_max,"err_ex_max":err_ex_max,
        "ez_exact":ez_exact,"z":z,"u_num":u_num,"u_exact":u_exact
    }