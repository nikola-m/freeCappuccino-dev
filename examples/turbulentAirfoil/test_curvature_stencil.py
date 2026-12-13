"""Offline accuracy test of the poor man's curvature stencil (curvature_sensor.f90) on stretched 2D meshes against an analytic laplacian;
shows the failure of the area-weighted average on high aspect ratio cells. Usage: python3 test_curvature_stencil.py"""
import numpy as np, sys
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'coupledPU'))
from mkcase import tanh_stretch
def run(n, st, aspect=1.0, wmode='A/d'):
    xn = tanh_stretch(n, st)*1.0; yn = tanh_stretch(n, st)/aspect   # node coordinates in [0,1] (x) and [0,1/aspect]
    xc = 0.5*(xn[1:]+xn[:-1]); yc = 0.5*(yn[1:]+yn[:-1]); dx = np.diff(xn); dy = np.diff(yn)
    L = yn[-1]
    f  = lambda y: np.exp(-((y-0.3*L)/(0.15*L))**2)
    f2 = lambda y: f(y)*(4*((y-0.3*L)/(0.15*L)**2)**2 - 2/(0.15*L)**2)
    g  = lambda x: np.cos(3*x); g2 = lambda x: -9*np.cos(3*x)
    U = lambda x,y: f(y)*g(x)
    lap = lambda x,y: f(y)*g2(x) + f2(y)*g(x)
    X,Y = np.meshgrid(xc,yc,indexing='ij'); DX,DY = np.meshgrid(dx,dy,indexing='ij')
    u = U(X,Y); ex = lap(X,Y)
    # pm stencil, faces: e,w,n,s ; areas dy (e,w) and dx (n,s) per unit depth
    def face(i,j,di,dj):
        ii,jj = i+di,j+dj
        if 0<=ii<n and 0<=jj<n:  # inner: linear interpolation at face centre
            xf = xn[i+1] if di==1 else xn[i]; yf = yn[j+1] if dj==1 else yn[j]
            pass
        return None
    out = np.zeros((n,n)); gg = np.zeros((n,n)); 
    # gradient (Green-Gauss, linear face interp) for gradient-of-gradient
    def gradGG(phi):
        gx = np.zeros((n,n)); gy = np.zeros((n,n))
        for i in range(n):
            for j in range(n):
                tot_x=0; tot_y=0
                for di,dj in ((1,0),(-1,0),(0,1),(0,-1)):
                    ii,jj=i+di,j+dj
                    xf = xn[i+1] if di==1 else (xn[i] if di==-1 else xc[i]); yf = yn[j+1] if dj==1 else (yn[j] if dj==-1 else yc[j])
                    if 0<=ii<n and 0<=jj<n:
                        d1 = np.hypot(xf-xc[i],yf-yc[j]); d2 = np.hypot(xf-xc[ii],yf-yc[jj]); w = d1/(d1+d2)
                        pf = phi[i,j]+(phi[ii,jj]-phi[i,j])*w
                    else:
                        pf = BC(phi,xf,yf)
                    A = dy[j] if di!=0 else dx[i]
                    tot_x += pf*A*di; tot_y += pf*A*dj
                gx[i,j]=tot_x/(dx[i]*dy[j]); gy[i,j]=tot_y/(dx[i]*dy[j])
        return gx,gy
    # boundary values exact only for u; for gradient fields use exact analytic gradients at the boundary
    ux = lambda x,y: -3*np.sin(3*x)*f(y)
    uy = lambda x,y: g(x)*f(y)*(-2*(y-0.3*L)/(0.15*L)**2)
    cur = {'u':U,'ux':ux,'uy':uy}
    def BC(phi,xf,yf):
        return cur[BC.name](xf,yf)
    BC.name='u'
    gx,gy = gradGG(u)
    # exact boundary gradient values to second differentiation: use computed gradients' boundary values from exact functions
    BC.name='ux'; gxx,_ = gradGG(gx)
    BC.name='uy'; _,gyy = gradGG(gy)
    gog = gxx+gyy
    # pm
    for i in range(n):
        for j in range(n):
            sw=0; sf=0; r=np.zeros(2); r2=0; ie=0
            for di,dj in ((1,0),(-1,0),(0,1),(0,-1)):
                ii,jj=i+di,j+dj
                xf = xn[i+1] if di==1 else (xn[i] if di==-1 else xc[i]); yf = yn[j+1] if dj==1 else (yn[j] if dj==-1 else yc[j])
                A = dy[j] if di!=0 else dx[i]
                rp = np.array([xf-xc[i],yf-yc[j]]); d1=np.linalg.norm(rp); w=A/d1 if wmode=='A/d' else A
                if 0<=ii<n and 0<=jj<n:
                    d2 = np.hypot(xf-xc[ii],yf-yc[jj]); wi=d1/(d1+d2); uf=u[i,j]+(u[ii,jj]-u[i,j])*wi; ie+=w*d1*d2
                else:
                    uf = U(xf,yf)
                sw+=w; sf+=w*uf; r+=w*rp; r2+=w*d1*d1
            r/=sw; cg = 0.5*(r2+ie)/(2*sw)
            avg = sf/sw - (gx[i,j]*r[0]+gy[i,j]*r[1])
            out[i,j] = -(u[i,j]-avg)/cg
    m = np.ones((n,n),bool); m[0,:]=m[-1,:]=m[:,0]=m[:,-1]=False   # exclude boundary cells
    sel = m & (np.abs(ex)>0.05*np.abs(ex[m]).max())
    for name,est in (('poor-man (weights %s)'%wmode,out),('gradient of gradient',gog)):
        r = est[sel]/ex[sel]
        print('  %-26s ratio to analytic: median %.3f  quartiles %.3f %.3f   max rel err %.2f'%(name,np.median(r),*np.percentile(r,[25,75]),np.abs(r-1).max()))
for n,st,asp,wm in ((64,2.0,1.0,'A/d'),(64,2.0,50.0,'A/d'),(64,2.0,50.0,'A')):
    print('n=%d stretch=%.1f aspect=%.0f'%(n,st,asp)); run(n,st,asp,wm)
