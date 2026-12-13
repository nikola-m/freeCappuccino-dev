# A-priori test of the FS-DES trigger Pi on a converged channel dump (ca_dump.txt from CA_DUMP=1) and analytic free-shear profiles.
# Usage: python3 apriori_fsdes_trigger.py  (run from a directory that contains cmp/new_CA_SAS_k_omega_sst/ca_dump.txt, or edit the path)
import numpy as np
nu=1e-4
def Pi(y,Om,Lt,cr=0.1):
    g=np.gradient(Om,y); l=np.gradient(g,y)
    return Om*l/(g**2+(cr*Om/Lt)**2+1e-30)
# channel, converged SST field, column x=50
d=np.loadtxt('cmp/new_CA_SAS_k_omega_sst/ca_dump.txt')
x,y,xi,fk,lp,le,S,dw,k,w=d.T
m=np.abs(x-50)<0.3
yu,inv=np.unique(np.round(y[m],7),return_inverse=True)
avg=lambda a: np.bincount(inv,a[m])/np.bincount(inv)
S,k,w,dw=[avg(a) for a in (S,k,w,dw)]; y=yu
h=y<0.5; y,S,k,w,dw=y[h],S[h],k[h],w[h],dw[h]
Lt=np.sqrt(k)/(0.09**0.25*w); nut=k/w
P=Pi(y,S,Lt); fnu=np.tanh((nut/(10*nu))**2)
f=np.tanh(np.maximum(-P,0)**2)*fnu
print('channel: y+   Pi    nut/nu  f_Pi')
ut=0.0583
for i in list(range(0,len(y),3))+[len(y)-1]:
    print('  %8.1f %7.2f %7.1f %5.2f'%(y[i]*ut/nu,P[i],nut[i]/nu,f[i]))
print('  max f_Pi in channel: %.3f'%f.max())
# free shear flows (analytic, Lt = 0.3 delta as a typical value)
yy=np.linspace(-4,4,801)
for name,Om in (('mixing layer U=tanh y',1/np.cosh(yy)**2),('wake, Gaussian deficit',np.abs(yy)*np.exp(-yy**2/2))):
    P=Pi(yy,Om,0.3); f=np.tanh(np.maximum(-P,0)**2)
    act=yy[f>0.5]
    print('%-24s f_Pi>0.5 for y in [%.2f, %.2f]  (fraction of |y|<2: %.2f)'%(name,act.min(),act.max(),(f[np.abs(yy)<2]>0.5).mean()))
    for yv in (0,0.5,1,1.5,2,3):
        j=np.argmin(np.abs(yy-yv)); print('     y=%.1f  Pi=%8.2f  f=%.2f'%(yv,P[j],f[j]))
