# Referee-3 §6.3: defined test of the analytic superpotential reconstruction.
# Same construction as the Leaver overlap code (cf_corrected.run): psi_AS integrated inward along
# r* = e^{i th} s from s=+S with outgoing data (psi=1, dpsi/dr*=i w_AS), r(s) co-integrated.
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import newton
Mf=0.5; mu2=4; K=mu2*(mu2+2)
def test(rp,rm,th=0.47,S=60.0,Ng=30001,exact_start=True):
    Q2=rp*rm; q1=3*Mf+np.sqrt(9*Mf**2+4*Q2*mu2); wAS=-1j*K/(2*q1)
    f=lambda r:(r-rp)*(r-rm)/r**2
    Vax=lambda r:((r-rp)*(r-rm)/r**5)*(6*r+4*Q2/r-q1)
    Wan=lambda r:K/(2*q1)+q1*(r-rp)*(r-rm)/(r**3*(mu2*r+q1))
    A_=rp**2/(rp-rm); Bt=(rm**2/(rp-rm) if rm>0 else 0.0)
    rstar=lambda r:r+A_*np.log(r-rp)-(Bt*np.log(r-rm) if rm>0 else 0.0)
    e=np.exp(1j*th); rS=newton(lambda r:rstar(r)-e*S,e*S+0j,maxiter=400,tol=1e-14)
    ss=np.linspace(-S,S,Ng)
    sol=solve_ivp(lambda s,y:[e*y[1],e*(Vax(y[2])-wAS**2)*y[0],e*f(y[2])],[S,-S],[1.0+0j,(-Wan(rS) if exact_start else 1j*wAS),rS],
                  rtol=1e-11,atol=1e-14,dense_output=True,max_step=0.06)
    Y=sol.sol(ss); W=-Y[1]/Y[0]; Wa=Wan(Y[2])
    rel=np.abs(W-Wa)/np.abs(Wa)
    # also: does W_an reproduce V-? (pointwise along the contour, relative to |V-|+|w_AS^2|)
    r=Y[2]; h=1e-6
    dW=(Wan(r+h)-Wan(r-h))/(2*h)*f(r)
    Vm=Wa**2-dW+wAS**2; Vref=Vax(r)
    relV=np.abs(Vm-Vref)/(np.abs(Vref)+abs(wAS)**2)
    return dict(q=2*np.sqrt(Q2),wAS=wAS,max=rel.max(),med=np.median(rel),argmax_s=ss[np.argmax(rel)],
                minWan=np.abs(Wa).min(),maxV=relV.max())
for rp,rm in [(1,0),(6399/6400,1/6400),(1599/1600,1/1600),(399/400,1/400),(99/100,1/100),(19/20,1/20),(9/10,1/10)]:
    d=test(rp,rm)
    print("q=%.4f  w_AS=%.6fi  max_s |W_num-W_an|/|W_an| = %.1e (median %.1e, at s=%.1f; min|W_an|=%.2f)  V- reconstruction %.1e"%(
        d['q'],d['wAS'].imag,d['max'],d['med'],d['argmax_s'],d['minWan'],d['maxV']))
for th in (0.44,0.54):
    d=test(9/10,1/10,th=th,exact_start=False); print(" OLD start q=0.6 th=%.2f: max %.1e, region where >1e-12: s>%.2f"%(th,d["max"],0))
    d=test(9/10,1/10,th=th); print(" q=0.6 th=%.2f: max %.1e"%(th,d['max']))
