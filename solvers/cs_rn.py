# Complex-scaling (exterior) discretisation on the Reissner-Nordstrom backbone, 2M=1 (M=1/2).
# Polar gravitational-led potential V+_1 = W1^2 + f W1' + beta1 (closed form, Eq. Wcharged);
# scalar potential f(l(l+1)/r^2 + f'/r); backbone coupling D^(0) with (r-2M)->(r-r_+).
import numpy as np, sympy as sp, scipy.sparse as sps, scipy.sparse.linalg as spl
from scipy.integrate import solve_ivp
M=0.5; mu2=4; KL=mu2*(mu2+2)
r_,w_=sp.symbols('r omega')
class RN:
    def __init__(s,rp,rm):
        s.rp,s.rm=float(rp),float(rm); rp_,rm_=sp.nsimplify(rp),sp.nsimplify(rm)
        f=(r_-rp_)*(r_-rm_)/r_**2; Q2=rp_*rm_; q1=3*sp.Rational(1,2)+sp.sqrt(sp.Rational(9,4)+4*Q2*mu2)
        W=sp.Rational(KL)/(2*q1)+q1*(r_-rp_)*(r_-rm_)/(r_**3*(mu2*r_+q1)); beta=-(sp.Rational(KL)/(2*q1))**2
        Vp=sp.simplify(W**2+f*sp.diff(W,r_)+beta)
        s.Vp=sp.lambdify(r_,Vp,'numpy'); s.f=sp.lambdify(r_,f,'numpy')
        s.Vs={l:sp.lambdify(r_,f*(l*(l+1)/r_**2+sp.diff(f,r_)/r_),'numpy') for l in (1,3)}
        s.ops={}
        for l in (3,1):
            if l==3:
                Pref=-48*M*(r_-rp_)/(7*r_**7*(3*M+2*r_)**2)
                qR=Pref*(99*M**3*r_-49*M**2*r_**2-70*M*r_**3+41*r_**4)
                pR=Pref*(3*w_**2*r_**5+3*M*w_**2*r_**4-136*r_**3+47*M*r_**2+156*M**2*r_-84*M**3)
            else:
                Pref=-24*M*(r_-rp_)/(9*r_**7*(4*r_+6*M)**2)
                qR=Pref*(24*M**3*r_-344*M**2*r_**2-320*M*r_**3+96*r_**4)
                pR=Pref*(1056*M**3+516*M**2*r_+48*M*w_**2*r_**4-568*M*r_**2+48*w_**2*r_**5-96*r_**3)
            qc=qR/r_; pc=pR/r_-qR/r_**2; pa=pc-sp.diff(qc,r_)+qc*sp.diff(f,r_)/f; qf=sp.cancel(qc/f)
            L=lambda e: sp.lambdify((r_,w_),e,'numpy'); s.ops[l]=(L(pc),L(pa),L(qf))
        A=s.rp**2/(s.rp-s.rm); B=(s.rm**2/(s.rp-s.rm) if s.rm>0 else 0.0)
        s.rstar=lambda r: r+A*np.log(r-s.rp)-(B*np.log(r-s.rm) if s.rm>0 else 0)
class Grid:
    def __init__(g,bg,th,S,N):
        g.bg=bg; g.th,g.S,g.N=th,S,N; s=np.linspace(-S,S,N); g.s=s; g.h=s[1]-s[0]; e=np.exp(1j*th); g.e=e
        # outer end by Newton, then continue inward: d ln(r-r+)/ds = e^{i th} (r-r-)/r^2
        x=S+3+0j
        for _ in range(80):
            F=bg.rstar(x)-e*S; dF=1/bg.f(x); x=x-F/dF
        sol=solve_ivp(lambda t,y:[e*((bg.rp+np.exp(y[0]))-bg.rm)/(bg.rp+np.exp(y[0]))**2],[S,-S],[np.log(x-bg.rp)],
                      t_eval=s[::-1],rtol=1e-13,atol=1e-14)
        g.r=(bg.rp+np.exp(sol.y[0]))[::-1]
        o=np.ones(N); D1=sps.diags([-o[:-1],o[:-1]],[-1,1])/(2*g.h); D2=sps.diags([o[:-1],-2*o,o[:-1]],[-1,0,1])/g.h**2
        g.Ds=(D1/e).tocsc(); g.Lap=(D2/e**2).tocsc(); g.w=e*g.h
    def pair(g,a,b): return g.w*np.sum(a*b)
def cores(g,seed):
    bg=g.bg; A=(g.Lap-sps.diags(bg.Vp(g.r))).tocsc(); vals,vecs=spl.eigs(A,k=8,sigma=-seed**2)
    ww=np.sqrt(-vals); ww=np.where(ww.imag>0,-ww,ww); j=np.argmin(abs(ww-seed)); om=ww[j]; H=vecs[:,j]
    Nn=g.pair(H,H); out={'om':om}
    for l in (3,1):
        P,Pa,QF=bg.ops[l]
        Dh=(sps.diags(P(g.r,om))+sps.diags(QF(g.r,om))@g.Ds).tocsc(); Da=(sps.diags(Pa(g.r,om))-sps.diags(QF(g.r,om))@g.Ds).tocsc()
        G=(g.Lap+om**2*sps.eye(g.N)-sps.diags(bg.Vs[l](g.r))).tocsc(); Th=spl.spsolve(G,Da@H)
        out[l]=g.pair(H,Dh@Th)/(2*om*Nn)
        out['def%d'%l]=abs(g.pair(H,Dh@Th)-g.pair(Da@H,Th))/abs(g.pair(H,Dh@Th))
    out['tot']=168/(320*np.pi)*out[3]+72/(320*np.pi)*out[1]; return out
