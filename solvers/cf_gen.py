# Leaver continued-fraction solver on the RN backbone (2M=1) and overlap core C_l (App. D, E).
# run(rp, rm, seed_Mw, theta, S, Ng, Nlv, Wmode, lT) -> (omega0 [solver units], C_lT).
# Polar eigenfunction obtained from the gravitational-led axial one by intertwining (superpotential W).
import numpy as np, sympy as sp, time, sys
from scipy.integrate import solve_ivp
from scipy.optimize import newton
from scipy.linalg import solve_banded
from collections import defaultdict
rs_,w_,u_,n_=sp.symbols('r omega u n'); Msy=sp.Rational(1,2); nZ=2; lT=3; Mf=0.5

def bands_axial(rp,rm):
    rp,rm=sp.Rational(rp),sp.Rational(rm); f=(rs_-rp)*(rs_-rm)/rs_**2; fp=sp.diff(f,rs_)
    Q2=rp*rm; Delta=(rs_-rp)*(rs_-rm); disc=sp.sqrt(9*Msy**2+4*Q2*(2*nZ)); q=3*Msy+disc
    V=(Delta/rs_**5)*((2*nZ+2)*rs_+4*Q2/rs_-q)
    kp=(rp-rm)/(2*rp**2); A0=-sp.I*w_/(2*kp); B0=sp.I*w_*(1+1/(2*kp))
    Lp=sp.I*w_+A0/(rs_-rp)+B0/rs_; Lpp=sp.expand(Lp**2)+sp.diff(Lp,rs_)
    A=f**2; Bc=2*f**2*Lp+f*fp; C=f**2*Lpp+f*fp*Lp+(w_**2-V)
    sub=lambda e: e.subs(rs_,rp/(1-u_))
    p2=sp.cancel(sub(A)*(1-u_)**4); p1=sp.cancel(sub(A)*(-2*(1-u_)**3)+sub(Bc)*rp*(1-u_)**2); p0=sp.cancel(sub(C)*rp**2)
    den=sp.lcm([sp.denom(sp.together(p)) for p in (p2,p1,p0)]); P2,P1,P0=sp.expand(p2*den),sp.expand(p1*den),sp.expand(p0*den)
    band=defaultdict(lambda:sp.S(0))
    for k,c in enumerate(sp.Poly(P2,u_).all_coeffs()[::-1]): band[k-2]+=c*n_*(n_-1)
    for k,c in enumerate(sp.Poly(P1,u_).all_coeffs()[::-1]): band[k-1]+=c*n_
    for k,c in enumerate(sp.Poly(P0,u_).all_coeffs()[::-1]): band[k]+=c
    return {int(o):sp.lambdify((n_,w_),sp.expand(band[o]),'numpy') for o in band if sp.expand(band[o])!=0}
def nullvec(B,om,N):
    offs=sorted(B); c=(offs[0]+offs[-1])//2; Mm=np.zeros((N,N),complex)
    for k in range(N):
        for o in offs:
            col=k+c-o
            if 0<=col<N: Mm[k,col]=B[o](col,om)
    U,s,Vh=np.linalg.svd(Mm); return Vh[-1].conj()
def hill_axial(B,om,N=240):
    offs=sorted(B); c=(offs[0]+offs[-1])//2; Mm=np.zeros((N,N),complex)
    for k in range(N):
        for o in offs:
            col=k+c-o
            if 0<=col<N: Mm[k,col]=B[o](col,om)
    s=np.max(np.abs(Mm),axis=1); s[s==0]=1; Mm=Mm/s[:,None]; sg,ld=np.linalg.slogdet(Mm); return sg*np.exp(ld)
def refine(B,seed):
    x0,x1=seed,seed+1e-4*(1+1j); f0,f1=hill_axial(B,x0),hill_axial(B,x1)
    for _ in range(120):
        if f1==f0: break
        x2=x1-f1*(x1-x0)/(f1-f0); x0,x1,f0,f1=x1,x2,f1,hill_axial(B,x2)
        if abs(x1-x0)<1e-13: break
    return x1
def build_ops(rpn,rmn,lT=3):
    r=rs_; w=w_; Mn=Mf
    if lT==3:
        Pref=-48*Mn*(r-rpn)/(7*r**7*(3*Mn+2*r)**2)
        PRp=41*r**4-70*Mn*r**3-49*Mn**2*r**2+99*Mn**3*r
        PR =3*w**2*r**5+3*Mn*w**2*r**4-136*r**3+47*Mn*r**2+156*Mn**2*r-84*Mn**3
    else:
        Pref=-24*Mn*(r-rpn)/(9*r**7*(4*r+6*Mn)**2)
        PRp=24*Mn**3*r-344*Mn**2*r**2-320*Mn*r**3+96*r**4
        PR =1056*Mn**3+516*Mn**2*r+48*Mn*w**2*r**4-568*Mn*r**2+48*w**2*r**5-96*r**3
    qR=Pref*PRp; pR=Pref*PR; f=(r-rpn)*(r-rmn)/r**2
    qc=qR/r; pc=pR/r-qR/r**2; pcadj=pc-sp.diff(qc,r)+qc*sp.diff(f,r)/f
    L=lambda e: sp.lambdify((r,w),e,'numpy'); return L(pc),L(qc),L(pcadj)

def run(rp,rm,w0Mw,theta=0.47,S=60,Ng=30001,Nlv=200,rtol=1e-12,atol=1e-15,Wmode='numeric_old',lT=3):
    """Wmode: 'numeric_old' (psi_AS from s=S with dpsi/dr*=i w_AS psi: the published construction),
    'numeric_exact' (same, start data dpsi/dr* = -W_an psi), 'analytic' (closed-form W of eq. Wcharged)."""
    rp,rm=sp.Rational(rp),sp.Rational(rm); rpn=float(rp); rmn=float(rm)
    B=bands_axial(rp,rm); w0=refine(B,2*w0Mw)
    Q2=rpn*rmn; mu2=4; K=mu2*(mu2+2); q=3*Mf+np.sqrt(9*Mf**2+4*Q2*mu2); wAS=-1j*K/(2*q)
    pc_,qc_,pcadj_=build_ops(rpn,rmn,lT)
    def f(r): return (r-rpn)*(r-rmn)/r**2
    def Vax(r): return ((r-rpn)*(r-rmn)/r**5)*((2*nZ+2)*r+4*Q2/r-q)
    def VT(r):
        ff=f(r); fp=((r-rpn)+(r-rmn))/r**2-2*(r-rpn)*(r-rmn)/r**3; return ff*(lT*(lT+1)/r**2+fp/r)
    Wan=lambda r: K/(2*q)+q*(r-rpn)*(r-rmn)/(r**3*(mu2*r+q))
    A_=rpn**2/(rpn-rmn); Bt=(rmn**2/(rpn-rmn) if rmn>0 else 0.0)
    def rstar(r): return r+A_*np.log(r-rpn)-(Bt*np.log(r-rmn) if rmn>0 else 0.0)
    def r_of(rs,g): return newton(lambda r:rstar(r)-rs,g,maxiter=400,tol=1e-14)
    kp=(rpn-rmn)/(2*rpn**2); r0=r_of(0j,1.28); a=nullvec(B,w0,Nlv)
    def Pf(r): return np.exp(1j*w0*r)*(r-rpn)**(-1j*w0/(2*kp))*r**(1j*w0*(1+1/(2*kp)))
    def Hm_dr(r):
        uu=(r-rpn)/r; N=len(a); g=np.dot(a,uu**np.arange(N)); dg=np.dot(a[1:]*np.arange(1,N),uu**np.arange(0,N-1))
        P=Pf(r); dP=P*(1j*w0-1j*w0/(2*kp)/(r-rpn)+1j*w0*(1+1/(2*kp))/r); return P*g,dP*g+P*dg*(rpn/r**2)
    Hm0,dHm0=Hm_dr(r0); Phim0=f(r0)*dHm0
    eth=np.exp(1j*theta); ss=np.linspace(-S,S,Ng); h=ss[1]-ss[0]
    def rhsA(s,y): H,Ph,r=y; return [eth*Ph, eth*(Vax(r)-w0**2)*H, eth*f(r)]
    Ho=solve_ivp(rhsA,[0,S],[Hm0,Phim0,r0],rtol=rtol,atol=atol,dense_output=True,max_step=0.05)
    Hi=solve_ivp(rhsA,[0,-S],[Hm0,Phim0,r0],rtol=rtol,atol=atol,dense_output=True,max_step=0.05)
    HA=np.array([(Ho if s>=0 else Hi).sol(s) for s in ss]); Hm,Phim,rs=HA[:,0],HA[:,1],HA[:,2]
    if Wmode=='analytic': W=Wan(rs)
    else:
        rSp_r=r_of(eth*S,eth*S+0j); P0=1j*wAS if Wmode=='numeric_old' else -Wan(rSp_r)
        def rhsAS(s,y): p,P,r=y; return [eth*P, eth*(Vax(r)-wAS**2)*p, eth*f(r)]
        solAS=solve_ivp(rhsAS,[S,-S],[1.0+0j,P0,rSp_r],rtol=1e-11,atol=1e-14,dense_output=True,max_step=0.06)
        PS=np.array([solAS.sol(s) for s in ss]); W=-PS[:,1]/PS[:,0]
    Hp=Phim+W*Hm; dHpdr=((W**2+wAS**2-w0**2)*Hm+W*Phim)/f(rs)
    mskN=np.abs(Hp)>1e-4*np.max(np.abs(Hp)); Hp2=Hp**2; Hp2[~mskN]=0; Nplus=eth*np.trapezoid(Hp2,ss)
    Vt=VT(rs); off=np.ones(Ng-1)/h**2
    def greens(src):
        diag=-2/h**2-eth**2*(Vt-w0**2)
        ab=np.zeros((3,Ng),complex); ab[0,1:]=off; ab[1,:]=diag; ab[2,:-1]=off; b=eth**2*src.copy()
        ab[1,0]=1;ab[0,1]=0;b[0]=0; ab[1,-1]=1;ab[2,-2]=0;b[-1]=0
        th=solve_banded((1,1),ab,b); dth=(np.gradient(th,h)/eth)/f(rs); return th,dth
    Dcd=lambda g,dg: pcadj_(rs,w0)*g-qc_(rs,w0)*dg
    Dc =lambda t,dt: pc_(rs,w0)*t+qc_(rs,w0)*dt
    Th,dTh=greens(Dcd(Hp,dHpdr)); integ=Hp*Dc(Th,dTh); integ[~mskN]=0
    return w0, +eth*np.trapezoid(integ,ss)/(2*w0*Nplus)
