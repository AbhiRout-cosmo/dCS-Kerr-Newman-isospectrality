# Complex-scaling (exterior) discretisation of the polar l'=2 <- scalar l=3 overlap, M=1, Q=0.
import numpy as np, sympy as sp, scipy.sparse as sps, scipy.sparse.linalg as spl
M=0.5
def rofrs_vec(rs):
    # r(r*) for Schwarzschild along the contour, continuation from large |s|
    out=np.zeros_like(rs); g=None
    order=np.argsort(-rs.real if np.isrealobj(rs) else -np.abs(rs)*np.sign(np.real(rs)+1e-300))
    return out
def build_r(s,th,mode="ode"):
    """r(s) on the rotated contour r*=e^{i th}s.  mode='newton_principal' reproduces the OLD
    implementation (principal-branch log; jumps sheet for s < -2 pi M/sin th).  mode='ode' continues
    analytically: Newton at the outer end, then dr/ds = e^{i th} f(r) integrated inward."""
    from scipy.integrate import solve_ivp
    rs=np.exp(1j*th)*s; rr=np.zeros_like(rs); g=s.max()+6+0j
    for k in np.argsort(-s):
        x=g
        for _ in range(60):
            F=x+2*M*np.log(x/(2*M)-1)-rs[k]; dF=1+2*M/(x-2*M); dx=F/dF; x=x-dx
            if abs(dx)<1e-15*abs(x): break
        rr[k]=x; g=x if abs(x-2*M)>1e-8 else 2*M+1e-6
    if mode=="newton_principal": return rr
    e=np.exp(1j*th)
    # integrate in log(r-2M) for accuracy near the horizon: d ln(r-2M)/ds = e/r
    def rhs(t,y): r=2*M+np.exp(y[0]); return [e/r]
    sol=solve_ivp(rhs,[s[-1],s[0]],[np.log(rr[-1]-2*M)],t_eval=s[::-1],rtol=1e-13,atol=1e-14)
    return (2*M+np.exp(sol.y[0]))[::-1]
f_=lambda r:1-2*M/r
Vz =lambda r:2*f_(r)/r**3*(4*3*r**3+3*4*M*r**2+9*2*M**2*r+9*M**3)/(2*r+3*M)**2
Vsc=lambda r,l:f_(r)*(l*(l+1)/r**2+2*M/r**3)
r_,w_=sp.symbols('r omega'); fs=1-2*M/r_
Pref=-48*M*(r_-2*M)/(7*r_**7*(3*M+2*r_)**2)
qR=Pref*(99*M**3*r_-49*M**2*r_**2-70*M*r_**3+41*r_**4)
pR=Pref*(3*w_**2*r_**5+3*M*w_**2*r_**4-136*r_**3+47*M*r_**2+156*M**2*r_-84*M**3)
qc=qR/r_; pc=pR/r_-qR/r_**2
pcadj=pc-sp.diff(qc,r_)+qc*sp.diff(fs,r_)/fs
qcf=sp.simplify(qc/fs)          # q/f, regular at horizon
L=lambda e: sp.lambdify((r_,w_),e,'numpy')
pc_,qc_,pcadj_,qcf_=L(pc),L(qc),L(pcadj),L(qcf)
NHNT=168/(320*np.pi)
class Grid:
    def __init__(s_,th,S,N,order=2,mode='ode'):
        s_.th,s_.S,s_.N=th,S,N
        s=np.linspace(-S,S,N); h=s[1]-s[0]; s_.s,s_.h=s,h; s_.r=build_r(s,th,mode); s_.e=np.exp(1j*th)
        o=np.ones(N)
        if order==2:
            D1=sps.diags([-o[:-1],o[:-1]],[-1,1])/(2*h); D2=sps.diags([o[:-1],-2*o,o[:-1]],[-1,0,1])/h**2
        else:
            D1=sps.diags([o[:-2],-8*o[:-1],8*o[:-1],-o[:-2]],[-2,-1,1,2])/(12*h)
            D2=sps.diags([-o[:-2],16*o[:-1],-30*o,16*o[:-1],-o[:-2]],[-2,-1,0,1,2])/(12*h**2)
        s_.Ds=D1.tocsc()/s_.e                 # d/dr*  (r*=e^{i th} s)
        s_.Lap=(D2/s_.e**2).tocsc()
        s_.w=s_.e*h                           # uniform quadrature weight (unconjugated)
    def eig(s_,V,seed):
        A=(s_.Lap-sps.diags(V)).tocsc()
        vals,vecs=spl.eigs(A,k=8,sigma=-seed**2)
        ww=np.sqrt(-vals); ww=np.where(ww.imag>0,-ww,ww); j=np.argmin(abs(ww-seed)); return ww[j],vecs[:,j]
    def pair(s_,a,b): return s_.w*np.sum(a*b)

# ---- l=1 -> 2 operator (eq. D012), same conventions ----
qR1=-24*M*(r_-2*M)/(9*r_**7*(4*r_+6*M)**2)*(24*M**3*r_-344*M**2*r_**2-320*M*r_**3+96*r_**4)
pR1=-24*M*(r_-2*M)/(9*r_**7*(4*r_+6*M)**2)*(1056*M**3+516*M**2*r_+48*M*w_**2*r_**4-568*M*r_**2+48*w_**2*r_**5-96*r_**3)
qc1=qR1/r_; pc1=pR1/r_-qR1/r_**2; pcadj1=pc1-sp.diff(qc1,r_)+qc1*sp.diff(fs,r_)/fs
OPS={3:(pc_,pcadj_,qcf_,168/(320*np.pi)),1:(L(pc1),L(pcadj1),L(sp.simplify(qc1/fs)),72/(320*np.pi))}
def ops(G,om,l):
    P,Pa,QF,Rw=OPS[l]; r=G.r
    Dh=(sps.diags(P(r,om))+sps.diags(QF(r,om))@G.Ds).tocsc()
    Da=(sps.diags(Pa(r,om))-sps.diags(QF(r,om))@G.Ds).tocsc()
    return Dh,Da,Rw
def cores(G,mask=False,adj='analytic'):
    om,H=G.eig(Vz(G.r),w0s); Nn=G.pair(H,H); out={}
    for l in (3,1):
        Dh,Da,Rw=ops(G,om,l); Dsrc=Da if adj=='analytic' else Dh.T.tocsc()
        A=(G.Lap+om**2*sps.eye(G.N)-sps.diags(Vsc(G.r,l))).tocsc()
        Th=spl.spsolve(A,Dsrc@H); integ=H*(Dh@Th)
        if mask: integ[np.abs(H)<1e-4*np.abs(H).max()]=0
        out[l]=G.w*np.sum(integ)/(2*om*Nn)
        out['defect%d'%l]=abs(G.pair(H,Dh@Th)-G.pair(Da@H,Th))/abs(G.pair(H,Dh@Th))
    out['om']=om; out['tot']=OPS[3][3]*out[3]+OPS[1][3]*out[1]; return out,H
w0s=0.7473433688-0.1779246314j
LEAV={3:-0.82951-0.43394j,1:0.47616+0.19492j}
LEAVTOT=OPS[3][3]*LEAV[3]+OPS[1][3]*LEAV[1]
