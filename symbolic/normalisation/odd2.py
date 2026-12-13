# Axial anchor: odd-parity RW source from kappa(-2 alpha C) reproduces C_dCS Theta = 96 pi M f/r^5 Theta (fixes kappa = 8 pi).
import sympy as sp, numpy as np
t,r,th,ph=sp.symbols('t r theta phi'); M,w,eps_=sp.symbols('M omega epsilon'); X=[t,r,th,ph]
f=1-2*M/r; P=(3*sp.cos(th)**2-1)/2; S=sp.sin(th)*sp.diff(P,th); E=sp.exp(-sp.I*w*t)
h0,h1=sp.Function('h0')(r),sp.Function('h1')(r)
g0=sp.diag(-f,1/f,r**2,r**2*sp.sin(th)**2); h=sp.zeros(4); h[0,3]=h[3,0]=h0*S*E; h[1,3]=h[3,1]=h1*S*E
gi0=g0.inv(); 
def christ(gm,gim): return [[[sum(gim[i,d]*(sp.diff(gm[d,j],X[k])+sp.diff(gm[d,k],X[j])-sp.diff(gm[j,k],X[d])) for d in range(4))/2 for k in range(4)] for j in range(4)] for i in range(4)]
G0=christ(g0,gi0)
# linear Christoffel: dGam^i_jk = 1/2 g0^{id}(h_dj;k + h_dk;j - h_jk;d) via direct linearization
gi1=-gi0*h*gi0
dG_=[[[sp.expand(sum(gi0[i,d]*(sp.diff(h[d,j],X[k])+sp.diff(h[d,k],X[j])-sp.diff(h[j,k],X[d]))+gi1[i,d]*(sp.diff(g0[d,j],X[k])+sp.diff(g0[d,k],X[j])-sp.diff(g0[j,k],X[d])) for d in range(4))/2) for k in range(4)] for j in range(4)] for i in range(4)]
def dRic(b,c):
    s=0
    for a_ in range(4):
        s+=sp.diff(dG_[a_][b][c],X[a_])-sp.diff(dG_[a_][b][a_],X[c])
        for d in range(4):
            s+=G0[a_][a_][d]*dG_[d][b][c]-G0[d][a_][b]*dG_[a_][d][c]-G0[d][a_][c]*dG_[a_][b][d]
            s-=(G0[a_][c][d]*dG_[d][b][a_]-G0[d][c][b]*dG_[a_][d][a_]-G0[d][c][a_]*dG_[a_][b][d])
    return s
th1=sp.Rational(7,10); Mv=sp.Rational(1,2); wv=sp.Rational(7,10)+sp.I/5
Sq=sp.diff(S,th)-sp.cos(th)/sp.sin(th)*S
def rad(e,ang): return sp.expand((e/E/ang).subs({th:th1,M:Mv,w:wv,t:0}))
stp=rad(dRic(0,3),S); srp=rad(dRic(1,3),S); sqp=rad(dRic(2,3),Sq)
print('built',flush=True)
fv=1-2*Mv/r; l=2; VRW=fv*(l*(l+1)/r**2-6*Mv/r**3)
psi=fv*h1/r; L=sp.expand(fv*sp.diff(fv*sp.diff(psi,r),r)+(wv**2-VRW)*psi)
cols=[stp,srp,sqp,sp.diff(sqp,r),sp.diff(stp,r),sp.diff(srp,r)]
ds=[sp.Derivative(h0,r,k) if k else h0 for k in range(4)]+[sp.Derivative(h1,r,k) if k else h1 for k in range(4)]
syms=sp.symbols('a0:4 b0:4')
def num(e,vals,rv):
    e=e.subs({ds[i]:syms[i] for i in reversed(range(8))}) if False else e
    for i in reversed(range(8)): e=e.subs(ds[i],syms[i])
    return complex(sp.N(e.subs(dict(zip(syms,vals))).subs(r,rv)))
rng=np.random.default_rng(1)
for rv in [2.5,4.0,7.0]:
    rows=[];bs=[]
    for k in range(9):
        vals=[complex(x) for x in rng.normal(size=8)+1j*rng.normal(size=8)]
        rows.append([num(c,vals,rv) for c in cols]); bs.append(num(L,vals,rv))
    A=np.array(rows); b=np.array(bs); sol=np.linalg.lstsq(A,b,rcond=None)[0]
    print(rv,np.round(sol,9),'resid %.2e'%np.abs(A@sol-b).max(),flush=True)
# apply to AY source  dG = -16 pi alpha C  (alpha=1), R on-shell
Rr=sp.Function('R')(r); l=2
Rpp=sp.solve(sp.Eq(sp.diff(r**2*fv*sp.diff(Rr,r),r)/r**2+(wv**2/fv-l*(l+1)/r**2)*Rr,0),sp.diff(Rr,r,2))[0]
s_tp=-16*sp.pi*3*fv*Mv*(r*sp.diff(Rr,r)-Rr)/r**4
s_rp=-16*sp.pi*(-3*sp.I*wv*Mv*Rr/(fv*r**3))
src=[s_tp,s_rp,0,0,sp.diff(s_tp,r),sp.diff(s_rp,r)]
R0,R1=sp.symbols('R0 R1')
def onshell(e):
    e=sp.sympify(e).subs(sp.Derivative(Rr,(r,2)),Rpp).doit()
    e=e.subs(sp.Derivative(Rr,(r,2)),Rpp)
    return e.subs(sp.Derivative(Rr,r),R1).subs(Rr,R0)
for rv in [2.5,4.0,7.0]:
    rows=[];bs=[]
    for k in range(9):
        vals=[complex(x) for x in rng.normal(size=8)+1j*rng.normal(size=8)]
        rows.append([num(c,vals,rv) for c in cols]); bs.append(num(L,vals,rv))
    sol=np.linalg.lstsq(np.array(rows),np.array(bs),rcond=None)[0]
    for (a0,a1) in [(1.0,0.3),(0.2,-1.1)]:
        S_=sum(sol[i]*complex(sp.N(onshell(src[i]).subs({R0:a0,R1:a1,r:rv}))) for i in range(6) if src[i]!=0)
        exp_=complex(sp.N((-sp.I*wv*96*sp.pi*Mv*fv*R0/r**4).subs({R0:a0,r:rv})))
        print(rv,(a0,a1),'S_RW/expected =',np.round(S_/exp_,6))
