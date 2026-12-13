# O(a^0) C-tensor components of the radiative pseudoscalar on slow Kerr (normalisation check).
import sympy as sp, itertools
t,r,th,ph=sp.symbols('t r theta phi'); M,w,a=sp.symbols('M omega a'); X=[t,r,th,ph]
R=sp.Function('R')(r); f=1-2*M/r
g=sp.zeros(4); g[0,0]=-f; g[1,1]=1/f; g[2,2]=r**2; g[3,3]=r**2*sp.sin(th)**2
g[0,3]=g[3,0]=-2*M*a*sp.sin(th)**2/r
def tr1(e): # truncate to O(a)
    e=sp.expand(e); return e.subs(a,0)+a*sp.diff(e,a).subs(a,0)
g0=g.subs(a,0); gi0=g0.inv(); h=(g-g0)/a
gi=(gi0-a*gi0*h*gi0).applyfunc(sp.simplify)
Gam=[[[tr1(sum(gi[i,d]*(sp.diff(g[d,j],X[k])+sp.diff(g[d,k],X[j])-sp.diff(g[j,k],X[d])) for d in range(4))/2) for k in range(4)] for j in range(4)] for i in range(4)]
print('Gamma done',flush=True)
# Riemann R^i_{jkl}
def Riem(i,j,k,l):
    e=sp.diff(Gam[i][j][l],X[k])-sp.diff(Gam[i][j][k],X[l])+sum(Gam[i][k][m]*Gam[m][j][l]-Gam[i][l][m]*Gam[m][j][k] for m in range(4))
    return tr1(e)
Rm={}
for i,j,k,l in itertools.product(range(4),repeat=4):
    if k<l: Rm[(i,j,k,l)]=Riem(i,j,k,l); Rm[(i,j,l,k)]=-Rm[(i,j,k,l)]
    elif k==l: Rm[(i,j,k,l)]=0
print('Riemann done',flush=True)
# R^{ij}_{kl} = g^{jm} R^i_{mkl}
Rud={}
for i,j,k,l in itertools.product(range(4),repeat=4):
    Rud[(i,j,k,l)]=tr1(sum(gi[j,m]*Rm[(i,m,k,l)] for m in range(4)))
detg=tr1(g.det()); sq=sp.sqrt(-detg.subs(a,0))  # det has no O(a) term? check
print('det O(a):',sp.simplify(sp.diff(sp.expand(g.det()),a).subs(a,0)))
def eps(i,j,k,l): return sp.LeviCivita(i,j,k,l)*(-1)/sq   # eps^{trthph} = -1/sqrt(-g)
P=(3*sp.cos(th)**2-1)/2; th_=R*P*sp.exp(-sp.I*w*t)
v=[sp.diff(th_,x) for x in X]
vcd=[[tr1(sp.diff(v[d],X[c])-sum(Gam[m][c][d]*v[m] for m in range(4))) for d in range(4)] for c in range(4)]
def dualR(d,A,b,c): # *R^{dAbc} = 1/2 eps^{bcef} R^{dA}_{ef}
    return sum(eps(b,c,e,f_)*Rud[(d,A,e,f_)] for e in range(4) for f_ in range(4) if len({b,c,e,f_})==4)/2
def Cup(mu,nu):
    s=0
    for c in range(4):
        for d in range(4):
            s+=vcd[c][d]*(dualR(d,mu,nu,c)+dualR(d,nu,mu,c))/2
    return tr1(s)
import pickle; Cs={k:sp.simplify(Cup(*k).subs(a,0)/sp.exp(-sp.I*w*t)) for k in [(0,3),(1,3),(2,3)]}; pickle.dump(Cs,open("C0.pkl","wb")); print(Cs); raise SystemExit
Ctth_low=tr1(sum(g[0,m]*g[2,n]*Cup(m,n) for m in range(4) for n in range(4)))
C1=sp.diff(Ctth_low,a).subs(a,0)/sp.exp(-sp.I*w*t)
print('C^{tphi} O(a^0):',sp.simplify(Ctph.subs(a,0)/sp.exp(-sp.I*w*t)))
# project O(a) C_{t theta} onto d_theta P3
P3=(5*sp.cos(th)**3-3*sp.cos(th))/2; dP3=sp.diff(P3,th)
num=sp.integrate(sp.expand(C1*dP3*sp.sin(th)),(th,0,sp.pi)); den=sp.integrate(dP3**2*sp.sin(th),(th,0,sp.pi))
proj=sp.simplify(num/den); print('proj C_tth (up, l=2->3):',sp.factor(proj))
l=2; Rp=sp.diff(R,r)
tau=6*sp.I*M*w*(2*M*r*Rp-2*M*R-l*r*R-r**2*Rp)/(r**5*(2*l+1))
print('tau_tth/proj =',sp.simplify(tau/proj))
