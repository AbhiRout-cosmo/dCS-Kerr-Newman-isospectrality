# Resolution study of the continued fraction (Fig. 5, panel a). Writes fig7a.json (archived in data/convergence/).
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np, sympy as sp, json, sys
r,w,u,n=sp.symbols('r omega u n')
exec(open(os.path.join(HERE,'..','solvers','cf_gen.py')).read().split('def build_ops')[0])
# generic bands for scalar too, Schwarzschild 2M=1
from collections import defaultdict
def bands(Vexpr):
    rp,rm=sp.Integer(1),sp.Integer(0); f=(rs_-rp)*(rs_-rm)/rs_**2; fp=sp.diff(f,rs_); V=Vexpr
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
f=(rs_-1)/rs_
Vg=f*(6/rs_**2-3/rs_**3); Vs=f*(6/rs_**2+1/rs_**3)
def root(B,seed,N):
    x0,x1=seed,seed+1e-4*(1+1j)
    h=lambda om: hill_axial(B,om,N)
    f0,f1=h(x0),h(x1)
    for _ in range(150):
        if f1==f0: break
        x2=x1-f1*(x1-x0)/(f1-f0); x0,x1,f0,f1=x1,x2,f1,h(x2)
        if abs(x1-x0)<1e-14: break
    return x1/2
out={}
for name,V,seed in [('grav',Vg,2*(0.373672-0.088962j)),('scal',Vs,2*(0.483644-0.096759j))]:
    B=bands(V); ref=root(B,seed,320); Ns=[10,15,20,25,30,40,50,60,80,100,120,150,200]
    out[name]=[[N,abs(root(B,seed,N)-ref)] for N in Ns]; print(name,ref,out[name],flush=True)
json.dump(out,open('fig7a.json','w'))
