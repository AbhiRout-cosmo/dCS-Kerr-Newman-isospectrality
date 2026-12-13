# Schwarzschild three-term Leaver recurrence (Q = 0 limit of rn_bands.py).
import sympy as sp
r,w,u,n,L,s=sp.symbols('r omega u n L s')
f=1-1/r; fp=sp.diff(f,r)
V=f*(L/r**2+(1-s**2)/r**3)
# psi = P * phi,  P'/P = Lp
Lp=sp.I*w - sp.I*w/(r-1) + 2*sp.I*w/r
Lpp=sp.expand(Lp**2)+sp.diff(Lp,r)
A=f**2; B=2*f**2*Lp+f*fp; C=f**2*Lpp+f*fp*Lp+(w**2-V)
sub=lambda e: e.subs(r,1/(1-u))
# d/dr = (1-u)^2 d/du ; d2/dr2 = (1-u)^4 d2/du2 - 2(1-u)^3 d/du
p2=sp.cancel(sub(A)*(1-u)**4); p1=sp.cancel(sub(A)*(-2*(1-u)**3)+sub(B)*(1-u)**2); p0=sp.cancel(sub(C))
den=sp.lcm([sp.denom(sp.together(x)) for x in (p2,p1,p0)])
P2,P1,P0=[sp.factor(sp.cancel(x*den)) for x in (p2,p1,p0)]
print('den',sp.factor(den)); print('P2',P2); print('P1',sp.expand(P1)); print('P0',sp.expand(P0))
P2e,P1e,P0e=[sp.expand(x) for x in (P2,P1,P0)]
from collections import defaultdict
band=defaultdict(lambda:0)
# sum_m a_m [P2 m(m-1) u^{m-2} + P1 m u^{m-1} + P0 u^m] ; coefficient of u^{n}: a_{n-j} terms
for k,cf in enumerate(sp.Poly(P2e,u).all_coeffs()[::-1]): band[k-2]+=cf  # u^k * u^{m-2} -> m = n+2-k ; offset j = k-2
for k,cf in enumerate(sp.Poly(P1e,u).all_coeffs()[::-1]): band[k-1]+=cf
for k,cf in enumerate(sp.Poly(P0e,u).all_coeffs()[::-1]): band[k]+=cf
g=sp.gcd(sp.gcd(P2e,P1e),P0e); print('gcd',sp.factor(g))
Q2,Q1,Q0=[sp.factor(sp.cancel(x/g)) for x in (P2e,P1e,P0e)]
print('Q2',Q2); print('Q1',sp.factor(sp.collect(sp.expand(Q1),u))); print('Q0',sp.collect(sp.expand(Q0),u))
band=defaultdict(lambda:0)
for k,cf in enumerate(sp.Poly(sp.expand(Q2),u).all_coeffs()[::-1]): band[k-2]+=cf*(n-k+2)*(n-k+1)
for k,cf in enumerate(sp.Poly(sp.expand(Q1),u).all_coeffs()[::-1]): band[k-1]+=cf*(n-k+1)
for k,cf in enumerate(sp.Poly(sp.expand(Q0),u).all_coeffs()[::-1]): band[k]+=cf
# coefficient of u^n: Q2 term u^k * m(m-1) u^{m-2}: m=n-k+2 ; a_{m}=a_{n-(k-2)}: offset j=k-2
for j in sorted(band): print('j=',j,' c_j =',sp.factor(sp.expand(band[j])))
