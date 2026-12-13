# Six-term Leaver recurrence on the Reissner-Nordstrom backbone (App. D), 2M=1 with r_p + r_m = 1 kept symbolic.
# Usage: python rn_bands.py s   (pseudoscalar)   |   python rn_bands.py a   (gravitational-led axial, q_1 symbolic)
# Writes rn_<s|a>_bands.txt with c_j(n,omega), j=-1..4, as in data/recurrence/rn_recurrence.txt.
import sympy as sp, sys
from collections import defaultdict
r,w,u,n,L,rp,rm,q1=sp.symbols('r omega u n L r_p r_m q_1')
M=(rp+rm)/2; Q2=rp*rm
Dl=(r-rp)*(r-rm); Dp=sp.diff(Dl,r)
kp=(rp-rm)/(2*rp**2); A0=-sp.I*w/(2*kp); B0=sp.I*w*(1+1/(2*kp))
Lp=sp.I*w+A0/(r-rp)+B0/r; Lpp=Lp**2+sp.diff(Lp,r)
which=sys.argv[1] if len(sys.argv)>1 else 's'; assert which in ('s','a')
V = Dl/r**5*(L*r+2*M-2*Q2/r) if which=='s' else Dl/r**5*(L*r+4*Q2/r-q1)
# r^4 * ODE
c2=Dl**2; c1=2*Dl**2*Lp+Dl*Dp-2*Dl**2/r; c0=Dl**2*Lpp+(Dl*Dp-2*Dl**2/r)*Lp+r**4*(w**2-V)
# to u: d/dr=(1-u)^2/rp d/du, d2/dr2=(1-u)^4/rp^2 d2 - 2(1-u)^3/rp^2 d
sb=lambda e: sp.together(e.subs(r,rp/(1-u)))
p2=sb(c2*(1-u)**4/rp**2); p1=sb(c2*(-2*(1-u)**3)/rp**2+c1*(1-u)**2/rp); p0=sb(c0)
nums=[]; dens=[]
for p in (p2,p1,p0):
    a,b=sp.fraction(p); nums.append(sp.expand(a)); dens.append(b)
D=sp.lcm(dens); P=[sp.expand(sp.cancel(nu*D/de)) for nu,de in zip(nums,dens)]
g=sp.gcd(sp.gcd(P[0],P[1]),P[2]); P=[sp.expand(sp.quo(x,g,u)) for x in P]
print('gcd',sp.factor(g),flush=True)
for k,x in zip(('P2','P1','P0'),P): print(k,'deg',sp.degree(x,u),flush=True)
band=defaultdict(lambda:0)
for sh,Pk,fac in [(-2,P[0],lambda k:(n-k+2)*(n-k+1)),(-1,P[1],lambda k:(n-k+1)),(0,P[2],lambda k:1)]:
    for k,cf in enumerate(sp.Poly(Pk,u).all_coeffs()[::-1]): band[k+sh]+=cf*fac(k)
import pickle; pickle.dump({'P':P,'band':dict(band)},open(f'rn_{which}.pkl','wb'))
with open(f'rn_{which}_bands.txt','w') as fo:
    for j in sorted(band):
        c=sp.expand(band[j])
        if c==0: continue
        fo.write(f'c_{j}(n,omega) = {c}\n')
print('written', f'rn_{which}_bands.txt', flush=True)
