# Parses the printed N-down, N-up polynomials of App. C (data/appC_N_polynomials.tex) -> Npoly.pkl; checks l=3 against Eq. (17).
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../..', 'solvers'))
DATA=os.path.join(HERE, '../..', 'data')
import re, sympy as sp
def conv(s):
    s=re.sub(r'\\label\{[^}]*\}','',s); s=s.replace(r'\nonumber','').replace('\\\\','').replace('&','').replace(r'\;','').replace('=','')
    s=s.replace(r"R'","Q").replace(r'\ell','l').replace(r'\omega','w')
    s=re.sub(r'\^\{(\d+)\}',r'**\1',s)
    s=s.replace('R','P').replace('[4pt]','').replace(',','').replace('.','')
    s=re.sub(r'\s+','',s)
    s=re.sub(r'(?<=[0-9A-Za-z])(?=[A-Za-z])','*',s)
    s=re.sub(r'(?<=\*\*\d)(?=[A-Za-z])','*',s)
    return s
tex=open(os.path.join(DATA,'appC_N_polynomials.tex')).read()
a=tex.index(r'\mathcal{N}^{\downarrow}_{\ell}'+'\n =')
b=tex.index(r'\mathcal{N}^{\uparrow}_{\ell}'+'\n =')
c=tex.index(r'\end{align}',b)
dn=tex[a+len(r'\mathcal{N}^{\downarrow}_{\ell}'):b]; up=tex[b+len(r'\mathcal{N}^{\uparrow}_{\ell}'):c]
M,l,r,w,P,Q=sp.symbols('M l r omega R0 R1')
loc={'M':M,'l':l,'r':r,'w':w,'P':P,'Q':Q}
Ndn=sp.sympify(conv(dn),locals=loc); Nup=sp.sympify(conv(up),locals=loc)
import pickle; pickle.dump((Ndn,Nup),open('Npoly.pkl','wb'))
print(len(Ndn.args),len(Nup.args))
# sanity: l=3 down vs D032 bracket ratio
ref=(99*M**3*r*Q-84*M**3*P-49*M**2*r**2*Q+156*M**2*r*P+3*M*w**2*r**4*P-70*M*r**3*Q+47*M*r**2*P+3*w**2*r**5*P+41*r**4*Q-136*r**3*P)
D3=-24*M*(r-2*M)*Ndn.subs(l,3)/(r**7*2*7*(4*r+6*M)**2)
D032=-48*M*(r-2*M)/(7*r**7*(3*M+2*r)**2)*ref
print('l=3 check:',sp.simplify(D3-D032))
