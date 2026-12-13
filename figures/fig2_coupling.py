# Fig. 2: radial profile of the coefficient functions p, q of D^(0)_{3->2}, Eq. (17).
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np, matplotlib as mpl; mpl.use('Agg'); import matplotlib.pyplot as plt
mpl.rcParams.update({'font.size':11,'font.family':'serif','mathtext.fontset':'cm','axes.linewidth':0.8,
 'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'legend.frameon':False})
M=1.0; w=0.37367169-0.08896231j            # l'=2 fundamental, M=1
r=np.linspace(2.0001,24,2000)
pref=-48*M*(r-2*M)/(7*r**7*(3*M+2*r)**2)   # per unit kappa*a*alpha  [Eq. (19)]
p=pref*(-84*M**3+156*M**2*r+3*M*w**2*r**4+47*M*r**2+3*w**2*r**5-136*r**3)
q=pref*(99*M**3*r-49*M**2*r**2-70*M*r**3+41*r**4)
fig,ax=plt.subplots(figsize=(4.1,3.1))
ax.semilogy(r,abs(p),'-',color='#0072B2',lw=1.6,label=r'$|p|$ ($R$ coefficient)')
ax.semilogy(r,abs(q),'--',color='#D55E00',lw=1.6,label=r"$|q|$ ($R'$ coefficient)")
ax.set_xlabel(r'$r/M$'); ax.set_ylabel(r'$|p|,\ |q|\ \ [\kappa a\alpha]$')
ax.set_xlim(2,24); ax.set_ylim(1e-5,0.5); ax.legend(fontsize=9,loc='upper right')
ax.grid(alpha=0.25,lw=0.5); fig.tight_layout(pad=0.5)
fig.savefig('fig2_coupling.pdf',bbox_inches='tight'); fig.savefig('fig2_coupling.png',dpi=200,bbox_inches='tight')
i=np.argmax(abs(p)); j=np.argmax(abs(q)); print('peak |p| %.3g at r=%.2f; peak |q| %.3g at r=%.2f; |p|,|q| at 24: %.2e %.2e'%(abs(p[i]),r[i],abs(q[j]),r[j],abs(p[-1]),abs(q[-1])))
