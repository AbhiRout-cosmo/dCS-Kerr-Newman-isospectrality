# Fig. 5 (App. D3): numerical convergence of the continued-fraction overlap.
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import json, numpy as np, matplotlib as mpl; mpl.use('Agg'); import matplotlib.pyplot as plt
mpl.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm','axes.linewidth':0.8,
 'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'legend.frameon':False})
A=json.load(open(os.path.join(DATA,'convergence','fig7a.json')))
fig,ax=plt.subplots(1,2,figsize=(7.0,2.9))
a=ax[0]
for k,lab,c,m in [('grav',r'gravitational $\ell=2$','#0072B2','o'),('scal',r'scalar $\ell=2$','#D55E00','s')]:
    N=[x[0] for x in A[k]]; e=[x[1] for x in A[k]]; a.semilogy(N,e,m+'-',color=c,ms=4,mfc='white',lw=1.1,label=lab)
a.set_xlabel(r'truncation order $N$'); a.set_ylabel(r'$|M\omega(N)-M\omega(320)|$'); a.legend(fontsize=8); a.grid(alpha=0.25,lw=0.5)
a.text(0.03,0.06,'(a)',transform=a.transAxes,fontweight='bold')
b=ax[1]
for S,ls in [(60,'-'),(120,'--')]:
    d=json.load(open(os.path.join(DATA,'convergence',f'fig7_S{S}.json'))); ref={x[0]:x for x in d}[27]
    for (i,lab,c,m) in [(1,r'$\mathcal{C}_3$','#0072B2','o'),(3,r'$\mathcal{C}_1$','#D55E00','s')]:
        th=[x[0] for x in d if x[0]!=27]; dev=[abs(complex(x[i],x[i+1])-complex(ref[i],ref[i+1]))/abs(complex(ref[i],ref[i+1])) for x in d if x[0]!=27]
        b.semilogy(th,dev,m+ls,color=c,ms=3.5,mfc='white' if S==120 else c,lw=1.0,label=f'{lab}, $S={S}$')
b.axvline(13.4,color='#555',ls=':',lw=0.9); b.text(13.6,1e-8,r'$\theta_c$',fontsize=8)
b.axvline(np.degrees(0.47),color='#009E73',ls='-',lw=0.8,alpha=0.6); b.text(27.2,3e1,'working\nangle',fontsize=7,color='#009E73',ha='left')
b.set_xlabel(r'contour angle $\theta$ (deg)'); b.set_ylabel(r'$|\mathcal{C}(\theta)-\mathcal{C}(27^\circ)|/|\mathcal{C}(27^\circ)|$')
b.set_ylim(1e-9,1e3); b.set_xlim(13,33.5); b.legend(fontsize=7,loc='lower left',bbox_to_anchor=(0.03,0.02),ncol=1); b.grid(alpha=0.25,lw=0.5)
b.text(0.92,0.04,'(b)',transform=b.transAxes,fontweight='bold')
fig.tight_layout(pad=0.4); fig.savefig('figD_convergence.pdf',bbox_inches='tight'); fig.savefig('figD_convergence.png',dpi=170,bbox_inches='tight')
