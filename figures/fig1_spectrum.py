# Fig. 1: Reissner-Nordstrom baseline spectrum vs q = Q/M (grav l=2, scalar l=2,3).
import os; HERE=os.path.dirname(os.path.abspath(__file__)); DATA=os.path.join(HERE,'..','data')
import csv, numpy as np, matplotlib as mpl; mpl.use('Agg'); import matplotlib.pyplot as plt
mpl.rcParams.update({'font.size':11,'font.family':'serif','mathtext.fontset':'cm','axes.linewidth':0.8,
 'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'legend.frameon':False,'figure.dpi':150})
W={'b':'#0072B2','o':'#D55E00','g':'#009E73'}
S={}
for r in list(csv.reader(open(os.path.join(DATA,'baseline','rn_spectrum_q.csv'))))[1:]:
    S.setdefault(r[0],[]).append((float(r[3]),float(r[4])+1j*float(r[5])))
lab={'grav_l2':r'gravitational $\ell=2$','scal_l2':r'scalar $\ell=2$','scal_l3':r'scalar $\ell=3$'}
col={'grav_l2':W['b'],'scal_l2':W['o'],'scal_l3':W['g']}; mk={'grav_l2':'o','scal_l2':'s','scal_l3':'^'}
fig,axs=plt.subplots(1,2,figsize=(7.0,2.8))
for k in ['grav_l2','scal_l2','scal_l3']:
    qq_=np.array([a for a,_ in S[k]]); w=np.array([b for _,b in S[k]])
    axs[0].plot(qq_,w.real,'-',marker=mk[k],color=col[k],ms=4,mfc='white',mew=1.1,lw=1.1,label=lab[k])
    axs[1].plot(qq_,-w.imag,'-',marker=mk[k],color=col[k],ms=4,mfc='white',mew=1.1,lw=1.1)
axs[0].set_ylabel(r'${\rm Re}\,(M\omega_{0})$'); axs[1].set_ylabel(r'$-{\rm Im}\,(M\omega_{0})$')
for a,t in zip(axs,['(a)','(b)']):
    a.set_xlabel(r'$q=Q/M$'); a.set_xlim(0,0.82); a.grid(alpha=0.25,lw=0.5); a.text(0.03,0.93,t,transform=a.transAxes,fontweight='bold')
fig.legend(loc='upper center',ncol=3,fontsize=9,bbox_to_anchor=(0.5,1.02))
fig.tight_layout(rect=(0,0,1,0.92)); fig.savefig('fig1_spectrum.pdf',bbox_inches='tight'); fig.savefig('fig1_spectrum.png',dpi=200,bbox_inches='tight')
