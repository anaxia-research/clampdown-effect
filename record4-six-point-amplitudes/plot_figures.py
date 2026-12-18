# Draws the six amplitude figures from the .dat files: python3 plot_figures.py <dat_dir> <out_dir>
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'axes.linewidth': 0.6, 'lines.linewidth': 1.1,
 'grid.color': '0.85', 'grid.linewidth': 0.5, 'legend.frameon': False, 'mathtext.fontset': 'cm'})
D=sys.argv[1]; O=sys.argv[2]
B,R,G,P,GR='#1f5fbf','#c0392b','#1e8449','#7d3c98','#d35400'
def rd(n): return np.genfromtxt(os.path.join(D,n+'.dat'),names=True)
def save(fig,n): fig.tight_layout(); fig.savefig(os.path.join(O,n+'.pdf')); plt.close(fig)
d=rd('line'); fig,ax=plt.subplots(figsize=(5.2,3.0))
ax.semilogx(d['x'],d['H'],'-',color=B,label=r'$H$'); ax.semilogx(d['x'],d['B'],'--',color=R,label=r'$B$')
ax.axhline(0,color='0.4',lw=0.6); ax.set_xlim(1e-3,1e3); ax.set_ylim(-7,8); ax.set_xlabel(r'$x$'); ax.set_ylabel(r'value at $(x,x,1)$'); ax.grid(True); ax.legend(loc='upper left'); save(fig,'line')
d=rd('slope'); fig,ax=plt.subplots(figsize=(5.2,2.9))
ax.plot(d['v'],d['k'],'-',color=B); ax.axhline(0.838,color=R,ls='--')
ax.text(0.02,0.842,r'certified lower bound $0.838$ on $K$',color=R)
ax.set_xlim(0,0.505); ax.set_ylim(0.8,1.02); ax.set_xlabel(r'$v$'); ax.set_ylabel(r'$-\partial_wH_0(v,1-v)$'); ax.grid(True); save(fig,'slope')
d=rd('scatter'); fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.loglog(d['e'],d['minusG'],'o',color=B,ms=1.0,mec='none',label='random points of the positive region')
x=np.array([1e-7,1e-2]); ax.loglog(x,x/10,'-',color=R,lw=1.4,label='Theorem C'); ax.loglog([1e-2,1e7],[1e-3,1e-3],'-',color=R,lw=1.4)
ax.set_xlim(1e-7,1e7); ax.set_ylim(1e-8,1e3); ax.set_xlabel(r'$e=u+v+w-1$'); ax.set_ylabel(r'$-2P^{(1)}_{6,1}/\Omega$'); ax.grid(True); ax.legend(loc='upper left'); save(fig,'scatter')
d=rd('l4'); fig,ax=plt.subplots(figsize=(5.2,3.0))
ax.plot(d['l'],d['d0'],'-',color=B,label=r'$\delta=0$'); ax.plot(d['l'],d['d2'],'--',color=R,label=r'$\delta=-2$'); ax.plot(d['l'],d['d5'],':',color=G,lw=1.4,label=r'$\delta=-5$')
x=np.linspace(0,6,60); ax.plot(x,x**4/192,'-',color=GR,lw=0.9,label=r'$\ell^4/192$')
ax.set_xlim(-6,6); ax.set_ylim(-0.2,7.5); ax.set_xlabel(r'$\ell$'); ax.set_ylabel(r'$L_4$'); ax.grid(True); ax.legend(loc='upper left'); save(fig,'l4')
d=rd('diag'); fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.loglog(d['t'],d['E2'],'-',color=B,label=r'$\mathcal{E}^{(2)}$'); ax.loglog(d['t'],d['E1'],'--',color=R,label=r'$\mathcal{E}^{(1)}$'); ax.loglog(d['t'],d['R'],':',color=G,lw=1.4,label=r'$R_6^{(2)}$')
ax.set_xlim(1e-6,0.25); ax.set_ylim(0.5,1e5); ax.set_xlabel(r'$t=u=v=w$'); ax.set_ylabel('value'); ax.grid(True); ax.legend(loc='upper right'); save(fig,'diag')
d=rd('face'); fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.loglog(d['eps'],d['R55'],'-',color=B,label=r'$(b,c)=(0.5,0.5)$'); ax.loglog(d['eps'],d['R19'],'--',color=R,label=r'$(b,c)=(0.1,0.9)$'); ax.loglog(d['eps'],d['Rbound'],'-',color=GR,lw=0.9,label=r'$\varepsilon\log^2(1/\varepsilon)$')
ax.set_xlim(1e-11,0.1); ax.set_ylim(1e-9,2); ax.set_xlabel(r'$\varepsilon=1-a$'); ax.set_ylabel(r'$R_6^{(2)}$'); ax.grid(True); ax.legend(loc='upper left'); save(fig,'face')
