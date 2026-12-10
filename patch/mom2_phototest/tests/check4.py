import sys, os, numpy as np, yt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ana import *
M=model()
def tot(case,i):
    ds=yt.load(f'{HERE}/{case}/output_{i:05d}/info_{i:05d}.txt'); ad=ds.all_data()
    V=ad['index','cell_volume'].to('cm**3').v; P=ad['ramses','Pressure'].to('dyne/cm**2').v; rho=ad['ramses','Density'].to('g/cm**3').v
    v2=sum(ad['ramses',f'{a}-velocity'].to('cm/s').v**2 for a in 'xyz')
    x=np.c_[ad['index','x'].v,ad['index','y'].v,ad['index','z'].v]; o=np.lexsort((x[:,2],x[:,1],x[:,0]))
    lev=ad['index','grid_level'].v
    return dict(Eth=(P/(GAM-1)*V).sum(),Ek=(0.5*rho*v2*V).sum(),eth=(P/(GAM-1))[o],rho=rho[o],n=len(V),nfine=(lev==lev.max()).sum(),t=float(ds.current_time.to('s'))/yr, T2max=(P/rho*mH/kB).max())
case='t8_amr_np1'; p=params(case); stars=np.load(f'{HERE}/{case}/stars.npy'); dt=p['dtout_yr']*yr
Eph=sum(float(qrate(m,0.0,M)) for x,y,z,m,age in stars)*dt*M['eps']*eV
a=[tot(case,i) for i in (1,2,7)]
print('T8 AMR (%d leaf cells, %d on the fine level; %d zero-age stars, 2 fine sub-steps per coarse step)'%(a[0]['n'],a[0]['nfine'],len(stars)))
print('   step 1: (thermal+kinetic energy added)/(photons*eps) = %.9f   [kinetic share %.1e, max T/mu %.0f K]'%((a[1]['Eth']+a[1]['Ek']-a[0]['Eth']-a[0]['Ek'])/Eph,a[1]['Ek']/(a[1]['Eth']-a[0]['Eth']),a[1]['T2max']))
print('   6 steps: (thermal+kinetic energy added)/(photons*eps) = %.9f   [max T/mu %.0f K]'%((a[2]['Eth']+a[2]['Ek']-a[0]['Eth']-a[0]['Ek'])/(6*Eph),a[2]['T2max']))
b=tot('t8_amr_np2',7)
print('   1 rank vs 2 ranks after 6 steps: same number of cells %s; max rel diff eth %.2e, rho %.2e'%(a[2]['n']==b['n'],np.abs(b['eth']/a[2]['eth']-1).max(),np.abs(b['rho']/a[2]['rho']-1).max()))
