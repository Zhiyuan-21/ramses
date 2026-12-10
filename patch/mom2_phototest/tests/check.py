import sys, numpy as np, filecmp, glob, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ana import *
from fastread import hydro
M=model()
def curve(case):
    """mean thermal energy density at every output + analytic recursion for the uniform layout"""
    p=params(case); V=(p['dx']*pc)**3; dt=p['dtout_yr']*yr
    n=nout(case); sim=[]; spread=[]; t=[]
    for i in range(1,n+1):
        inf,v=hydro(f'{HERE}/{case}/output_{i:05d}')
        ue=inf['unit_d']*(inf['unit_l']/inf['unit_t'])**2
        eth=v[4]*ue/(GAM-1)
        sim.append(eth.mean()); spread.append(np.ptp(eth)/eth.mean()); t.append(inf['time']*inf['unit_t']/yr)
        vmax=max(np.abs(v[k]).max() for k in (1,2,3))*inf['unit_l']/inf['unit_t']
        assert len(eth)==(2**p['lmin'])**3
    e=sim[0]; ana=[e]
    for k in range(1,n):
        age=p['age']+k*p['dtout_yr']*1e-6      # the code evaluates the age after the time update, i.e. at the end of the step
        nph=qrate(p['mstar'],age,M)*dt
        e,f=step(e,nph,dt,p['nH'],V,M); ana.append(float(e))
    return np.array(t),np.array(sim),np.array(ana),max(spread),float(f),vmax
print('T1/T4/T5-offset: mean thermal energy vs analytic recursion (uniform layout)')
print('%-14s %8s %10s %12s %12s %10s %10s %10s'%('case','f_ion','T2_end[K]','max|sim/ana-1|','t_sat[yr]','spread','vmax[cm/s]','nsteps'))
res={}
for case in ['t1_n10','t1_n100','t1_n1000','t1_n10000','t4_age6','t5_off','t2_n100_8p','t2_n1000_8p','t3_n100_dt25','t3_n100_dt100','t3_n1000_dt25','t3_n1000_dt100']:
    if not os.path.isdir(f'{HERE}/{case}/output_00002'): print(case,'missing'); continue
    t,sim,ana,spread,f,vmax=curve(case); res[case]=(t,sim)
    p=params(case); rho=p['nH']*mH/X
    T2=sim[-1]*(GAM-1)/rho*mH/kB
    sat=t[np.argmax(sim>=sim[-1]*(1-1e-9))]
    print('%-14s %8.2e %10.1f %12.2e %12.0f %10.1e %10.1e %6d'%(case,f,T2,np.abs(sim/ana-1).max(),sat,spread,vmax,len(t)-1))
print()
print('T2: 8 particles of mstar/8 vs 1 particle (max relative difference of the mean energy at all outputs)')
for n in (100,1000):
    a=res[f't1_n{n}'][1]; b=res[f't2_n{n}_8p'][1]; print('  nH=%d: %.2e'%(n,np.abs(b/a-1).max()))
print('T3: time step 25 / 100 yr vs 50 yr at common times')
for n in (100,1000):
    t0,e0=res[f't1_n{n}']
    for tag in ('dt25','dt100'):
        t1,e1=res[f't3_n{n}_{tag}']
        common=[(i,j) for i,a in enumerate(t0) for j,b in enumerate(t1) if abs(a-b)<1e-3 and a>0]
        d=max(abs(e1[j]/e0[i]-1) for i,j in common)
        # only while both are rate-limited or both saturated the curves must agree exactly
        print('  nH=%d %s: max rel diff %.2e over %d common times (final: %.2e)'%(n,tag,d,len(common),abs(e1[-1]/e0[-1]-1)))
