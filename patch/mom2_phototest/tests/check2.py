import sys, numpy as np, filecmp, glob, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ana import *
M=model()
# ---- T5: random stars, first step against the CIC prediction
case='t5_rand_np1'; p=params(case); n=2**p['lmin']; dx=p['dx']; V=(dx*pc)**3; dt=p['dtout_yr']*yr; box=n*dx
stars=np.load(f'{HERE}/{case}/stars.npy')
N=np.zeros((n,n,n))
for x,y,z,m,age in stars:
    nph=float(qrate(m,age+p['dtout_yr']*1e-6,M))*dt   # age at the end of the step, as in the code
    xs=(np.array([x,y,z])+box/2)/dx
    dd=xs+0.5; idd=np.floor(dd).astype(int); dd=dd-idd; dg=1-dd; ig=idd-1
    for a,wa in ((ig[0],dg[0]),(idd[0],dd[0])):
        for b,wb in ((ig[1],dg[1]),(idd[1],dd[1])):
            for c,wc in ((ig[2],dg[2]),(idd[2],dd[2])):
                N[a%n,b%n,c%n]+=nph*wa*wb*wc
o1=load(case,1); o2=load(case,2)
pred,f=step(o1['eth'],N.ravel(),dt,o1['nH'],V,M)
heated=N.ravel()>0
print('T5 random stars (%d stars, %d^3 cells): cells with photons %d, heated in the run %d'%(len(stars),n,heated.sum(),(o2['eth']>o1['eth']*(1+1e-12)).sum()))
print('   step 1: max |sim/pred-1| over all cells = %.2e ; f_ion range of heated cells %.3g-%.3g'%(np.abs(o2['eth']/pred-1).max(),f[heated].min(),f[heated].max()))
print('   photons deposited / emitted = %.12f'%(N.sum()/sum(float(qrate(m,age+p['dtout_yr']*1e-6,M))*dt for x,y,z,m,age in stars)))
print('   energy added in step 1 / (photons*eps) = %.6f (rate-limited cells only: %d of %d)'%(((o2['eth']-o1['eth']).sum()*V)/(N.sum()*M['eps']*eV),(f[heated]*o1['rho'][heated]*M['T']/0.6*kB/mH/(GAM-1)-o1['eth'][heated]>N.ravel()[heated]*M['eps']*eV/V).sum(),heated.sum()))
# ---- 1 rank vs 2 ranks
last=nout('t5_rand_np1'); a=load('t5_rand_np1',last); b=load('t5_rand_np2',last)
print('T5 1 rank vs 2 ranks at output %d (t=%.0f yr): max rel diff eth %.2e, rho %.2e, max |dv| %.2e cm/s (max |v| %.2e)'%(last,a['t'],np.abs(b['eth']/a['eth']-1).max(),np.abs(b['rho']/a['rho']-1).max(),np.abs(b['v']-a['v']).max(),np.abs(a['v']).max()))
import re
for c in ('t5_rand_np2',):
    log=open(f'{HERE}/{c}/run.log',errors='replace').read()
    m=re.findall(r'Level\s+4 has\s+\d+ grids \(([^)]*)\)',log)
    print('   2-rank domain split of level 4 (min,max,avg grids per rank):',m[-1] if m else '?')
# ---- T6: legacy model, new vs baseline binary
for tp in (0,300):
    A=f'{HERE}/t6_new_tp{tp}'; B=f'{HERE}/t6_base_tp{tp}'; nfile=0; ndiff=0
    for fa in sorted(glob.glob(A+'/output_*/hydro_*.out*')+glob.glob(A+'/output_*/part_*.out*')+glob.glob(A+'/output_*/amr_*.out*')):
        fb=fa.replace(A,B); nfile+=1
        if not (os.path.exists(fb) and filecmp.cmp(fa,fb,shallow=False)): ndiff+=1
    la=load(f't6_new_tp{tp}',nout(f't6_new_tp{tp}')); lb=load(f't6_base_tp{tp}',nout(f't6_base_tp{tp}'))
    print('T6 legacy t_photo=%d: %d hydro/part/amr files compared, %d differ; final max rel diff eth %.1e; heating happened: eth/eth0 max %.3g'%(tp,nfile,ndiff,np.abs(la['eth']/lb['eth']-1).max(),la['eth'].max()/load(f't6_new_tp{tp}',1)['eth'].max()))
