"""Checks of the early momentum feedback tests (run_mom.sh). Radial momentum delivered to the gas is measured as
sum over cells of (|px|+|py|+|pz|)*volume: with a fixed deposit geometry and before the gas reacts (times << sound
crossing time of a cell) every cell is pushed in one direction only, so this sum is the injected momentum."""
import numpy as np, json, glob, os, sys, filecmp
import fastread
Msun=1.9891e33; Lsun=3.828e33; c=2.9979246e10; Myr=3.15576e13; km=1e5; pc=3.0857e18
here=os.path.dirname(os.path.abspath(__file__))
def nml(case):
    o=dict(eta_early=0.0,lm_early=1.5e3,t_early=3.0,beta_early=1.55,ncol_early=1.0e21)
    for l in open(f'{here}/{case}/test.nml'):
        l=l.strip()
        for k in o:
            if l.startswith(k+'='): o[k]=float(l.split('=')[1].replace('d','e'))
    return o
def rate(o,age):   # momentum rate per unit mass, cm/s2
    r=o['eta_early']*o['lm_early']*Lsun/Msun/c
    return r*np.where(age>o['t_early'],(np.maximum(age,1e-30)/o['t_early'])**(-o['beta_early']),1.0)
def psum(out):
    inf,v=fastread.hydro(out)
    dx=inf['boxlen']/2**int(inf['levelmax']); um=inf['unit_d']*inf['unit_l']**3; uv=inf['unit_l']/inf['unit_t']
    return inf['time'],(np.abs(v[0]*v[1])+np.abs(v[0]*v[2])+np.abs(v[0]*v[3])).sum()*dx**3*um*uv, inf, v
def series(case):
    p=json.load(open(f'{here}/{case}/params.json')); o=nml(case); res=[]
    for out in sorted(glob.glob(f'{here}/{case}/output_?????')):
        t,P,inf,v=psum(out); dt=p['dtout_yr']*1e-6; n=int(round(t/dt))
        if n<2: continue
        # the code evaluates the age at the end of each step
        # and the momentum deposited during one step is applied to the gas during the next one
        exp=sum(rate(o,p['age']+(k+1)*dt)*dt*Myr for k in range(n-1))*p['mstar']*Msun
        # fraction taken up by a deposit cell of hydrogen column density nH*dx (uniform gas)
        if o['ncol_early']>0: exp*=-np.expm1(-p['nH']*p['dx']*pc/o['ncol_early'])
        res.append((t,P,exp))
    return np.array(res)
print('M1-M4: delivered momentum / expected (eta*L/c*m*(t - one step)); in Msun km/s at the last output')
print('(m1_cell: one-cell deposit, 2/3 expected when the push exceeds the thermal pressure, 1/2 when far below it)')
ref=None
for case in ('m1_block','m1_cell','m2_8p','m3_dt25','m3_dt100','m4_age6','m4_eta3','m4_lm','m8_col05','m8_col3','m8_default','m10_vac_lim'):
    if not os.path.isdir(f'{here}/{case}'): continue
    r=series(case)
    if len(r)==0: print(case,'no output'); continue
    ratio=r[:,1]/r[:,2]
    print('%-9s n=%2d  t=%7.1f yr  P=%.6e  expected=%.6e  ratio first/last %.8f %.8f  max|ratio-1| %.2e'%(case,len(r),r[-1,0]*1e6,r[-1,1]/Msun/km,r[-1,2]/Msun/km,ratio[0],ratio[-1],np.abs(ratio-1).max()))
    if case=='m1_block': ref=r
    if case=='m2_8p' and ref is not None:
        tt=[x for x in r[:,0] if np.any(np.isclose(ref[:,0],x,rtol=1e-9))]
        d=[abs(r[np.isclose(r[:,0],x,rtol=1e-9),1][0]/ref[np.isclose(ref[:,0],x,rtol=1e-9),1][0]-1) for x in tt]
        print('          against m1_block at %d common times: max relative difference %.2e'%(len(tt),max(d)))
print('\nM5: 1 rank against 2 ranks (cells sorted), maximum relative difference of density, momentum, pressure')
for d in ('block',):
    a=sorted(glob.glob(f'{here}/m5_{d}_np1/output_?????')); b=sorted(glob.glob(f'{here}/m5_{d}_np2/output_?????'))
    if not a or len(a)!=len(b): print(d,'missing outputs',len(a),len(b)); continue
    worst=0; pm=0
    for x,y in zip(a,b):
        _,v1=fastread.hydro(x); _,v2=fastread.hydro(y)
        A=np.array([v1[0],v1[0]*v1[1],v1[0]*v1[2],v1[0]*v1[3],v1[4]]).T; B=np.array([v2[0],v2[0]*v2[1],v2[0]*v2[2],v2[0]*v2[3],v2[4]]).T
        A=A[np.lexsort(A.T[::-1])]; B=B[np.lexsort(B.T[::-1])]
        sc=np.abs(A).max(0); worst=max(worst,(np.abs(A-B)/sc).max()); pm=max(pm,np.abs(A[:,1:4]).max())
    print('m5_%-5s %d outputs: max difference %.2e (largest momentum density %.3e code units)'%(d,len(a),worst,pm))
print('\nM6: eta_early=0, this branch against the previous commit (hydro and particle files compared byte by byte)')
for pmv in (0,1):
    a=f'{here}/m6_new_pm{pmv}'; b=f'{here}/m6_base_pm{pmv}'
    if not os.path.isdir(b): print('m6 pm%d: no baseline run (set BASE)'%pmv); continue
    n=0; bad=0
    for f in sorted(glob.glob(a+'/output_?????/hydro_*.out*')+glob.glob(a+'/output_?????/part_*.out*')):
        g=f.replace(a,b); n+=1
        if not (os.path.exists(g) and filecmp.cmp(f,g,shallow=False)): bad+=1
    print('m6 photo_model=%d: %d files compared, %d differ'%(pmv,n,bad))
print('\nM9: ncol_early=0, this branch against commit f16e2a17 (hydro and particle files compared byte by byte)')
a=f'{here}/m9_new'; b=f'{here}/m9_base'
if not os.path.isdir(b): print('m9: no baseline run (set BASE2)')
else:
    n=0; bad=0
    for f in sorted(glob.glob(a+'/output_?????/hydro_*.out*')+glob.glob(a+'/output_?????/part_*.out*')):
        g=f.replace(a,b); n+=1
        if not (os.path.exists(g) and filecmp.cmp(f,g,shallow=False)): bad+=1
    print('m9: %d files compared, %d differ'%(n,bad))
print('\nM10: star in an evacuated region (nH=1e-8), 10 outputs 50 yr apart requested')
for case in ('m10_vac_lim','m10_vac_nolim'):
    if not os.path.isdir(f'{here}/{case}'): continue
    dts=[float(l.split('dt=')[1].split()[0]) for l in open(f'{here}/{case}/run.log',errors='replace') if l.startswith(' Fine step=')]
    out=sorted(glob.glob(f'{here}/{case}/output_?????'))
    inf,v=fastread.hydro(out[-1]); vmax=np.abs(np.array(v[1:4])).max()*inf['unit_l']/inf['unit_t']/km
    print('%-14s outputs written %2d, fine steps %4d, smallest time step %.3e yr, largest velocity component in the last output %.3e km/s'%(case,len(out)-1,len(dts)-1,min(dts)*1e6,vmax))
