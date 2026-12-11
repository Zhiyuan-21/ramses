"""M7 (run_mom.sh): one star on the fine level and one on the coarse level of an AMR mesh with two fine sub-steps per
coarse step. Momentum delivered around each star (sum of |p_i|*volume over the leaf cells of both levels) against
eta*L/c*m*(t - one step of the star's level). Needs yt."""
import numpy as np, json, glob, os, yt
yt.set_log_level(50)
Msun=1.9891e33; Lsun=3.828e33; c=2.9979246e10; Myr=3.15576e13; km=1e5
here=os.path.dirname(os.path.abspath(__file__))
for case in ('m7_amr_np1','m7_amr_np2'):
    p=json.load(open(f'{here}/{case}/params.json')); rate=1.0*1.5e3*Lsun/Msun/c*p['mstar']*Msun
    outs=sorted(glob.glob(f'{here}/{case}/output_?????'))
    print(case)
    for out in outs[1:]:
        ds=yt.load(out+'/info_'+out[-5:]+'.txt'); ad=ds.all_data()
        d=ad['gas','density'].to('g/cm**3').value; V=ad['gas','cell_volume'].to('cm**3').value
        P=sum(np.abs(d*ad['gas','velocity_'+k].to('cm/s').value) for k in 'xyz')*V
        x=ad['index','x'].to('code_length').value/float(ds.domain_width[0].to('code_length').value); lev=ad['index','grid_level'].value+ds.min_level
        t=float(ds.current_time.to('Myr').value); dtc=p['dtout_yr']*1e-6
        W=float(ds.domain_width[0].to('code_length').value)
        y=ad['index','y'].to('code_length').value/W; z=ad['index','z'].to('code_length').value/W
        a=np.sqrt((x-0.5)**2+(y-0.5)**2+(z-0.5)**2)<0.25; b=~a   # fine-level star at the centre, coarse-level star at the corner
        ea=rate*(t-dtc/2)*Myr; eb=rate*(t-dtc)*Myr   # one step of the star's own level is still to be applied
        print('  t=%6.0f yr  fine-level star: P=%.5e Msun km/s ratio %.6f (cells pushed: levels %s) | coarse-level star: P=%.5e ratio %.6f (levels %s)'%(
            t*1e6,P[a].sum()/Msun/km,P[a].sum()/ea,sorted(set(lev[a&(P>1e-6*P.max())].astype(int))),P[b].sum()/Msun/km,(P[b].sum()/eb if eb>1e-6*ea else float('nan')),sorted(set(lev[b&(P>1e-6*P.max())].astype(int)))))
a=sorted(glob.glob(f'{here}/m7_amr_np1/output_?????')); b=sorted(glob.glob(f'{here}/m7_amr_np2/output_?????'))
w=0
for x,y in zip(a[1:],b[1:]):
    r=[]
    for o in (x,y):
        ds=yt.load(o+'/info_'+o[-5:]+'.txt'); ad=ds.all_data()
        A=np.array([ad['index','x'].value,ad['index','y'].value,ad['index','z'].value,ad['gas','density'].value]+[ad['gas','velocity_'+k].value*ad['gas','density'].value for k in 'xyz']+[ad['gas','pressure'].value]).T
        r.append(A[np.lexsort(A[:,:3].T[::-1])])
    sc=np.abs(r[0][:,3:]).max(0); sc[sc==0]=1; w=max(w,(np.abs(r[0][:,3:]-r[1][:,3:])/sc).max())
print('1 rank against 2 ranks, %d outputs: maximum relative difference %.2e'%(len(a)-1,w))
