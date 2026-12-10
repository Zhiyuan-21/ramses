"""Helpers to read the photo-heating unit tests and compute the analytic expectation."""
import os, json, glob, numpy as np, yt
yt.set_log_level(50)
mH=1.6605390e-24; kB=1.3806490e-16; X=0.76; Msun=1.9891e33; pc=3.0857e18; Myr=3.15576e13; yr=3.15576e7; eV=1.6021766e-12
GAM=1.6666667
HERE=os.path.dirname(os.path.abspath(__file__))
def params(case): return json.load(open(f'{HERE}/{case}/params.json'))
def nout(case): return len(glob.glob(f'{HERE}/{case}/output_?????'))
def load(case,i):
    ds=yt.load(f'{HERE}/{case}/output_{i:05d}/info_{i:05d}.txt'); ad=ds.all_data()
    o={}
    o['t']=float(ds.current_time.to('s'))/yr
    o['x']=np.c_[ad['index','x'].to('cm').v,ad['index','y'].to('cm').v,ad['index','z'].to('cm').v]/pc
    o['rho']=ad['ramses','Density'].to('g/cm**3').v
    o['nH']=o['rho']*X/mH
    o['P']=ad['ramses','Pressure'].to('dyne/cm**2').v
    o['eth']=o['P']/(GAM-1)
    o['v']=np.c_[ad['ramses','x-velocity'].to('cm/s').v,ad['ramses','y-velocity'].to('cm/s').v,ad['ramses','z-velocity'].to('cm/s').v]
    o['T2']=o['P']/o['rho']*mH/kB
    order=np.lexsort((o['x'][:,2],o['x'][:,1],o['x'][:,0]))
    for k in ('x','rho','nH','P','eth','v','T2'): o[k]=o[k][order]
    return o
def model(q_photo=5.85e46,tq=3.0,beta=4.0,T=2e4,eps=3.0,clump=1.0):
    return dict(q=q_photo,tq=tq,beta=beta,T=T,eps=eps,clump=clump)
def qrate(m_msun,age_myr,M):
    q=M['q']*m_msun
    return q*np.where(age_myr>M['tq'],(np.maximum(age_myr,1e-30)/M['tq'])**(-M['beta']),1.0)
def step(eth,nphot,dt_s,nH,V,M):
    """one application of photo_heating to a cell: eth [erg/cm3], nphot photons in the step"""
    alphaB=2.58e-13*(M['T']/1e4)**(-0.82)
    rho=nH*mH/X
    e_ion=M['T']/0.6*kB/mH/(GAM-1)
    f=np.minimum(1.0,nphot/dt_s/(M['clump']*alphaB*nH**2*V))
    etar=f*rho*e_ion
    return eth+np.where(eth<etar,np.minimum(etar-eth,nphot*M['eps']*eV/V),0.0), f
