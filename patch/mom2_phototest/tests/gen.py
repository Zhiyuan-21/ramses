"""Generate a unit-test case for the photoionization heating (patch/mom2, photo_model).
usage: gen.py CASE  key=value ...
Uniform periodic box, static gas, star particles from an ASCII file (test loader in patch/mom2_phototest).
Units: length pc, time Myr, density such that code density = nH [H/cc].
"""
import sys, os, numpy as np
mH=1.6605390e-24; kB=1.3806490e-16; X=0.76; Msun=1.9891e33; pc=3.0857e18; Myr=3.15576e13
p=dict(case='t', lmin=3, dx=12.0, nH=100.0, T2=100.0, mstar=7074.0, nper=1, age=0.0, dtout_yr=50.0, nout=30,
       layout='uniform', nrand=20, seed=1, photo_model=1, t_photo=0.0, cooling=0, extra='', vkick=0.0, offset=0.0, lmax=0, rref=0.25, zeroage=0, xa=0.0, xb=0.0)
p['case']=sys.argv[1]
for a in sys.argv[2:]:
    k,v=a.split('=',1)
    p[k]=type(p[k])(v) if not isinstance(p[k],str) else v
n=2**p['lmin']; box=n*p['dx']
ud=mH/X; ul=pc; ut=Myr; uv=ul/ut; um=ud*ul**3
scale_T2=mH/kB*uv**2
d=os.path.join(os.path.dirname(os.path.abspath(__file__)),p['case']); os.makedirs(d+'/ic',exist_ok=True)
rows=[]
if p['layout']=='uniform':
    # nper particles of mass mstar/nper in every cell, at the cell centre (+offset in cell units along x,y,z)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for q in range(p['nper']):
                    rows.append(((i+0.5+p['offset'])*p['dx']-box/2,(j+0.5+p['offset'])*p['dx']-box/2,(k+0.5+p['offset'])*p['dx']-box/2,
                                 p['mstar']/p['nper'],p['age']))
elif p['layout']=='single':
    # one star of mass mstar (as nper particles) at the cell vertex of the box centre (+offset in cell units)
    for q in range(p['nper']):
        rows.append((p['offset']*p['dx'],p['offset']*p['dx'],p['offset']*p['dx'],p['mstar']/p['nper'],p['age']))
elif p['layout']=='pair':
    # two stars, at (xa,xa,xa)*box and (xb,xb,xb)*box from the box centre (AMR test: one star per level)
    for xs in (p['xa'],p['xb']):
        rows.append((xs*box+p['offset']*p['dx'],xs*box+p['offset']*p['dx'],xs*box+p['offset']*p['dx'],p['mstar'],p['age']))
else:
    rng=np.random.default_rng(p['seed'])
    for q in range(p['nrand']):
        x=rng.uniform(-box/2,box/2,3); m=p['mstar']*10**rng.uniform(-0.5,0.5); age=rng.choice([0.0,1.0,2.9,5.0,12.0]) if not p['zeroage'] else 0.0
        rows.append((x[0],x[1],x[2],m,age))
with open(d+'/ic/ic_part','w') as f:
    for x,y,z,m,age in rows:
        f.write('%.15e %.15e %.15e 0.0 0.0 0.0 %.15e %.15e\n'%(x,y,z,m*Msun/um,-age))
np.save(d+'/stars.npy',np.array(rows))
amr=p['lmax']>p['lmin']; P0=p['nH']*p['T2']/scale_T2
# AMR test: a denser sphere in pressure equilibrium, refined at its surface by the density gradient
init=f"""nregion={2 if amr else 1}
region_type(1)='square'
region_type(2)='square'
x_center={box/2},{box/2}
y_center={box/2},{box/2}
z_center={box/2},{box/2}
length_x={10*box},{2*p['rref']*box}
length_y={10*box},{2*p['rref']*box}
length_z={10*box},{2*p['rref']*box}
exp_region=10.0,2.0
d_region={p['nH']},{2*p['nH']}
u_region={p['vkick']},{p['vkick']}
v_region=0.0,0.0
w_region=0.0,0.0
p_region={P0:.10e},{P0:.10e}"""
touts=','.join('%.10e'%((i+1)*p['dtout_yr']*1e-6) for i in range(p['nout']))
nml=f"""&RUN_PARAMS
hydro=.true.
pic=.true.
poisson=.false.
nrestart=0
ncontrol=1
nsubcycle={'1,1,1' if p['lmax']<=p['lmin'] else '2,2'}
/

&AMR_PARAMS
levelmin={p['lmin']}
levelmax={max(p['lmin'],p['lmax'])}
ngridmax=20000
npartmax=100000
boxlen={box}
/

&UNITS_PARAMS
units_density={ud:.10e}
units_time={ut:.10e}
units_length={ul:.10e}
/

&INIT_PARAMS
{init}
initfile(1)='ic'
/

{'' if p['lmax']<=p['lmin'] else '''&REFINE_PARAMS
err_grad_d=0.05
interpol_type=0
/

'''}&OUTPUT_PARAMS
noutput={p['nout']}
exact_output_time=.true.
tout={touts}
/

&HYDRO_PARAMS
gamma=1.6666667
courant_factor=0.5
slope_type=1
riemann='hllc'
pressure_fix=.true.
beta_fix=0.2
/

&COOLING_PARAMS
metal=.true.
cooling={'.true.' if p['cooling'] else '.false.'}
z_ave=0.001
/

&SF_PARAMS
sf_virial=.true.
sf_model=5
n_star=1d10
eps_star=1.0
m_star=1.0
/

&FEEDBACK_PARAMS
delayed_cooling=.false.
momentum_feedback=1
yield=0.1
eta_sn=1d-10
t_sne=3.0
{('photo_model=%d'%p['photo_model']) if p['photo_model']>=0 else ''}
t_photo={p['t_photo']}
{p['extra']}
/
"""
open(d+'/test.nml','w').write(nml)
import json; json.dump(p,open(d+'/params.json','w'))
print(d, len(rows),'stars')
