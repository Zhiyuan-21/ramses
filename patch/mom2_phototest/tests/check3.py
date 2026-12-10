import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ana import *
from fastread import hydro
M=model()
def T2s(case):
    out=[]
    for i in range(1,nout(case)+1):
        inf,v=hydro(f'{HERE}/{case}/output_{i:05d}')
        out.append((v[4]/v[0]).mean()*mH/kB*(inf['unit_l']/inf['unit_t'])**2)
    return np.array(out)
print('T7 cooling on, 500 yr steps, one zero-age 7074 Msun star per 12 pc cell: T/mu [K] after 1 step, after 20 kyr (end of step, i.e. after cooling)')
print('%8s %8s | %22s | %22s | %22s'%('nH','f_ion','Stromgren model','legacy t_photo=300','legacy per step'))
for n in (30,100,300,1000,10000):
    V=(12*pc)**3; f=min(1,5.85e46*7074/(2.58e-13*2**-0.82*n**2*V))
    a=T2s(f't7_n{n}_cool'); b=T2s(f't7_n{n}_cool_tp300'); c=T2s(f't7_n{n}_cool_tp0')
    print('%8d %8.2e | %10.0f %10.0f | %10.0f %10.0f | %10.0f %10.0f'%(n,f,a[1],a[-1],b[1],b[-1],c[1],c[-1]))
