"""Minimal reader of RAMSES hydro files (leaf cells of the finest level only; all tests are single-level)."""
import numpy as np, glob, re, struct
def _rec(f):
    n=struct.unpack('i',f.read(4))[0]; d=f.read(n); f.read(4); return d
def info(path):
    o={}
    for l in open(path):
        m=re.match(r'\s*(\w+)\s*=\s*([-+0-9.eEdD]+)\s*$',l)
        if m: o[m.group(1)]=float(m.group(2).replace('D','E').replace('d','e'))
    return o
def hydro(outdir):
    """returns dict of arrays (code units) for the cells of the finest level: var[ivar] concatenated over cpus"""
    i=int(outdir[-5:]); inf=info(f'{outdir}/info_{i:05d}.txt')
    out=None
    for fn in sorted(glob.glob(f'{outdir}/hydro_{i:05d}.out*')):
        with open(fn,'rb') as f:
            ncpu=struct.unpack('i',_rec(f))[0]; nvar=struct.unpack('i',_rec(f))[0]; ndim=struct.unpack('i',_rec(f))[0]
            nlev=struct.unpack('i',_rec(f))[0]; nb=struct.unpack('i',_rec(f))[0]; gam=struct.unpack('d',_rec(f))[0]
            mycpu=int(fn[-5:])
            if out is None: out=[[] for _ in range(nvar)]
            for il in range(nlev):
                for ib in range(ncpu+nb):
                    lev=struct.unpack('i',_rec(f))[0]; nc=struct.unpack('i',_rec(f))[0]
                    if nc>0:
                        for ind in range(2**ndim):
                            for iv in range(nvar):
                                a=np.frombuffer(_rec(f),dtype='f8')
                                if ib==mycpu-1 and lev==int(inf['levelmax']): out[iv].append(a)
    return inf,[np.concatenate(v) for v in out]
