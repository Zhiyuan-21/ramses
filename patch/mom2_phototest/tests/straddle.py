import numpy as np, json
p=json.load(open('t5_rand_np1/params.json')); n=2**p['lmin']; dx=p['dx']; box=n*dx
s=np.load('t5_rand_np1/stars.npy'); xs=(s[:,:3]+box/2)/dx
lo=np.floor(xs+0.5).astype(int)-1; hi=lo+1          # CIC cells per dimension
for d,name in enumerate('xyz'):
    cross=((lo[:,d]%n)<n//2)!=((hi[:,d]%n)<n//2)
    print('stars whose CIC stencil crosses the %s mid-plane or the periodic boundary: %d of %d'%(name,cross.sum(),len(s)))
