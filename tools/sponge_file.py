#!/usr/bin/env python3
"""Damping band along the OPEN parts of the edges only.   python sponge_file.py GRID.nc ROMS/src/set_nudgcof.F CELLS OUT.F
Stock ROMS damps along a whole side as soon as part of it is water. Where the edge itself is land (the Carolina side of the 200 m grid, where the sounds end
at a wall) nothing comes in, so nothing needs damping. Here the strength falls with the distance to the nearest water cell of an edge: full at it, 0 after CELLS."""
import sys,numpy as np
from netCDF4 import Dataset
def parts(m):
    o=[]
    for s,v in dict(WEST=m[:,0],EAST=m[:,-1],SOUTH=m[0],NORTH=m[-1]).items():
        d=np.diff(np.r_[0,v.astype(int),0]); o+=[(s,int(a),int(b)-1) for a,b in zip(np.flatnonzero(d==1),np.flatnonzero(d==-1))]
    return o
def make(grid,src,cells):
    m=np.asarray(Dataset(grid)['mask_rho'][:])>0; M,L=m.shape; P=parts(m); t=open(src).read(); a=t.index('#  ifdef MPI\n#   ifdef OBC_WEST'); b=t.index('#  ifdef PACIFIC',a); assert t.count('sponge_size = 15 ')==1 and len(P)<60
    q='! open parts of the edges, from the grid file (tools/sponge_file.py)\n'
    for s,j0,j1 in P:
        n={'WEST':'i+iSW_corn','EAST':f'{L-1}-(i+iSW_corn)','SOUTH':'j+jSW_corn','NORTH':f'{M-1}-(j+jSW_corn)'}[s]; w='j+jSW_corn' if s in('WEST','EAST') else 'i+iSW_corn'
        q+=f'          ibnd=min(ibnd, int(sqrt(real(({n})**2\n     &      +max({j0}-({w}),({w})-{j1},0)**2))))\n'
    return t[:a].replace('sponge_size = 15 ',f'sponge_size = {cells} ')+q+t[b:],P
if __name__=='__main__':
    t,P=make(sys.argv[1],sys.argv[2],int(sys.argv[3])); open(sys.argv[4],'w').write(t); print('damping along: '+', '.join(f'{s.lower()} {a} to {b}' for s,a,b in P))
