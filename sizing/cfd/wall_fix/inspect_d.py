import sys
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
from cfd import wall_fix_post as P
from cfd.openfoam import read_internal_vector

case=P.case_path(sys.argv[1] if len(sys.argv)>1 else "coarse")
gr=P.Grid(case)
meta=gr.meta
g=P.load_angled_panel(meta["geometry"],P.ROWS_PATH)
cc=gr.cc*1000
loc=gr.local*1000
r=np.hypot(cc[:,0],cc[:,1])
for t,p in P.list_time_dirs(case):
 if t < .00089: continue
 a=P.read_internal_scalar(p/"alpha.diesel")
 u=read_internal_vector(p/"U")
 m=(a>=.05)&(cc[:,2]>=4)&(cc[:,2]<=19)
 i=np.argmax(np.where(m,r,-1))
 rel=gr.cc[i]-g["I"]
 print("t",t,"xyz",np.round(cc[i],2),"local",np.round(loc[i],2),"U",np.round(u[i],2),
       "sb,sf,sn",np.round([rel@g["b"]*1000,rel@g["f"]*1000,rel@g["n"]*1000],2))
 print(" local alpha>=.05",np.round(loc[a>=.05].min(0),2),np.round(loc[a>=.05].max(0),2))
 side=np.zeros(len(cc),bool)
 for k in range(2):
   side|=(gr.idx[k]==0)|(gr.idx[k]==gr.shape[k]-1)
 j=np.argmax(np.where(side,a,-1))
 print(" side max",round(float(a[j]),4),"local",np.round(loc[j],2),"r",round(float(r[j]),2))
 for lo,hi in [(0,4),(4,8),(8,12),(12,16),(16,19),(19,21)]:
   mm=(a>=.05)&(cc[:,2]>=lo)&(cc[:,2]<hi)
   if mm.any():
     print("  z",lo,hi,"rmax",round(float(r[mm].max()),2))
