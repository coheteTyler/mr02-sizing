import sys, math
sys.path[:0] = ["/workspace/mr02/work/sizing/injector", "/workspace/mr02/work/sizing"]
import numpy as np
from cfd import wall_fix_post as P
from cfd.openfoam import read_internal_vector

case=P.case_path("medium")
gr=P.Grid(case)
g=P.load_angled_panel(P.FIXED,P.ROWS_PATH)
cc=gr.cc*1000
r=np.hypot(cc[:,0],cc[:,1])
for t,p in P.list_time_dirs(case):
 if t < .00119: continue
 a=P.read_internal_scalar(p/"alpha.diesel")
 u=read_internal_vector(p/"U")
 m=a>=.05
 i=np.argmax(np.where(m,r,-1))
 rel=gr.cc[i]-g["I"]
 print("t",t,"xyz",np.round(cc[i],2),"local",np.round(gr.local[i]*1000,2),"U",np.round(u[i],2),
       "sb,sf,sn",np.round([rel@g["b"]*1000,rel@g["f"]*1000,rel@g["n"]*1000],2))
 for thr in [.5,.1,.05,.01]:
  mm=m=(a>=thr)&(cc[:,2]>=4)&(cc[:,2]<=19)
  if mm.any():
   print(" ",thr,"r",round(float(r[mm].max()),2))
 total=a.sum()
 print(" beyond wall %",100*a[r>15.875].sum()/total,"r>14 %",100*a[r>14].sum()/total)

import gen3d as G
Pd,Pox,ls=G.loads(5e5)
print("loads",Pd,Pox,ls)
