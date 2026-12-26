import sys, math
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
from cfd.geometries.mr02_vof import load_angled_panel
import gen3d as G
import gen3d_pick as P

g=load_angled_panel("a")
for k in ["H1","H2","G","I","C","b","f","n","d_ox"]:
 print(k,np.round(g[k]*(1000 if k in ["H1","H2","G","I","C"] else 1),4))

Pd,Pox,ls=G.loads(5e5)
# Shift panel a inward while retaining its orientation.
for ri in [1/8,9/64,5/32,3/16]:
 for sb in [.226,.24,.28,.32]:
  dd=G.doublet(ri,-5,0,0,4)
  sol=G.solve_sb(dd,sb,1,Pd,Pox,(.45,0))
  if sol is None:continue
  rho,psi=sol
  e=G.evaluate(ri,-5,0,0,4,psi,1,Pd,Pox,ls,sol=(sb,rho))
  print(dict(ri=ri,sb=sb,rho=round(rho,4),feasible=bool(G.feasible(e)),web=round(e["web_min"]*25.4,2),
   gap=round(e["gap"]*25.4,2),gapo=round(e["gap_other"]*25.4,2),clear30=round(e["clear30"]*25.4,2),
   graze=round(e["graze"],1)))
