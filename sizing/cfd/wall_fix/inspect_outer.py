import sys,json
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
from cfd import wall_fix_post as P
from cfd.openfoam import list_time_dirs,read_internal_scalar

cases=[("E fine",P.case_path("fine"),P.FIXED),("D coarse",P.RUNS_DIR/"wallfix_D_compact_coarse","D_narrow_inward"),("C medium",P.RUNS_DIR/"wallfix_C_compact_medium","C_inward_axial")]
for label,case,name in cases:
 grid=P.Grid(case);g=P.load_angled_panel(name,P.ROWS_PATH)
 print("===",label,"box",grid.box,"T",np.round(grid.T,3).tolist())
 for t,p in list_time_dirs(case):
  if t<1.19e-3 or not (p/"alpha.diesel").exists():continue
  a=read_internal_scalar(p/"alpha.diesel")
  cc=grid.cc*1000
  r=np.hypot(cc[:,0],cc[:,1])
  m=(a>=.05)&(cc[:,2]>=4)&(cc[:,2]<=19)
  i=np.argmax(np.where(m,r,-1))
  print(round(t*1000,2),"clear",round(15.875-r[i],3),"xyz",np.round(cc[i],2),"local",np.round(grid.local[i]*1000,2),
        "outside cells",int(np.sum((a>=.05)&(r>15.875))),
        "r>14",int(np.sum(m&(r>14))))
