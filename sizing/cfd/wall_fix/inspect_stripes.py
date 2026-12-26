import sys,json
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
from cfd import wall_fix_post as P
from cfd.wall_fix_report import averaged
from cfd.openfoam import list_time_dirs,read_internal_scalar

case=P.case_path("fine")
gr,a=averaged(case)
g=P.load_angled_panel(P.FIXED,P.ROWS_PATH)
cc=gr.cc*1000
loc=gr.local*1000
r=np.hypot(cc[:,0],cc[:,1])
m=(a>=.01)&(r>12)&(cc[:,2]>=4)&(cc[:,2]<=19)
print("count",m.sum())
idx=np.where(m)[0]
idx=idx[np.argsort(-r[idx])]
for i in idx[:35]:
 print(i,"xyz",np.round(cc[i],2),"local",np.round(loc[i],2),"idx",[int(v[i]) for v in gr.idx],"avg",round(float(a[i]),4))
print("unique z",np.unique(np.round(loc[m,2],2)))
for t,p in list_time_dirs(case):
 if t<1.19e-3:continue
 al=read_internal_scalar(p/"alpha.diesel")
 mm=(al>=.01)&(r>12)&(cc[:,2]>=4)&(cc[:,2]<=19)
 print("t",t,"n",int(mm.sum()),"max",float(al[mm].max()) if mm.any() else None)
