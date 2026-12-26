import sys, json, math
sys.path.insert(0,'/workspace/mr02/work/sizing')
sys.path.insert(0,'/workspace/mr02/work/sizing/cfd')
import numpy as np
from cfd import run_panel_c_wall_fix as W

for h,c in W.BASELINE_CASES.items():
 p=W.RUNS_DIR/c
 cc=W.read_cell_centers(p)
 g=W.load_geom('panel_c')
 print('=== ',c)
 for t,td in W.list_time_dirs(p):
  if t==0: continue
  a=W.read_internal_scalar(td/'alpha.diesel')
  m=a>=.05
  r=np.hypot(cc[:,0],cc[:,1])
  zw=m&(cc[:,2]>=.004)&(cc[:,2]<=.019)
  i=np.argmax(np.where(zw,r,-1))
  print(round(t*1e3,2),'rmax',round(r[i]*1e3,2),'xyz',np.round(cc[i]*1e3,2),'zmax',round(cc[m,2].max()*1e3,2),
   'bounds',np.round(cc[zw].min(0)*1e3,2),np.round(cc[zw].max(0)*1e3,2))
 for name in ['panel_c','A_inward_ri','B_inward_yaw']:
  if c=='panel_c_gci_coarse':
   g=W.load_geom(name)
   print(name,{k:(np.round(v,5).tolist() if isinstance(v,np.ndarray) else v) for k,v in g.items()})
