import sys, math, json
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
from cfd import wall_fix_post as P
import gen3d as G
Pd,Pox,ls=G.loads(5e5)
print("Pd,Pox",Pd,Pox)
for name in ["panel_c",P.FIXED]:
 row=json.loads(P.ROWS_PATH.read_text())[name]
 g=P.load_angled_panel(name,P.ROWS_PATH)
 half=row.get("half_angle",30)
 corr=Pd*math.cos(math.radians(half))/math.cos(math.radians(30))
 print(name,half,"corrected",corr)
 for label,p in [("original",Pd),("corrected",corr)]:
  M=p*g["b"]+Pox*g["d_ox"]
  C=g["C"]*1000
  t=np.hypot(C[0],C[1])/np.hypot(M[0],M[1])
  print(label,M/np.linalg.norm(M),"zaxis",C[2]+t*M[2])
 print(P.analytic(name,40))
