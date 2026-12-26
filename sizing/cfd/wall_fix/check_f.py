import sys,math,warnings
warnings.filterwarnings("ignore")
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
import gen3d as G
from cfd.postprocess_m2 import _basis_perp
Pd,Pox,ls=G.loads(5e5)
for half in [20,30]:
 G.HALF=math.radians(half)
 dd=G.doublet(1/16,10,0,40,4)
 Gp,C,d=G.gox(dd,.24,15/32,0)
 f=dd["f"][:2]/np.linalg.norm(dd["f"][:2])
 q=np.array([f[1],-f[0]])
 if q@(Gp-dd["I"])[:2]<0:q,f=-q,-f
 T=np.eye(3);T[:2,:2]=[q,f]
 u,v=_basis_perp(d)
 pts=[]
 L=np.linalg.norm(C-Gp)
 for a in np.linspace(0,2*np.pi,60):
  o=Gp+5/64*(math.cos(a)*u+math.sin(a)*v)
  for t in [0,.5*L,L+6/25.4]:
   pts.append(T@((o+t*d)*25.4))
 pts=np.array(pts)
 print("half",half)
 print({k:np.round(T@v*25.4,2).tolist() for k,v in [("H1",dd["H1"]),("H2",dd["H2"]),("G",Gp),("I",dd["I"]),("C",C)]})
 print("gox",np.round(pts.min(0),2),np.round(pts.max(0),2))
 print("M",G.unit(Pd*dd["b"]+Pox*d))
 print("local M",T@G.unit(Pd*dd["b"]+Pox*d))
