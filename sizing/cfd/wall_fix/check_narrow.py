import sys,json,math,warnings
warnings.filterwarnings("ignore")
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
import gen3d as G
from cfd.postprocess_m2 import _basis_perp
Pd,Pox,ls=G.loads(5e5)
G.HALF=math.radians(15)
for chi in [20,40]:
 dd=G.doublet(9/64,-5,0,chi,4)
 rho,psi=G.solve_sb(dd,.28,1,Pd,Pox,(.45,0))
 Gp,C,d=G.gox(dd,.28,rho,psi)
 f=dd["f"][:2]/np.linalg.norm(dd["f"][:2])
 q=np.array([f[1],-f[0]])
 if q@(Gp-dd["I"])[:2]<0:q,f=-q,-f
 T=np.eye(3);T[:2,:2]=[q,f]
 print("=== chi",chi,"rho",rho)
 for k,v in [("H1",dd["H1"]),("H2",dd["H2"]),("G",Gp),("I",dd["I"]),("C",C)]:
  print(k,"global",np.round(v*25.4,3),"local",np.round(T@v*25.4,3))
 u,v=_basis_perp(d)
 pts=[]
 L=np.linalg.norm(C-Gp)
 for a in np.linspace(0,2*np.pi,100):
  o=Gp+5/64*(math.cos(a)*u+math.sin(a)*v)
  for t in [0,.5*L,L+6/25.4]:
   pts.append(T@((o+t*d)*25.4))
 pts=np.array(pts)
 print("gox local",np.round(pts.min(0),2),np.round(pts.max(0),2))
 print("b",dd["b"],"f",dd["f"],"d",d)
