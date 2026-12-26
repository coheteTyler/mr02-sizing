import sys,json,math,warnings
warnings.filterwarnings("ignore")
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
import gen3d as G
from cfd.postprocess_m2 import _basis_perp
Pd,Pox,ls=G.loads(5e5)

cands=[
 (20,4,1/8,5,0,.24,.44,0),
 (20,4,1/8,0,40,.24,.44,0),
 (20,4,1/8,5,0,.20,.40,0),
 (20,5,3/32,15,40,.24,.44,60),
 (20,4,1/8,10,0,.24,.44,0),
 (20,4,3/32,10,20,.20,.40,0),
 (20,4,1/8,15,0,.24,.44,0),
 (25,4,1/8,10,0,.20,.40,0),
]
for half,lmax,ri,td,chi,sb,rho,psi in cands:
 G.HALF=math.radians(half)
 dd=G.doublet(ri,td,0,chi,lmax)
 Gp,C,d=G.gox(dd,sb,rho,psi)
 pair,wall=G.webs(dd,Gp,d)
 own,other=G.jet_clearance(dd,Gp,C)
 res=G.resultant(dd,C,d,Pd,Pox)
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
 print("===",(half,lmax,ri,td,chi,sb,rho,psi))
 print("web",round(min(min(pair.values()),min(wall.values()))*25.4,2),"gap",round(min(own,other)*25.4,2),
       "graze",round(math.degrees(math.asin(abs(d@dd["n"]))),1),"inward",res["inward"],
       "zaxis",round(res["z_axis"]*25.4,2),"miss",round(res["miss"]*25.4,2))
 print("local points",{k:np.round(T@v*25.4,2).tolist() for k,v in [("H1",dd["H1"]),("H2",dd["H2"]),("G",Gp),("I",dd["I"]),("C",C)]})
 print("gox",np.round(pts.min(0),2),np.round(pts.max(0),2))
