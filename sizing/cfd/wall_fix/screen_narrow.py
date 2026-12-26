import sys,json,math,warnings
warnings.filterwarnings("ignore")
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
import gen3d as G
from cfd.correlations import taylor_hasson_half_angle_for_fraction as thf

for a in [10,15,20,25,30]:
 print("half",a,"Taylor 90/95/99",*[round(thf(f,a),2) for f in [.9,.95,.99]])

Pd,Pox,ls=G.loads(5e5)
out=[]
for half in [15,20,25]:
 G.HALF=math.radians(half)
 for ri in [1/16,3/32,1/8,5/32]:
  for td in [-5,0,5,10,15]:
   for lam in [0]:
    for chi in [0,20,40,60,90]:
     dd=G.doublet(ri,td,lam,chi,4.)
     for sb in [.20,.24,.28,.32,.36]:
      sol=G.solve_sb(dd,sb,1.,Pd,Pox,(.35,0.))
      if sol is None: continue
      rho,psi=sol
      if not 0<rho<.6: continue
      Gp,C,d=G.gox(dd,sb,rho,psi)
      pair,wall=G.webs(dd,Gp,d)
      web=min(min(pair.values()),min(wall.values()))*25.4
      own,other=G.jet_clearance(dd,Gp,C)
      gap=min(own,other)*25.4
      if web<1 or gap<.5: continue
      res=G.resultant(dd,C,d,Pd,Pox)
      if not res["inward"]:continue
      graze=math.degrees(math.asin(min(1,abs(float(d@dd["n"])))))
      if graze<15:continue
      I=dd["I"]*25.4
      M=G.unit(Pd*dd["b"]+Pox*d)
      phi_max={15:35,20:42,25:48}[half]
      mx=0
      for phi in [-phi_max,phi_max]:
       a=math.radians(phi)
       v=math.cos(a)*dd["b"]+math.sin(a)*dd["f"]
       p=I+sb*25.4*v
       w=M+math.tan(a)*dd["f"]
       q=p+(19-p[2])/w[2]*w
       mx=max(mx,float(np.linalg.norm(p[:2])),float(np.linalg.norm(q[:2])))
      end=C*25.4+6*d
      if end[2]>19:continue
      out.append(dict(half=half,ri=ri,td=td,chi=chi,sb=sb,rho=round(rho,4),web=round(web,2),gap=round(gap,2),
                      graze=round(graze,1),clear=round(15.875-mx,2),cz=round(float(C[2]*25.4),2)))
for half in [15,20,25]:
 arr=[o for o in out if o["half"]==half]
 arr.sort(key=lambda o:-o["clear"])
 print("=== half",half,"count",len(arr))
 for o in arr[:8]:print(o)
