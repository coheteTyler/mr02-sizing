import sys,json,math,warnings
warnings.filterwarnings("ignore")
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
import gen3d as G

Pd,Pox,ls=G.loads(5e5)
out=[]
for half,lmax in [(15,4),(15,5),(20,4),(20,5),(30,4)]:
 G.HALF=math.radians(half)
 for ri in [1/16,3/32,1/8]:
  for td in [-5,0,5,10,15,20]:
   for chi in [0,20,40,60,90]:
    dd=G.doublet(ri,td,0,chi,lmax)
    for sb in [.20,.24,.28,.32]:
     # Place GOX outside the diesel doublet, aimed at C, in the radial plane.
     C=dd["I"]+sb*dd["b"]
     for rho in [.28,.32,.36,.40,.44,.48]:
      Gp,C,d=G.gox(dd,sb,rho,0.)
      pair,wall=G.webs(dd,Gp,d)
      web=min(min(pair.values()),min(wall.values()))*25.4
      if web<1:continue
      own,other=G.jet_clearance(dd,Gp,C)
      gap=min(own,other)*25.4
      if gap<.5:continue
      res=G.resultant(dd,C,d,Pd,Pox)
      if not res["inward"]:continue
      graze=math.degrees(math.asin(min(1,abs(float(d@dd["n"])))))
      if graze<15:continue
      I=dd["I"]*25.4
      M=G.unit(Pd*dd["b"]+Pox*d)
      phi_max={15:35,20:42,30:55}[half]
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
      out.append(dict(half=half,lmax=lmax,ri=ri,td=td,chi=chi,sb=sb,rho=rho,web=round(web,2),gap=round(gap,2),
                      graze=round(graze,1),clear=round(15.875-mx,2),cz=round(float(C[2]*25.4),2),
                      zaxis=round(res["z_axis"]*25.4,2)))
for half in [30,20,15]:
 arr=[o for o in out if o["half"]==half]
 arr.sort(key=lambda o:-(o["clear"]+.2*min(o["web"],3)))
 print("=== half",half,"count",len(arr))
 for o in arr[:10]:print(o)
