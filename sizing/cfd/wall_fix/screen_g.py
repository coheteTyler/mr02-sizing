import sys,json,math,warnings
warnings.filterwarnings("ignore")
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
import gen3d as G

Pd,Pox,ls=G.loads(5e5)
out=[]
for half in [15,20,25,30]:
 G.HALF=math.radians(half)
 for lmax in [3.,4.,5.]:
  for ri in [1/16,3/32,1/8,9/64]:
   for td in [0,10,20]:
    for chi in [0,20,40,60,80]:
     dd=G.doublet(ri,td,0,chi,lmax)
     for sb in [.12,.16,.20,.24]:
      for rho in [5/16,11/32,3/8,13/32,7/16,15/32,1/2]:
       Gp,C,d=G.gox(dd,sb,rho,0)
       pair,wall=G.webs(dd,Gp,d)
       web=min(min(pair.values()),min(wall.values()))*25.4
       if web<1:continue
       own,other=G.jet_clearance(dd,Gp,C)
       gap=min(own,other)*25.4
       if gap<.5:continue
       res=G.resultant(dd,C,d,Pd,Pox)
       if not res["inward"]:continue
       graze=math.degrees(math.asin(min(1,abs(float(d@dd["n"])))))
       if graze<25:continue
       tilt=max(math.degrees(math.acos(v[2])) for v in [dd["e1"],dd["e2"],d])
       if tilt>50:continue
       M=G.unit(Pd*dd["b"]+Pox*d)
       out.append(dict(half=half,lmax=lmax,ri=ri,td=td,chi=chi,sb=sb,rho=rho,
         web=round(web,2),gap=round(gap,2),graze=round(graze,1),
         cz=round(float(C[2]*25.4),2),zaxis=round(res["z_axis"]*25.4,2),
         M=np.round(M,3).tolist()))
out.sort(key=lambda o:(o["M"][0]))
print(len(out))
for half in [15,20,25,30]:
 print("===",half)
 for o in [v for v in out if v["half"]==half][:6]:print(o)
