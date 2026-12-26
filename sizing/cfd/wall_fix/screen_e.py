import sys,json,math,warnings
warnings.filterwarnings("ignore")
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
import gen3d as G

Pd,Pox,ls=G.loads(5e5)
out=[]
for half in [20,25]:
 G.HALF=math.radians(half)
 for lmax in [4.,5.]:
  for ri in [1/16,3/32,1/8]:
   for td in [0,5,10,15,20]:
    for chi in [0,20,40,60,90]:
     dd=G.doublet(ri,td,0,chi,lmax)
     for sb in [.16,.20,.24,.28]:
      for rho in [.24,.28,.32,.36,.40,.44,.48]:
       for psi in [0,30,-30,60,-60,90]:
        Gp,C,d=G.gox(dd,sb,rho,psi)
        pair,wall=G.webs(dd,Gp,d)
        web=min(min(pair.values()),min(wall.values()))*25.4
        if web<1.2:continue
        own,other=G.jet_clearance(dd,Gp,C)
        gap=min(own,other)*25.4
        if gap<.7:continue
        res=G.resultant(dd,C,d,Pd,Pox)
        if not res["inward"] or res["miss"]*25.4>1.0:continue
        graze=math.degrees(math.asin(min(1,abs(float(d@dd["n"])))))
        if graze<20:continue
        tilt=max(math.degrees(math.acos(v[2])) for v in [dd["e1"],dd["e2"],d])
        if tilt>50:continue
        I=dd["I"]*25.4
        M=G.unit(Pd*dd["b"]+Pox*d)
        phi_max=40 if half==20 else 48
        mx=0
        for phi in [-phi_max,phi_max]:
         a=math.radians(phi)
         v=math.cos(a)*dd["b"]+math.sin(a)*dd["f"]
         p=I+sb*25.4*v
         w=M+math.tan(a)*dd["f"]
         q=p+(19-p[2])/w[2]*w
         mx=max(mx,float(np.linalg.norm(p[:2])),float(np.linalg.norm(q[:2])))
        end=C*25.4+6*d
        if end[2]>18.8:continue
        out.append(dict(half=half,lmax=lmax,ri=ri,td=td,chi=chi,sb=sb,rho=rho,psi=psi,
          web=round(web,2),gap=round(gap,2),graze=round(graze,1),clear=round(15.875-mx,2),
          cz=round(float(C[2]*25.4),2),zaxis=round(res["z_axis"]*25.4,2),miss=round(res["miss"]*25.4,2)))
out.sort(key=lambda o:-o["clear"])
json.dump(out,open("/workspace/mr02/work/sizing/cfd/wall_fix/screen_e.json","w"),indent=1)
print("count",len(out))
for o in out[:25]:print(o)
