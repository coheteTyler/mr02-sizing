import sys,json,math,warnings
warnings.filterwarnings("ignore")
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
import gen3d as G

Pd,Pox,ls=G.loads(5e5)
out=[]
for half in [20,25,30]:
 G.HALF=math.radians(half)
 for lmax in [4.,5.]:
  for ri in [1/16,3/32,1/8,5/32]:
   for td in [10,20,30]:
    for chi in [0,30,60,90]:
     dd=G.doublet(ri,td,0,chi,lmax)
     for sb in [.16,.20,.24,.28]:
      C=dd["I"]+sb*dd["b"]
      for rho in [.20,.28,.36,.44,.52]:
       for psi in range(0,360,45):
        Gp,C,d=G.gox(dd,sb,rho,psi)
        pair,wall=G.webs(dd,Gp,d)
        web=min(min(pair.values()),min(wall.values()))*25.4
        if web<1.0:continue
        own,other=G.jet_clearance(dd,Gp,C)
        gap=min(own,other)*25.4
        if gap<.5:continue
        res=G.resultant(dd,C,d,Pd,Pox)
        if not res["inward"]:continue
        graze=math.degrees(math.asin(min(1,abs(float(d@dd["n"])))))
        if graze<20:continue
        tilt=max(math.degrees(math.acos(v[2])) for v in [dd["e1"],dd["e2"],d])
        if tilt>55:continue
        end=C*25.4+6*d
        if end[2]>18.5:continue
        I=dd["I"]*25.4
        M=G.unit(Pd*dd["b"]+Pox*d)
        # Estimate lateral splash: directions from I with 60% axial and lateral components.
        mx=0.
        for phi in np.linspace(-70,70,15):
         a=math.radians(phi)
         v=math.cos(a)*dd["b"]+math.sin(a)*dd["f"]
         if v[2]<=.1:
           mx=99;break
         p=I+(19-I[2])/v[2]*v
         mx=max(mx,float(np.linalg.norm(p[:2])))
        out.append(dict(half=half,lmax=lmax,ri=ri,td=td,chi=chi,sb=sb,rho=rho,psi=psi,
          web=round(web,2),gap=round(gap,2),graze=round(graze,1),clear=round(15.875-mx,2),
          cz=round(float(C[2]*25.4),2),miss=round(res["miss"]*25.4,2),
          M=np.round(M,3).tolist()))
out.sort(key=lambda o:(-o["clear"]))
json.dump(out,open("/workspace/mr02/work/sizing/cfd/wall_fix/screen_f.json","w"),indent=1)
print("count",len(out))
for half in [30,25,20]:
 print("half",half)
 arr=[o for o in out if o["half"]==half]
 for o in arr[:8]:print(o)
