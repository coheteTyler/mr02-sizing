import sys,json,math,warnings
warnings.filterwarnings("ignore")
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
import gen3d as G
Pd0,Pox,ls=G.loads(5e5)
out=[]
for half in [10,15,20]:
 G.HALF=math.radians(half)
 Pd=Pd0*math.cos(G.HALF)/math.cos(math.radians(30))
 for lmax in [2.,3.,4.]:
  for ri in [1/32,1/16,3/32,1/8]:
   for td in [0,5,10,15,20]:
    for chi in [0,20,40,60,80,90]:
     dd=G.doublet(ri,td,0,chi,lmax)
     for sb in [.08,.12,.16,.20,.24]:
      for rho in [5/16,11/32,3/8,13/32,7/16,15/32,1/2]:
       Gp,C,d=G.gox(dd,sb,rho,0)
       if d[2]<=0:continue
       pair,wall=G.webs(dd,Gp,d)
       web=min(min(pair.values()),min(wall.values()))*25.4
       if web<1:continue
       own,other=G.jet_clearance(dd,Gp,C)
       gap=min(own,other)*25.4
       if gap<.5:continue
       res=G.resultant(dd,C,d,Pd,Pox)
       if not res["inward"]:continue
       graze=math.degrees(math.asin(min(1,abs(float(d@dd["n"])))))
       if graze<20:continue
       tilt=max(math.degrees(math.acos(min(1,v[2]))) for v in [dd["e1"],dd["e2"],d])
       if tilt>50:continue
       M=G.unit(Pd*dd["b"]+Pox*d)
       I=dd["I"]*25.4
       mx=0
       for a in np.linspace(-50,50,21):
        ar=math.radians(a)
        v=math.cos(ar)*dd["b"]+math.sin(ar)*dd["f"]
        pc=I+sb*25.4*v
        w=M+math.tan(ar)*dd["f"]
        for z in np.linspace(I[2],19,31):
         p=I+(z-I[2])/v[2]*v
         if z>pc[2]:p=pc+(z-pc[2])/w[2]*w
         mx=max(mx,float(np.hypot(p[0],p[1])))
       out.append(dict(clear=round(15.875-mx,2),half=half,lmax=lmax,ri=ri,td=td,chi=chi,sb=sb,rho=rho,
         web=round(web,2),gap=round(gap,2),graze=round(graze,1),iz=round(float(I[2]),2),
         cz=round(float(C[2]*25.4),2),zaxis=round(res["z_axis"]*25.4,2)))
out.sort(key=lambda o:-o["clear"])
print(len(out))
for half in [10,15,20]:
 print("===",half)
 for o in [v for v in out if v["half"]==half][:10]:print(o)
