import sys,json,math,warnings
warnings.filterwarnings("ignore")
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
import gen3d as G
import gen3d_pick as P
Pd,Pox,ls=G.loads(5e5)
out=[]
for half in [15,20]:
 G.HALF=math.radians(half)
 for lmax in [4.,5.]:
  for ri in [3/32,1/8,9/64]:
   for td in [-5,0,5]:
    for chi in [0,20,40,60]:
     dd=G.doublet(ri,td,0,chi,lmax)
     for sb in [.20,.24,.28,.32,.36]:
      sol=G.solve_sb(dd,sb,1.,Pd,Pox,(.35,0.))
      if sol is None:continue
      rho,psi=sol
      if not 0<rho<.6:continue
      e=G.evaluate(ri,td,0,chi,lmax,psi,1.,Pd,Pox,ls,sol=(sb,rho))
      if not G.feasible(e):continue
      if e["graze"]<15:continue
      Gp,C,d=G.gox(dd,sb,rho,psi)
      end=C*25.4+6*d
      if end[2]>18.8:continue
      out.append(dict(half=half,lmax=lmax,ri=ri,td=td,chi=chi,sb=sb,rho=round(rho,4),
        web=round(e["web_min"]*25.4,2),gap=round(min(e["gap"],e["gap_other"])*25.4,2),
        graze=round(e["graze"],1),clear30=round(e["clear30"]*25.4,2),cz=round(float(C[2]*25.4),2)))
out.sort(key=lambda o:(o["half"],-min(o["web"],o["gap"]*2),-o["clear30"]))
for o in out:print(o)
