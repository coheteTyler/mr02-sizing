import sys, json, math, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0,'/workspace/mr02/work/sizing')
sys.path.insert(0,'/workspace/mr02/work/sizing/injector')
import numpy as np
import gen3d as G
import gen3d_pick as P
Pd,Pox,ls=G.loads(5e5)
print('loads',Pd,Pox,ls,'D',G.D_D,'web',G.WEB,G.GMIN)
out=[]
for ri in [1/16,3/32,1/8,9/64,5/32]:
 for td in [-13,-5,0,5,10,15,20]:
  for chi in [0,10,20,30,40]:
   dd=G.doublet(ri,td,0,chi,4.)
   for sb in [.16,.20,.24,.28,.32,.36]:
    sol=G.solve_sb(dd,sb,1.,Pd,Pox,(.45,0.))
    if sol is None: continue
    rho,psi=sol
    if rho<=0 or abs(psi)>1: continue
    e=G.evaluate(ri,td,0,chi,4.,psi,1.,Pd,Pox,ls,sol=(sb,rho))
    if not G.feasible(e): continue
    I=dd['I']*25.4
    f=dd['f']; b=dd['b']
    mx=0
    for phi in np.linspace(-50,50,41):
      a=math.radians(phi)
      v=math.cos(a)*b+math.sin(a)*f
      if v[2]<=0:
        mx=999;break
      for z in [I[2],19]:
        p=I+(z-I[2])/v[2]*v
        mx=max(mx,math.hypot(p[0],p[1]))
    e["feasible"]=True
    out.append(dict(ri=ri,td=td,chi=chi,sb=sb,rho=round(rho,4),web=round(e['web_min']*25.4,3),gap=round(e['gap']*25.4,3),gapo=round(e['gap_other']*25.4,3),clear30=round(e['clear30']*25.4,2),straight50=round(15.875-mx,2),graze=round(e['graze'],1),tilt=round(e['tilt_max'],1),hot=bool(P.hotspot_ok(e)),strict=bool(P.strict_ok(e))))
json.dump(out,open('/workspace/mr02/work/sizing/cfd/wall_fix/screen_geometry.json','w'),indent=1)
print('feasible',len(out))
for td in [-13,-5,0,5,10,15,20]:
 arr=[o for o in out if o['td']==td]
 arr.sort(key=lambda o:-(o['straight50']+.2*o['clear30']))
 print('td',td,'count',len(arr))
 for o in arr[:5]: print(o)
