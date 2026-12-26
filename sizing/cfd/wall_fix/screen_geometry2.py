import sys,json,math,warnings
warnings.filterwarnings('ignore')
sys.path[:0]=['/workspace/mr02/work/sizing/injector','/workspace/mr02/work/sizing']
import numpy as np
import gen3d as G
import gen3d_pick as P
Pd,Pox,ls=G.loads(5e5)

def ev(ri,td,lam,chi,sb,zf):
 dd=G.doublet(ri,td,lam,chi,4.)
 sol=G.solve_sb(dd,sb,zf,Pd,Pox,(.45,0.))
 if sol is None:return None
 rho,psi=sol
 if rho<=0 or abs(psi)>90:return None
 e=G.evaluate(ri,td,lam,chi,4.,psi,zf,Pd,Pox,ls,sol=(sb,rho))
 e['feasible']=bool(G.feasible(e))
 return dd,e

def score(dd,e):
 I=dd['I']*25.4
 C=np.array(e['C'])*25.4
 A=np.array([0.,0.,e['z_axis']*25.4])
 d=G.unit(A-C)
 mx=0
 # straight fan before GOX, deflected fan after GOX, to z=19 mm
 for phi in np.linspace(-50,50,21):
  a=math.radians(phi)
  v=math.cos(a)*dd['b']+math.sin(a)*dd['f']
  p=I+e['s_b']*25.4*v
  mx=max(mx,math.hypot(*p[:2]))
  # deflect the centerline, retain lateral fan spread
  w=G.unit(d+math.tan(a)*dd['f'])
  if w[2]<=0:return -999
  q=p+(19-p[2])/w[2]*w
  mx=max(mx,math.hypot(*q[:2]))
 return 15.875-mx

rows=json.load(open('/workspace/mr02/work/sizing/cfd/wall_fix/panel_c_wall_fix_rows.json'))
for n,r in rows.items():
 z=ev(r['r_i'],r['td'],r['lam'],r['chi'],r['s_b'],1.)
 dd,e=z
 print(n,'feasible',e['feasible'],'score',round(score(dd,e),2),'web',round(e['web_min']*25.4,2),'gap',round(e['gap']*25.4,2),'clear30',round(e['clear30']*25.4,2))

out=[]
for ri in [1/16,3/32,1/8,5/32]:
 for td in [-5,0,5,10,15,20]:
  for lam in [-10,0,10]:
   for chi in [0,20,40,60]:
    for sb in [.24,.32,.40]:
     for zf in [1.,1.25,1.5,2.]:
      z=ev(ri,td,lam,chi,sb,zf)
      if z is None:continue
      dd,e=z
      if not e['feasible'] or e['tilt_max']>50:continue
      out.append(dict(ri=ri,td=td,lam=lam,chi=chi,sb=sb,zf=zf,rho=round(e['rho'],4),psi=round(e['psi'],2),web=round(e['web_min']*25.4,2),gap=round(e['gap']*25.4,2),clear30=round(e['clear30']*25.4,2),score=round(float(score(dd,e)),2),graze=round(e['graze'],1),hot=bool(P.hotspot_ok(e))))
json.dump(out,open('/workspace/mr02/work/sizing/cfd/wall_fix/screen_geometry2.json','w'),indent=1)
print('count',len(out))
out.sort(key=lambda o:-o['score'])
for o in out[:25]:print(o)
