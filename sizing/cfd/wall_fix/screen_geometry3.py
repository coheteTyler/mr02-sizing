import sys, json, math, warnings
warnings.filterwarnings("ignore")
sys.path[:0] = ["/workspace/mr02/work/sizing/injector", "/workspace/mr02/work/sizing"]
import numpy as np
import gen3d as G

Pd, Pox, ls = G.loads(5e5)
out = []
for ri in [1/16, 3/32, 1/8, 5/32, 3/16]:
 for td in [0, 5, 10, 15, 20, 25]:
  for lam in [-15, -10, -5, 0, 5, 10, 15]:
   for chi in [0, 15, 30, 45, 60, 75, 90]:
    dd = G.doublet(ri, td, lam, chi, 4.)
    for sb in [.20, .24, .28, .32, .36, .40, .48, .56, .64]:
     for zf in [.75, 1., 1.5, 2., 3.]:
      sol = G.solve_sb(dd, sb, zf, Pd, Pox, (.35, 0.))
      if sol is None: continue
      rho, psi = sol
      if not (0 < rho < .6): continue
      Gp, C, d = G.gox(dd, sb, rho, psi)
      pair, wall = G.webs(dd, Gp, d)
      web = min(min(pair.values()), min(wall.values()))
      if web < G.WEB: continue
      own, other = G.jet_clearance(dd, Gp, C)
      if min(own, other) < G.GMIN: continue
      res = G.resultant(dd, C, d, Pd, Pox)
      if not res["inward"]: continue
      tilt = max(math.degrees(math.acos(v[2])) for v in [dd["e1"], dd["e2"], d])
      if tilt > 50: continue
      I = dd["I"]*25.4
      M = G.unit(Pd*dd["b"] + Pox*d)
      mx = 0.
      for phi in np.linspace(-55,55,23):
       a = math.radians(phi)
       v = math.cos(a)*dd["b"] + math.sin(a)*dd["f"]
       p = I + sb*25.4*v
       w = M + math.tan(a)*dd["f"]
       q = p + (19-p[2])/w[2]*w
       mx = max(mx, float(np.linalg.norm(p[:2])), float(np.linalg.norm(q[:2])))
      out.append(dict(ri=ri,td=td,lam=lam,chi=chi,sb=sb,zf=zf,rho=round(rho,4),psi=round(psi,2),
                      web=round(web*25.4,2),gap=round(min(own,other)*25.4,2),
                      clear55=round(15.875-mx,2),cz=round(float(C[2]*25.4),2)))
out.sort(key=lambda o:-o["clear55"])
json.dump(out,open("/workspace/mr02/work/sizing/cfd/wall_fix/screen_geometry3.json","w"),indent=1)
print("count",len(out))
for o in out[:30]: print(o)
