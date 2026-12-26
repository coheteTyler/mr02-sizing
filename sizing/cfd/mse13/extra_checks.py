import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import summarize as s

path=s.OUT
d=json.loads(path.read_text())
extra={}
for tag,(c,z0) in s.CASES.items():
 g=s.cell_geometry(c)
 ft=d["rings"][tag]["flow"]["time_dir"]
 p=s.r.read_internal_scalar(c/ft/"p")*s.RHO
 U=s.r.read_internal_vector(c/ft/"U")
 out={"wall_static":[],"injector_static_Pa":None}
 n,st=s.r.read_boundary_info(c)["chamberWall"]
 oc=g["owner"][st:st+n]; area=np.linalg.norm(g["sf"][st:st+n],axis=1); z=g["cf"][st:st+n,2]
 for zz in np.arange(.005,.136,.005):
  m=np.abs(z-zz)<=.0025
  if m.any():
   out["wall_static"].append({"z_mm":float(zz*1000),"p_Pa":s.wavg(p[oc[m]],area[m])})
 n,st=s.r.read_boundary_info(c)["injectorFace"]
 oc=g["owner"][st:st+n]; area=np.linalg.norm(g["sf"][st:st+n],axis=1)
 out["injector_static_Pa"]=s.wavg(p[oc],area)
 # Inlet mechanical-energy flux, signed.
 p0=p+.5*s.RHO*np.sum(U*U,axis=1)
 num=0.; den=0.
 for inlet in s.r.m3.element_inlets("c",s.r.m3.mixing_operating_point(5)):
  n,st=s.r.read_boundary_info(c)[inlet["name"]]
  q=-s.expand(s.read_patch_flux(c/ft/"phi",inlet["name"]),n)
  num += float(np.sum(q*p0[g["owner"][st:st+n]]))
  den += float(q.sum())
 out["inlet_adjacent_p0_Pa"]=num/den
 n,st=s.r.read_boundary_info(c)["outlet"]
 q=s.expand(s.read_patch_flux(c/ft/"phi","outlet"),n)
 out["outlet_adjacent_p0_Pa"]=float(np.sum(q*p0[g["owner"][st:st+n]])/q.sum())
 out["inlet_to_outlet_p0_Pa"]=out["inlet_adjacent_p0_Pa"]-out["outlet_adjacent_p0_Pa"]
 extra[tag]=out

q=d["reference"]["dynamic_pressure_cold_model_Pa"]
qh=d["reference"]["dynamic_pressure_hot_Pa"]
for tag in ("ring_1p5in","ring_2p0in"):
 e=extra[tag]; b=extra["bare"]
 comp={}
 for key in ("injector_static_Pa","inlet_to_outlet_p0_Pa"):
  dp=e[key]-b[key]
  comp[key]={"ring_Pa":e[key],"bare_Pa":b[key],"net_Pa":dp,"K":dp/q,
             "hot_scaled_Pa":dp/q*qh,"hot_scaled_percent_5bar":100*dp/q*qh/5e5}
 extra[tag]["vs_bare"]=comp
d["global_pressure_checks"]=extra
path.write_text(json.dumps(d,indent=2)+"\n")
for tag in extra:
 print(tag,{k:v for k,v in extra[tag].items() if k!="wall_static"})
for tag in ("ring_1p5in","ring_2p0in"):
 print("==",tag)
 print([(round(x["z_mm"],1),round(x["mean_uz_m_s"],2)) for x in d["rings"][tag]["reattachment"]["profile"][:25]])
 print("upstream",[(round(x["z_mm"],1),round(x["mean_uz_m_s"],2)) for x in d["rings"][tag]["recirculation"]["upstream_profile"]])
