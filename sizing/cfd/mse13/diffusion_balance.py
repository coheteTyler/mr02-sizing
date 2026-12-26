"""Estimate diffusive marker flux through fixed-value inlet patches."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import summarize as s

def inlet_diffusion(c, panel, marker, dt):
    if "exact" in c.name:
        g=s.r.m3.read_mesh_fields(c)
        poly=c/"constant/polyMesh"
        pts=s.rp.cell_geometry.__globals__["read_points"](poly)
        import re
        txt=(poly/"faces").read_text()
        faces=np.fromstring(txt[txt.index("\n(\n")+3:txt.rfind("\n)")].replace("("," ").replace(")"," "),sep=" ")
        faces=faces.reshape(-1,5)[:,1:].astype(int)
        cf=pts[faces].mean(axis=1)
        q=pts[faces]
        sf=.5*np.cross(q[:,2]-q[:,0],q[:,3]-q[:,1])
        g["cf"]=cf; g["sf"]=sf
    else:
        g=s.cell_geometry(c)
    field=s.r.read_internal_scalar(marker)
    out={"diesel":0.0,"gox":0.0}
    for inlet in s.r.m3.element_inlets(panel,s.r.m3.mixing_operating_point(5)):
        n,st=s.r.read_boundary_info(c)[inlet["name"]]
        oc=g["owner"][st:st+n]
        sb=s.expand(s.patch_values(marker,inlet["name"]),n)
        sf=g["sf"][st:st+n]
        area=np.linalg.norm(sf,axis=1)
        normal=sf/area[:,None]
        dist=np.abs(np.sum((g["cf"][st:st+n]-g["centers"][oc])*normal,axis=1))
        # Outward diffusive flux = -DT * gradient_outward * area.
        out[inlet["stream"]] += float(np.sum(dt*(sb-field[oc])/dist*area))
    return out

if __name__=="__main__":
 for p in "ace":
  c=s.r.RUNS/f"tier3_exact_{p}"
  d=json.loads((c/"exact_result.json").read_text())
  for label,key in [("fuel_marker","s_fuel"),("ox_marker","s_ox")]:
   f=c/d["scalar"][label]["time_dir"]/key
   print(p,label,inlet_diffusion(c,p,f,d["scalar"]["DT_m2_s"]))
