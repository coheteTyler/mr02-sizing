"""Compare the two halves of the panel e averaging window."""
import json, sys
from pathlib import Path
import numpy as np
CFD=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(CFD.parent))
sys.path.insert(0,str(CFD/"mse13"))
from cfd.openfoam import read_internal_vector
from cfd.geometries import mr02_chamber_mixing as m3
from avg_fields import time_dirs

c=CFD/"runs/tier3_exact_e"
v=m3.read_mesh_fields(c)["volumes"]

def mean(t0,t1):
 ts=time_dirs(c,t0,t1)
 t=np.array([float(x) for x in ts])
 w=np.zeros(len(t))
 w[:-1]+=np.diff(t)/2
 w[1:]+=np.diff(t)/2
 w/=w.sum()
 acc=np.zeros((len(v),3))
 for wi,tm in zip(w,ts):
  acc += wi*read_internal_vector(c/tm/"U")
 return acc, [float(t[0]),float(t[-1]),len(ts)]

a,ia=mean(.00999,.02001)
b,ib=mean(.01999,.03001)
full=read_internal_vector(c/"2000/U")
def rms(x): return float(np.sqrt(np.sum(v*np.sum(x*x,axis=1))/v.sum()))
out={"first_window":ia,"second_window":ib,
     "rms_velocity_difference_m_s":rms(a-b),
     "rms_mean_velocity_m_s":rms(full),
     "relative_difference":rms(a-b)/rms(full)}
(CFD/"mse13/panel_e_stationarity.json").write_text(json.dumps(out,indent=2)+"\n")
print(out)
