import re, sys
from pathlib import Path
cfd=Path(__file__).resolve().parents[1]
for name in ["tier3_ring_1p5in_c","tier3_ring_2p0in_c","tier3_bare_long_c"]:
 c=cfd/"runs"/name
 for fn in ["log.simpleFoam","log.scalarTransportFoam.fuel_marker","log.scalarTransportFoam.ox_marker"]:
  p=c/fn
  if not p.exists(): continue
  blocks=re.split(r"\nTime = ",p.read_text(errors="replace"))[1:]
  print("==",name,fn,"steps",len(blocks))
  for i,b in enumerate(blocks):
   if (i+1)%50==0 or i==len(blocks)-1:
    res={}
    for k,v in re.findall(r"Solving for (\w+), Initial residual = ([\d.eE+-]+)",b):
     res.setdefault(k,float(v))
    ex=re.findall(r"ClockTime = (\d+)",b)
    print(b.splitlines()[0], {k:f"{v:.2e}" for k,v in res.items()}, "clock",ex[-1] if ex else "")
p=cfd/"mse13/run_rings.log"
if p.exists(): print(p.read_text()[-2000:])
