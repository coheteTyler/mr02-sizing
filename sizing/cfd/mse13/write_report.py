"""Generate numerical tables for section 11."""
import json
from pathlib import Path
CFD=Path(__file__).resolve().parents[1]
d=json.loads((CFD/"results/tier3_exact_and_ring_summary.json").read_text())
P=d["panels"]; R=d["rings"]; ref=d["reference"]
L=[]
def add(x=""): L.append(x)
def table(title,head,rows):
 add("**"+title+"**"); add()
 add("| "+" | ".join(head)+" |")
 add("|"+"|".join(["---"]*len(head))+"|")
 for row in rows: add("| "+" | ".join(str(x) for x in row)+" |")
 add()
def ml(x): return "not reached" if x is None else f'{x["z_mm"]:.1f}'
names={"bare":"Bare","ring_1p5in":"Ring 1-1/2 in (38.1 mm)","ring_2p0in":"Ring 2 in (50.8 mm)"}
tags=list(names)
T={}
def save(k):
 T[k]="\n".join(L); L.clear()

rows=[]
for p in "ace":
 a=P[p]; e=a["exit_70mm"]; w=a["wall_all"]
 rows.append([p,"steady RANS" if p!="e" else "URANS, 10-30 ms",f'{e["mixing_index"]:.5f}',
 f'{a["outlet"]["mixing_index"]:.5f}',f'{e["wall_mean_OF"]:.4f}',f'{w["mean_OF"]:.4f}',
 f'{w["max_OF"]:.4f} (z = {w["peak_z_mm"]:.2f} mm)',ml(a["mixing_length"]["0.95"]),ml(a["mixing_length"]["0.99"])])
table("Panel comparison, PREDICTED",["Panel","Flow","MI at 70 mm","Outlet MI","Wall mean O/F at 70 mm","Wall mean O/F, all walls","Peak wall O/F, all walls","z at MI 0.95 [mm]","z at MI 0.99 [mm]"],rows)
table("Axial mixing index, PREDICTED",["z [mm]","a","c","e"],
 [[f'{P["a"]["axial"][i]["z_mm"]:.0f}']+[f'{P[p]["axial"][i]["mixing_index"]:.5f}' for p in "ace"] for i in range(8)])
table("Axial wall O/F, mean / maximum, PREDICTED",["z [mm]","a","c","e"],
 [[f'{P["a"]["wall_of"][i]["z_mm"]:.0f}']+[f'{P[p]["wall_of"][i]["mean_OF"]:.4f} / {P[p]["wall_of"][i]["max_OF"]:.4f}' for p in "ace"] for i in range(8)])
rows=[]
for p in "ace":
 lo,hi=P[p]["velocity_scale_range"]
 rows.append([p,f"{lo:.4f} to {hi:.4f}",f"{lo**2:.3f} to {hi**2:.3f}",f'{P[p]["scalar"]["DT_m2_s"]:.6f}'])
table("Inlet velocity correction",["Panel","Velocity scale lambda","Momentum-flux factor lambda^2","D [m2/s]"],rows)
save("PANELS")

rows=[]
for t in tags:
 a=R[t]; f=a["flow"]; res=f["final_residuals"]; m=a["scalar"]["markers"]
 rows.append([names[t],f'{a["n_cells"]:,}',f["iterations"],f'{res["p"]:.2e}',
 f'{max(res["Ux"],res["Uy"],res["Uz"]):.2e}',f'{res["k"]:.2e}',f'{res["omega"]:.2e}',
 "yes" if f["converged"] else "**no**",
 f'{m["fuel_marker"]["final_residual_T"]:.2e} / {m["ox_marker"]["final_residual_T"]:.2e}',
 f'{a["scalar"]["DT_m2_s"]:.6f}'])
table("Long-chamber convergence",["Case","Cells","Flow iterations","p","max U","k","omega","Meets flow limits","Scalar residual fuel / ox","D [m2/s]"],rows)
save("CONVERGENCE")

rows=[]
for t in tags[1:]:
 for k,label in [("dp_forward_flux_Pa","Forward-flux total"),("dp_area_Pa","Volume-averaged total"),("dp_static_Pa","Volume-averaged static")]:
  c=R[t]["pressure_comparison"][k]
  rows.append([names[t],label,f'{c["ring_Pa"]:.1f}',f'{c["bare_Pa"]:.1f}',f'{c["net_Pa"]:.1f}',
  f'{c["net_bar"]:.5f}',f'{c["net_percent_of_5bar"]:.3f}%',f'{c["K_net"]:.2f}',
  f'{c["hot_scaled_net_Pa"]:.0f}',f'{c["hot_scaled_net_bar"]:.3f}',
  f'{c["hot_scaled_net_percent_of_5bar"]:.2f}%',f'{c["hot_scaled_vs_1d_percent"]:+.0f}%'])
table("Pressure differences, PREDICTED",["Case","Definition","Ring CFD [Pa]","Bare CFD [Pa]","Net CFD [Pa]","Net CFD [bar]","Net CFD / 5 bar","K net","Hot-scaled [Pa]","Hot-scaled [bar]","Hot-scaled / 5 bar","Hot-scaled vs 1D"],rows)
rows=[]
for t in tags[1:]:
 c=d["global_pressure_checks"][t]["vs_bare"]["injector_static_Pa"]
 rows.append([names[t],f'{c["ring_Pa"]:.1f}',f'{c["bare_Pa"]:.1f}',f'{c["net_Pa"]:.1f}',f'{c["K"]:.2f}',f'{c["hot_scaled_Pa"]:.0f}',f'{c["hot_scaled_percent_5bar"]:.2f}%'])
table("Injector-face static pressure relative to outlet, PREDICTED",["Case","Ring [Pa]","Bare [Pa]","Difference [Pa]","K","Hot-scaled [Pa]","Hot-scaled / 5 bar"],rows)
save("PRESSURE")

rows=[]
for t in tags:
 a=R[t]; at={round(x["z_mm"]):x["mixing_index"] for x in a["axial"]}
 w=a["wall_regions"]["common_downstream"]
 rows.append([names[t],f'{at[70]:.5f}',f'{at[130]:.5f}',f'{a["outlet"]["mixing_index"]:.5f}',
 ml(a["mixing_length"]["0.95"]),ml(a["mixing_length"]["0.99"]),f'{w["mean_OF"]:.4f}',f'{w["max_OF"]:.4f}'])
table("Ring mixing, PREDICTED",["Case","MI at 70 mm","MI at 130 mm","Outlet MI at 140 mm","z at MI 0.95 [mm]","z at MI 0.99 [mm]","Common downstream wall mean O/F","Common downstream wall peak O/F"],rows)
for t in tags[1:]:
 red=R[t]["mixing_vs_bare"]["outlet_unmixed_reduction_percent"]
 add(f'- {names[t]}: outlet unmixed fraction (1-MI) is reduced by {red:.1f}% relative to bare.')
add()
zs=[5,10,20,30,35,40,45,50,55,60,70,80,100,120,130]
maps={t:{round(x["z_mm"]):x["mixing_index"] for x in R[t]["axial"]} for t in tags}
table("Axial mixing index, long chamber, PREDICTED",["z [mm]"]+[names[t] for t in tags],[[z]+[f"{maps[t][z]:.5f}" for t in tags] for z in zs])
save("MIXING")

rows=[]
for t in tags[1:]:
 a=R[t]; z0=a["ring_z0_m"]; rec=a["recirculation"]
 rows.append([names[t],f'{z0*1000:.1f} to {(z0+.1875*.0254)*1000:.3f}',
 f'{rec["downstream_connected_length_m"]*1000:.2f}',f'{rec["downstream_connected_length_over_D"]:.3f}',
 f'{rec["downstream_connected_length_over_step"]:.2f}',f'{rec["upstream_connected_length_m"]*1000:.2f}'])
table("Recirculation, PREDICTED",["Case","Ring extent z [mm]","Downstream recirculation [mm]","Length / D","Length / radial step","Upstream connected reverse flow [mm]"],rows)
rows=[]
for t in tags[1:]:
 a=R[t]; w=a["wall_regions"][t]; b=R["bare"]["wall_regions"][t]
 for key,label in [("upstream_5mm","Chamber wall, 5 mm upstream"),("downstream_10mm","Chamber wall, 10 mm downstream"),("downstream","Chamber wall, all downstream")]:
  rows.append([names[t],label,f'{w[key]["mean_OF"]:.4f}',f'{w[key]["max_OF"]:.4f}',f'{b[key]["mean_OF"]:.4f}',f'{b[key]["max_OF"]:.4f}'])
 for key,label in [("upstream_face","Ring upstream face"),("bore","Ring bore"),("downstream_face","Ring downstream face")]:
  f=a["ring_face_of"][key]
  rows.append([names[t],label,f'{f["mean_OF"]:.4f}',f'{f["max_OF"]:.4f}',"-","-"])
table("Local wall and ring-face O/F, PREDICTED",["Case","Surface","Mean O/F","Peak O/F","Bare mean O/F","Bare peak O/F"],rows)
save("RECIRC")

rows=[]
for label,a in [(f"Panel {p}",P[p]) for p in "ace"]+[(names[t],R[t]) for t in tags]:
 b=a["balance"]
 rows.append([label,f'{b["diesel_in_kg_s"]:.6f}',f'{b["gox_in_kg_s"]:.6f}',f'{b["OF_in"]:.5f}',
 f'{b["OF_in_total"]:.5f}',f'{100*b["diesel_balance_rel"]:+.2f}%',
 f'{100*b["diesel_total_balance_rel"]:+.2f}%',f'{100*b["gox_total_balance_rel"]:+.2f}%'])
table("Marker balance, PREDICTED",["Case","Convective diesel in [kg/s]","Convective GOX in [kg/s]","Convective O/F","O/F including inlet diffusion","Diesel outlet vs convective inlet","Diesel outlet vs total inlet","GOX outlet vs total inlet"],rows)
save("BALANCE")

doc=(CFD/"mse13/doc_intro.md").read_text()+"\n"+(CFD/"mse13/doc_results.md").read_text()
for k,v in T.items():
 doc=doc.replace("{{"+k+"}}",v)
assert "{{" not in doc
(CFD/"D_cfd_sec11_tier3_ring.md").write_text(doc)
print(CFD/"D_cfd_sec11_tier3_ring.md")
