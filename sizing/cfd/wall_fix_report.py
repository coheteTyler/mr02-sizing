"""Build the compact wall-fix summary and figure. All CFD values PREDICTED."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
sys.path.insert(0, str(ROOT.parent / "injector"))

from cfd import wall_fix_post as P
from cfd.wall_fix_compact import BOX_MM, FIXED, GRIDS, SEGMENTS, R_MM, case_path, segment_counts


def build():
    baseline_path = ROOT / "wall_fix" / "baseline_history.json"
    baseline = json.loads(baseline_path.read_text())
    fixed = {k: P.analyse(case_path(k), FIXED) for k in GRIDS}
    hs = [fixed[k]["h_mm"] for k in GRIDS]
    convergence = {m: P.gci([fixed[k][m] for k in GRIDS], hs) for m in P.METRICS}
    bh = [baseline[k]["h_mm"] for k in GRIDS]
    bconv = {m: P.gci([baseline[k][m] for k in GRIDS], bh) for m in P.METRICS}
    angles = list(range(20, 61, 5))
    sensitivity = {
        n: [P.analytic(n, a) for a in angles] for n in ("panel_c", FIXED)
    }
    fine = fixed["fine"]
    comparison = {}
    for n, d in (("panel_c", baseline["fine"]), (FIXED, fine)):
        comparison[n] = {
            "30": P.analytic(n, 30.0),
            "cfd_angle": P.analytic(n, d["fan_half_angle_deg"]),
        }
    summary = dict(
        status="PREDICTED", openfoam_version="v1912", mpi_ranks=4, winner=FIXED,
        operating_point=dict(pc_bar=5.0, u_diesel_m_s=15.76, u_gox_m_s=180.5),
        drills=dict(diesel_in="1/16", diesel_mm=1.5875, gox_in="5/32", gox_mm=3.96875,
                    bore_in="1.25", bore_mm=31.75),
        domain=dict(local_box_mm=list(BOX_MM), segments=SEGMENTS,
                    segment_counts={k: segment_counts(k) for k in GRIDS}),
        geometry=P.geometry_report(),
        performance=P.performance(),
        baseline=baseline, fixed=fixed,
        baseline_gci=bconv, gci=convergence,
        analytic_comparison=comparison, analytic_sensitivity=sensitivity,
    )
    trials = {}
    for case, name in (
        ("wallfix_C_compact_coarse", "C_inward_axial"),
        ("wallfix_C_compact_medium", "C_inward_axial"),
        ("wallfix_D_compact_coarse", "D_narrow_inward"),
        ("wallfix_E_compact_coarse", "E_inward_early_gox"),
        ("wallfix_E_compact_medium", "E_inward_early_gox"),
        ("wallfix_E_compact_fine", "E_inward_early_gox"),
        ("wallfix_F_compact_coarse", "F_inward_tilt"),
    ):
        path = P.RUNS_DIR / case
        if path.exists():
            d = P.analyse(path, name)
            trials[case] = {k: d[k] for k in (
                "status", "geometry", "cells", "h_mm", "clearance_mm", "fan_half_angle_deg",
                "bypass_pct", "late_min_snapshot_clearance_mm", "side_boundary_liquid_cells",
                "side_boundary_max_alpha", "wall_time_s")}
    summary["rejected_trials"] = trials
    P.SUMMARY_PATH.write_text(json.dumps(summary, indent=2))
    return summary


def averaged(case):
    grid = P.Grid(case)
    fields = [P.read_internal_scalar(p / "alpha.diesel")
              for t, p in P.list_time_dirs(case) if t >= 1.2e-3 - 1e-9]
    return grid, np.mean(fields, axis=0)


def plot(s):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    
    fig, axs = plt.subplots(2, 3, figsize=(16, 10), dpi=150)
    th = np.linspace(0, 2*np.pi, 361)
    panels = [
        (axs[0,0], P.RUNS_DIR / P.BASELINE["fine"], "panel_c", s["baseline"]["fine"], "(a) Baseline panel c, fine"),
        (axs[0,1], case_path("fine"), FIXED, s["fixed"]["fine"], "(b) Candidate geometry D, fine"),
    ]
    for ax, case, name, d, title in panels:
        grid, a = averaged(case)
        cc = grid.cc * 1e3
        m = (cc[:,2] >= 4) & (cc[:,2] <= 19) & (a >= 0.01)
        sc = ax.scatter(cc[m,0], cc[m,1], c=np.clip(a[m],0,1), s=5, cmap="viridis",
                        vmin=0, vmax=1, rasterized=True)
        ax.plot(R_MM*np.cos(th), R_MM*np.sin(th), "k-", lw=1.6, label="Bore R = 15.875 mm")
        x0,x1,y0,y1,_,_ = grid.box
        corners = np.array([[x0,y0,0],[x1,y0,0],[x1,y1,0],[x0,y1,0],[x0,y0,0]]) @ grid.T
        ax.plot(corners[:,0],corners[:,1],"--",color="0.4",lw=1,label="CFD domain")
        g = P.load_angled_panel(name, P.ROWS_PATH)
        for sign in (-1,1):
            phi = math.radians(d["fan_half_angle_deg"])
            v = math.cos(phi)*g["b"] + sign*math.sin(phi)*g["f"]
            I = g["I"]*1e3
            end = I + (19-I[2])/v[2]*v
            ax.plot([I[0],end[0]],[I[1],end[1]],":",color="crimson",lw=1.2,
                    label="Straight fan edges" if sign == -1 else None)
        p = d["max_radius_xyz_mm"]
        ax.plot(p[0],p[1],"x",color="red",ms=8,mew=2,label="Outermost diesel, alpha >= 0.05")
        ax.plot(g["G"][0]*1e3,g["G"][1]*1e3,"o",mfc="none",mec="tab:orange",ms=9,mew=1.5,label="GOX inlet")
        ax.set(xlim=(-19,19),ylim=(-19,19),xlabel="x (mm)",ylabel="y (mm)",aspect="equal")
        ax.set_title(f"{title}\nPREDICTED clearance {d['clearance_mm']:+.2f} mm".replace("\\n","\n"))
        worst = min((h for h in d["history"] if h["t_ms"] >= 1.2 - 1e-6), key=lambda h: h["clearance_mm"])
        q = worst["max_radius_xyz_mm"]
        ax.plot(q[0], q[1], "+", color="magenta", ms=10, mew=2,
                label=f"Outermost late snapshot ({worst['clearance_mm']:+.2f} mm)")
        pass
        ax.grid(alpha=.2)
    fig.colorbar(sc,ax=axs[0,1],fraction=.046,pad=.03,label="Time-averaged diesel volume fraction")
    handles, labels = axs[0,1].get_legend_handles_labels()
    labels = ["Outermost late snapshot" if x.startswith("Outermost late snapshot") else x for x in labels]
    fig.legend(handles, labels, loc="lower center", ncol=6, fontsize=9, frameon=False)

    ax=axs[0,2]
    colors={"coarse":"tab:blue","medium":"tab:orange","fine":"tab:green"}
    for k in GRIDS:
        for data,style,label in ((s["baseline"],"--","baseline"),(s["fixed"],"-","fixed")):
            h=data[k]["history"]
            ax.plot([v["t_ms"] for v in h],[v["clearance_mm"] for v in h],style,
                    marker="o",ms=3,color=colors[k],label=f"{label} {k}")
    ax.axhline(0,color="k",lw=1)
    ax.axvspan(1.2,1.8,color="0.9",zorder=-1)
    ax.set(xlabel="Time (ms)",ylabel="Instantaneous wall clearance (mm)",
           title="(c) Time history, PREDICTED")
    ax.legend(fontsize=7,ncol=2)
    ax.grid(alpha=.2)

    for ax,m,title in (
        (axs[1,0],"clearance_mm","(d) Wall-clearance grid convergence"),
        (axs[1,1],"bypass_pct","(e) GOX-bypass grid convergence"),
    ):
        for data,conv,color,label in (
            (s["baseline"],s["baseline_gci"],"tab:red","Baseline c"),
            (s["fixed"],s["gci"],"tab:blue","Candidate D"),
        ):
            hh=[data[k]["h_mm"] for k in GRIDS]
            yy=[data[k][m] for k in GRIDS]
            ax.plot(hh,yy,"o-",color=color,label=label)
            g=conv[m]
            if g.get("extrapolated") is not None and label=="Candidate D":
                if m == "bypass_pct" and not (0 <= g["extrapolated"] <= 100):
                    ax.text(.03, .95, "Formal bypass extrapolation is unphysical" + chr(10) +
                            f"({g['extrapolated']:.1f}%); not grid-converged",
                            transform=ax.transAxes, va="top", fontsize=8, color=color)
                    continue
                ax.plot([0],[g["extrapolated"]],"*",ms=11,color=color,label="Candidate D extrapolated")
                ax.errorbar([hh[-1]],[yy[-1]],yerr=[g["uncertainty_abs"]],fmt="none",
                            ecolor=color,capsize=4,label="Candidate D fine GCI band")
        if m=="clearance_mm":
            ax.axhline(0,color="k",lw=1)
            if s["gci"]["clearance_mm"]["p"] is None:
                ax.text(.03,.95,"Candidate D: formal GCI undefined" + chr(10) +
                        "(" + s["gci"]["clearance_mm"]["kind"] + ")",
                        transform=ax.transAxes,va="top",fontsize=8,color="tab:blue")
        ax.set(xlabel="Representative cell size h (mm)",ylabel=P.METRICS[m],
               title=title+", PREDICTED")
        ax.set_xlim(left=-.02)
        ax.grid(alpha=.2)
        ax.legend(fontsize=8)

    ax=axs[1,2]
    for n,color,label in (("panel_c","tab:red","Baseline c"),(FIXED,"tab:blue","Candidate D")):
        arr=s["analytic_sensitivity"][n]
        x=[v["phi_deg"] for v in arr]
        ax.plot(x,[v["deflected_clearance_mm"] for v in arr],"-",color=color,label=f"{label}, GOX-deflected rays")
        ax.plot(x,[v["straight_clearance_mm"] for v in arr],"--",color=color,label=f"{label}, straight rays")
    g=s["gci"]["clearance_mm"]
    fine=s["fixed"]["fine"]
    ax.plot([fine["fan_half_angle_deg"]],[fine["clearance_mm"]],"ko",label="Candidate D fine VOF")
    if g.get("uncertainty_abs") is not None:
        ax.errorbar([fine["fan_half_angle_deg"]],[fine["clearance_mm"]],
                    yerr=[g["uncertainty_abs"]],fmt="none",ecolor="k",capsize=4)
    ax.axhline(0,color="k",lw=1)
    ax.set(xlabel="Fan half-angle (deg)",ylabel="Wall clearance (mm)",
           title="(f) Fan-angle sensitivity, PREDICTED")
    ax.grid(alpha=.2)
    ax.legend(fontsize=7)

    fig.suptitle("MR-02 panel c wall-contact study — cold-flow 3D VOF, Pc = 5 bar — PREDICTED",fontsize=14)
    fig.tight_layout(rect=(0,.035,1,.96))
    fig.savefig(P.PLOT_PATH)
    plt.close(fig)


if __name__ == "__main__":
    summary = build()
    plot(summary)
    print(P.SUMMARY_PATH)
    print(P.PLOT_PATH)
