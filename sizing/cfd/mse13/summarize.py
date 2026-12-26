"""Extract the exact-area panel and mixing-ring comparison. All CFD values are PREDICTED."""
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

CFD = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CFD.parent))
sys.path.insert(0, str(CFD / "mse13"))
from cfd import run_tier3_exact_and_ring as r
from cfd.openfoam import read_patch_flux
import ring_post as rp
from mesh_geom import cell_geometry
from run_rings import CASES, marker_balance, expand, patch_values

OUT = CFD / "results/tier3_exact_and_ring_summary.json"
PC = 5.0e5
RHO = 6.28650376597987
IN = 0.0254


def wavg(a, w):
    return float(np.sum(a * w) / np.sum(w))


def stats(of, w):
    return {
        "mean_OF": wavg(of, w),
        "max_OF": float(np.max(of)),
        "min_OF": float(np.min(of)),
        "p95_OF": float(np.percentile(of, 95)),
        "n": int(len(of)),
    }


def mixing_length(axial, threshold, start_mm=0.0):
    """First station after which every sampled station remains at or above threshold."""
    rows = [a for a in axial if a["z_mm"] >= start_mm]
    if not rows or rows[-1]["mixing_index"] < threshold:
        return None
    i = len(rows) - 1
    while i > 0 and rows[i - 1]["mixing_index"] >= threshold:
        i -= 1
    if i == 0:
        return {"z_mm": rows[0]["z_mm"], "already_mixed_at_first_station": True}
    a, b = rows[i - 1], rows[i]
    f = (threshold - a["mixing_index"]) / (b["mixing_index"] - a["mixing_index"])
    return {"z_mm": float(a["z_mm"] + f * (b["z_mm"] - a["z_mm"])),
            "already_mixed_at_first_station": False}


def outlet_mixture(c, ft, fuel_file, ox_file):
    n = r.read_boundary_info(c)["outlet"][0]
    q = expand(read_patch_flux(c / ft / "phi", "outlet"), n)
    sf = expand(patch_values(fuel_file, "outlet"), n)
    so = expand(patch_values(ox_file, "outlet"), n)
    yf, _ = r.m3.combine_yf(sf, so)
    w = np.maximum(q, 0)
    m = wavg(yf, w)
    rms = math.sqrt(max(wavg((yf - m) ** 2, w), 0))
    return {
        "mixing_index": 1 - rms / math.sqrt(m * (1 - m)),
        "mean_Yf": m,
        "OF_of_mean_Yf": (1 - m) / m,
        "fuel_out_kg_s": float(np.sum(q * sf)),
        "ox_out_kg_s": float(np.sum(q * so)),
        "volume_out_m3_s": float(q.sum()),
        "backflow_volume_m3_s": float(-q[q < 0].sum()),
    }


def balances(c, ft, ff, of):
    f = marker_balance(c, ft, ff)
    o = marker_balance(c, ft, of)
    return {
        "diesel_in_kg_s": f["diesel"],
        "gox_in_kg_s": o["gox"],
        "OF_in": o["gox"] / f["diesel"],
        "diesel_out_kg_s": f["outlet"],
        "gox_out_kg_s": o["outlet"],
        "diesel_balance_rel": (f["outlet"] - f["diesel"]) / f["diesel"],
        "gox_balance_rel": (o["outlet"] - o["gox"]) / o["gox"],
    }


def panel_summary(p):
    c = r.RUNS / f"tier3_exact_{p}"
    d = json.loads((c / "exact_result.json").read_text())
    ft = d["flow"]["time_dir"]
    ff = c / d["scalar"]["fuel_marker"]["time_dir"] / "s_fuel"
    of = c / d["scalar"]["ox_marker"]["time_dir"] / "s_ox"
    geo = r.m3.read_mesh_fields(c)
    yf = r.read_internal_scalar(of.parent / "Yf")
    wall = r.m3.wall_cell_ids(c, geo["owner"])
    ow = rp.of_from_yf(yf[wall])
    k = int(np.argmax(ow))
    out = {
        "status": "PREDICTED",
        "flow": d["flow"],
        "scalar": d["scalar"],
        "mesh": d["mesh"],
        "balance": balances(c, ft, ff, of),
        "axial": d["axial"],
        "wall_of": [{k2: w[k2] for k2 in ("z_mm", "mean_OF", "max_OF", "p95_OF")} for w in d["wall_of"]],
        "exit_70mm": {**d["axial"][-1], "wall_mean_OF": d["wall_of"][-1]["mean_OF"],
                      "wall_max_OF": d["wall_of"][-1]["max_OF"]},
        "wall_all": {**stats(ow, geo["volumes"][wall]),
                     "peak_z_mm": float(geo["centers"][wall[k], 2] * 1000)},
        "outlet": outlet_mixture(c, ft, ff, of),
        "mixing_length": {str(t): mixing_length(d["axial"], t) for t in (0.95, 0.99)},
        "velocity_scale_range": [min(s["velocity_scale"] for s in d["scales"]),
                                 max(s["velocity_scale"] for s in d["scales"])],
    }
    old = c / "exact_result_double_corrected_markers.json"
    if old.exists():
        od = json.loads(old.read_text())
        out["superseded_double_corrected"] = {
            "exit_mixing_index": od["axial"][-1]["mixing_index"],
            "exit_wall_mean_OF": od["wall_of"][-1]["mean_OF"],
        }
    return out


def plane(g, U, p, zs, half=0.0015):
    z = g["centers"][:, 2]
    s = np.abs(z - zs) <= half
    v = g["volumes"][s]
    uz = U[s, 2]
    p0 = p[s] + 0.5 * np.sum(U[s] ** 2, axis=1)
    fw = v * np.maximum(uz, 0)
    return {
        "z_mm": float(zs * 1000),
        "p0_area_Pa": RHO * wavg(p0, v),
        "p0_forward_flux_Pa": RHO * wavg(p0, fw),
        "p_static_area_Pa": RHO * wavg(p[s], v),
        "uz_area_m_s": wavg(uz, v),
    }


def pressure_pair(g, U, p, z0):
    z1 = z0 + rp.T_RING
    up = plane(g, U, p, z0 - 0.006)
    dn = plane(g, U, p, min(z1 + 0.060, 0.130))
    ex = plane(g, U, p, 0.130)
    return {
        "upstream": up,
        "downstream": dn,
        "near_exit": ex,
        "dp_area_Pa": up["p0_area_Pa"] - dn["p0_area_Pa"],
        "dp_forward_flux_Pa": up["p0_forward_flux_Pa"] - dn["p0_forward_flux_Pa"],
        "dp_static_Pa": up["p_static_area_Pa"] - dn["p_static_area_Pa"],
    }


def connected_length(profile, z_start, direction=1):
    """Length of the reverse-flow interval connected to the ring, with linear interpolation."""
    rows = profile if direction == 1 else list(reversed(profile))
    if not rows or rows[0]["mean_uz_m_s"] >= 0:
        return 0.0
    for a, b in zip(rows[:-1], rows[1:]):
        if b["mean_uz_m_s"] >= 0:
            f = -a["mean_uz_m_s"] / (b["mean_uz_m_s"] - a["mean_uz_m_s"])
            zc = (a["z_mm"] + f * (b["z_mm"] - a["z_mm"])) / 1000
            return float(abs(zc - z_start))
    return float(abs(rows[-1]["z_mm"] / 1000 - z_start))


def add_diffusion(c, panel, d):
    from diffusion_balance import inlet_diffusion
    markers = d["scalar"].get("markers", d["scalar"])
    b = d["balance"]
    dt = d["scalar"]["DT_m2_s"]
    for label, key, stream, short in (
        ("fuel_marker", "s_fuel", "diesel", "diesel"),
        ("ox_marker", "s_ox", "gox", "gox"),
    ):
        f = c / markers[label]["time_dir"] / key
        diff = inlet_diffusion(c, panel, f, dt)
        total = b[f"{short}_in_kg_s"] + sum(diff.values())
        b[f"{short}_inlet_diffusion_kg_s"] = sum(diff.values())
        b[f"{short}_in_total_kg_s"] = total
        b[f"{short}_total_balance_rel"] = (b[f"{short}_out_kg_s"] - total) / total
    b["OF_in_total"] = b["gox_in_total_kg_s"] / b["diesel_in_total_kg_s"]


def main():
    op = r.m3.mixing_operating_point(5.0)
    ac = math.pi * rp.R_CHAMBER ** 2
    ub = op["Q_total_m3_s"] / ac
    q = 0.5 * RHO * ub ** 2
    beta = (rp.R_HOLE / rp.R_CHAMBER) ** 2
    d_h = 2 * rp.R_HOLE
    td = rp.T_RING / d_h
    phi = (0.25 + 0.535 * td ** 8) / (0.05 + td ** 7)
    tau = (2.4 - td) * 10 ** (-phi)
    k_nofric = (0.5 * (1 - beta) ** 0.75 + tau * (1 - beta) ** 1.375 + (1 - beta) ** 2) / beta ** 2
    q_hot = 0.5 * 1.0855 * 116.4 ** 2
    summary = {
        "status": "PREDICTED",
        "operating_point": {k: op[k] for k in (
            "pc_bar", "mdot_fuel_kg_s", "mdot_ox_kg_s", "OF_design", "rho_ref_kg_m3",
            "Q_total_m3_s", "nu_m2_s", "Sc_t")},
        "reference": {
            "bulk_velocity_m_s": ub,
            "dynamic_pressure_cold_model_Pa": q,
            "beta": beta,
            "t_over_d": td,
            "K_1d_reported": 1.465,
            "K_1d_without_friction": k_nofric,
            "dp_1d_hot_Pa": 10768.0,
            "dynamic_pressure_hot_Pa": q_hot,
            "dp_1d_at_cold_model_Pa": 1.465 * q,
            "Re_hole_cold_model": ub / beta * d_h / op["nu_m2_s"],
        },
        "panels": {p: panel_summary(p) for p in "ace"},
        "rings": {},
    }
    summary["panel_ranking_exit_mixing"] = sorted(
        "ace", key=lambda p: -summary["panels"][p]["exit_70mm"]["mixing_index"])

    for tag, (c, z0) in CASES.items():
        fi = json.loads((c / "flow_stage.json").read_text())
        si = json.loads((c / "scalar_stage.json").read_text())
        ft = fi["time_dir"]
        ff = c / si["markers"]["fuel_marker"]["time_dir"] / "s_fuel"
        ofile = c / si["markers"]["ox_marker"]["time_dir"] / "s_ox"
        yf = r.read_internal_scalar(c / si["scalar_time"] / "Yf")
        d = rp.analyse(c, ft, yf, z0, rho_ref=RHO)
        g = cell_geometry(c)
        U = r.read_internal_vector(c / ft / "U")
        p = r.read_internal_scalar(c / ft / "p")
        nut = r.read_internal_scalar(c / ft / "nut")
        cc, vol = g["centers"], g["volumes"]
        z = cc[:, 2]
        rr = np.hypot(cc[:, 0], cc[:, 1])
        of = rp.of_from_yf(yf)
        ns, ne = rp.patch_face_slice(c, "chamberWall")
        wc = g["owner"][ns:ne]
        wa = np.linalg.norm(g["sf"][ns:ne], axis=1)
        wz = g["cf"][ns:ne, 2]
        d.update({
            "status": "PREDICTED",
            "flow": fi,
            "scalar": si,
            "ring_z0_m": z0,
            "balance": balances(c, ft, ff, ofile),
            "outlet": outlet_mixture(c, ft, ff, ofile),
            "mixing_length": {str(t): mixing_length(d["axial"], t) for t in (0.95, 0.99)},
            "pressure_at_positions": {},
            "wall_regions": {},
            "pressure_profile": [],
        })
        for name, pos in (("ring_1p5in", 1.5 * IN), ("ring_2p0in", 2.0 * IN)):
            d["pressure_at_positions"][name] = pressure_pair(g, U, p, pos)
            z1 = pos + rp.T_RING
            down = wz > z1
            near_up = (wz >= pos - 0.005) & (wz < pos)
            near_dn = (wz > z1) & (wz <= z1 + 0.010)
            d["wall_regions"][name] = {
                "downstream": stats(of[wc[down]], wa[down]),
                "upstream_5mm": stats(of[wc[near_up]], wa[near_up]),
                "downstream_10mm": stats(of[wc[near_dn]], wa[near_dn]),
            }
            peak = np.flatnonzero(down)[np.argmax(of[wc[down]])]
            d["wall_regions"][name]["downstream"]["peak_z_mm"] = float(wz[peak] * 1000)
            common = wz > (2.0 * IN + rp.T_RING)
            d["wall_regions"]["common_downstream"] = stats(of[wc[common]], wa[common])

        for zmm in range(5, 136, 5):
            pl = plane(g, U, p, zmm / 1000)
            s = np.abs(z - zmm / 1000) <= 0.0015
            pl["nut_mean_m2_s"] = wavg(nut[s], vol[s])
            d["pressure_profile"].append(pl)

        if z0 is not None:
            z1 = z0 + rp.T_RING
            down_prof = d["reattachment"]["profile"]
            ld = connected_length(down_prof, z1, 1)
            up_prof = []
            for zs in np.arange(z0 - 0.0005, 0.002, -0.001)[::-1]:
                s = (rr > 0.90 * rp.R_CHAMBER) & (z < z0) & (np.abs(z - zs) <= 0.00075)
                if s.sum() >= 3:
                    up_prof.append({"z_mm": float(zs * 1000),
                                    "mean_uz_m_s": wavg(U[s, 2], vol[s]),
                                    "frac_negative": float(np.mean(U[s, 2] < 0))})
            lu = connected_length(up_prof, z0, -1)
            rev_dn = (z > z1) & (U[:, 2] < 0)
            rev_up = (z < z0) & (z > z0 - 0.010) & (U[:, 2] < 0)
            rec = {
                "downstream_connected_length_m": ld,
                "downstream_connected_length_over_D": ld / (2 * rp.R_CHAMBER),
                "downstream_connected_length_over_step": ld / (rp.R_CHAMBER - rp.R_HOLE),
                "upstream_connected_length_m": lu,
                "upstream_profile": up_prof,
                "downstream_reverse_volume_m3": float(vol[rev_dn].sum()),
            }
            for name, m in (("downstream_reverse", rev_dn), ("upstream_10mm_reverse", rev_up)):
                if m.any():
                    rec[name] = stats(of[m], vol[m])
            wall_rec = (wz > z1) & (wz <= z1 + max(ld, 0.001))
            if wall_rec.any():
                rec["downstream_recirculation_wall"] = stats(of[wc[wall_rec]], wa[wall_rec])
            d["recirculation"] = rec
            d["downstream_mixing_length"] = {
                str(t): mixing_length(d["axial"], t, start_mm=z1 * 1000) for t in (0.95, 0.99)
            }
        # Save a longitudinal slab for plotting.
        slab = np.abs(cc[:, 1]) < 0.0008
        np.savez_compressed(CFD / "mse13" / f"section_{tag}.npz",
                            x=cc[slab, 0], z=z[slab], uz=U[slab, 2], yf=yf[slab])
        summary["rings"][tag] = d
        del g

    bare = summary["rings"]["bare"]
    for tag in ("ring_1p5in", "ring_2p0in"):
        d = summary["rings"][tag]
        pr = d["pressure_at_positions"][tag]
        bp = bare["pressure_at_positions"][tag]
        comp = {}
        for key in ("dp_area_Pa", "dp_forward_flux_Pa", "dp_static_Pa"):
            raw = pr[key]
            net = raw - bp[key]
            hot = net / q * q_hot
            comp[key] = {
                "ring_Pa": raw,
                "bare_Pa": bp[key],
                "net_Pa": net,
                "net_bar": net / 1e5,
                "net_percent_of_5bar": 100 * net / PC,
                "K_net": net / q,
                "K_raw": raw / q,
                "hot_scaled_net_Pa": hot,
                "hot_scaled_net_bar": hot / 1e5,
                "hot_scaled_net_percent_of_5bar": 100 * hot / PC,
                "hot_scaled_vs_1d_percent": 100 * (hot / 10768.0 - 1),
            }
        d["pressure_comparison"] = comp
        d["mixing_vs_bare"] = {
            "exit_130mm_ring": d["axial"][-1]["mixing_index"],
            "exit_130mm_bare": bare["axial"][-1]["mixing_index"],
            "outlet_unmixed_reduction_percent": 100 * (
                1 - (1 - d["outlet"]["mixing_index"]) / (1 - bare["outlet"]["mixing_index"])),
        }
    from diffusion_balance import inlet_diffusion
    for p, d in summary["panels"].items():
        c = r.RUNS / f"tier3_exact_{p}"
        add_diffusion(c, p, d)
    for tag, (c, _) in CASES.items():
        add_diffusion(c, "c", summary["rings"][tag])
    summary["panels"]["e"]["stationarity"] = json.loads((CFD / "mse13/panel_e_stationarity.json").read_text())
    OUT.write_text(json.dumps(summary, indent=2) + "\n")
    print(OUT)


if __name__ == "__main__":
    main()
