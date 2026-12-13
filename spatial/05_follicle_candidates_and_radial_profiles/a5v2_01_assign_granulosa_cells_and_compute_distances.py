# Purpose: Compute granulosa-cell distances and assign cells/ranks under four geometry modes.

from __future__ import annotations

import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT = Path("/home/fengtang/Duan_revise/cell_stem_cell/plan_glm")
sys.path.insert(0, str(ROOT / ".pylibs"))
from scipy.spatial import Delaunay
from shapely import wkt as shwkt
from shapely.geometry import Point

OUT = ROOT / "A5_geometry_v2"
GEOD = OUT / "geometry"
ASET = ROOT / "A5_final" / "A5_analysis_set.csv"
TIE_EPS = 0.5
MODES = ["main_thick_med", "fixed_15_30_40", "fixed_20_60_80", "delaunay"]
FIXED_A = {"原始": 15.0, "初级": 15.0, "次级": 30.0, "窦状": 40.0}
FIXED_B = {"原始": 15.0, "初级": 20.0, "次级": 60.0, "窦状": 80.0}
SUBTYPES = ["Granulosa A", "Granulosa B", "Granulosa C"]


def load_labels(aset: pd.DataFrame) -> dict[str, pd.DataFrame]:
    labels = {}
    for sec in sorted(aset["section"].unique()):
        m = pd.read_csv(
            ROOT / "A5_final" / "labels_qs" / f"{sec}.csv", low_memory=False
        )
        need = {"cell_id", "coord_x", "coord_y", "final_cell_label"}
        if not need.issubset(m.columns):
            raise ValueError(f"{sec}: missing columns {need - set(m.columns)}")
        m = m[list(need)].drop_duplicates("cell_id").set_index("cell_id")
        labels[sec] = m
    return labels


def mode_radius(mode: str, stage: str, wall_r: float) -> float | None:
    if mode == "main_thick_med":
        return float(wall_r)
    if mode == "fixed_15_30_40":
        return FIXED_A[stage]
    if mode == "fixed_20_60_80":
        return FIXED_B[stage]
    return None


def add_mode_follicle_stats(sel: pd.DataFrame, mode: str) -> pd.DataFrame:
    """Add n/rank/percentile/counts after assignment. No old fields reused."""
    if sel.empty:
        return sel
    sel = sel.copy()
    sel["n_gc_mode"] = sel.groupby("follicle_id")["cell_id"].transform("size")
    sel["rank_average"] = (
        sel.groupby("follicle_id")["dist_um"].rank(method="average").astype(float)
    )
    denom = (sel["n_gc_mode"] - 1).clip(lower=1)
    sel["radial_percentile"] = np.where(
        sel["n_gc_mode"] > 1, (sel["rank_average"] - 1) / denom, 0.0
    )
    for st, short in [
        ("Granulosa A", "n_A"),
        ("Granulosa B", "n_B"),
        ("Granulosa C", "n_C"),
    ]:
        sel[short] = sel.groupby("follicle_id")["subtype"].transform(
            lambda x: int((x == st).sum())
        )
    sel["pass_gc3"] = (sel["n_gc_mode"] >= 3).astype(int)
    sel["mode"] = mode
    sel["assignment_eligible"] = 1
    sel["exclude_reason"] = ""
    return sel


def nearest_qc(
    cand: pd.DataFrame, candidate_set: str
) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows, ties = [], []
    for fid, g in cand.groupby("follicle_id"):
        g = g.sort_values(["dist_um", "cell_id"], kind="mergesort")
        if g.empty:
            continue
        d = g["dist_um"].to_numpy(float)
        d1 = float(d[0])
        d2 = float(d[1]) if len(d) > 1 else np.nan
        gap = d2 - d1 if len(d) > 1 else np.nan
        tie = g[d <= d1 + TIE_EPS]
        top2 = g.iloc[: min(2, len(g))]
        unique = int(len(g) > 1 and gap >= TIE_EPS)
        rows.append(
            dict(
                follicle_id=fid,
                candidate_set=candidate_set,
                section=g["section"].iloc[0],
                sample=g["sample"].iloc[0],
                stage=g["stage"].iloc[0],
                n_candidates=len(g),
                d1_um=round(d1, 4),
                d2_um=round(d2, 4) if np.isfinite(d2) else np.nan,
                gap_um=round(gap, 4) if np.isfinite(gap) else np.nan,
                top1_cell_id=g["cell_id"].iloc[0],
                top1_subtype=g["subtype"].iloc[0],
                top2_cell_id=top2["cell_id"].iloc[1] if len(top2) > 1 else "",
                top2_subtype=top2["subtype"].iloc[1] if len(top2) > 1 else "",
                zero_distance=int(d1 <= 1e-9),
                unique_05=unique,
                tie_set_n=len(tie),
                tie_set_cell_ids=";".join(tie["cell_id"].astype(str)),
                tie_set_subtypes=";".join(tie["subtype"].astype(str)),
                eligibility_reason=""
                if unique
                else ("single_candidate" if len(g) < 2 else "near_tie_gap_lt_0.5um"),
            )
        )
        if len(g) > 1 and gap < TIE_EPS:
            ties.append(
                dict(
                    follicle_id=fid,
                    candidate_set=candidate_set,
                    section=g["section"].iloc[0],
                    sample=g["sample"].iloc[0],
                    stage=g["stage"].iloc[0],
                    d1_um=round(d1, 4),
                    d2_um=round(d2, 4),
                    gap_um=round(gap, 4),
                    top1_cell_id=g["cell_id"].iloc[0],
                    top1_subtype=g["subtype"].iloc[0],
                    top2_cell_id=g["cell_id"].iloc[1],
                    top2_subtype=g["subtype"].iloc[1],
                )
            )
    return pd.DataFrame(rows), pd.DataFrame(ties)


def main() -> None:
    aset_all = pd.read_csv(ASET, encoding="utf-8-sig")
    aset = aset_all[aset_all["kept"] == "yes"].copy()
    ref = pd.read_csv(OUT / "A5_oocyte_ref.csv").set_index("follicle_id")
    ai = pd.read_csv(OUT / "A5_analysis_index.csv", encoding="utf-8-sig")
    geom_ok = set(ai.loc[ai["analysis_ready"] == 1, "follicle_id"])
    aset = aset[aset["follicle_id"].isin(geom_ok)].copy()
    polys = pd.read_parquet(OUT / "A5_oocyte_polys.parquet").set_index("follicle_id")
    masks = {fid: shwkt.loads(w) for fid, w in polys["wkt"].items()}
    members = pd.read_csv(OUT / "A5_oocyte_members.csv", encoding="utf-8-sig")
    member_ids = (
        members[members["include"] == 1]
        .groupby("follicle_id")["source_cell_id"]
        .apply(set)
        .to_dict()
    )
    labels = load_labels(aset)

    candidate_rows = []
    for _, r in aset.iterrows():
        fid, sample, sec, stage = (
            r["follicle_id"],
            str(r["sample"]),
            r["section"],
            r["stage"],
        )
        wall_r = float(ref.loc[fid, "wall_r"])
        search_r = max(wall_r, 80.0) + 70.0
        lab = labels[sec]
        dx = lab["coord_x"].to_numpy(float) - float(ref.loc[fid, "cx"])
        dy = lab["coord_y"].to_numpy(float) - float(ref.loc[fid, "cy"])
        local = lab[np.hypot(dx, dy) <= search_r]
        mask = masks[fid]
        gc = local[local["final_cell_label"].isin(SUBTYPES)]
        if gc.empty:
            continue
        # Delaunay among all local cells; GC sharing a simplex with a mask member
        # is a Delaunay-neighbour candidate for this follicle.
        loc_ids = local.index.astype(str).to_numpy()
        idx_of = {cid: i for i, cid in enumerate(loc_ids)}
        pts = local[["coord_x", "coord_y"]].to_numpy(float)
        m_idx = {idx_of[c] for c in member_ids.get(fid, set()) if c in idx_of}
        dela = set()
        if len(pts) >= 4 and m_idx:
            try:
                tri = Delaunay(pts)
                for simplex in tri.simplices:
                    if set(simplex) & m_idx:
                        dela |= set(simplex) - m_idx
            except Exception:
                dela = set()
        for cid, row in gc.iterrows():
            p = Point(float(row["coord_x"]), float(row["coord_y"]))
            d = (
                0.0
                if mask.contains(p) or p.distance(mask) <= 1e-9
                else float(mask.boundary.distance(p))
            )
            candidate_rows.append(
                dict(
                    follicle_id=fid,
                    cell_id=str(cid),
                    cell_key=f"{sec}|{cid}",
                    section=sec,
                    sample=sample,
                    stage=stage,
                    subtype=row["final_cell_label"],
                    coord_x=float(row["coord_x"]),
                    coord_y=float(row["coord_y"]),
                    dist_um=float(d),
                    in_oocyte_mask=int(mask.contains(p) or d <= 1e-9),
                    delaunay_candidate=int(idx_of[str(cid)] in dela),
                    wall_r=wall_r,
                    search_r=search_r,
                )
            )
    cand = pd.DataFrame(candidate_rows)
    if cand.empty:
        raise RuntimeError("no GC candidates; check labels/masks")
    cand["assign_radius"] = 0
    cand["assign_delaunay"] = 0

    selected_by_mode = {}
    tie_rows = []
    for mode in MODES:
        eligible = []
        for fid, g in cand.groupby("follicle_id"):
            if mode == "delaunay":
                e = g[g["delaunay_candidate"] == 1].copy()
            else:
                rad = mode_radius(mode, g["stage"].iloc[0], float(g["wall_r"].iloc[0]))
                e = g[g["dist_um"] <= rad].copy()
            eligible.append(e)
        e = (
            pd.concat(eligible, ignore_index=True)
            if eligible
            else cand.iloc[0:0].copy()
        )
        keep_ids = []
        for (sec, cid), g in e.groupby(["section", "cell_id"]):
            if len(g) == 1:
                keep_ids.append((sec, cid, g.iloc[0]["follicle_id"]))
                continue
            g = g.sort_values(["dist_um", "follicle_id"], kind="mergesort")
            gap = float(g["dist_um"].iloc[1] - g["dist_um"].iloc[0])
            if gap < TIE_EPS:
                tie_rows.append(
                    dict(
                        mode=mode,
                        section=sec,
                        cell_id=cid,
                        follicles=";".join(g["follicle_id"].astype(str)),
                        distances=";".join(f"{x:.4f}" for x in g["dist_um"]),
                        gap_um=round(gap, 4),
                    )
                )
            else:
                keep_ids.append((sec, cid, g.iloc[0]["follicle_id"]))
        kept = pd.DataFrame(keep_ids, columns=["section", "cell_id", "follicle_id"])
        sel = e.merge(kept, on=["section", "cell_id", "follicle_id"], how="inner")
        sel = add_mode_follicle_stats(sel, mode)
        selected_by_mode[mode] = sel
        if mode == "main_thick_med":
            for _, x in sel.iterrows():
                m = (
                    (cand["section"] == x["section"])
                    & (cand["cell_id"] == x["cell_id"])
                    & (cand["follicle_id"] == x["follicle_id"])
                )
                cand.loc[m, "assign_radius"] = 1
        elif mode == "delaunay":
            for _, x in sel.iterrows():
                m = (
                    (cand["section"] == x["section"])
                    & (cand["cell_id"] == x["cell_id"])
                    & (cand["follicle_id"] == x["follicle_id"])
                )
                cand.loc[m, "assign_delaunay"] = 1

    by_mode = pd.concat(selected_by_mode.values(), ignore_index=True)
    by_mode = by_mode[
        [
            "mode",
            "follicle_id",
            "cell_id",
            "cell_key",
            "section",
            "sample",
            "stage",
            "subtype",
            "coord_x",
            "coord_y",
            "dist_um",
            "in_oocyte_mask",
            "rank_average",
            "radial_percentile",
            "n_gc_mode",
            "n_A",
            "n_B",
            "n_C",
            "pass_gc3",
            "assignment_eligible",
            "exclude_reason",
        ]
    ]
    by_mode.to_parquet(OUT / "tables" / "A5_gc_by_mode.parquet", index=False)

    cand_out = cand[
        [
            "follicle_id",
            "cell_id",
            "cell_key",
            "section",
            "sample",
            "stage",
            "subtype",
            "coord_x",
            "coord_y",
            "dist_um",
            "in_oocyte_mask",
            "assign_radius",
            "assign_delaunay",
            "delaunay_candidate",
            "wall_r",
        ]
    ].copy()
    cand_out.to_parquet(OUT / "tables" / "A5_gc_candidates.parquet", index=False)

    # Per-mode follicle QC (including empty modes).
    qrows = []
    for mode in MODES:
        sel = selected_by_mode[mode]
        for fid in aset["follicle_id"]:
            g = sel[sel["follicle_id"] == fid]
            n = len(g)
            counts = {st: int((g["subtype"] == st).sum()) for st in SUBTYPES}
            qrows.append(
                dict(
                    mode=mode,
                    follicle_id=fid,
                    section=aset.loc[aset["follicle_id"] == fid, "section"].iloc[0],
                    sample=aset.loc[aset["follicle_id"] == fid, "sample"].iloc[0],
                    stage=aset.loc[aset["follicle_id"] == fid, "stage"].iloc[0],
                    n_gc=n,
                    n_A=counts["Granulosa A"],
                    n_B=counts["Granulosa B"],
                    n_C=counts["Granulosa C"],
                    pass_gc3=int(n >= 3),
                    b_informative=int(0 < counts["Granulosa B"] < n),
                    c_informative=int(0 < counts["Granulosa C"] < n),
                    a_informative=int(0 < counts["Granulosa A"] < n),
                    p_B=(counts["Granulosa B"] / n) if n else np.nan,
                    p_C=(counts["Granulosa C"] / n) if n else np.nan,
                    p_A=(counts["Granulosa A"] / n) if n else np.nan,
                    exclude_reason="" if n else "no_assigned_gc",
                )
            )
    fq = pd.DataFrame(qrows)
    fq.to_csv(
        OUT / "tables" / "A5_follicle_mode_qc.csv", index=False, encoding="utf-8-sig"
    )

    # A7 nearest QC: all local candidates and the main assigned set.
    near_all, ties_all = nearest_qc(cand, "all_candidates")
    main_cand = cand[cand["assign_radius"] == 1].copy()
    near_main, ties_main = nearest_qc(main_cand, "main")
    near = pd.concat([near_all, near_main], ignore_index=True)
    ties = (
        pd.concat([ties_all, ties_main], ignore_index=True)
        if len(ties_all) or len(ties_main)
        else pd.DataFrame()
    )
    near.to_csv(
        OUT / "tables" / "A5_nearest_gc_qc.csv", index=False, encoding="utf-8-sig"
    )
    ties.to_csv(OUT / "A5_nearest_ties.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(
        tie_rows,
        columns=[
            "mode",
            "section",
            "cell_id",
            "follicles",
            "distances",
            "gap_um",
        ],
    ).to_csv(OUT / "A5_assignment_ties.csv", index=False, encoding="utf-8-sig")

    summary = {
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "n_follicles": int(len(aset)),
        "n_gc_candidates": int(len(cand)),
        "n_assignment_ties": int(len(tie_rows)),
        "n_nearest_ties": int(len(ties)),
        "modes": {
            m: {
                "n_selected_cells": int(len(selected_by_mode[m])),
                "n_follicles_with_gc3": int(fq[(fq["mode"] == m)]["pass_gc3"].sum()),
                "n_follicles_any": int((fq[fq["mode"] == m]["n_gc"] > 0).sum()),
            }
            for m in MODES
        },
        "main_zero_distance_cells": int(
            (cand["assign_radius"].eq(1) & cand["in_oocyte_mask"].eq(1)).sum()
        ),
        "nearest_main_unique_secondary_aged": int(
            near[
                (near["candidate_set"] == "main")
                & (near["stage"] == "次级")
                & (near["sample"] == "aged")
                & (near["unique_05"] == 1)
            ].shape[0]
        ),
        "nearest_main_unique_secondary_young": int(
            near[
                (near["candidate_set"] == "main")
                & (near["stage"] == "次级")
                & (near["sample"] == "young")
                & (near["unique_05"] == 1)
            ].shape[0]
        ),
    }
    (OUT / "logs" / "step1_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
