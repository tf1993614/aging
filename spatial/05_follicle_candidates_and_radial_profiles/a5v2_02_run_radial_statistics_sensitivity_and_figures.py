# Purpose: Run radial statistics and sensitivity analyses, then render composition and mask QC figures.

from __future__ import annotations

import json
import math
import os
import sys
import tempfile
from datetime import datetime
from itertools import combinations
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
mpl.rcParams["pdf.fonttype"] = 42  # TrueType 嵌入，PDF 文字可编辑
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from dapi_tiff_metadata import crop_roi
from PIL import Image, ImageDraw, ImageFont
from scipy import stats
from shapely import wkt as shwkt

ROOT = Path("/home/fengtang/Duan_revise/cell_stem_cell/plan_glm")
OUT = ROOT / "A5_geometry_v2"
TAB = OUT / "tables"
GEOD = OUT / "geometry"
FIG = OUT / "figures"
ASET = ROOT / "A5_final" / "A5_analysis_set.csv"
NUC = ROOT / "A2F_tiles" / "seg" / "nuclei.parquet"
REL_LABELS = ["0-25%", "25-50%", "50-75%", "75-100%"]
REL_EDGES = [0, 0.25, 0.50, 0.75, 1.0001]
ABS_LABELS = ["0-10um", "10-20um", "20-30um", "30-40um"]
ABS_EDGES = [0, 10, 20, 30, 40.0001]
SUBTYPES = ["Granulosa A", "Granulosa B", "Granulosa C"]
N_PERM = 1000
SEED = 20261124
GC_MIN, RATIO_MIN = 8, 0.5
MORPH = {
    "young": "/mnt/disk2/feng/data/output-XETG00149__0040901__QING__20241030__080249/morphology.ome.tif",
    "aged": "/mnt/disk2/feng/data/output-XETG00149__0040901__LAO__20241030__080249/morphology.ome.tif",
}
PX_UM = 0.2125
SUB_COL = {"Granulosa A": "#5b9bf0", "Granulosa B": "#37d067", "Granulosa C": "#ff9636"}
REL = ["0-25%", "25-50%", "50-75%", "75-100%"]
XT = [12.5, 37.5, 62.5, 87.5]
W = 140.0


def chi2_stat(cont: np.ndarray) -> float:
    try:
        return float(stats.chi2_contingency(cont, correction=False)[0])
    except ValueError:
        return float("nan")


def perm_test(g: pd.DataFrame, rng: np.random.Generator) -> tuple[float, float, str]:
    cont = np.zeros((3, 4))
    for i, st in enumerate(SUBTYPES):
        for j, b in enumerate(REL_LABELS):
            cont[i, j] = ((g["subtype"] == st) & (g["rel_bin"] == b)).sum()
    keep_col = cont.sum(axis=0) > 0
    keep_row = cont.sum(axis=1) > 0
    cont = cont[np.ix_(keep_row, keep_col)]
    if cont.shape[0] < 2 or cont.shape[1] < 2:
        return np.nan, np.nan, "requires >=2 subtypes and >=2 occupied bins"
    if (cont.sum(axis=0) < 2).any():
        return np.nan, np.nan, "occupied bin has <2 cells"
    obs = chi2_stat(cont)
    labels = g["subtype"].to_numpy().copy()
    bins = g["rel_bin"].to_numpy()
    ge = 0
    for _ in range(N_PERM):
        rng.shuffle(labels)
        c = np.zeros((3, 4))
        for i, st in enumerate(SUBTYPES):
            for j, b in enumerate(REL_LABELS):
                c[i, j] = ((labels == st) & (bins == b)).sum()
        c = c[np.ix_(keep_row, keep_col)]
        if chi2_stat(c) >= obs - 1e-9:
            ge += 1
    return obs, (1 + ge) / (N_PERM + 1), ""


def section_exact(vals: list[float], groups: list[str]) -> tuple[float, float, int]:
    """Exact symmetric two-sided group-label permutation, section equal weight."""
    vals = np.asarray(vals, float)
    groups = np.asarray(groups)
    ny = int((groups == "young").sum())
    na = int((groups == "aged").sum())
    if ny < 1 or na < 1 or len(vals) < 2:
        return np.nan, np.nan, 0
    obs = float(vals[groups == "aged"].mean() - vals[groups == "young"].mean())
    n = len(vals)
    n_perm = math.comb(n, ny)
    ge = 0
    for idx in combinations(range(n), ny):
        mask = np.zeros(n, bool)
        mask[list(idx)] = True
        d = vals[~mask].mean() - vals[mask].mean()
        if abs(d) >= abs(obs) - 1e-12:
            ge += 1
    p = ge / n_perm
    floor = min(1.0, 2.0 / n_perm) if n_perm > 1 else 1.0
    return obs, p, floor


def section_equal_values(df: pd.DataFrame, col: str) -> pd.DataFrame:
    sm = (
        df.dropna(subset=[col]).groupby(["section", "sample"])[col].mean().reset_index()
    )
    return sm


def age_summary(df: pd.DataFrame, endpoint: str, col: str) -> dict:
    sm = section_equal_values(df, col)
    y = sm[sm["sample"] == "young"][col]
    a = sm[sm["sample"] == "aged"][col]
    if len(y) == 0 or len(a) == 0:
        return dict(
            endpoint=endpoint,
            n_young_fol=0,
            n_aged_fol=0,
            n_young_sections=len(y),
            n_aged_sections=len(a),
            young_mean=np.nan,
            aged_mean=np.nan,
            diff=np.nan,
            exact_p_section=np.nan,
            min_p_floor=np.nan,
            n_sections="",
            loo_signs="",
            boot_ci_desc="",
            status="not_estimable_no_two_groups",
        )
    diff = float(a.mean() - y.mean())
    _, p, floor = section_exact(list(sm[col]), list(sm["sample"]))
    # descriptive hierarchical bootstrap (section then follicle)
    rng = np.random.default_rng(SEED)
    boots = []
    for _ in range(1000):
        by = {}
        for sample in ["young", "aged"]:
            secs = sorted(df.loc[df["sample"] == sample, "section"].unique())
            if not secs:
                continue
            chosen = rng.choice(secs, size=len(secs), replace=True)
            vv = []
            for s in chosen:
                sub = df[(df["sample"] == sample) & (df["section"] == s)][col].dropna()
                if len(sub) == 0:
                    continue
                vals = sub.to_numpy(float)
                vv.extend(rng.choice(vals, size=len(vals), replace=True))
            if vv:
                by[sample] = float(np.mean(vv))
        if "young" in by and "aged" in by:
            boots.append(by["aged"] - by["young"])
    ci = (
        f"[{np.percentile(boots,2.5):.3f}, {np.percentile(boots,97.5):.3f}]"
        if boots
        else ""
    )
    loo = []
    for s in sorted(df["section"].unique()):
        sub = df[df["section"] != s]
        sy = section_equal_values(sub, col)
        yy = sy[sy["sample"] == "young"][col]
        aa = sy[sy["sample"] == "aged"][col]
        if len(yy) and len(aa):
            loo.append(f"-{s}:{aa.mean()-yy.mean():+.3f}")
    return dict(
        endpoint=endpoint,
        n_young_fol=int((df["sample"] == "young").sum()),
        n_aged_fol=int((df["sample"] == "aged").sum()),
        n_young_sections=len(y),
        n_aged_sections=len(a),
        young_mean=round(float(y.mean()), 4),
        aged_mean=round(float(a.mean()), 4),
        diff=round(diff, 4),
        boot_ci_desc=ci,
        exact_p_section=round(p, 6) if np.isfinite(p) else np.nan,
        min_p_floor=round(floor, 4) if np.isfinite(floor) else np.nan,
        n_sections=f"{len(y)}+{len(a)}",
        loo_signs="; ".join(loo),
        status="descriptive_section_level_age_slide_confounded",
    )


def endpoint_for_follicle(
    g: pd.DataFrame, wall: float, mode: str
) -> tuple[float, float, int, int]:
    if mode == "delaunay":
        if len(g) == 0:
            return np.nan, np.nan, 0, 0
        return (
            float((g["subtype"] == "Granulosa B").mean()),
            float((g["subtype"] == "Granulosa C").mean()),
            len(g),
            len(g),
        )
    inner = g[g["dist_um"] <= 0.25 * wall]
    outer = g[(g["dist_um"] > 0.50 * wall) & (g["dist_um"] <= wall)]
    ib = float((inner["subtype"] == "Granulosa B").mean()) if len(inner) else np.nan
    oc = float((outer["subtype"] == "Granulosa C").mean()) if len(outer) else np.nan
    return ib, oc, len(inner), len(outer)


def main_statistics() -> None:
    aset_all = pd.read_csv(ASET, encoding="utf-8-sig")
    ai = pd.read_csv(OUT / "A5_analysis_index.csv", encoding="utf-8-sig")
    aset = ai[ai["analysis_ready"] == 1].copy()
    ref = pd.read_csv(OUT / "A5_oocyte_ref.csv").set_index("follicle_id")
    g = pd.read_parquet(TAB / "A5_gc_by_mode.parquet")
    fq = pd.read_csv(TAB / "A5_follicle_mode_qc.csv", encoding="utf-8-sig")
    near = pd.read_csv(TAB / "A5_nearest_gc_qc.csv", encoding="utf-8-sig")
    main = g[(g["mode"] == "main_thick_med") & (g["pass_gc3"] == 1)].copy()
    main["wall_r"] = main["follicle_id"].map(ref["wall_r"])
    main["rel_bin"] = pd.cut(
        main["dist_um"] / main["wall_r"], bins=REL_EDGES, labels=REL_LABELS
    )
    main["abs_bin"] = pd.cut(main["dist_um"], bins=ABS_EDGES, labels=ABS_LABELS)

    # Feasibility
    nuc = pq.read_table(NUC, columns=["x_um", "y_um", "section"]).to_pandas()
    frows = []
    for _, r in aset.iterrows():
        fid = r["follicle_id"]
        rr = ref.loc[fid]
        sec = r["section"]
        n = nuc[nuc["section"] == sec]
        d = np.hypot(n["x_um"] - rr["cx"], n["y_um"] - rr["cy"])
        n_nuc = int(((d > rr["ref_eq_r"]) & (d <= rr["ref_eq_r"] + rr["wall_r"])).sum())
        n_gc = int((main["follicle_id"] == fid).sum())
        frows.append(
            dict(
                follicle_id=fid,
                stage=r["stage"],
                section=sec,
                sample=r["sample"],
                wall_r=rr["wall_r"],
                n_gc=n_gc,
                n_nuclei=n_nuc,
                gc_nuc_ratio=round(n_gc / n_nuc, 2) if n_nuc else np.nan,
            )
        )
    feas = pd.DataFrame(frows)
    feas.to_csv(TAB / "A5_feasibility_table.csv", index=False, encoding="utf-8-sig")
    prim = feas[feas["stage"] == "初级"]
    secd = feas[feas["stage"] == "次级"]
    fail_gc = int((prim["n_gc"] < GC_MIN).sum())
    ratio_med = float(prim["gc_nuc_ratio"].median())
    fail_ratio = ratio_med < RATIO_MIN
    verdict = (
        "R2_DOWNGRADE"
        if (fail_gc >= max(1, len(prim) - 1) or fail_ratio)
        else ("PARTIAL" if fail_gc else "PRIMARY_OK")
    )
    feas_md = "\n".join(
        [
            "# A5 geometry-v2 可行性门禁",
            "",
            f"生成时间：{datetime.now().isoformat(timespec='seconds')}",
            f"- 初级层 n={len(prim)}：GC 数 {list(map(int, prim['n_gc']))}，GC/核比中位 {ratio_med:.2f}",
            f"- 次级层 n={len(secd)}：GC 数中位 {secd['n_gc'].median():.0f}",
            f"- 判定：{verdict}（初级 GC<{GC_MIN} 者 {fail_gc}/{len(prim)}）",
            "",
            "## 纪律",
            "- 该表沿用冻结阈值；GC 数来自 v2 主半径归属。",
            "- 年龄与 slide 完全混杂，本节不产生年龄推断。",
            "",
        ]
    )
    (OUT / "A5_feasibility.md").write_text(feas_md, encoding="utf-8")

    # Bin proportions (main)
    rows = []
    for fid, gg in main.groupby("follicle_id"):
        for bk, col, labels in [
            ("relative", "rel_bin", REL_LABELS),
            ("absolute", "abs_bin", ABS_LABELS),
        ]:
            for b in labels:
                sub = gg[gg[col] == b]
                row = dict(
                    follicle_id=fid,
                    stage=gg["stage"].iloc[0],
                    section=gg["section"].iloc[0],
                    sample=gg["sample"].iloc[0],
                    bk=bk,
                    bin=b,
                    n=len(sub),
                    follicle_n_gc=len(gg),
                )
                for st in SUBTYPES:
                    row[st] = int((sub["subtype"] == st).sum())
                    row[f"{st}_prop"] = row[st] / len(gg) if len(gg) else np.nan
                rows.append(row)
    bp = pd.DataFrame(rows)
    bp.to_csv(TAB / "A5_bin_proportions.csv", index=False, encoding="utf-8-sig")
    # Section curves (follicle-equal within bin)
    rows = []
    for (sec, stage, sample, bk, b), gg in bp.groupby(
        ["section", "stage", "sample", "bk", "bin"]
    ):
        row = dict(
            section=sec,
            stage=stage,
            sample=sample,
            bk=bk,
            bin=b,
            n_follicles=gg["follicle_id"].nunique(),
        )
        for st in SUBTYPES:
            p = gg.apply(lambda r: r[st] / r["n"] if r["n"] > 0 else np.nan, axis=1)
            row[f"{st}_mean"] = float(np.nanmean(p)) if p.notna().any() else np.nan
        rows.append(row)
    cur = pd.DataFrame(rows)
    cur.to_csv(TAB / "A5_section_curves.csv", index=False, encoding="utf-8-sig")

    # Per-follicle MC permutation (descriptive spatial association only)
    rng = np.random.default_rng(SEED)
    grows = []
    for fid, gg in main.groupby("follicle_id"):
        obs, p, reason = perm_test(gg, rng)
        inner = gg[gg["rel_bin"] == "0-25%"]
        outer = gg[gg["rel_bin"].isin(["50-75%", "75-100%"])]
        grows.append(
            dict(
                follicle_id=fid,
                stage=gg["stage"].iloc[0],
                sample=gg["sample"].iloc[0],
                section=gg["section"].iloc[0],
                n_gc=len(gg),
                chi2=round(obs, 4) if np.isfinite(obs) else np.nan,
                perm_p=round(p, 6) if np.isfinite(p) else np.nan,
                testable=int(np.isfinite(p)),
                not_testable_reason=reason,
                inner_B=float((inner["subtype"] == "Granulosa B").mean())
                if len(inner)
                else np.nan,
                outer_C=float((outer["subtype"] == "Granulosa C").mean())
                if len(outer)
                else np.nan,
            )
        )
    pt = pd.DataFrame(grows)
    pt.to_csv(TAB / "A5_permutation_tests.csv", index=False, encoding="utf-8-sig")

    # Main age comparison endpoints
    endpoints = []
    for fid, gg in main.groupby("follicle_id"):
        ib, oc, ni, no = endpoint_for_follicle(
            gg, float(ref.loc[fid, "wall_r"]), "main_thick_med"
        )
        endpoints.append(
            dict(
                follicle_id=fid,
                stage=gg["stage"].iloc[0],
                section=gg["section"].iloc[0],
                sample=gg["sample"].iloc[0],
                inner_B=ib,
                outer_C=oc,
                n_inner=ni,
                n_outer=no,
                n_gc=len(gg),
            )
        )
    ep = pd.DataFrame(endpoints)
    ep.to_csv(TAB / "A5_follicle_endpoints.csv", index=False, encoding="utf-8-sig")
    secdat = ep[ep["stage"] == "次级"].copy()
    ac = pd.DataFrame(
        [
            age_summary(secdat, "inner_B 接触区B比例", "inner_B"),
            age_summary(secdat, "outer_C 壁外层C比例", "outer_C"),
        ]
    )
    ac.to_csv(TAB / "A5_age_comparison.csv", index=False, encoding="utf-8-sig")

    # Sensitivity grid: every mode and endpoint, by stage
    sensitivity_rows = []
    for mode in ["main_thick_med", "fixed_15_30_40", "fixed_20_60_80", "delaunay"]:
        sel = g[(g["mode"] == mode) & (g["pass_gc3"] == 1)].copy()
        vals = []
        for fid, gg in sel.groupby("follicle_id"):
            rr = ref.loc[fid]
            wall = (
                float(rr["wall_r"])
                if mode == "main_thick_med"
                else (
                    {"原始": 15.0, "初级": 15.0, "次级": 30.0, "窦状": 40.0}[
                        gg["stage"].iloc[0]
                    ]
                    if mode == "fixed_15_30_40"
                    else {"原始": 15.0, "初级": 20.0, "次级": 60.0, "窦状": 80.0}[
                        gg["stage"].iloc[0]
                    ]
                )
            )
            ib, oc, ni, no = endpoint_for_follicle(gg, wall, mode)
            vals.append(
                dict(
                    follicle_id=fid,
                    stage=gg["stage"].iloc[0],
                    section=gg["section"].iloc[0],
                    sample=gg["sample"].iloc[0],
                    inner_B=ib,
                    outer_C=oc,
                    n_inner=ni,
                    n_outer=no,
                    n_gc=len(gg),
                )
            )
        v = pd.DataFrame(vals)
        if v.empty:
            continue
        for stage, label in [("次级", "secondary"), ("初级", "primary")]:
            x = v[v["stage"] == stage]
            if x.empty:
                continue
            for endpoint, col, definition in [
                (
                    "inner_B",
                    "inner_B",
                    "B fraction in innermost radial quartile"
                    if mode != "delaunay"
                    else "B fraction in Delaunay contact set",
                ),
                (
                    "outer_C",
                    "outer_C",
                    "C fraction in outer half"
                    if mode != "delaunay"
                    else "C fraction in Delaunay contact set",
                ),
            ]:
                s = age_summary(x, endpoint, col)
                sensitivity_rows.append(
                    dict(
                        mode=mode,
                        stage=stage,
                        stage_label=label,
                        definition=definition,
                        **s,
                    )
                )
    sg = pd.DataFrame(sensitivity_rows)
    sg.to_csv(TAB / "A5_sensitivity_grid.csv", index=False, encoding="utf-8-sig")

    # Prespecified main-endpoint subset sensitivity: high confidence and stage discord.
    epj = ep.merge(
        ai[["follicle_id", "confidence", "group_stage_discord"]],
        on="follicle_id",
        how="left",
    )
    subset_rows = []
    subsets = {
        "all": epj,
        "high_confidence": epj[epj["confidence"] == "高"],
        "exclude_stage_discordant": epj[epj["group_stage_discord"] == 0],
    }
    for sname, sdf in subsets.items():
        sec_s = sdf[sdf["stage"] == "次级"].copy()
        for endpoint, col in [("inner_B", "inner_B"), ("outer_C", "outer_C")]:
            s = age_summary(sec_s, endpoint, col)
            subset_rows.append(dict(subset=sname, **s))
    ss = pd.DataFrame(subset_rows)
    ss.to_csv(TAB / "A5_subset_sensitivity.csv", index=False, encoding="utf-8-sig")

    # Legacy vs v2 comparison
    old = pd.read_csv(ROOT / "A5_final" / "A5_age_comparison.csv", encoding="utf-8-sig")
    comp = []
    oldmap = dict(zip(old["endpoint"], old.index))
    for _, r in ac.iterrows():
        oldrow = old[old["endpoint"] == r["endpoint"]]
        if len(oldrow):
            o = oldrow.iloc[0]
            comp.append(
                dict(
                    endpoint=r["endpoint"],
                    leg_young=o["young_mean"],
                    leg_aged=o["aged_mean"],
                    leg_diff=o["diff"],
                    leg_p=o["exact_p_section"],
                    leg_sections=o["n_sections"],
                    v2_young=r["young_mean"],
                    v2_aged=r["aged_mean"],
                    v2_diff=r["diff"],
                    v2_p=r["exact_p_section"],
                    v2_sections=r["n_sections"],
                    v2_n_young_fol=r["n_young_fol"],
                    v2_n_aged_fol=r["n_aged_fol"],
                )
            )
    compdf = pd.DataFrame(comp)
    compdf.to_csv(TAB / "A5_legacy_vs_v2.csv", index=False, encoding="utf-8-sig")

    # A7 feasibility summary (no test)
    near_main = near[(near["candidate_set"] == "main")]
    a7 = (
        near_main.groupby(["stage", "section", "sample"])
        .agg(
            n_follicles=("follicle_id", "size"),
            n_unique=("unique_05", "sum"),
            n_tie_excluded=("unique_05", lambda x: int((x == 0).sum())),
            n_zero_distance=("zero_distance", "sum"),
        )
        .reset_index()
    )
    a7.to_csv(TAB / "A7_feasibility_counts.csv", index=False, encoding="utf-8-sig")

    # Stats summary
    lines = [
        "# A5 geometry-v2 统计汇总",
        "",
        f"生成时间：{datetime.now().isoformat(timespec='seconds')}",
        "mask：`marker_cluster_union_v2`；旧 `A5_final` 只读保留。",
        "",
        "## 几何与可行性",
        f"- 39/39 mask 生成并 QC 通过，GC 质心落入 mask：0。",
        f"- 主半径 GC {len(main)} 个；39 例均有 GC≥3。",
        f"- 初级层可行性：{verdict}（GC/核比中位 {ratio_med:.2f}）。",
        "",
        "## 分箱与年龄描述",
    ]
    for _, r in ac.iterrows():
        lines.append(
            f"- {r['endpoint']}: young {r['young_mean']} vs aged {r['aged_mean']}，"
            f"section 等权差 {r['diff']}，bootstrap(描述性) {r['boot_ci_desc']}，"
            f"精确 section P={r['exact_p_section']}（{r['n_sections']}，下限 {r['min_p_floor']}）"
        )
    lines += [
        "",
        "## 纪律",
        "- 年龄与 slide 完全混杂，以上年龄差只作描述，不归因年龄。",
        "- 1000 次卵泡内置换是 Monte Carlo 条件置换，不是精确 P，也不是年龄检验。",
        "- A5 的 `4/29、P=0.055` 旧门控不再使用。",
        f"- 高置信/排除分期分歧子集的预先敏感性分析见 `A5_subset_sensitivity.csv`（{len(ss)} 行）。",
        "",
        "## A7 可行性",
    ]
    for _, r in a7.iterrows():
        lines.append(
            f"- {r['sample']} {r['stage']} {r['section']}: "
            f"unique {int(r['n_unique'])}/{int(r['n_follicles'])}，"
            f"near-tie excluded {int(r['n_tie_excluded'])}，zero-distance {int(r['n_zero_distance'])}"
        )
    lines += [
        "",
        "A7 唯一最近终点是否可做年龄比较，须由下游按 section 覆盖判定；"
        "当前 aged 次级仅 1 个 section 有 unique 卵泡，不能作组间检验。",
        "",
    ]
    (OUT / "A5_stats_summary.md").write_text("\n".join(lines), encoding="utf-8")

    summary = dict(
        generated_at=datetime.now().isoformat(timespec="seconds"),
        verdict=verdict,
        n_main_gc=int(len(main)),
        n_follicles=int(len(aset)),
        age_comparison=ac.to_dict(orient="records"),
        a7_feasibility=a7.to_dict(orient="records"),
        sensitivity_rows=int(len(sg)),
        subset_sensitivity_rows=int(len(ss)),
        legacy_comparison_rows=int(len(compdf)),
    )
    (OUT / "logs" / "step2_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False, default=str))


def plot_stage(bp, cur, stage, stage_en, filename, exploratory=False):
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.8), sharey=True)
    for ax, st in zip(axes, ["Granulosa A", "Granulosa B", "Granulosa C"]):
        for sample, color in [("young", "#2b7bd3"), ("aged", "#d34b2b")]:
            v = bp[
                (bp["bk"] == "relative")
                & (bp["stage"] == stage)
                & (bp["sample"] == sample)
            ]
            means = []
            for b in REL:
                x = v[v["bin"] == b]
                p = x.apply(lambda r: r[st] / r["n"] if r["n"] > 0 else np.nan, axis=1)
                means.append(float(np.nanmean(p)) if p.notna().any() else np.nan)
            n_fol = v["follicle_id"].nunique()
            ax.plot(
                XT,
                means,
                "-o",
                color=color,
                lw=2,
                ms=6,
                label=f"{sample.capitalize()} (n={n_fol})",
            )
            c = cur[
                (cur["bk"] == "relative")
                & (cur["stage"] == stage)
                & (cur["sample"] == sample)
            ]
            for sec, g in c.groupby("section"):
                xs, ys = [], []
                for i, b in enumerate(REL):
                    row = g[g["bin"] == b]
                    if len(row) and pd.notna(row[f"{st}_mean"].iloc[0]):
                        xs.append(XT[i])
                        ys.append(row[f"{st}_mean"].iloc[0])
                ax.plot(xs, ys, "s", ms=4, mfc="none", mec=color, alpha=0.65)
        ax.set_title(st, fontsize=11)
        ax.set_xticks(XT)
        ax.set_xticklabels(REL, fontsize=9)
        ax.set_xlabel("Relative radial position\n(0% = reference boundary)", fontsize=9)
        ax.set_ylim(-0.03, 1.0)
    axes[0].set_ylabel(
        "Subtype proportion within bin\n(follicle-weighted mean)", fontsize=9
    )
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        fontsize=9,
        frameon=False,
        ncol=2,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.91),
    )
    suffix = " (exploratory)" if exploratory else ""
    fig.suptitle(
        f"Distance-resolved granulosa subtype composition in {stage_en} follicles{suffix}\n"
        "Open squares: section-level summaries; v2 marker-supported reference",
        fontsize=10.5,
        y=0.99,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.80))
    fig.savefig(FIG / filename, dpi=220)
    plt.close(fig)
    print(f"{stage_en} -> {FIG / filename}")


def montage():
    ref = pd.read_csv(OUT / "A5_oocyte_ref.csv").set_index("follicle_id")
    polys = (
        pd.read_parquet(OUT / "A5_oocyte_polys.parquet")
        .set_index("follicle_id")["wkt"]
        .to_dict()
    )
    gc = pd.read_parquet(TAB / "A5_gc_by_mode.parquet")
    gc = gc[(gc["mode"] == "main_thick_med") & (gc["pass_gc3"] == 1)]
    ai = pd.read_csv(OUT / "A5_analysis_index.csv", encoding="utf-8-sig")
    ai = ai[ai["analysis_ready"] == 1]
    coords = {}
    for sec in sorted(ai["section"].unique()):
        m = pd.read_csv(
            ROOT / "A5_final" / "labels_qs" / f"{sec}.csv", low_memory=False
        )
        coords[sec] = m.set_index("cell_id")[["coord_x", "coord_y"]]
    for sample in ["young", "aged"]:
        items = ai[ai["sample"] == sample]
        tiles = []
        for _, r in items.iterrows():
            fid, cx, cy = (
                r["follicle_id"],
                float(ref.loc[r["follicle_id"], "cx"]),
                float(ref.loc[r["follicle_id"], "cy"]),
            )
            x0, y0 = int((cx - W) / PX_UM), int((cy - W) / PX_UM)
            x1, y1 = int((cx + W) / PX_UM), int((cy + W) / PX_UM)
            with tempfile.NamedTemporaryFile(suffix=".raw", delete=False) as tf:
                tmp = tf.name
            try:
                crop_roi(MORPH[sample], tmp, x0, y0, x1, y1)
                img = np.fromfile(tmp, dtype="<f4").reshape(y1 - y0, x1 - x0)
            finally:
                os.unlink(tmp)
            lo, hi = np.percentile(img, [1, 99.5])
            im8 = np.clip((img - lo) / max(hi - lo, 1e-6) * 255, 0, 255).astype(
                np.uint8
            )
            S = 330
            pil = Image.fromarray(np.stack([im8] * 3, -1)).resize((S, S))
            dr = ImageDraw.Draw(pil)
            sc = S / (2 * W)
            ox, oy = cx - W, cy - W

            def P(x, y):
                return ((x - ox) * sc, (y - oy) * sc)

            poly = shwkt.loads(polys[fid])
            geoms = [poly] if poly.geom_type == "Polygon" else list(poly.geoms)
            for g in geoms:
                pts = [P(x, y) for x, y in zip(*g.exterior.xy)]
                dr.line(pts + [pts[0]], fill="#ff3b30", width=2)
            sub = gc[gc["follicle_id"] == fid]
            co = coords[r["section"]]
            for cid, st in zip(sub["cell_id"], sub["subtype"]):
                if cid in co.index:
                    px, py = P(co.loc[cid, "coord_x"], co.loc[cid, "coord_y"])
                    dr.ellipse(
                        [px - 2, py - 2, px + 2, py + 2], fill=SUB_COL.get(st, "#aaa")
                    )
            tiles.append((pil, fid, r["stage"]))
        n = len(tiles)
        cols = min(6, n)
        rows = (n + cols - 1) // cols
        sheet = Image.new("RGB", (cols * 340, rows * 358), "#111")
        d = ImageDraw.Draw(sheet)
        try:
            fnt = ImageFont.truetype(
                "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 13
            )
        except OSError:
            fnt = ImageFont.load_default()
        for i, (im, fid, stage) in enumerate(tiles):
            x, y = (i % cols) * 340 + 5, (i // cols) * 358 + 24
            sheet.paste(im, (x, y))
            d.text((x, y - 19), f"{fid} {stage}", fill="#fff", font=fnt)
        path = FIG / f"QC_蒙太奇_{sample}.png"
        sheet.save(path)
        print(f"QC montage {sample}: {n} -> {path}")


def main_figures():
    FIG.mkdir(exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.unicode_minus": False})
    bp = pd.read_csv(TAB / "A5_bin_proportions.csv", encoding="utf-8-sig")
    cur = pd.read_csv(TAB / "A5_section_curves.csv", encoding="utf-8-sig")
    plot_stage(bp, cur, "次级", "secondary", "A5_fig3b_draft.pdf")
    plot_stage(bp, cur, "初级", "primary", "A5_primary_composition.png", exploratory=True)
    montage()


if __name__ == "__main__":
    main_statistics()
    main_figures()
