# Purpose: Build marker-supported oocyte reference masks and geometry QC tables.

from __future__ import annotations

import hashlib
import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT = Path("/home/fengtang/Duan_revise/cell_stem_cell/plan_glm")
sys.path.insert(0, str(ROOT / ".pylibs"))
from shapely.geometry import Point, Polygon
from shapely.ops import unary_union

ASET = ROOT / "A5_final" / "A5_analysis_set.csv"
OLDREF = ROOT / "A5_final" / "A5_oocyte_ref.csv"
OLDGC = ROOT / "A5_final" / "A5_gc_cells.parquet"
CAND = Path(
    "/home/fengtang/Duan_revise/cell_stem_cell/plan_glm/"
    "02_analysis/A2_oocyte_audit/candidates.csv"
)
OUT = ROOT / "A5_geometry_v2"
GEOD = OUT / "geometry"
XDIR = {
    "young": Path(
        "/mnt/disk2/feng/data/output-XETG00149__0040901__QING__20241030__080249"
    ),
    "aged": Path(
        "/mnt/disk2/feng/data/output-XETG00149__0040901__LAO__20241030__080249"
    ),
}
MASK_VERSION = "marker_cluster_union_v2"
REVIEW_STATUS = "automated_pass_pending_human_visual"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_cluster_members() -> dict[tuple[str, str], set[str]]:
    c = pd.read_csv(CAND, encoding="utf-8-sig")
    c = c[
        c["cluster_id"].notna() & ~c["cluster_id"].astype(str).isin(["", "NA", "None"])
    ]
    out: dict[tuple[str, str], set[str]] = {}
    for (sample, cluster), g in c.groupby(["sample", "cluster_id"]):
        out[(str(sample), str(cluster))] = set(g["cell_id"].astype(str))
    return out


def load_boundaries() -> dict[str, dict[str, Polygon]]:
    by_sample: dict[str, dict[str, Polygon]] = {}
    for sample, xdir in XDIR.items():
        b = pq.read_table(
            xdir / "cell_boundaries.parquet",
            columns=["cell_id", "vertex_x", "vertex_y"],
        ).to_pandas()
        d: dict[str, Polygon] = {}
        for cid, g in b.groupby("cell_id", sort=False):
            p = Polygon(zip(g["vertex_x"], g["vertex_y"])).buffer(0)
            if p.area > 0:
                d[str(cid)] = p
        by_sample[sample] = d
    return by_sample


def load_labels(aset: pd.DataFrame) -> dict[str, pd.DataFrame]:
    labels = {}
    for sec in sorted(aset["section"].unique()):
        labels[sec] = pd.read_csv(
            OUT.parent / "A5_final" / "labels_qs" / f"{sec}.csv", low_memory=False
        ).set_index("cell_id")
    return labels


def component_for_point(poly, x: float, y: float) -> int:
    if poly.geom_type == "Polygon":
        return 0
    p = Point(x, y)
    for i, g in enumerate(poly.geoms):
        if g.buffer(1e-9).contains(p):
            return i
    # fall back to nearest component representative point
    best = min(range(len(poly.geoms)), key=lambda i: poly.geoms[i].centroid.distance(p))
    return int(best)


def main() -> None:
    OUT.mkdir(exist_ok=True)
    GEOD.mkdir(exist_ok=True)
    aset_all = pd.read_csv(ASET, encoding="utf-8-sig")
    aset = aset_all[aset_all["kept"] == "yes"].copy()
    oldref = pd.read_csv(OLDREF).set_index("follicle_id")
    oldgc = pd.read_parquet(OLDGC)
    gc_candidates = oldgc[["follicle_id", "cell_id", "subtype"]].copy()
    cluster = load_cluster_members()
    boundaries = load_boundaries()
    labels = load_labels(aset)

    member_rows, poly_rows, ref_rows, qc_rows = [], [], [], []
    for _, r in aset.iterrows():
        fid, sample, sec, stage = (
            r["follicle_id"],
            str(r["sample"]),
            r["section"],
            r["stage"],
        )
        members = sorted(cluster.get((sample, str(r["cluster_id"])), set()))
        polys = []
        kept_members = []
        for cid in members:
            p = boundaries[sample].get(cid)
            if p is not None and p.area > 0:
                polys.append(p)
                kept_members.append(cid)
        if not polys:
            ref_rows.append(
                dict(
                    follicle_id=fid,
                    ok=0,
                    section=sec,
                    sample=sample,
                    stage=stage,
                    mask_version=MASK_VERSION,
                    geometry_qc_pass=0,
                    geometry_qc_reason="no_valid_member_polygon",
                )
            )
            qc_rows.append(
                dict(
                    follicle_id=fid,
                    section=sec,
                    sample=sample,
                    stage=stage,
                    mask_version=MASK_VERSION,
                    n_members=0,
                    n_components=0,
                    mask_area=np.nan,
                    mask_eq_r=np.nan,
                    center_shift_um=np.nan,
                    gc_inside_n=np.nan,
                    gc_inside_subtypes="",
                    geometry_qc_pass=0,
                    geometry_qc_reason="no_valid_member_polygon",
                    review_status=REVIEW_STATUS,
                )
            )
            continue
        poly = unary_union(polys)
        if poly.is_empty:
            raise RuntimeError(f"{fid}: union is empty")
        ncomp = 1 if poly.geom_type == "Polygon" else len(poly.geoms)
        area = float(poly.area)
        eq_r = float(np.sqrt(area / np.pi))
        cen = poly.centroid
        old = oldref.loc[fid]
        shift = float(np.hypot(cen.x - old["cx"], cen.y - old["cy"]))
        # Component traceability for every retained member.
        for cid, p in zip(kept_members, polys):
            q = p.representative_point()
            comp = component_for_point(poly, q.x, q.y)
            member_rows.append(
                dict(
                    follicle_id=fid,
                    section=sec,
                    sample=sample,
                    cluster_id=r["cluster_id"],
                    source_cell_id=cid,
                    component_id=comp,
                    include=1,
                    evidence="marker_positive_candidate_cluster",
                    review_status=REVIEW_STATUS,
                    notes="",
                )
            )
        # Detect RCTD granulosa centroids inside the new mask.
        cand = gc_candidates[gc_candidates["follicle_id"] == fid]
        lab = labels[sec]
        inside = []
        for cid, subtype in zip(cand["cell_id"], cand["subtype"]):
            if cid not in lab.index:
                continue
            x, y = float(lab.loc[cid, "coord_x"]), float(lab.loc[cid, "coord_y"])
            if poly.contains(Point(x, y)):
                inside.append((cid, subtype))
        subtypes = sorted(set(s for _, s in inside))
        qc_pass = int(len(inside) == 0)
        qc_reason = "" if qc_pass else "granulosa_centroid_inside_mask"
        poly_rows.append(
            dict(
                follicle_id=fid,
                wkt=poly.wkt,
                mask_version=MASK_VERSION,
                n_components=ncomp,
                n_members=len(kept_members),
                mask_area=area,
                mask_eq_r=eq_r,
                centroid_x=float(cen.x),
                centroid_y=float(cen.y),
            )
        )
        ref_rows.append(
            dict(
                follicle_id=fid,
                ok=1,
                section=sec,
                sample=sample,
                stage=stage,
                cx0=old["cx0"],
                cy0=old["cy0"],
                cx=round(float(cen.x), 3),
                cy=round(float(cen.y), 3),
                disp_um=round(shift, 3),
                r_dark=old["r_dark"],
                dark_src=old["dark_src"],
                refined=0,
                n_ref_cells=len(kept_members),
                n_cluster_cells=len(cluster.get((sample, str(r["cluster_id"])), set())),
                ref_area=round(area, 3),
                ref_eq_r=round(eq_r, 3),
                eq_r_over_rdark=round(eq_r / float(old["r_dark"]), 4)
                if old["r_dark"]
                else np.nan,
                hull_area=np.nan,
                wall_src=old["wall_src"],
                wall_match_d=old.get("wall_match_d", np.nan),
                wall_r=old["wall_r"],
                manual_wall=old.get("manual_wall", np.nan),
                mask_version=MASK_VERSION,
                n_mask_components=ncomp,
                n_mask_members=len(kept_members),
                center_shift_um=round(shift, 3),
                gc_inside_n=len(inside),
                gc_inside_subtypes=";".join(subtypes),
                geometry_qc_pass=qc_pass,
                geometry_qc_reason=qc_reason,
                review_status=REVIEW_STATUS,
            )
        )
        qc_rows.append(
            dict(
                follicle_id=fid,
                section=sec,
                sample=sample,
                stage=stage,
                mask_version=MASK_VERSION,
                n_members=len(kept_members),
                n_components=ncomp,
                mask_area=round(area, 3),
                mask_eq_r=round(eq_r, 3),
                r_dark=float(old["r_dark"]),
                eq_r_over_rdark=round(eq_r / float(old["r_dark"]), 4)
                if old["r_dark"]
                else np.nan,
                center_shift_um=round(shift, 3),
                gc_inside_n=len(inside),
                gc_inside_subtypes=";".join(subtypes),
                geometry_qc_pass=qc_pass,
                geometry_qc_reason=qc_reason,
                review_status=REVIEW_STATUS,
            )
        )

    members_df = pd.DataFrame(member_rows)
    polys_df = pd.DataFrame(poly_rows)
    ref_df = pd.DataFrame(ref_rows)
    qc_df = pd.DataFrame(qc_rows)
    members_df.to_csv(OUT / "A5_oocyte_members.csv", index=False, encoding="utf-8-sig")
    polys_df.to_parquet(OUT / "A5_oocyte_polys.parquet", index=False)
    ref_df.to_csv(OUT / "A5_oocyte_ref.csv", index=False, encoding="utf-8-sig")
    qc_df.to_csv(GEOD / "A5_geometry_qc.csv", index=False, encoding="utf-8-sig")

    # Analysis index: all original rows retained; downstream uses kept & geometry_qc_pass.
    ai = aset_all.merge(
        qc_df[
            [
                "follicle_id",
                "mask_version",
                "geometry_qc_pass",
                "geometry_qc_reason",
                "gc_inside_n",
            ]
        ],
        on="follicle_id",
        how="left",
    )
    ai["geometry_exclude_reason"] = np.where(
        ai["kept"] != "yes",
        "not_in_A5_analysis_set",
        np.where(
            ai["geometry_qc_pass"] == 1,
            "",
            ai["geometry_qc_reason"].fillna("geometry_missing"),
        ),
    )
    ai["independent_unit_type"] = np.where(ai["kept"] == "yes", "section", "")
    ai["independent_unit_id"] = np.where(ai["kept"] == "yes", ai["section"], "")
    ai["analysis_ready"] = (
        (ai["kept"] == "yes") & (ai["geometry_qc_pass"] == 1)
    ).astype(int)
    ai.to_csv(OUT / "A5_analysis_index.csv", index=False, encoding="utf-8-sig")

    passed = int(qc_df["geometry_qc_pass"].sum())
    report = [
        "# A5 geometry-v2 参考 mask 报告",
        "",
        f"生成时间：{datetime.now().isoformat(timespec='seconds')}",
        f"mask 版本：`{MASK_VERSION}`",
        "",
        "## 定义",
        "每个卵泡的 mask = 该卵泡 `sample + cluster_id` 下所有候选细胞的多边形并集；"
        "成员只来自 marker 阳性候选簇，不使用年龄或 GC 亚型选择。",
        "",
        "## 结果",
        f"- kept 卵泡：{len(aset)}；生成有效 mask：{len(polys_df)}；QC 通过：{passed}",
        f"- 成员细胞：{len(members_df)}；每卵泡中位 member 数：{qc_df['n_members'].median():.0f}",
        f"- 零组件 mask：{int((qc_df['n_components'] == 0).sum())}",
        f"- GC 质心落入 mask 的卵泡：{int((qc_df['gc_inside_n'] > 0).sum())}；"
        f"共 {int(qc_df['gc_inside_n'].fillna(0).sum())} 个 GC",
        f"- 质心位移中位：{qc_df['center_shift_um'].median():.2f} µm；最大：{qc_df['center_shift_um'].max():.2f} µm",
        f"- mask 等效半径中位：{qc_df['mask_eq_r'].median():.2f} µm；"
        f"范围 {qc_df['mask_eq_r'].min():.2f}–{qc_df['mask_eq_r'].max():.2f} µm",
        "",
        "## 必须披露的限制",
        "- 这是 marker-supported reference，不是完整细胞膜分割；距离为 GC 质心到该参考边界。",
        f"- 人工盲法视觉复核状态：`{REVIEW_STATUS}`；本轮未完成人工复核，Methods/Limitations 须披露。",
        "- `eq_r_over_rdark` 仅透明报告，未用作排除阈值；旧 r_dark 本身含 fallback。",
        "- 任何 GC 质心落入 mask 的卵泡整例 geometry fail，不采用“删除个别 GC”的做法。",
        "",
    ]
    (GEOD / "A5_geometry_report.md").write_text("\n".join(report), encoding="utf-8")

    fixed = {
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "mask_version": MASK_VERSION,
        "n_analyzed_follicles": int(len(aset)),
        "n_masks": int(len(polys_df)),
        "n_qc_pass": passed,
        "n_members": int(len(members_df)),
        "inputs_sha256": {
            "A5_analysis_set.csv": sha256_file(ASET),
            "old_A5_oocyte_ref.csv": sha256_file(OLDREF),
            "candidates.csv": sha256_file(CAND),
        },
        "mask_definition": "union of marker-positive candidate-cluster cell polygons",
        "distance_definition": "GC centroid to mask boundary; inside mask => 0 + QC flag",
        "review_status": REVIEW_STATUS,
    }
    (OUT / "logs" / "step0_manifest.json").write_text(
        json.dumps(fixed, indent=2), encoding="utf-8"
    )
    print(
        f"masks={len(polys_df)}/{len(aset)} qc_pass={passed} members={len(members_df)} "
        f"gc_inside={int(qc_df['gc_inside_n'].fillna(0).sum())}"
    )
    if passed != len(aset):
        print(qc_df[qc_df["geometry_qc_pass"] != 1].to_string(index=False))


if __name__ == "__main__":
    main()
