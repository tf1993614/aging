# Purpose: Quantify full-resolution (0.2125 um/px) DAPI nuclear chains, dark zones, and marker clusters for follicle staging adjudication.

"""原生分辨率 B/C 测量 v5（最终）。

要点：
  - young=QING（图像尺寸核实）；原生像素分析（渲染面板黑区=stretch 伪影，已证）。
  - 卵母细胞暗区：σ=3 平滑后 < Otsu(fac) 且在组织内的连通域中含窗口中心者，
    fac=0.85/0.90/0.95 敏感性（v3 已验证稳定）。
  - 核分割：预注册参数（σ2, Otsu, disk2 开, ≥64px, dist+peak9+watershed）；
    realistic 核 2.5–15 µm，>15µm 视为伪影（卵母细胞边缘亮环）。
  - 层数：上/右/下/左 14° 楔形，自暗区边向外，圆核(AR<1.5)计层，
    AR∈[1.5,2) 计入并标注，AR>2 终止，核间隙>8µm 断链。
  - 环形剖面：暗区边起每 10µm 环带内 realistic 核数与圆核占比（复核层数）。
  - 窦腔候选：暗区分量(≥300µm², 非中心域)，报 eq/max 径、表面间距、
    内部 Zp3 计数、是否大于卵母细胞暗区（antrum 样=更大+近+无Zp3）。
  - 分子点：transcripts.parquet (qv≥20) 精确坐标；Zp3 DBSCAN(eps=6µm,min=8)。
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial.distance import pdist
from skimage.feature import peak_local_max
from skimage.filters import gaussian, threshold_otsu
from skimage.measure import regionprops
from skimage.segmentation import watershed

PX_UM = 0.2125
XDIR = {
    "young": Path(
        "/mnt/disk2/feng/data/output-XETG00149__0040901__QING__20241030__080249"
    ),
    "aged": Path(
        "/mnt/disk2/feng/data/output-XETG00149__0040901__LAO__20241030__080249"
    ),
}
DAPI = None  # per-sample, set in main()
TX = None
HERE = Path(__file__).resolve().parent
MAN = HERE.parents[2] / "admin/A2F_manifest.csv"
OUTD = HERE / "debug"
OUTD.mkdir(exist_ok=True)
WIN = 200.0
N = int(round(WIN / PX_UM))
HALF = N // 2
MARKERS = ("Zp3", "Gdf9", "Bmp15")


def load_fol():
    return {
        r["follicle_id"]: (float(r["x_um"]), float(r["y_um"]), r["sample"])
        for r in csv.DictReader(open(MAN, encoding="utf-8-sig"))
    }


STATE = {"sample": None, "W": 39796, "H": 27286, "mks": None}


def set_sample(s):
    global DAPI, TX
    if STATE["sample"] != s:
        STATE["sample"] = s
        DAPI = XDIR[s] / "morphology_focus" / "morphology_focus_0000.ome.tif"
        TX = XDIR[s] / "transcripts.parquet"
        import tifffile

        with tifffile.TiffFile(str(DAPI), is_ome=False) as t:
            STATE["W"] = t.pages[0].imagewidth
            STATE["H"] = t.pages[0].imagelength
        print(f"[样本] {s}: {XDIR[s].name} ({STATE['W']}x{STATE['H']}px)", flush=True)
        STATE["mks"] = markers()
    return STATE["mks"]


def crop(x_um, y_um):
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "a2dm",
        HERE.parent / "05_follicle_candidates_and_radial_profiles" / "dapi_tiff_metadata.py",
    )
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    x0 = int(round((x_um - WIN / 2) / PX_UM))
    y0 = int(round((y_um - WIN / 2) / PX_UM))
    tmp = Path(f"/tmp/a2f_{x0}_{y0}_{STATE['sample']}.raw")
    arr = np.zeros((N, N), "<f4")
    xa, ya = max(0, x0), max(0, y0)
    xb, yb = min(STATE["W"], x0 + N), min(STATE["H"], y0 + N)
    m.crop_roi(str(DAPI), str(tmp), xa, ya, xb, yb)
    arr[ya - y0 : yb - y0, xa - x0 : xb - x0] = np.fromfile(tmp, dtype="<f4").reshape(
        yb - ya, xb - xa
    )
    tmp.unlink(missing_ok=True)
    return arr


def markers():
    import pyarrow.compute as pc
    import pyarrow.dataset as ds

    d = ds.dataset(str(TX))
    filt = pc.field("feature_name").isin(list(MARKERS)) & (pc.field("qv") >= 20)
    t = d.to_table(
        columns=["feature_name", "x_location", "y_location"], filter=filt
    ).to_pandas()
    return {
        g: (s.x_location.to_numpy(), s.y_location.to_numpy())
        for g, s in t.groupby("feature_name")
    }


def disk(r_px):
    y, x = np.ogrid[-r_px : r_px + 1, -r_px : r_px + 1]
    return (x * x + y * y) <= r_px * r_px


def segment(arr):
    sm = gaussian(arr, 2)
    t = threshold_otsu(sm[arr > 0])
    mask = (sm > t) & (arr > 0)
    mask = ndi.binary_opening(mask, disk(2))
    lab = ndi.label(ndi.binary_fill_holes(mask))[0]
    for p in regionprops(lab):
        if p.area < 64:
            lab[lab == p.label] = 0
    dist = ndi.distance_transform_edt(lab > 0)
    co = peak_local_max(dist, min_distance=9, labels=lab > 0, exclude_border=False)
    mk = np.zeros(lab.shape, int)
    for i, (y, x) in enumerate(co, 1):
        mk[y, x] = i
    ws = watershed(-dist, mk, mask=lab > 0)
    props = [
        dict(
            y=p.centroid[0],
            x=p.centroid[1],
            area_um2=p.area * PX_UM**2,
            diam_um=p.equivalent_diameter * PX_UM,
            ar=p.axis_major_length / max(p.axis_minor_length, 1e-6),
            ok=2.5 <= p.equivalent_diameter * PX_UM <= 15,
        )
        for p in regionprops(ws)
    ]
    return ws > 0, props


def dark_regions(arr, tis, fac):
    sm = gaussian(arr, 3)
    t = threshold_otsu(sm[tis])
    dark = (sm < t * fac) & tis
    lab = ndi.label(dark)[0]
    return lab, dark


def geom(reg):
    a = reg.sum() * PX_UM**2
    ys, xs = np.where(reg)
    if len(ys) > 4000:
        sel = np.random.default_rng(0).choice(len(ys), 4000, replace=False)
        pts = np.stack([ys[sel], xs[sel]], 1)
    else:
        pts = np.stack([ys, xs], 1)
    mx = (pdist(pts).max() * PX_UM) if len(pts) > 1 else 0.0
    return a, 2 * (a / np.pi) ** 0.5, mx


DIRS = {"上": (0, -1), "右": (1, 0), "下": (0, 1), "左": (-1, 0)}


def layers(props, oo, half_deg=14.0, gap_um=8.0):
    ok = [p for p in props if p["ok"]]
    dmap = ndi.distance_transform_edt(~oo) * PX_UM
    ys = np.array([p["y"] for p in ok])
    xs = np.array([p["x"] for p in ok])
    dr = dmap[np.clip(ys, 0, N - 1).astype(int), np.clip(xs, 0, N - 1).astype(int)]
    out = {}
    for name, (dx, dy) in DIRS.items():
        vx, vy = xs - HALF, ys - HALF
        along = vx * dx + vy * dy
        perp = np.abs(vx * dy - vy * dx)
        sel = np.where(
            (along > 0) & (perp < along * np.tan(np.deg2rad(half_deg)) + 3) & (dr >= -2)
        )[0]
        idx = sel[np.argsort(dr[sel])]
        chain, last_edge, stop = [], None, None
        for i in idx:
            p = ok[i]
            d0 = max(dr[i], 0.0)
            if last_edge is not None and d0 - last_edge > gap_um:
                stop = "gap>8µm"
                break
            if p["ar"] > 2.0:
                stop = f"首核AR={p['ar']:.2f}(细长)"
                break
            chain.append(i)
            last_edge = d0 + p["diam_um"] / 2
        thick = max((dr[i] + ok[i]["diam_um"] / 2 for i in chain), default=0.0)
        # 径向带合并层数：核径向区间 [d-r, d+r] 重叠者并为同一层
        bands = 0
        hi_edge = None
        for i in chain:
            d0, r = dr[i], ok[i]["diam_um"] / 2
            lo_ = max(d0 - r, 0.0)
            if hi_edge is None or lo_ > hi_edge:
                bands += 1
                hi_edge = d0 + r
            else:
                hi_edge = max(hi_edge, d0 + r)
        out[name] = dict(
            n=len(chain),
            n_mid=sum(1 for i in chain if ok[i]["ar"] >= 1.5),
            bands=bands,
            stop=stop or "链尽/窗边",
            thick_um=round(float(thick), 1),
            mean_diam_um=round(float(np.mean([ok[i]["diam_um"] for i in chain])), 1)
            if chain
            else None,
            ars=[round(ok[i]["ar"], 2) for i in chain],
            dists=[round(float(dr[i]), 1) for i in chain],
        )
    return out


def annuli(props, oo, step=10.0, rmax=80.0):
    ok = [p for p in props if p["ok"]]
    dmap = ndi.distance_transform_edt(~oo) * PX_UM
    ds = np.array([dmap[int(p["y"]), int(p["x"])] for p in ok])
    ars = np.array([p["ar"] for p in ok])
    rows = []
    for lo in np.arange(0, rmax, step):
        m = (ds >= lo) & (ds < lo + step)
        if m.sum() == 0:
            rows.append(f"{lo:.0f}-{lo+step:.0f}:0")
        else:
            frac = float((ars[m] < 1.5).mean())
            rows.append(f"{lo:.0f}-{lo+step:.0f}:{m.sum()}核(圆{frac:.0%})")
    return rows


def zp3_cluster(pts_um):
    if len(pts_um) == 0:
        return None
    from sklearn.cluster import DBSCAN

    cl = DBSCAN(eps=6.0, min_samples=8).fit(pts_um).labels_
    u, c = np.unique(cl[cl >= 0], return_counts=True)
    if len(u) == 0:
        return dict(n_clusters=0)
    b = u[np.argmax(c)]
    m = cl == b
    cen = pts_um[m].mean(axis=0)
    rr = np.sort(((pts_um[m] - cen) ** 2).sum(axis=1) ** 0.5)
    return dict(
        n_clusters=len(u),
        largest_n=int(m.sum()),
        r90_um=round(float(rr[int(0.9 * (len(rr) - 1))]), 1),
        d_ctr_um=round(float(((cen - [WIN / 2, WIN / 2]) ** 2).sum() ** 0.5), 1),
    )


def main(fids):
    fol = load_fol()
    for fid in fids:
        x, y, smp = fol[fid]
        mks = set_sample(smp)
        arr = crop(x, y)
        tis = arr > 0
        nmask, props = segment(arr)
        n_blob = sum(1 for p in props if not p["ok"])
        dens = len(props) / (tis.sum() * PX_UM**2 / 1e6)
        print(f"\n===== {fid}  (center {x:.1f}, {y:.1f} µm) =====")
        print(
            f"[核] n={len(props)} (伪影排除{n_blob}) 密度≈{dens:.0f}/mm² "
            f"中位diam={np.median([p['diam_um'] for p in props if p['ok']]):.1f}µm "
            f"中位AR={np.median([p['ar'] for p in props if p['ok']]):.2f}"
        )
        # 卵母细胞暗区（强度法，敏感性）
        oo = None
        for fac in (0.85, 0.90, 0.95):
            lab, dark = dark_regions(arr, tis, fac)
            c = (HALF, HALF)
            lid = lab[c]
            if lid == 0:
                _, idx = ndi.distance_transform_edt(dark == 0, return_indices=True)
                lid = lab[idx[0][c], idx[1][c]]
            reg = ndi.binary_fill_holes(lab == lid)
            a, eq, mx = geom(reg)
            print(f"[暗区 fac={fac:.2f}] {a:.0f}µm² eq={eq:.1f}µm max={mx:.1f}µm")
            if fac == 0.90:
                oo, oo_lab, oo_lab_img = reg, lid, lab
        a_oo, eq_oo, mx_oo = geom(oo)
        # 层
        for k, v in layers(props, oo).items():
            print(
                f"  [{k}] 层数(径向带)={v['bands']} 链内核数={v['n']} (AR1.5-2:{v['n_mid']}) "
                f"带宽={v['thick_um']}µm 均核径={v['mean_diam_um']}µm 停:{v['stop']}"
            )
            print(f"     AR {v['ars']}")
            print(f"     d(µm) {v['dists']}")
        print(f"[环形剖面 暗区边→外] {' | '.join(annuli(props, oo))}")
        # 分子点
        pts_by = {}
        for g in MARKERS:
            xs_, ys_ = mks[g]
            m = (
                (xs_ > x - WIN / 2)
                & (xs_ < x + WIN / 2)
                & (ys_ > y - WIN / 2)
                & (ys_ < y + WIN / 2)
            )
            px = (xs_[m] - (x - WIN / 2)) / PX_UM
            py = (ys_[m] - (y - WIN / 2)) / PX_UM
            pts_by[g] = np.stack([px, py], 1) if m.sum() else np.zeros((0, 2))
            r40 = int(((px - HALF) ** 2 + (py - HALF) ** 2 <= (40 / PX_UM) ** 2).sum())
            oo_d = ndi.binary_dilation(oo, iterations=8)
            in_oo = (
                int(
                    oo_d[
                        np.clip(py, 0, N - 1).astype(int),
                        np.clip(px, 0, N - 1).astype(int),
                    ].sum()
                )
                if m.sum()
                else 0
            )
            extra = ""
            if g == "Zp3" and m.sum():
                inside = pts_by[g][
                    oo_d[
                        np.clip(pts_by[g][:, 0], 0, N - 1).astype(int),
                        np.clip(pts_by[g][:, 1], 0, N - 1).astype(int),
                    ]
                ]
                extra = f"  簇(全)={zp3_cluster(pts_by[g]*PX_UM)}"
            print(f"[分子点]{g}: 窗口内={int(m.sum())} 中心40µm内={r40} 暗区内={in_oo}{extra}")
        # 窦腔候选：暗区分量 ≥300µm², 非中心
        dist_oo = ndi.distance_transform_edt(~oo) * PX_UM
        zp3px = pts_by["Zp3"]
        out = []
        for p in regionprops(oo_lab_img):
            if p.label == oo_lab:
                continue
            a = p.area * PX_UM**2
            if a < 300:
                continue
            mm = oo_lab_img == p.label
            gap = float(dist_oo[mm].min())
            yy, xx = np.where(mm)
            if len(yy) > 4000:
                sel = np.random.default_rng(1).choice(len(yy), 4000, replace=False)
                pts2 = np.stack([yy[sel], xx[sel]], 1)
            else:
                pts2 = np.stack([yy, xx], 1)
            mx2 = (pdist(pts2).max() * PX_UM) if len(pts2) > 1 else 0.0
            nz = (
                int(
                    mm[
                        np.clip(zp3px[:, 0], 0, N - 1).astype(int),
                        np.clip(zp3px[:, 1], 0, N - 1).astype(int),
                    ].sum()
                )
                if len(zp3px)
                else 0
            )
            out.append(
                dict(
                    area=f"{a:.0f}µm²",
                    eq=f"{p.equivalent_diameter*PX_UM:.0f}µm",
                    max_d=f"{mx2:.0f}µm",
                    gap=f"{gap:.0f}µm",
                    Zp3_inside=nz,
                    bigger_than_oo=bool(a > a_oo),
                )
            )
        out.sort(key=lambda d: float(d["gap"].rstrip("µm")))
        print(f"[窦腔候选≥300µm²] {out if out else '无'}")
        print(f"[汇总] 卵母细胞暗区 eq={eq_oo:.0f}µm max={mx_oo:.0f}µm (fac0.9)")
        np.save(OUTD / f"{fid}_oo.npy", oo)


if __name__ == "__main__":
    main(sys.argv[1:])
