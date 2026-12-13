# Purpose: Render blinded follicle review ROIs and write administrator/reviewer tables.

from __future__ import annotations

import argparse
import csv
import random
import sys
from pathlib import Path

import numpy as np
import pyarrow.compute as pc
import pyarrow.dataset as pa_ds
from PIL import Image, ImageDraw, ImageFont

sys.path.insert(0, str(Path(__file__).resolve().parent))
from dapi_tiff_metadata import crop_roi  # noqa: E402

PX_UM = 0.2125
CONTEXT_UM = 500.0
DETAIL_UM = 200.0
PANEL_PX = 1100
GAP = 40
HEAD = 90
MARKERS = ("Zp3", "Gdf9", "Bmp15")
MCOL = {"Zp3": (76, 154, 255), "Gdf9": (0, 210, 106), "Bmp15": (255, 92, 92)}
FONT_PATH = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
FONT_BOLD = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"

SHEET_COLS = [
    "follicle_id",
    "可分期",
    "不可分期原因",
    "卵母细胞可辨",
    "GV可见",
    "切面质量",
    "分期",
    "层数_R1",
    "层数_R2",
    "层数_R3",
    "层数_R4",
    "层数众数",
    "GC核形",
    "ZP",
    "theca",
    "窦腔",
    "闭锁",
    "固缩核数",
    "置信度",
    "猜测年龄组",
    "备注",
    "评审人",
    "评审日期",
]


def font(size: int, bold: bool = False):
    p = FONT_BOLD if bold else FONT_PATH
    try:
        return ImageFont.truetype(p, size)
    except OSError:
        return ImageFont.load_default()


def load_seeds(a2dir: Path):
    seeds = {}
    for r in csv.DictReader(open(a2dir / "candidates.csv")):
        cid = r.get("cluster_id", "")
        if cid in ("", "NA", "None"):
            continue
        k = (r["sample"], cid)
        if k in seeds:
            continue
        seeds[k] = dict(
            sample=r["sample"],
            cluster_id=cid,
            x=float(r["x_cluster"]),
            y=float(r["y_cluster"]),
            n_cells=int(r["cluster_n_cells"]),
            total_mk=int(float(r["cluster_total_mk"])),
            max_single=int(float(r["cluster_max_single"])),
        )
    return list(seeds.values())


def load_markers(d: Path) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    ds = pa_ds.dataset(str(d / "transcripts.parquet"))
    filt = pc.field("feature_name").isin(list(MARKERS)) & (pc.field("qv") >= 20)
    t = ds.to_table(
        columns=["feature_name", "x_location", "y_location"], filter=filt
    ).to_pandas()
    out = {}
    for g in MARKERS:
        s = t[t.feature_name == g]
        out[g] = (s.x_location.to_numpy(), s.y_location.to_numpy())
    return out


def crop_padded(
    dapi: Path, cx: float, cy: float, win_um: float, w_img: int, h_img: int
):
    """Fixed-size crop in µm; out-of-image area is black; returns (array, clipped)."""
    n = int(round(win_um / PX_UM))
    x0 = int(round((cx - win_um / 2) / PX_UM))
    y0 = int(round((cy - win_um / 2) / PX_UM))
    xa, ya = max(0, x0), max(0, y0)
    xb, yb = min(w_img, x0 + n), min(h_img, y0 + n)
    clipped = (xa != x0) or (ya != y0) or (xb != x0 + n) or (yb != y0 + n)
    out = np.zeros((n, n), np.float32)
    if xb > xa and yb > ya:
        tmp = Path("/tmp") / f"a2f_{abs(hash((str(dapi), xa, ya, xb, yb)))}.raw"
        crop_roi(str(dapi), str(tmp), xa, ya, xb, yb)
        arr = np.fromfile(tmp, dtype="<f4").reshape(yb - ya, xb - xa)
        tmp.unlink(missing_ok=True)
        out[ya - y0 : yb - y0, xa - x0 : xb - x0] = arr
    return out, clipped


def stretch(a: np.ndarray) -> np.ndarray:
    v = a[a > 0]
    if v.size == 0:
        return np.zeros(a.shape, np.uint8)
    lo, hi = np.percentile(v, [1, 99.5])
    if hi <= lo:
        lo, hi = float(v.min()), float(v.max())
    if hi <= lo:
        return np.zeros(a.shape, np.uint8)
    return (np.clip((a - lo) / (hi - lo), 0, 1) * 255).astype(np.uint8)


def draw_scale_bar(
    d: ImageDraw.ImageDraw, size_px: int, win_um: float, bar_um: float, label: str
):
    px_per_um = size_px / win_um
    bar = int(bar_um * px_per_um)
    x, y = size_px - bar - 45, size_px - 70
    d.rectangle([x - 5, y - 5, x + bar + 5, y + 20], fill=(0, 0, 0))
    d.rectangle([x, y, x + bar, y + 14], fill=(255, 255, 255))
    d.text(
        (x, y - 52),
        label,
        font=font(34, True),
        fill=(255, 255, 255),
        stroke_width=4,
        stroke_fill=(0, 0, 0),
    )


def panel(
    arr: np.ndarray,
    win_um: float,
    fol_id: str,
    caption: str,
    bar_um: float,
    markers=None,
    cx=0.0,
    cy=0.0,
) -> Image.Image:
    img = (
        Image.fromarray(stretch(arr))
        .resize((PANEL_PX, PANEL_PX), Image.LANCZOS)
        .convert("RGBA")
    )
    if markers is not None:
        layer = Image.new("RGBA", img.size, (0, 0, 0, 0))
        dl = ImageDraw.Draw(layer)
        half = win_um / 2
        for g, (xs, ys) in markers.items():
            m = (
                (xs > cx - half)
                & (xs < cx + half)
                & (ys > cy - half)
                & (ys < cy + half)
            )
            for x, y in zip(xs[m], ys[m]):
                px = (x - (cx - half)) / win_um * PANEL_PX
                py = (y - (cy - half)) / win_um * PANEL_PX
                dl.ellipse([px - 3, py - 3, px + 3, py + 3], fill=MCOL[g] + (205,))
        img = Image.alpha_composite(img, layer)
    d = ImageDraw.Draw(img)
    if markers is not None:
        y0 = PANEL_PX - 165
        for i, g in enumerate(MARKERS):
            x0 = 45 + i * 235
            d.rectangle([x0, y0, x0 + 26, y0 + 26], fill=MCOL[g])
            d.text(
                (x0 + 36, y0 - 6),
                g,
                font=font(34, True),
                fill=(255, 255, 255),
                stroke_width=4,
                stroke_fill=(0, 0, 0),
            )
    draw_scale_bar(d, PANEL_PX, win_um, bar_um, f"{int(bar_um)} um")
    d.text(
        (24, 18),
        fol_id,
        font=font(40, True),
        fill=(255, 230, 0),
        stroke_width=4,
        stroke_fill=(0, 0, 0),
    )
    d.text(
        (24, 68),
        caption,
        font=font(30),
        fill=(255, 255, 255),
        stroke_width=4,
        stroke_fill=(0, 0, 0),
    )
    return img.convert("RGB")


def compose(panels: list[Image.Image], fol_id: str) -> Image.Image:
    w = PANEL_PX * len(panels) + GAP * (len(panels) - 1)
    canvas = Image.new("RGB", (w, PANEL_PX + HEAD), "black")
    for i, p in enumerate(panels):
        canvas.paste(p, (i * (PANEL_PX + GAP), HEAD))
    return canvas


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--a2dir",
        default=(
            "/home/fengtang/Duan_revise/cell_stem_cell/plan_glm/"
            "02_analysis/A2_oocyte_audit"
        ),
    )
    ap.add_argument("--xdir", action="append", required=True, metavar="SAMPLE=DIR")
    ap.add_argument("--out", required=True)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--seed", type=int, default=20261118)
    ap.add_argument("--min-mk", type=int, default=0, help="只导出总 marker ≥ N 的簇")
    a = ap.parse_args()

    xdir = dict(s.split("=", 1) for s in a.xdir)
    out = Path(a.out)
    imgdir = out / "admin" / "full"
    imgdir.mkdir(parents=True, exist_ok=True)
    for rel in ("reviewer/stage", "reviewer/marker"):
        (out / rel).mkdir(parents=True, exist_ok=True)

    seeds = sorted(load_seeds(Path(a.a2dir)), key=lambda s: -s["total_mk"])
    if a.min_mk:
        seeds = [s for s in seeds if s["total_mk"] >= a.min_mk]
    if a.limit:
        seeds = seeds[: a.limit]
    rng = random.Random(a.seed)
    order = list(range(len(seeds)))
    rng.shuffle(order)

    meta = {}
    for s in {s["sample"] for s in seeds}:
        d = Path(xdir[s])
        dapi = d / "morphology_focus" / "morphology_focus_0000.ome.tif"
        with __import__("tifffile").TiffFile(dapi, is_ome=False) as t:
            w_img, h_img = t.pages[0].imagewidth, t.pages[0].imagelength
        meta[s] = dict(dapi=dapi, w=w_img, h=h_img, mk=load_markers(d))
        print(f"[{s}] image {w_img}x{h_img}, markers loaded", flush=True)

    key_rows, man_rows = [], []
    for i, si in enumerate(order, start=1):
        s = seeds[si]
        fol = f"FOL{i:04d}"
        m = meta[s["sample"]]
        ctx, clip_c = crop_padded(m["dapi"], s["x"], s["y"], CONTEXT_UM, m["w"], m["h"])
        det, clip_d = crop_padded(m["dapi"], s["x"], s["y"], DETAIL_UM, m["w"], m["h"])
        pA = panel(ctx, CONTEXT_UM, fol, "A  500 um context", 100.0)
        pB = panel(det, DETAIL_UM, fol, "B  200 um detail", 25.0)
        pC = panel(
            det,
            DETAIL_UM,
            fol,
            "C  detail + Zp3/Gdf9/Bmp15",
            25.0,
            markers=m["mk"],
            cx=s["x"],
            cy=s["y"],
        )
        compose([pA, pB], fol).save(out / "reviewer" / "stage" / f"{fol}.png")
        compose([pC], fol).save(out / "reviewer" / "marker" / f"{fol}.png")
        compose([pA, pB, pC], fol).save(out / "admin" / "full" / f"{fol}.png")
        key_rows.append(
            dict(
                follicle_id=fol,
                sample=s["sample"],
                cluster_id=s["cluster_id"],
                x_um=f"{s['x']:.2f}",
                y_um=f"{s['y']:.2f}",
            )
        )
        man_rows.append(
            dict(
                follicle_id=fol,
                sample=s["sample"],
                cluster_id=s["cluster_id"],
                n_cells=s["n_cells"],
                total_mk=s["total_mk"],
                max_single=s["max_single"],
                x_um=f"{s['x']:.2f}",
                y_um=f"{s['y']:.2f}",
                border=bool(clip_c or clip_d),
            )
        )
        if i % 10 == 0 or i == len(order):
            print(f"{i}/{len(order)}", flush=True)

    for name, rows in [("A2F_key.csv", key_rows), ("A2F_manifest.csv", man_rows)]:
        with open(out / "admin" / name, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    for tag in ("A", "B"):
        with open(
            out / "reviewer" / f"A2F_评审表_{tag}.csv",
            "w",
            newline="",
            encoding="utf-8-sig",
        ) as f:
            w = csv.DictWriter(f, fieldnames=SHEET_COLS)
            w.writeheader()
            for r in man_rows:
                w.writerow({"follicle_id": r["follicle_id"]})
    print("done:", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
