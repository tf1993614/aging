# Purpose: Read DAPI TIFF metadata and decode requested pixel windows without full-image loading.


import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import tifffile


def crop_roi(path, output, x0, y0, x1, y1):
    """Decode only TIFF tiles/strips intersecting a pixel window (half-open)."""
    import numpy as np

    with tifffile.TiffFile(path, is_ome=False) as tif:
        page = tif.pages[0]
        if not (0 <= x0 < x1 <= page.imagewidth and 0 <= y0 < y1 <= page.imagelength):
            raise ValueError("Invalid pixel crop bounds")
        if page.samplesperpixel != 1:
            raise ValueError("ROI decoding requires a single grayscale channel")
        tw = page.tilewidth if page.is_tiled else page.imagewidth
        th = page.tilelength if page.is_tiled else page.rowsperstrip
        columns = (page.imagewidth + tw - 1) // tw
        result = np.zeros((y1 - y0, x1 - x0), dtype="<f4")
        for row in range(y0 // th, (y1 - 1) // th + 1):
            for col in range(x0 // tw, (x1 - 1) // tw + 1):
                index = row * columns + col
                tif.filehandle.seek(page.dataoffsets[index])
                data = tif.filehandle.read(page.databytecounts[index])
                tile, _, _ = page.decode(data, index, jpegtables=page.jpegtables)
                if tile is None:  # sparse TIFF tile, implicitly zero
                    continue
                block = tile[0, :, :, 0]
                left, top = col * tw, row * th
                xa, xb = max(x0, left), min(x1, left + block.shape[1])
                ya, yb = max(y0, top), min(y1, top + block.shape[0])
                result[ya - y0 : yb - y0, xa - x0 : xb - x0] = block[
                    ya - top : yb - top, xa - left : xb - left
                ]
        result.tofile(output)


def metadata(path):
    # Do not let tifffile assemble other channels from a multi-file OME dataset.
    with tifffile.TiffFile(path, is_ome=False) as tif:
        page = tif.pages[0]
        width, height = page.imagewidth, page.imagelength
        if page.samplesperpixel != 1 or page.is_reduced:
            raise ValueError("First TIFF page must be full-resolution grayscale DAPI")
        # Reject Z stacks / multi-channel pages, but allow lower-resolution IFDs.
        if any(
            p.imagewidth == width and p.imagelength == height for p in tif.pages[1:]
        ):
            raise ValueError(
                "Multiple full-resolution planes: supply a single 2D DAPI focus image"
            )
        result = dict(width=width, height=height, sx=None, sy=None)
        description = page.description or ""
        if "<OME" not in description and ":OME" not in description:
            return result
        root = ET.fromstring(description)
        pixels = [p for p in root.iter() if p.tag.split("}")[-1] == "Pixels"]
        matches = [
            p
            for p in pixels
            if int(p.get("SizeX", 0)) == width and int(p.get("SizeY", 0)) == height
        ]
        if len(matches) != 1:
            raise ValueError(
                "OME image series is ambiguous or differs from full-resolution TIFF"
            )
        p = matches[0]
        if int(p.get("SizeZ", 1)) != 1 or int(p.get("SizeT", 1)) != 1:
            raise ValueError(
                "OME describes a Z stack/time series, not a 2D focus image"
            )
        channels = [c.get("Name", "") for c in p if c.tag.split("}")[-1] == "Channel"]
        if int(p.get("SizeC", 1)) > 1:
            # XOA versions with numbered file names identify the local channel
            # through OME TiffData/UUID, rather than through the file name.
            local_channels = set()
            for td in p:
                if td.tag.split("}")[-1] != "TiffData":
                    continue
                for uuid in td:
                    filename = uuid.get("FileName", "").replace("\\", "/")
                    if Path(filename).name == Path(path).name:
                        local_channels.add(int(td.get("FirstC", 0)))
            if local_channels:
                if len(local_channels) != 1:
                    raise ValueError("Multiple OME channels map to the selected TIFF")
                idx = next(iter(local_channels))
                if idx >= len(channels) or "dapi" not in channels[idx].lower():
                    raise ValueError(
                        "Selected TIFF is not mapped to the OME DAPI channel"
                    )
            elif "dapi" not in Path(path).name.lower():
                raise ValueError(
                    "Cannot identify DAPI in multi-channel OME; use a DAPI-labelled file"
                )
        if len(channels) == 1 and channels[0] and "dapi" not in channels[0].lower():
            raise ValueError(f"OME channel is not labelled DAPI: {channels[0]}")
        units = {"µm": 1, "μm": 1, "um": 1, "nm": 0.001, "mm": 1000, "m": 1e6}
        for axis in ("X", "Y"):
            value = p.get("PhysicalSize" + axis)
            if value is not None:
                unit = p.get("PhysicalSize" + axis + "Unit", "µm")
                if unit not in units:
                    raise ValueError(f"Unsupported physical unit: {unit}")
                result["s" + axis.lower()] = float(value) * units[unit]
        return result


if __name__ == "__main__":
    try:
        if sys.argv[1] == "--crop":
            crop_roi(sys.argv[2], sys.argv[3], *map(int, sys.argv[4:8]))
        else:
            print(json.dumps(metadata(sys.argv[1]), allow_nan=False))
    except Exception as exc:
        sys.exit(f"DAPI metadata error: {exc}")
