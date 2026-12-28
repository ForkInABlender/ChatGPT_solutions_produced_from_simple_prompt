# Dylan Kenneth Eliot
"""
satbraille - live Braille rendering of composited open-access satellite imagery.

Composites multiple publicly accessible satellite layers from NASA GIBS
(no API key required) into one unified picture for a bounding box, then
renders that picture as Unicode Braille dot cells (2x4 pixels per character)
with xterm-256 colors, updating in place ("live time") in any POSIX terminal.

Unified composite layers:
  base   : VIIRS_SNPP_CorrectedReflectance_TrueColor        (Suomi NPP)
  blend  : VIIRS_NOAA20_CorrectedReflectance_TrueColor      (NOAA-20)
  blend  : MODIS_Terra_CorrectedReflectance_TrueColor        (Terra)
  overlay: Coastlines_15m                                     (reference)

Usage:
  ./satbraille [--bbox LON1,LAT1,LON2,LAT2] [--date YYYY-MM-DD] [--zoom 6]
               [--interval 600] [--once] [--invert] [--mono] [--blend 0.5]

Note: pass negative bboxes as --bbox=-125,31,-113,42 (equals form).
Requires: python3 with Pillow. Everything else is stdlib.

this took little time. but at least you'll know some of the weather with a top down view.
"""


import argparse
import datetime
import io
import math
import shutil
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor

try:
    from PIL import Image, ImageChops
except ImportError:
    sys.stderr.write("Pillow is required: pip install pillow\n")
    sys.exit(1)

GIBS = "https://gibs.earthdata.nasa.gov/wmts/epsg4326/best"
UA = {"User-Agent": "satbraille/1.0 (terminal braille satellite renderer)"}

# (layer id, extension, role, blend alpha)
# role: 'base' first layer, 'blend' satellite source averaged in,
#       'overlay' drawn on top (transparent PNG).
# (layer id, extension, role)
LAYERS_META = [
    ("VIIRS_NOAA20_CorrectedReflectance_TrueColor", "jpeg", "base"),
    ("VIIRS_NOAA21_CorrectedReflectance_TrueColor", "jpeg", "blend"),
    ("MODIS_Aqua_CorrectedReflectance_TrueColor", "jpeg", "blend"),
    ("MODIS_Terra_CorrectedReflectance_TrueColor", "jpeg", "blend"),
    ("Coastlines_15m", "png", "overlay"),
]

SAT_NAMES = {
    "VIIRS_NOAA20_CorrectedReflectance_TrueColor": "NOAA-20 VIIRS",
    "VIIRS_NOAA21_CorrectedReflectance_TrueColor": "NOAA-21 VIIRS",
    "MODIS_Aqua_CorrectedReflectance_TrueColor": "Aqua MODIS",
    "MODIS_Terra_CorrectedReflectance_TrueColor": "Terra MODIS",
    "Coastlines_15m": "coastlines",
}

# All GIBS EPSG:4326 TileMatrixSets share level-0 geometry (2x1 tiles of
# 512 px), so tile geo bounds depend only on z: cols = 2^(z+1), rows = 2^z.
TILE_PX = 512


def tile_url(layer, tms, ext, date, z, row, col):
    return f"{GIBS}/{layer}/default/{date}/{tms}/{z}/{row}/{col}.{ext}"


def fetch_tile(layer, tms, ext, date, z, row, col):
    try:
        req = urllib.request.Request(tile_url(layer, tms, ext, date, z, row, col), headers=UA)
        with urllib.request.urlopen(req, timeout=30) as r:
            data = r.read()
    except urllib.error.HTTPError as e:
        return None
    except (urllib.error.URLError, TimeoutError, OSError):
        raise
    try:
        return Image.open(io.BytesIO(data)).convert("RGBA")
    except Exception:
        return None


def matrix_dims(z):
    return (1 << (z + 1), 1 << z)  # (cols, rows)


def tile_range(z, bbox):
    lon1, lat1, lon2, lat2 = bbox
    mw, mh = matrix_dims(z)
    c0 = max(0, int(math.floor((lon1 + 180.0) / (360.0 / mw))))
    c1 = min(mw - 1, int(math.floor((lon2 + 180.0) / (360.0 / mw))))
    r0 = max(0, int(math.floor((90.0 - lat2) / (180.0 / mh))))
    r1 = min(mh - 1, int(math.floor((90.0 - lat1) / (180.0 / mh))))
    return c0, c1, r0, r1


def layer_tms(layer):
    return "15.625m" if layer == "Coastlines_15m" else "250m"


def stitch_layer(layer, ext, date, z, bbox):
    """Download and mosaic all tiles covering bbox; crop to exact bbox."""
    tms = layer_tms(layer)
    c0, c1, r0, r1 = tile_range(z, bbox)
    w = (c1 - c0 + 1) * TILE_PX
    h = (r1 - r0 + 1) * TILE_PX
    canvas = Image.new("RGBA", (w, h), (0, 0, 0, 0))
    got = 0
    coords = [(row, col) for row in range(r0, r1 + 1) for col in range(c0, c1 + 1)]
    with ThreadPoolExecutor(max_workers=8) as pool:
        tiles = pool.map(
            lambda rc: (rc, fetch_tile(layer, tms, ext, date, z, rc[0], rc[1])),
            coords,
        )
        for (row, col), tile in tiles:
            if tile is None:
                continue
            canvas.paste(tile, ((col - c0) * TILE_PX, (row - r0) * TILE_PX), tile)
            got += 1
    if got == 0:
        return None, 0

    lon1, lat1, lon2, lat2 = bbox
    mw, mh = matrix_dims(z)
    dpx = 360.0 / (mw * TILE_PX)
    dpy = 180.0 / (mh * TILE_PX)

    def gx(lon):
        return (lon + 180.0) / dpx - c0 * TILE_PX

    def gy(lat):
        return (90.0 - lat) / dpy - r0 * TILE_PX

    x0 = max(0, int(gx(lon1)))
    x1 = min(w, int(math.ceil(gx(lon2))))
    y0 = max(0, int(gy(lat2)))
    y1 = min(h, int(math.ceil(gy(lat1))))
    if x1 <= x0 or y1 <= y0:
        return None, got
    return canvas.crop((x0, y0, x1, y1)), got


def blend_satellite(base, overlay, alpha):
    """Blend overlay into base only where the overlay has real (non-black) data."""
    if base.size != overlay.size:
        overlay = overlay.resize(base.size, Image.LANCZOS)
    ov_rgb = overlay.convert("RGB")
    lum = ov_rgb.convert("L")
    # mask: pixels where the overlay actually imaged something
    mask = lum.point(lambda v: 255 if v > 12 else 0)
    blended = Image.blend(base.convert("RGB"), ov_rgb, alpha)
    out = base.convert("RGB").copy()
    out.paste(blended, (0, 0), mask)
    return out


def composite(bbox, date, z, blend_alpha):
    base = None
    used = []
    for layer, ext, role in LAYERS_META:
        region, got = stitch_layer(layer, ext, date, z, bbox)
        if region is None:
            continue  # satellite not available for this date/region
        if base is None and role == "base":
            base = region.convert("RGB")
            used.append(SAT_NAMES[layer])
        elif base is not None and role == "blend":
            base = blend_satellite(base, region, blend_alpha)
            used.append(SAT_NAMES[layer])
        elif base is not None and role == "overlay":
            ov = region.resize(base.size, Image.LANCZOS)
            base = Image.alpha_composite(base.convert("RGBA"), ov).convert("RGB")
            used.append(SAT_NAMES[layer])
    return base, used


def latest_available_date(z, bbox):
    layer, ext = LAYERS_META[0][0], LAYERS_META[0][1]
    d = datetime.datetime.now(datetime.timezone.utc).date() - datetime.timedelta(days=1)
    for _ in range(8):
        _, got = stitch_layer(layer, ext, d.isoformat(), z, bbox)
        if got > 0:
            return d.isoformat()
        d -= datetime.timedelta(days=1)
    return d.isoformat()


# --- Braille rendering -------------------------------------------------------

# Cell-local pixel (col 0..1, row 0..3) -> Unicode Braille dot bit.
DOT_BITS = [
    [0x01, 0x08],
    [0x02, 0x10],
    [0x04, 0x20],
    [0x40, 0x80],
]

ANSI_STEPS = (0, 95, 135, 175, 215, 255)


def ansi_index(r, g, b):
    def idx(v):
        best, bi = abs(ANSI_STEPS[0] - v), 0
        for i in range(1, 6):
            d = abs(ANSI_STEPS[i] - v)
            if d < best:
                best, bi = d, i
        return bi
    return 16 + 36 * idx(r) + 6 * idx(g) + idx(b)


def render_braille(img, cols, rows, invert=False, mono=False):
    img = img.convert("RGB").resize((cols * 2, rows * 4), Image.LANCZOS)
    rgb = img.load()
    lum_img = img.convert("L")
    lum = lum_img.load()
    w, h = img.size
    total = sum(lum[x, y] for y in range(h) for x in range(w))
    mean = total / (w * h) if w and h else 128
    thr = mean * (0.92 if invert else 1.08)

    lines = []
    for cy in range(rows):
        parts = []
        for cx in range(cols):
            bits = 0
            rs = gs = bs = n = 0
            for dy in range(4):
                for dx in range(2):
                    x, y = cx * 2 + dx, cy * 4 + dy
                    r, g, b = rgb[x, y]
                    rs += r; gs += g; bs += b; n += 1
                    if (lum[x, y] > thr) != invert:
                        bits |= DOT_BITS[dy][dx]
            ch = chr(0x2800 | bits)
            if mono or bits == 0:
                parts.append(ch)
            else:
                parts.append("\033[38;5;%dm%s" % (ansi_index(rs // n, gs // n, bs // n), ch))
        parts.append("\033[0m")
        lines.append("".join(parts))
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser(description="Live Braille satellite composite renderer")
    ap.add_argument("--bbox", default="-125.5,31.5,-113.0,42.5",
                    help="lon1,lat1,lon2,lat2 (use --bbox= form for negatives)")
    ap.add_argument("--date", default=None, help="YYYY-MM-DD (default: latest available)")
    ap.add_argument("--zoom", type=int, default=6, help="GIBS tile zoom (0..8)")
    ap.add_argument("--interval", type=float, default=600.0, help="seconds between refreshes")
    ap.add_argument("--blend", type=float, default=0.5, help="alpha for extra satellites")
    ap.add_argument("--once", action="store_true", help="render one frame and exit")
    ap.add_argument("--invert", action="store_true", help="dots where dark instead of bright")
    ap.add_argument("--mono", action="store_true", help="disable ANSI colors")
    args = ap.parse_args()

    try:
        v = [float(x) for x in args.bbox.split(",")]
        lon1, lat1, lon2, lat2 = v
        bbox = (min(lon1, lon2), min(lat1, lat2), max(lon1, lon2), max(lat1, lat2))
    except Exception:
        sys.stderr.write("bad --bbox; expected lon1,lat1,lon2,lat2\n")
        sys.exit(2)

    z = max(0, min(8, args.zoom))
    tty = sys.stdout.isatty()
    size = shutil.get_terminal_size((100, 40))
    cols = max(20, (size.columns if tty else 100) - 2)
    rows = max(10, (size.lines if tty else 40) - 2)

    date = args.date or latest_available_date(z, bbox)

    if tty:
        sys.stdout.write("\033[?25l")
    try:
        while True:
            t0 = time.time()
            img, used = composite(bbox, date, z, args.blend)
            if img is None:
                sys.stderr.write(f"no imagery for {date} at zoom {z}\n")
                if args.once:
                    sys.exit(1)
                date = latest_available_date(z, bbox)
                continue

            body = render_braille(img, cols, rows, invert=args.invert, mono=args.mono)
            status = ("%s | sats: %s | z%d | %s | %s"
                      % (date, "+".join(used) or "-", z, args.bbox,
                         time.strftime("%H:%M:%S")))
            if tty:
                sys.stdout.write("\033[2J\033[H")
            sys.stdout.write(body + "\n" + status[:cols] + "\n")
            sys.stdout.flush()

            if args.once:
                break
            time.sleep(max(1.0, args.interval - (time.time() - t0)))
            if not args.date:
                nd = latest_available_date(z, bbox)
                if nd != date:
                    date = nd
    except KeyboardInterrupt:
        pass
    finally:
        if tty:
            sys.stdout.write("\033[?25h\033[0m\n")


if __name__ == "__main__":
    main()
