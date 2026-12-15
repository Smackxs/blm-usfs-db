#!/usr/bin/env python3
"""
Build blmusf.db: BLM + US Forest Service surface-management polygons
(OR, WA, CA, ID, NV, AZ, UT, MT, WY, CO, NM, SD, ND) in a compact SQLite database, test its size at several
simplification levels, and save the result to your Desktop.

Pure Python (standard library only; `requests` is needed only for --fetch).

Examples:
  python build_blmusf_db.py                      # read ./sma_data, size sweep, build, save to Desktop
  python build_blmusf_db.py --no-sweep           # just build at --tolerance
  python build_blmusf_db.py --fetch              # download from the BLM service first
  python build_blmusf_db.py --tolerance 0.0005   # coarser = smaller DB
  python build_blmusf_db.py --check 44.06,-121.31   # which agency covers this lat,lon?
  python build_blmusf_db.py --out ./blmusf.db    # e.g. in a GitHub Action

Schema
  meta(key, value)
  parcels(id, agency, st, unit, nverts, geom)   one row per polygon
  parcels_rtree(id, minx, maxx, miny, maxy)     bounding-box index
  geom BLOB = zlib( varint ring count, then per ring: varint point count and
                    zig-zag varint deltas of lon/lat scaled by 1e5 )
  First ring of a polygon is the outer boundary, any others are holes.

Data: BLM National Surface Management Agency (SMA). Shows which agency manages
the surface. Not a legal survey; boundaries are approximate.
"""
import argparse
import glob
import json
import os
import shutil
import sqlite3
import sys
import tempfile
import time
import zlib
from datetime import datetime, timezone
from pathlib import Path

LAYER_URL = ("https://gis.blm.gov/arcgis/rest/services/lands/"
             "BLM_Natl_SMA_LimitedScale/MapServer/1")
USFS_UNIT = "US Forest Service"   # 'unit' value for every USFS row (source has none)
STATES = ["OR", "WA", "CA", "ID", "NV", "AZ",
          "UT", "MT", "WY", "CO", "NM", "SD", "ND"]
AGENCIES = ["BLM", "USFS"]
SCRIPT_DIR = Path(__file__).resolve().parent
SCALE = 100000            # 1e-5 degree is roughly 1 m
SWEEP = [0, 0.0001, 0.0002, 0.0005, 0.001]   # degrees; 0.0001 is roughly 11 m


# ---------------------------------------------------------------- fetching
def fetch_all(dst):
    import requests
    os.makedirs(dst, exist_ok=True)

    def get(params):
        for attempt in range(4):
            try:
                r = requests.get(f"{LAYER_URL}/query", params=params, timeout=120)
                r.raise_for_status()
                d = r.json()
                if "error" in d:
                    raise RuntimeError(d["error"])
                return d
            except (requests.RequestException, RuntimeError, ValueError):
                if attempt == 3:
                    raise
                time.sleep(2 ** attempt)

    for st in STATES:
        for ag in AGENCIES:
            where = f"ADMIN_ST = '{st}' AND ADMIN_AGENCY_CODE = '{ag}'"
            n = get({"where": where, "returnCountOnly": "true", "f": "json"}).get("count", 0)
            feats, off = [], 0
            while off < n:
                page = get({"where": where, "outFields": "ADMIN_AGENCY_CODE,ADMIN_UNIT_NAME,ADMIN_ST",
                            "outSR": 4326, "returnGeometry": "true", "orderByFields": "OBJECTID",
                            "resultOffset": off, "resultRecordCount": 2000, "f": "geojson"})
                batch = page.get("features", [])
                if not batch:
                    break
                feats += batch
                off += len(batch)
            path = os.path.join(dst, f"sma_{st}_{ag}.geojson")
            with open(path, "w", encoding="utf-8") as f:
                json.dump({"type": "FeatureCollection", "features": feats}, f)
            print(f"  fetched {st}/{ag}: {len(feats)} features")


# ---------------------------------------------------------------- loading
def load_polygons(src):
    """Return list of dicts: agency, st, unit, rings (list of rings of [lon, lat])."""
    missing = [f"sma_{st}_{ag}.geojson" for st in STATES for ag in AGENCIES
               if not os.path.exists(os.path.join(src, f"sma_{st}_{ag}.geojson"))]
    if missing:
        sys.exit(f"Missing files in '{src}': {', '.join(missing)}. Run with --fetch.")
    files = sorted(glob.glob(os.path.join(src, "sma_*_*.geojson")))
    if not files:
        sys.exit(f"No sma_*_*.geojson files in '{src}'. Use --src PATH or --fetch.")
    polys = []
    for path in files:
        base = Path(path).stem.split("_")            # sma, ST, AGENCY
        file_st, file_ag = base[1], base[2]
        with open(path, encoding="utf-8") as f:
            feats = json.load(f).get("features", [])
        n_before = len(polys)
        for ft in feats:
            g = ft.get("geometry")
            if not g:
                continue
            p = ft.get("properties", {})
            agency = p.get("ADMIN_AGENCY_CODE") or file_ag
            st = p.get("ADMIN_ST") or file_st
            unit = USFS_UNIT if agency == "USFS" else (p.get("ADMIN_UNIT_NAME") or "")
            parts = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
            for rings in parts:
                polys.append({"agency": agency, "st": st, "unit": unit,
                              "rings": [[(c[0], c[1]) for c in r] for r in rings]})
        print(f"  loaded {Path(path).name}: {len(polys) - n_before} polygons")
    return polys


# ---------------------------------------------------------------- simplification
def rdp(pts, eps):
    """Douglas-Peucker on an open polyline (iterative)."""
    n = len(pts)
    if n < 3:
        return list(pts)
    keep = [False] * n
    keep[0] = keep[-1] = True
    eps2 = eps * eps
    stack = [(0, n - 1)]
    while stack:
        a, b = stack.pop()
        ax, ay = pts[a]
        dx, dy = pts[b][0] - ax, pts[b][1] - ay
        L = dx * dx + dy * dy
        idx, dmax = -1, 0.0
        for i in range(a + 1, b):
            px, py = pts[i]
            if L == 0:
                d = (px - ax) ** 2 + (py - ay) ** 2
            else:
                t = ((px - ax) * dx + (py - ay) * dy) / L
                t = 0.0 if t < 0 else 1.0 if t > 1 else t
                d = (px - ax - t * dx) ** 2 + (py - ay - t * dy) ** 2
            if d > dmax:
                dmax, idx = d, i
        if idx > 0 and dmax > eps2:
            keep[idx] = True
            stack.append((a, idx))
            stack.append((idx, b))
    return [p for p, k in zip(pts, keep) if k]


def simplify_ring(ring, eps):
    """Simplify a closed ring; returns None if it collapses."""
    pts = list(ring[:-1]) if ring[0] == ring[-1] else list(ring)
    if eps > 0 and len(pts) > 4:
        x0, y0 = pts[0]
        k = max(range(len(pts)), key=lambda i: (pts[i][0] - x0) ** 2 + (pts[i][1] - y0) ** 2)
        left = rdp(pts[:k + 1], eps)
        right = rdp(pts[k:] + [pts[0]], eps)
        pts = left[:-1] + right[:-1]
    if len(pts) < 3:
        return None
    return pts + [pts[0]]


# ---------------------------------------------------------------- encoding
def _zz(n):
    return (n << 1) ^ (n >> 63)


def _unzz(n):
    return (n >> 1) ^ -(n & 1)


def _put(n, out):
    while n > 0x7F:
        out.append((n & 0x7F) | 0x80)
        n >>= 7
    out.append(n)


def _get(buf, i):
    n = shift = 0
    while True:
        b = buf[i]
        i += 1
        n |= (b & 0x7F) << shift
        if not b & 0x80:
            return n, i
        shift += 7


def encode_polygon(rings):
    out = bytearray()
    _put(len(rings), out)
    for ring in rings:
        _put(len(ring), out)
        px = py = 0
        for x, y in ring:
            ix, iy = round(x * SCALE), round(y * SCALE)
            _put(_zz(ix - px), out)
            _put(_zz(iy - py), out)
            px, py = ix, iy
    return zlib.compress(bytes(out), 9)


def decode_polygon(blob):
    buf = zlib.decompress(blob)
    nr, i = _get(buf, 0)
    rings = []
    for _ in range(nr):
        n, i = _get(buf, i)
        px = py = 0
        ring = []
        for _ in range(n):
            dx, i = _get(buf, i)
            dy, i = _get(buf, i)
            px += _unzz(dx)
            py += _unzz(dy)
            ring.append((px / SCALE, py / SCALE))
        rings.append(ring)
    return rings


# ---------------------------------------------------------------- database
def make_rows(polys, eps):
    rows = []
    for p in polys:
        rings = []
        for j, r in enumerate(p["rings"]):
            s = simplify_ring(r, eps)
            if s is None:
                if j == 0:
                    rings = []
                    break          # outer ring collapsed: drop the polygon
                continue           # collapsed hole: drop the hole
            rings.append(s)
        if not rings:
            continue
        xs = [c[0] for c in rings[0]]
        ys = [c[1] for c in rings[0]]
        nverts = sum(len(r) for r in rings)
        rows.append((p["agency"], p["st"], p["unit"], nverts,
                     encode_polygon(rings), min(xs), max(xs), min(ys), max(ys)))
    return rows


def build_db(rows, path, tolerance, source_note):
    if os.path.exists(path):
        os.remove(path)
    con = sqlite3.connect(path)
    try:
        con.execute("CREATE VIRTUAL TABLE _t USING rtree(id, a, b)")
        con.execute("DROP TABLE _t")
    except sqlite3.OperationalError:
        con.close()
        sys.exit("This Python's SQLite lacks R-tree support.")
    con.executescript("""
        CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);
        CREATE TABLE parcels(id INTEGER PRIMARY KEY, agency TEXT NOT NULL, st TEXT,
                             unit TEXT, nverts INTEGER, geom BLOB NOT NULL);
        CREATE VIRTUAL TABLE parcels_rtree USING rtree(id, minx, maxx, miny, maxy);
    """)
    con.executemany("INSERT INTO parcels(agency, st, unit, nverts, geom) VALUES (?,?,?,?,?)",
                    [r[:5] for r in rows])
    ids = [x[0] for x in con.execute("SELECT id FROM parcels ORDER BY id")]
    con.executemany("INSERT INTO parcels_rtree VALUES (?,?,?,?,?)",
                    [(i, r[5], r[6], r[7], r[8]) for i, r in zip(ids, rows)])
    con.executemany("INSERT INTO meta VALUES (?,?)", [
        ("source", "BLM National Surface Management Agency (SMA)"),
        ("source_service", LAYER_URL),
        ("built_utc", datetime.now(timezone.utc).isoformat(timespec="seconds")),
        ("simplify_tolerance_deg", str(tolerance)),
        ("coord_scale", str(SCALE)),
        ("crs", "EPSG:4326"),
        ("states", ",".join(STATES)),
        ("note", source_note),
        ("disclaimer", "Boundaries are approximate and not a legal survey. "
                       "Source: Bureau of Land Management."),
    ])
    con.commit()
    con.execute("VACUUM")
    con.close()
    return os.path.getsize(path)


# ---------------------------------------------------------------- queries
def point_in_ring(x, y, ring):
    inside = False
    j = len(ring) - 1
    for i in range(len(ring)):
        xi, yi = ring[i]
        xj, yj = ring[j]
        if (yi > y) != (yj > y) and x < (xj - xi) * (y - yi) / (yj - yi) + xi:
            inside = not inside
        j = i
    return inside


def check_point(con, lat, lon):
    hits = []
    q = ("SELECT p.agency, p.st, p.geom FROM parcels_rtree r JOIN parcels p ON p.id = r.id "
         "WHERE r.minx <= ? AND r.maxx >= ? AND r.miny <= ? AND r.maxy >= ?")
    for agency, st, blob in con.execute(q, (lon, lon, lat, lat)):
        rings = decode_polygon(blob)
        if point_in_ring(lon, lat, rings[0]) and not any(
                point_in_ring(lon, lat, h) for h in rings[1:]):
            hits.append(f"{agency} ({st})")
    return hits


def self_test(path):
    con = sqlite3.connect(path)
    n, total = con.execute("SELECT COUNT(*), SUM(nverts) FROM parcels").fetchone()
    bad = 0
    for nverts, blob in con.execute("SELECT nverts, geom FROM parcels LIMIT 200"):
        if sum(len(r) for r in decode_polygon(blob)) != nverts:
            bad += 1
    t = time.time()
    rows = con.execute(
        "SELECT p.geom FROM parcels_rtree r JOIN parcels p ON p.id = r.id "
        "WHERE r.maxx >= -121.5 AND r.minx <= -121.1 AND r.maxy >= 43.9 AND r.miny <= 44.2"
    ).fetchall()
    verts = sum(sum(len(r) for r in decode_polygon(b[0])) for b in rows)
    ms = (time.time() - t) * 1000
    print(f"  self-test: {n} polygons, {total} vertices; round-trip mismatches in sample: {bad}")
    print(f"  viewport query (~30 km box near Bend, OR): {len(rows)} polygons, "
          f"{verts} vertices decoded in {ms:.0f} ms")
    con.close()


# ---------------------------------------------------------------- desktop
def desktop_dir():
    home = Path.home()
    for c in (home / "Desktop", home / "OneDrive" / "Desktop"):
        if c.is_dir():
            return c
    return home


def mb(n):
    return f"{n / 1_048_576:.2f} MB"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default="sma_data", help="folder of sma_<ST>_<AGENCY>.geojson files")
    ap.add_argument("--fetch", action="store_true", help="download GeoJSON from BLM into --src first")
    ap.add_argument("--tolerance", type=float, default=0.0002,
                    help="simplification in degrees for the saved DB (default 0.0002, ~22 m)")
    ap.add_argument("--no-sweep", action="store_true", help="skip the size comparison table")
    ap.add_argument("--out", help="output path (default: Desktop/blmusf.db)")
    ap.add_argument("--check", metavar="LAT,LON", help="after building, report agency at this point")
    args = ap.parse_args()

    out = Path(args.out) if args.out else desktop_dir() / "blmusf.db"
    if not args.fetch and not os.path.isdir(args.src):
        alt = SCRIPT_DIR / args.src
        print(f"Folder '{args.src}' not found in {os.getcwd()}; trying {alt}")
        if alt.is_dir():
            args.src = str(alt)
        else:
            sys.exit(f"Source folder not found. Tried:\n  {Path(args.src).resolve()}\n  {alt}\n"
                     f"Use --src PATH_TO_FOLDER_WITH_sma_*.geojson")

    if args.fetch:
        print("Fetching from BLM service...")
        fetch_all(args.src)

    print(f"Loading GeoJSON from '{args.src}'...")
    polys = load_polygons(args.src)
    raw_v = sum(len(r) for p in polys for r in p["rings"])
    print(f"  total: {len(polys)} polygons, {raw_v} vertices")
    print()

    tmp = tempfile.mkdtemp(prefix="blmusf_")
    try:
        tols = [] if args.no_sweep else list(SWEEP)
        if args.tolerance not in tols:
            tols.append(args.tolerance)
        tols.sort()
        results = {}
        if not args.no_sweep:
            print("Size test (smaller tolerance = more detail = bigger file):")
            print(f"  {'tolerance':>10} {'~metres':>8} {'polygons':>9} {'vertices':>10} {'DB size':>10}")
        for t in tols:
            t0 = time.time()
            rows = make_rows(polys, t)
            path = os.path.join(tmp, f"test_{t}.db")
            size = build_db(rows, path, t, "built by build_blmusf_db.py")
            results[t] = path
            if not args.no_sweep:
                print(f"  {t:>10} {t * 111000:>8.0f} {len(rows):>9} "
                      f"{sum(r[3] for r in rows):>10} {mb(size):>10}   ({time.time() - t0:.0f}s)")

        chosen = results[args.tolerance]
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(chosen, out)
        print(f"\nSaved: {out}  ({mb(os.path.getsize(out))}, tolerance {args.tolerance} deg)")
        self_test(str(out))

        if args.check:
            lat, lon = (float(v) for v in args.check.split(","))
            con = sqlite3.connect(str(out))
            hits = check_point(con, lat, lon)
            con.close()
            print(f"  point {lat},{lon}: " +
                  (", ".join(hits) if hits else "not on BLM or USFS land"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
