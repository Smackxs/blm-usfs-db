#!/usr/bin/env python3
"""
Pull BLM and US Forest Service surface-management polygons (SMA) for
OR, WA, CA, ID, NV, AZ, UT, MT, WY, CO, NM, SD, ND from the BLM national SMA ArcGIS service.

Layer 1 of BLM_Natl_SMA_LimitedScale has fields:
  ADMIN_AGENCY_CODE, ADMIN_UNIT_NAME, ADMIN_UNIT_TYPE, ADMIN_ST, ...

Usage:
  pip install requests
  python pull_sma_blm_usfs.py --discover          # print agency codes/counts only
  python pull_sma_blm_usfs.py --limit 50          # smoke test
  python pull_sma_blm_usfs.py --simplify 0.0002   # full pull, generalized (degrees)

Output: sma_data/sma_<ST>_<AGENCY>.geojson  (one file per state per agency)

Cite BLM as the data source. SMA shows which agency manages the surface;
it is not a legal survey or parcel-level ownership record.
"""
import argparse
import json
import os
import sys
import time

import requests

LAYER_URL = ("https://gis.blm.gov/arcgis/rest/services/lands/"
             "BLM_Natl_SMA_LimitedScale/MapServer/1")
STATES = ["OR", "WA", "CA", "ID", "NV", "AZ",
          "UT", "MT", "WY", "CO", "NM", "SD", "ND"]
PAGE_SIZE = 2000  # layer MaxRecordCount
KEEP_FIELDS = "ADMIN_AGENCY_CODE,ADMIN_UNIT_NAME,ADMIN_UNIT_TYPE,ADMIN_ST,OBJECTID"


def get_json(url, params, retries=4):
    for attempt in range(retries):
        try:
            r = requests.get(url, params=params, timeout=120)
            r.raise_for_status()
            data = r.json()
            if "error" in data:
                raise RuntimeError(data["error"])
            return data
        except (requests.RequestException, RuntimeError, ValueError) as e:
            if attempt == retries - 1:
                raise
            wait = 2 ** attempt
            print(f"  retry in {wait}s ({e})", file=sys.stderr)
            time.sleep(wait)


def st_list():
    return ",".join(f"'{s}'" for s in STATES)


def discover():
    """Print agency codes and feature counts per state, so we filter on real values."""
    print("Agency codes and feature counts in target states:\n")
    params = {
        "where": f"ADMIN_ST IN ({st_list()})",
        "outFields": "ADMIN_ST,ADMIN_AGENCY_CODE",
        "groupByFieldsForStatistics": "ADMIN_ST,ADMIN_AGENCY_CODE",
        "outStatistics": json.dumps([{
            "statisticType": "count",
            "onStatisticField": "OBJECTID",
            "outStatisticFieldName": "n"}]),
        "returnGeometry": "false",
        "f": "json",
    }
    data = get_json(f"{LAYER_URL}/query", params)
    rows = [f["attributes"] for f in data.get("features", [])]
    rows.sort(key=lambda r: (r["ADMIN_ST"] or "", r["ADMIN_AGENCY_CODE"] or ""))
    for r in rows:
        print(f"  {r['ADMIN_ST']}  {str(r['ADMIN_AGENCY_CODE']):10s} {r['n']}")
    return {r["ADMIN_AGENCY_CODE"] for r in rows}


def pull(state, agency, limit=None, simplify=None):
    where = f"ADMIN_ST = '{state}' AND ADMIN_AGENCY_CODE = '{agency}'"
    count = get_json(f"{LAYER_URL}/query", {
        "where": where, "returnCountOnly": "true", "f": "json"}).get("count", 0)
    target = min(count, limit) if limit else count
    print(f"[{state}/{agency}] {count} features; pulling {target}")

    feats, offset = [], 0
    while offset < target:
        params = {
            "where": where,
            "outFields": KEEP_FIELDS,
            "outSR": 4326,
            "returnGeometry": "true",
            "orderByFields": "OBJECTID",
            "resultOffset": offset,
            "resultRecordCount": min(PAGE_SIZE, target - offset),
            "f": "geojson",
        }
        if simplify:
            params["maxAllowableOffset"] = simplify
        batch = get_json(f"{LAYER_URL}/query", params).get("features", [])
        if not batch:
            break
        feats.extend(batch)
        offset += len(batch)
        print(f"  {len(feats)}/{target}")
    return {"type": "FeatureCollection", "features": feats}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="sma_data")
    ap.add_argument("--agencies", default="BLM,USFS",
                    help="comma-separated ADMIN_AGENCY_CODE values (default BLM,USFS)")
    ap.add_argument("--discover", action="store_true", help="list agency codes and exit")
    ap.add_argument("--limit", type=int, help="max features per state/agency")
    ap.add_argument("--simplify", type=float,
                    help="maxAllowableOffset in degrees, e.g. 0.0002 (~20 m)")
    args = ap.parse_args()

    codes = discover()
    if args.discover:
        return

    wanted = [a.strip() for a in args.agencies.split(",")]
    missing = [a for a in wanted if a not in codes]
    if missing:
        sys.exit(f"\nAgency code(s) {missing} not found. Re-run with "
                 f"--agencies using values from the list above.")

    os.makedirs(args.out, exist_ok=True)
    print()
    for st in STATES:
        for ag in wanted:
            fc = pull(st, ag, args.limit, args.simplify)
            path = os.path.join(args.out, f"sma_{st}_{ag}.geojson")
            with open(path, "w") as f:
                json.dump(fc, f)
            print(f"[{st}/{ag}] saved {len(fc['features'])} -> {path}\n")


if __name__ == "__main__":
    main()
