import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GW_DIR = ROOT / "Data" / "GW"
API = "https://api.waterdata.usgs.gov/ogcapi/v0/collections"
BBOX = "-110.33,31.33,-110.0,31.96"
DAILY_COLUMNS = [
    "monitoring_location_id", "site_no", "time", "value", "unit_of_measure", "approval_status",
    "qualifier", "parameter_code", "statistic_id", "time_series_id", "x", "y", "last_modified",
    "in_CamSPRNCA_GW", "site", "camera",
]


def get_json(url):
    for attempt in range(12):
        try:
            with urllib.request.urlopen(url, timeout=300) as response:
                return json.load(response)
        except Exception as error:
            print(f"retry {attempt}: {error}", flush=True)
            time.sleep(20 * (attempt + 1))
    raise SystemExit(f"Gave up on {url}")


def get_all_features(collection, **params):
    url = f"{API}/{collection}/items?" + urllib.parse.urlencode({"limit": 10000, "f": "json", **params})
    features = []
    while url:
        page = get_json(url)
        features += page["features"]
        url = next((link["href"] for link in page.get("links", []) if link.get("rel") == "next"), None)
        time.sleep(2)
    return features


def drop_overlapping_series(rows):
    series_end = {}
    for row in rows:
        series_end[row["time_series_id"]] = max(series_end.get(row["time_series_id"], ""), row["time"])
    rows = sorted(rows, key=lambda r: (r["site_no"], r["time"], series_end[r["time_series_id"]]))
    return [row for row, following in zip(rows, rows[1:] + [None])
            if following is None or (following["site_no"], following["time"]) != (row["site_no"], row["time"])]


def main():
    camera_wells = {}
    for row in csv.DictReader(open(GW_DIR / "CamSPRNCA_GW.csv")):
        camera_wells.setdefault(row["site_no"], (row["site"], row["camera"]))

    logger_series = get_all_features(
        "time-series-metadata", bbox=BBOX, parameter_code="72019", statistic_id="00003", skipGeometry="true",
    )
    logger_wells = {f["properties"]["monitoring_location_id"][5:] for f in logger_series if f["properties"].get("begin")}
    wells = sorted(logger_wells | set(camera_wells))
    print(f"{len(logger_wells)} logger wells in region, {len(wells)} wells including camera wells")

    rows = []
    for well in wells:
        site, camera = camera_wells.get(well, ("", ""))
        for feature in get_all_features(
            "daily", monitoring_location_id=f"USGS-{well}", parameter_code="72019", statistic_id="00003",
        ):
            props = feature["properties"]
            lon, lat = (feature.get("geometry") or {}).get("coordinates", [None, None])
            qualifier = props.get("qualifier")
            rows.append({
                "monitoring_location_id": props["monitoring_location_id"], "site_no": well,
                "time": props["time"], "value": props["value"], "unit_of_measure": props["unit_of_measure"],
                "approval_status": props.get("approval_status"),
                "qualifier": ";".join(qualifier) if isinstance(qualifier, list) else (qualifier or ""),
                "parameter_code": props["parameter_code"], "statistic_id": props["statistic_id"],
                "time_series_id": props["time_series_id"], "x": lon, "y": lat,
                "last_modified": props.get("last_modified"), "in_CamSPRNCA_GW": int(well in camera_wells),
                "site": site, "camera": camera,
            })
        print(well, sum(r["site_no"] == well for r in rows), "days")

    rows = drop_overlapping_series(rows)
    with open(GW_DIR / "Daily_SPRNCA_GW.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, DAILY_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    span = {}
    for row in rows:
        start, end = span.get(row["site_no"], (row["time"], row["time"]))
        span[row["site_no"]] = (min(start, row["time"]), max(end, row["time"]))
    with open(GW_DIR / "SPRNCA_well_metadata.csv", "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "site_no", "name", "well_depth_ft", "constructed", "altitude_ft", "lat", "lon",
            "cam_site", "camera", "daily_start", "daily_end", "daily_days",
        ])
        for well in wells:
            feature = get_json(f"{API}/monitoring-locations/items/USGS-{well}?f=json")
            props, (lon, lat) = feature["properties"], feature["geometry"]["coordinates"]
            start, end = span.get(well, ("", ""))
            writer.writerow([
                well, props["monitoring_location_name"], props["well_constructed_depth"],
                props["construction_date"], props["altitude"], lat, lon, *camera_wells.get(well, ("", "")),
                start, end, sum(r["site_no"] == well for r in rows),
            ])
            time.sleep(1)
    print(f"Wrote {len(rows)} daily values from {len(span)} wells")


if __name__ == "__main__":
    main()
