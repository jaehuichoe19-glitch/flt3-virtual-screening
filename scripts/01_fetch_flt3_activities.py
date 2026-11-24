"""1단계 - ChEMBL FLT3(CHEMBL1974) 활성 데이터 수집 (raw).

서버 쿼리는 target_chembl_id 하나로만 최소화하고, 모든 필터는
02 단계에서 pandas로 적용한다. (교안 W12 권장)
출력: experiment/01_chembl/flt3_activities_raw.csv + fetch_metadata.json
"""
import json, sys, time, urllib.request, csv, os, datetime

TARGET = "CHEMBL1974"
BASE = "https://www.ebi.ac.uk/chembl/api/data/activity.json"
PAGE = 1000
OUTDIR = os.path.join(os.path.dirname(__file__), "..", "experiment", "01_chembl")
COLS = ["activity_id","molecule_chembl_id","canonical_smiles","standard_type",
        "standard_relation","standard_value","standard_units","pchembl_value",
        "assay_type","assay_chembl_id","bao_label","document_chembl_id",
        "data_validity_comment","target_chembl_id","activity_comment"]

def get(url, tries=5):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return json.loads(r.read().decode())
        except Exception as e:
            print(f"  retry {i+1}/{tries}: {e}", file=sys.stderr)
            time.sleep(5 * (i + 1))
    raise SystemExit("failed after retries: " + url)

os.makedirs(OUTDIR, exist_ok=True)
rows, offset, total = [], 0, None
while True:
    d = get(f"{BASE}?target_chembl_id={TARGET}&limit={PAGE}&offset={offset}")
    total = d["page_meta"]["total_count"]
    batch = d["activities"]
    if not batch:
        break
    rows.extend(batch)
    print(f"{len(rows)}/{total}")
    offset += PAGE
    if offset >= total:
        break
    time.sleep(0.3)

raw = os.path.join(OUTDIR, "flt3_activities_raw.csv")
with open(raw, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=COLS, extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow({c: r.get(c) for c in COLS})

status = get("https://www.ebi.ac.uk/chembl/api/data/status.json")
meta = {
    "fetched_at": datetime.datetime.now().astimezone().isoformat(),
    "target_chembl_id": TARGET,
    "endpoint": BASE,
    "server_side_filters": "target_chembl_id only",
    "total_count_reported": total,
    "rows_written": len(rows),
    "chembl_db_version": status.get("chembl_db_version"),
    "chembl_release_date": status.get("chembl_release_date"),
    "api_status": status.get("status"),
    "python": sys.version.split()[0],
    "provenance": "ChEMBL REST API (직접 수집)",
}
with open(os.path.join(OUTDIR, "fetch_metadata.json"), "w", encoding="utf-8") as f:
    json.dump(meta, f, ensure_ascii=False, indent=2)
print(json.dumps(meta, ensure_ascii=False, indent=2))
