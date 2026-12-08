import json
import sys
import time
from pathlib import Path

from collect_p3_inputs import OUTPUT, WORK, read_csv
from extract_cis import extract


if __name__ == "__main__":
    status = OUTPUT / "decode_download_audit.csv"
    staged = WORK / "decode_cis_checks"
    staged.mkdir(exist_ok=True)
    (WORK / "cis").mkdir(exist_ok=True)
    attempted = set()
    while True:
        rows = read_csv(status)
        for r in rows:
            assay = r["assay"]
            verified = r["status"] == "verified"
            if not verified or assay in attempted or not r["official_md5"]:
                continue
            local = Path(r["local_path"])
            receipt = staged / f"{assay}.json"
            if receipt.exists() and json.loads(receipt.read_text()).get("official_md5") == r["official_md5"]:
                continue
            attempted.add(assay)
            try:
                audit, variants = extract((r["gene"], "deCODE", assay, local))
                content = {"official_md5": r["official_md5"], "audit": audit, "eligible": variants}
                receipt.write_text(json.dumps(content, ensure_ascii=False) + "\n")
                print(f"CIS {r['gene']} {assay} {audit['cis_rows']:,} rows", flush=True)
            except (OSError, AssertionError, ValueError) as exc:
                print(f"CIS pending {r['gene']} {assay}: {exc}", file=sys.stderr, flush=True)
        if not any(r["status"] in {"queued", "downloading"} for r in rows):
            break
        if time.time() - status.stat().st_mtime > 600:
            raise SystemExit("Download progress audit stopped updating for 10 minutes.")
        time.sleep(30)
