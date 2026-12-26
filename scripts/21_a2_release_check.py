#!/usr/bin/env python3
"""A2 release check: build, unit tests, schema validation, mapping and Zenodo metadata."""
import json
import subprocess
import sys
import unittest
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from traceaudit import __version__
from traceaudit.core import MINIMAL_FIELDS


def run(cmd, **kwargs):
    return subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, **kwargs)


def main():
    checks = {}

    # 1. Unit tests
    loader = unittest.TestLoader()
    suite = loader.discover(str(ROOT / "traceaudit" / "tests"), top_level_dir=str(ROOT))
    res = unittest.TextTestRunner(verbosity=0, stream=open(__import__("os").devnull, "w")).run(suite)
    checks["unit_tests"] = {
        "passed": res.wasSuccessful(),
        "run": res.testsRun,
        "failures": len(res.failures),
        "errors": len(res.errors),
        "skipped": len(res.skipped),
    }

    # 2. Build sdist + wheel
    b = run([sys.executable, "-m", "build", "--no-isolation"])
    dists = sorted(p.name for p in (ROOT / "dist").glob("*")) if (ROOT / "dist").exists() else []
    checks["build"] = {
        "passed": b.returncode == 0 and any(x.endswith(".whl") for x in dists) and any(x.endswith(".tar.gz") for x in dists),
        "returncode": b.returncode,
        "artifacts": dists,
    }

    # 3. JSON Schema validation of emitted records
    try:
        import jsonschema
        schema = json.loads((ROOT / "schema/traceaudit_minimal_report.schema.json").read_text(encoding="utf-8"))
        records = json.loads((ROOT / "examples/audit.json").read_text(encoding="utf-8"))["records"]
        for r in records:
            jsonschema.validate(r, schema)
        defs = schema["$defs"]["MinimalReportingFields"]
        checks["json_schema"] = {
            "passed": True,
            "validated_records": len(records),
            "required_fields_match_core": set(defs["required"]) == set(MINIMAL_FIELDS),
        }
    except Exception as e:
        checks["json_schema"] = {"passed": False, "error": f"{type(e).__name__}: {e}"}

    # 4. mzTab-M crosswalk
    mapping = json.loads((ROOT / "schema/mztabm_mapping.json").read_text(encoding="utf-8"))
    mapped = {f["traceaudit_field"] for f in mapping["fields"]}
    checks["mztabm_mapping"] = {
        "passed": mapped == set(MINIMAL_FIELDS) and len(mapping["audit_results_as_optional_columns"]) >= 3,
        "mapped_fields": sorted(mapped),
        "target_standard": mapping["target_standard"],
    }

    # 5. Zenodo metadata and published deposition record
    zenodo = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    deposition_path = ROOT / "results/stage7_zenodo_deposition.json"
    deposition = json.loads(deposition_path.read_text(encoding="utf-8")) if deposition_path.exists() else {}
    doi = deposition.get("doi")
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    checks["zenodo_metadata"] = {
        "passed": (
            zenodo["upload_type"] == "software"
            and "TODO" not in json.dumps(zenodo, ensure_ascii=False)
            and bool(doi)
            and doi in readme
        ),
        "doi": doi,
        "note": "Real creator metadata validated via scripts/22_zenodo_deposit.py --check; DOI recorded in results/stage7_zenodo_deposition.json.",
    }

    # 6. CI workflow
    ci = ROOT / ".github/workflows/tests.yml"
    checks["ci_workflow"] = {"passed": ci.exists() and "python -m unittest discover" in ci.read_text(encoding="utf-8")}

    out = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "tool_version": __version__,
        "all_passed": all(v["passed"] for v in checks.values()),
        "checks": checks,
    }
    p = ROOT / "results/stage6_a2_release_check.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out, indent=2, ensure_ascii=False))
    return 0 if out["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
