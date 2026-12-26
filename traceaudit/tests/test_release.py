"""Release-readiness tests: minimal reporting schema, mzTab-M crosswalk, CLI examples."""
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from traceaudit.core import MINIMAL_FIELDS, audit_record, minimal_reporting

ROOT = Path(__file__).resolve().parents[2]


class ReleaseTests(unittest.TestCase):
    def test_minimal_reporting_eight_fields_and_nulls(self):
        rec = {"compound_name": "Caffeine [M+H]+", "smiles": "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
               "inchikey_deposited": "RYYVLZVUVIJVGH-UHFFFAOYSA-N"}
        a = audit_record(rec)
        mr = a["minimal_reporting"]
        self.assertEqual(set(mr), set(MINIMAL_FIELDS))
        self.assertEqual(len(mr), 8)
        self.assertEqual(mr["compound_name"], "Caffeine")
        self.assertIsNone(mr["formula"])
        self.assertIsNone(mr["confidence_or_evidence"])
        self.assertEqual(minimal_reporting({}, {k: False for k in MINIMAL_FIELDS}),
                         {k: None for k in MINIMAL_FIELDS})

    def test_schema_requires_exact_eight_fields(self):
        schema = json.loads((ROOT / "schema/traceaudit_minimal_report.schema.json").read_text(encoding="utf-8"))
        defs = schema["$defs"]["MinimalReportingFields"]
        self.assertEqual(set(defs["required"]), set(MINIMAL_FIELDS))
        self.assertEqual(set(defs["properties"]), set(MINIMAL_FIELDS))
        self.assertTrue(defs["additionalProperties"] is False)

    def test_schema_validates_example_records(self):
        try:
            import jsonschema
        except ImportError:
            self.skipTest("jsonschema not installed")
        schema = json.loads((ROOT / "schema/traceaudit_minimal_report.schema.json").read_text(encoding="utf-8"))
        data = json.loads((ROOT / "examples/audit.json").read_text(encoding="utf-8"))
        self.assertEqual(len(data["records"]), 4)
        for rec in data["records"]:
            jsonschema.validate(rec, schema)

    def test_schema_rejects_missing_field(self):
        try:
            import jsonschema
        except ImportError:
            self.skipTest("jsonschema not installed")
        schema = json.loads((ROOT / "schema/traceaudit_minimal_report.schema.json").read_text(encoding="utf-8"))
        data = json.loads((ROOT / "examples/audit.json").read_text(encoding="utf-8"))
        bad = json.loads(json.dumps(data["records"][0]))
        del bad["minimal_reporting"]["adduct"]
        with self.assertRaises(jsonschema.ValidationError):
            jsonschema.validate(bad, schema)

    def test_mztabm_mapping_covers_eight_fields(self):
        mapping = json.loads((ROOT / "schema/mztabm_mapping.json").read_text(encoding="utf-8"))
        mapped = {f["traceaudit_field"] for f in mapping["fields"]}
        self.assertEqual(mapped, set(MINIMAL_FIELDS))
        for f in mapping["fields"]:
            self.assertTrue(f["mztabm_section"])
            self.assertTrue(f["mztabm_column"])
        self.assertIn("2019", mapping["standard_citation"])
        self.assertTrue(any("reliability" in s for s in mapping["unmapped_semantics"]))

    def test_cli_csv_example_reproduces_expected_summary(self):
        expected = json.loads((ROOT / "examples/expected_summary.json").read_text(encoding="utf-8"))
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / "audit.csv"
            summ = Path(td) / "summary.json"
            jout = Path(td) / "audit.json"
            r = subprocess.run(
                [sys.executable, "-m", "traceaudit", "examples/minimal_records.csv",
                 "--format", "csv", "--out", str(out), "--summary", str(summ), "--json-out", str(jout)],
                cwd=ROOT, capture_output=True, text=True, check=True,
            )
            self.assertIn("records= 4", r.stdout)
            self.assertEqual(json.loads(summ.read_text(encoding="utf-8")), expected)
            self.assertEqual(len(json.loads(jout.read_text(encoding="utf-8"))["records"]), 4)

    def test_cli_massbank_example_reproduces_expected_summary(self):
        expected = json.loads((ROOT / "examples/massbank_expected_summary.json").read_text(encoding="utf-8"))
        with tempfile.TemporaryDirectory() as td:
            summ = Path(td) / "summary.json"
            subprocess.run(
                [sys.executable, "-m", "traceaudit", "examples/minimal_massbank.txt",
                 "--format", "massbank", "--out", str(Path(td) / "audit.csv"), "--summary", str(summ)],
                cwd=ROOT, capture_output=True, text=True, check=True,
            )
            self.assertEqual(json.loads(summ.read_text(encoding="utf-8")), expected)


if __name__ == "__main__":
    unittest.main()
