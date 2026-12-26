# traceaudit

Deterministic, rule-based traceability auditing for nontargeted HRMS compound annotations.

`traceaudit` checks whether a deposited annotation record carries mutually consistent structural identifiers, a clean compound name, explicit confidence/evidence, and the eight minimal reporting fields. It is designed for spectral libraries (MassBank, GNPS2), published metabolite assignment tables (MetaboLights MAF), and generic CSV exports. Rules and scoring weights are fixed before evaluation; no external lookup is required for the base audit.

## Installation

```bash
python -m pip install .
# development / schema validation:
python -m pip install -e ".[dev]"
# GNPS2 full-library streaming audit additionally needs ijson:
python -m pip install -e ".[full]"
```

Requires Python >= 3.10 and RDKit >= 2023.3.

## Command line

```bash
python -m traceaudit examples/minimal_records.csv --format csv \
  --out examples/audit.csv --summary examples/summary.json \
  --json-out examples/audit.json

python -m traceaudit examples/minimal_massbank.txt --format massbank \
  --out examples/massbank_audit.csv --summary examples/massbank_summary.json

python -m traceaudit data/raw/metabolights --format maf \
  --out results/metabolights_audit.csv --summary results/metabolights_summary.json

python -m traceaudit data/processed/normalized_annotations.csv --format csv \
  --authority data/processed/pubchem_name_lookup.csv \
  --out results/full_audit.csv --summary results/full_audit_summary.json
```

`--json-out` emits schema-validatable records (`schema/traceaudit_minimal_report.schema.json`), including the `minimal_reporting` object.

## Minimal reporting fields (8)

| Field | Meaning |
|---|---|
| `compound_name` | Normalized name, adducts and semicolon synonyms removed |
| `smiles_or_inchi` | Parseable SMILES or InChI used for structure-derived InChIKey |
| `inchikey_deposited` | Syntactically valid 27-character deposited InChIKey |
| `formula` | Neutral elemental formula |
| `exact_mass` | Neutral monoisotopic exact mass (Da) |
| `confidence_or_evidence` | Explicit identification confidence / evidence statement |
| `ms2_or_retention_evidence` | MS2 peaks, spectral match, or retention time |
| `adduct` | Ion/adduct form |

A record passes `minimal_reporting_fields` when at least 6 of 8 fields are present; the 8-field checklist itself is always reported per record so that no information is collapsed into a binary flag.

## Discrepancy classes and fixed weights

`consistent`, `structure_not_parseable`, `inchikey_missing_or_invalid`, `layer1_connectivity_or_formula_conflict`, `stereo_lost_in_deposited_inchikey`, `stereo_lost_in_deposited_smiles`, `stereo_value_conflict`.

| Check | Weight |
|---|---:|
| `structure_id_parseable` | 20 |
| `valid_inchikey` | 20 |
| `inchikey_smiles_consistent` | 30 |
| `clean_name` | 10 |
| `evidence_or_confidence` | 10 |
| `minimal_reporting_fields` | 10 |

**Important interpretation constraint (A1 calibration):** the composite score does **not** calibrate measured MS2 stereoisomer misannotation (AUC = 0.541; threshold filtering gives near-random separation). Use the **discrepancy category** and **spectral discriminability / collision risk** as two separate axes; do not use the composite score as a misannotation filter. See `reports/阶段5_A1评分校准与双轴框架.md`.

## Standards and schemas

- `schema/traceaudit_minimal_report.schema.json`: JSON Schema (draft 2020-12) for the eight minimal reporting fields and the full audited record.
- `schema/mztabm_mapping.json`: crosswalk to HUPO-PSI mzTab-M 2.0-M / 2.1 (SML/SMF/SME columns, ambiguity rules, `opt_global_traceaudit_*` optional columns). The composite score must not be written into `reliability`.

## Tests and release check

```bash
python -m unittest discover -s traceaudit/tests -v
python scripts/21_a2_release_check.py
```

`scripts/21_a2_release_check.py` builds sdist/wheel, runs the full test suite, audits both example files, validates every emitted record against the JSON Schema, checks the mzTab-M mapping coverage, and writes `results/stage6_a2_release_check.json`.

## Zenodo archival

Version 0.1.0 is archived on Zenodo under DOI **10.5281/zenodo.25654091** (https://doi.org/10.5281/zenodo.25654091, record: https://zenodo.org/records/25654091). The archived files are the sdist/wheel, `README.md`, `LICENSE`, `pyproject.toml`, `.zenodo.json`, and both JSON Schema/mapping files. To issue a new version, update `.zenodo.json` and `__version__`, rebuild `dist/`, and run `python scripts/22_zenodo_deposit.py --publish` with `ZENODO_TOKEN` set.

## Citation

Yin, L. (2026). traceaudit: Deterministic Traceability Auditing for Nontargeted HRMS Compound Annotations (v0.1.0). Zenodo. https://doi.org/10.5281/zenodo.25654091

Manuscript citation details will be updated after submission/publication. Prior work that must be cited alongside this tool is listed in `manuscript/04_reference_audit.json`.

## License

MIT — see `LICENSE`.
