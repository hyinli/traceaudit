# Cover Letter (working draft, Analytical Chemistry)

Dear Editor-in-Chief,

We are submitting our manuscript entitled "**Quantitative Traceability Audit of Nontargeted HRMS Annotations: Field-Level Discrepancies, External Attribution, and Measurable MS2 Misannotation Consequences**" for consideration as an Article in *Analytical Chemistry*.

The manuscript directly responds to the call for editorial standards in nontargeted HRMS annotation raised by Díaz-Galiano and co-workers in this journal (*Anal. Chem.* 2026, 98(21), 15273–15276, doi:10.1021/acs.analchem.6c00439). Rather than proposing another annotation pipeline, we quantify the measurement-reporting defects that undermine downstream chemical interpretation in public spectral resources and provide a deterministic, machine-checkable remedy.

Four results define the contribution:

1. **Full-library field audit.** Across 144,947 MassBank records, deposited InChIKeys disagree with SMILES-derived InChIKeys in 8,952/144,541 cases (6.11%); 95.1% of the dominant discrepancy class is stereochemistry loss in deposited SMILES, and 41.77% of records lack explicit confidence or evidence fields.
2. **External attribution.** In 6,772 externally resolvable records, PubChem agrees with the deposited InChIKey in 76.93% of cases but with the SMILES-derived key in only 4.15%, showing that indiscriminate recomputation of InChIKeys from SMILES would destroy correct stereochemical information.
3. **Measurable analytical consequence.** Under a strictly defined leave-one-out MS/MS evaluation (14,141 queries, 0.01 Da binning, square-root intensity, cosine), stripping stereochemistry from the search index reduces top-1 accuracy from 64.20% to 42.46% (−21.75 percentage points, McNemar p = 2.44 × 10⁻³⁰⁸); the effect persists across all nine binning/intensity configurations and under instrument-type matching. MassBank's current formula-and-format validation passes 98.88% of the dominant conflict class, whereas `traceaudit` detects 100%.
4. **An honestly negative calibration result.** A pre-specified composite traceability score did not predict measured MS/MS misannotation (AUC = 0.541). We report this result explicitly and replace a score-as-filter claim with a two-axis reporting framework: field-level discrepancy plus spectral discriminability and collision risk. We consider this separation between metadata completeness and spectral discriminability to be the manuscript's most transferable methodological conclusion.

We have cited the relevant prior work prominently in the Introduction, including MassBank-data issue #63, Akhondi et al. (*J. Cheminformatics* 2012), and the two-layer structural key framework of Deng et al. (*Metabolites* 2026), and we make no claim of novelty for the underlying stereochemical phenomenon itself. Limitations—including the absence of authenticated reference-standard confirmation, potential internal derivation of GNPS2 InChIKeys, the zero-sample collision-energy-matched stratum, and the four-study scope of the MetaboLights MAF audit—are stated explicitly in the Discussion.

Software and data availability are addressed in full: the `traceaudit` package is distributed under the MIT license with a `pyproject.toml`, 13 passing unit tests, a GitHub Actions CI workflow, minimal reproducible example datasets, a JSON Schema for the eight minimal reporting fields, and a crosswalk to HUPO-PSI mzTab-M 2.0-M/2.1; all raw manifests, processing scripts, numerical results, and figures are provided. The software is archived at Zenodo under DOI 10.5281/zenodo.25654091, which is cited in the Data Availability Statement.

We believe the work fits *Analytical Chemistry* because it treats annotation traceability as a quantifiable figure of merit of chemical measurement workflows, with direct implications for spectral library curation, reporting standards, and the reliability of stereoisomer assignment. Suggested reviewers: specialists in HRMS spectral library curation, computational metabolomics standards (mzTab-M / MassBank / GNPS), and chemoinformatics identifier harmonization.

Sincerely,

`[Corresponding author name, affiliation, and signature to be inserted]`
