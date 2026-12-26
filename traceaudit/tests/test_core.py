import unittest

from traceaudit.core import audit_record, classify_discrepancy, clean_name, wilson_ci


class CoreTests(unittest.TestCase):
    def test_consistent_record(self):
        rec = {"compound_name": "Caffeine", "smiles": "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
               "inchikey_deposited": "RYYVLZVUVIJVGH-UHFFFAOYSA-N", "confidence_raw": "standard",
               "formula": "C8H10N4O2", "exact_mass": "194.0804", "has_ms2_peaks": True}
        a = audit_record(rec)
        self.assertEqual(a["discrepancy"], "consistent")
        self.assertEqual(a["score"], 100)

    def test_stereo_loss_in_smiles(self):
        rec = {"compound_name": "Quercitrin",
               "smiles": "CC1OC(OC2=C(OC3=CC(O)=CC(O)=C3C2=O)C2=CC(O)=C(O)C=C2)C(O)C(O)C1O",
               "inchikey_deposited": "OXGUCUVFOIWWQJ-HQBVPOQASA-N"}
        a = audit_record(rec)
        self.assertEqual(a["discrepancy"], "stereo_lost_in_deposited_smiles")
        self.assertFalse(a["flags"]["inchikey_smiles_consistent"])
        self.assertLess(a["score"], 100)

    def test_stereo_loss_in_inchikey(self):
        self.assertEqual(classify_discrepancy("YHWNASRGLKJRJJ-UHFFFAOYSA-N", "YHWNASRGLKJRJJ-KRWDZBQOSA-N"),
                         "stereo_lost_in_deposited_inchikey")

    def test_layer1_conflict(self):
        self.assertEqual(classify_discrepancy("RYYVLZVUVIJVGH-UHFFFAOYSA-N", "OXGUCUVFOIWWQJ-HQBVPOQASA-N"),
                         "layer1_connectivity_or_formula_conflict")

    def test_adduct_and_authority(self):
        rec = {"compound_name": "Quercitrin [M+H]+", "smiles": "CCO",
               "inchikey_deposited": "OXGUCUVFOIWWQJ-HQBVPOQASA-N"}
        a = audit_record(rec, {"Quercitrin": "OXGUCUVFOIWWQJ-HQBVPOQASA-N"})
        self.assertTrue(a["flags"]["adduct_contaminated_name"])
        self.assertEqual(a["flags"]["authority_match"], "deposited_inchikey")
        self.assertEqual(clean_name("Quercitrin; Quercetin 3-rhamnoside [M+H]+"), "Quercitrin")

    def test_wilson(self):
        lo, hi = wilson_ci(50, 100)
        self.assertLess(lo, 0.5)
        self.assertGreater(hi, 0.5)


if __name__ == "__main__":
    unittest.main()
