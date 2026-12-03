"""Regression tests for the explicit feature-ID override used in Census 2025-11-08."""
import unittest

import pandas as pd

from census_cyclops import cohort


class FeatureOverrideTests(unittest.TestCase):
    def setUp(self):
        self.var = pd.DataFrame({
            "soma_joinid": [15, 2],
            "feature_id": ["ENSG00000133794", "CLOCK_ID"],
            "feature_name": ["BMAL1", "CLOCK"],
        })

    def test_explicit_id_resolves_renamed_gene_without_renaming_panel(self):
        mapped = cohort.resolve_features(
            self.var, ["ARNTL", "CLOCK"], {"ARNTL": "ENSG00000133794"}
        )
        self.assertEqual(mapped.gene.tolist(), ["ARNTL", "CLOCK"])
        self.assertEqual(mapped.feature_id.tolist(), ["ENSG00000133794", "CLOCK_ID"])
        self.assertEqual(mapped.feature_soma_joinid.tolist(), [15, 2])
        self.assertEqual(mapped.mapping_status.iloc[0], "mapped_explicit_override")

    def test_no_implicit_alias_or_fallback_for_bad_override(self):
        with self.assertRaisesRegex(cohort.CohortError, "Requested feature unavailable"):
            cohort.resolve_features(self.var, ["ARNTL"])
        with self.assertRaisesRegex(cohort.CohortError, "Requested feature unavailable"):
            cohort.resolve_features(
                self.var, ["ARNTL"], {"ARNTL": "ABSENT_ID"},
                missing_policy="drop-features",
            )
        with self.assertRaisesRegex(cohort.CohortError, "Feature overrides not requested"):
            cohort.resolve_features(
                self.var, ["CLOCK"], {"ARNTL": "ENSG00000133794"}
            )


if __name__ == "__main__":
    unittest.main()
