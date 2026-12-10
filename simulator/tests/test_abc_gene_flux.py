import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path

import yaml


ROOT = Path(__file__).resolve().parents[1]
MODULE_PATH = ROOT / "tools" / "abc_gene_flux.py"
SPEC = importlib.util.spec_from_file_location("abc_gene_flux", MODULE_PATH)
ABC = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ABC)


class GeneFluxAbcTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.config = {
            "summary_mutation_rate": 1.3e-9,
            "parameter": {
                "fixed": {
                    "InversionAge": 1_300_000,
                    "HomokaryotypicGeneConversionRate": 4.88e-8,
                },
                "scaled": {
                    "HeterokaryotypicGeneConversionRate": 4.88e-7,
                    "DoubleRecombinationRate": 4.88e-7,
                },
            },
            "observed": {
                "pop0_pi_inv": 0.008,
                "pop0_dxy_st_inv": 0.010,
            },
            "held_out": {"pop0_pi_st": 0.0098},
        }

    def tearDown(self):
        self.temporary.cleanup()

    def scenario(self, name, multiplier, rows, *, age=1_300_000, dr_multiplier=None):
        scenario = self.root / name
        task = scenario / "task_0000"
        task.mkdir(parents=True)
        if dr_multiplier is None:
            dr_multiplier = multiplier
        parameters = {
            "InversionAge": str(age),
            "HomokaryotypicGeneConversionRate": "4.88e-8",
            "HeterokaryotypicGeneConversionRate": str(4.88e-7 * multiplier),
            "DoubleRecombinationRate": str(4.88e-7 * dr_multiplier),
        }
        (task / "parameters.yaml").write_text(yaml.safe_dump(parameters))
        fields = ["tree_file", "pop0_pi_st", "pop0_pi_inv", "pop0_dxy_st_inv"]
        with (scenario / "whole_inversion_replicate_statistics.csv").open(
            "w", newline=""
        ) as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)

    def test_reads_common_multiplier_and_calculates_distance(self):
        self.scenario(
            "flux_4x",
            4.0,
            [
                {
                    "tree_file": "one.trees",
                    "pop0_pi_st": 0.0097,
                    "pop0_pi_inv": 0.008,
                    "pop0_dxy_st_inv": 0.010,
                }
            ],
        )
        simulations = ABC.read_simulations(self.root, self.config)
        self.assertEqual(len(simulations), 1)
        self.assertAlmostEqual(simulations[0]["gene_flux_multiplier"], 4.0)
        self.assertAlmostEqual(simulations[0]["distance"], 0.0)

    def test_rejects_changed_fixed_age(self):
        self.scenario("wrong_age", 1.0, [], age=2_000_000)
        with self.assertRaisesRegex(ValueError, "changed fixed parameter InversionAge"):
            ABC.read_simulations(self.root, self.config)

    def test_rejects_rates_that_do_not_share_one_multiplier(self):
        self.scenario("two_parameters", 4.0, [], dr_multiplier=2.0)
        with self.assertRaisesRegex(ValueError, "one common gene-flux multiplier"):
            ABC.read_simulations(self.root, self.config)

    def test_posterior_corrects_for_unequal_replicate_counts(self):
        simulations = [
            {"gene_flux_multiplier": 1.0, "distance": 0.1},
            {"gene_flux_multiplier": 1.0, "distance": 0.2},
            {"gene_flux_multiplier": 2.0, "distance": 0.3},
            {"gene_flux_multiplier": 2.0, "distance": 0.4},
            {"gene_flux_multiplier": 2.0, "distance": 0.5},
            {"gene_flux_multiplier": 2.0, "distance": 0.6},
        ]
        for row in simulations:
            row.update(
                {
                    "HeterokaryotypicGeneConversionRate": 4.88e-7
                    * row["gene_flux_multiplier"],
                    "DoubleRecombinationRate": 4.88e-7
                    * row["gene_flux_multiplier"],
                }
            )
        results, accepted, count, epsilon = ABC.calculate_posterior(simulations, 0.5)
        self.assertEqual(count, 3)
        self.assertEqual(len(accepted), 3)
        self.assertAlmostEqual(epsilon, 0.3)
        by_value = {row["gene_flux_multiplier"]: row for row in results}
        self.assertAlmostEqual(by_value[1.0]["acceptance_rate"], 1.0)
        self.assertAlmostEqual(by_value[2.0]["acceptance_rate"], 0.25)
        self.assertAlmostEqual(by_value[1.0]["posterior_probability"], 0.8)


if __name__ == "__main__":
    unittest.main()
