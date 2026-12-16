"""What decides an MD stage's random numbers, and whether it is recorded.

A replicate is only an independent sample if something distinguishes it, and
only reproducible if that something is written down. These tests pin the
refusal that keeps a clock-derived seed out of the audit chain, and the warning
for a random stream that is unrecorded but cannot be refused honestly.
"""

import importlib.util
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).parents[1] / "scripts" / "md_run_cli.py"
SPEC = importlib.util.spec_from_file_location("md_run_cli", SCRIPT)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError("Unable to load md_run_cli test module")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def mdp(body: str) -> Path:
    path = Path(tempfile.mkdtemp()) / "stage.mdp"
    path.write_text(body, encoding="utf-8")
    return path


class MdpSettingsTests(unittest.TestCase):
    def test_dashes_and_underscores_name_the_same_option(self):
        settings = MODULE.mdp_settings(mdp("gen-seed = 7\ncutoff-scheme = Verlet\n"))
        self.assertEqual(settings["gen_seed"], "7")
        self.assertEqual(settings["cutoff_scheme"], "Verlet")

    def test_comments_are_not_values(self):
        settings = MODULE.mdp_settings(mdp("gen_seed = 42 ; chosen for replicate 1\n"))
        self.assertEqual(settings["gen_seed"], "42")


class RandomnessTests(unittest.TestCase):
    def test_a_clock_seed_with_generated_velocities_is_refused(self):
        for value in ("-1", "-1 ", "unset"):
            body = "integrator = md\ngen_vel = yes\ngen_temp = 310\n"
            if value != "unset":
                body += f"gen_seed = {value}\n"
            with self.subTest(gen_seed=value):
                with self.assertRaises(MODULE.MDError) as caught:
                    MODULE.mdp_randomness(mdp(body))
                self.assertIn("one per replicate", str(caught.exception))

    def test_a_recorded_seed_is_accepted_and_reported(self):
        record = MODULE.mdp_randomness(
            mdp(
                "integrator = md\ntcoupl = V-rescale\ngen_vel = yes\n"
                "gen_temp = 310\ngen_seed = 2026\nld_seed = 7\n"
            )
        )
        self.assertEqual(record["gen_seed"], 2026)
        self.assertEqual(record["ld_seed"], 7)
        self.assertTrue(record["stochastic_dynamics"])
        self.assertTrue(record["seeds_recorded"])
        self.assertEqual(record["warnings"], [])

    def test_an_unrecorded_thermostat_stream_warns_without_refusing(self):
        record = MODULE.mdp_randomness(
            mdp("integrator = md\ntcoupl = V-rescale\ngen_vel = no\ncontinuation = yes\n")
        )
        self.assertFalse(record["seeds_recorded"])
        self.assertEqual(len(record["warnings"]), 1)
        self.assertIn("ld_seed", record["warnings"][0])
        self.assertIn("bit-for-bit", record["warnings"][0])

    def test_a_stochastic_integrator_counts_even_without_a_thermostat(self):
        record = MODULE.mdp_randomness(mdp("integrator = sd\ngen_vel = no\n"))
        self.assertTrue(record["stochastic_dynamics"])
        self.assertIn("integrator", record["warnings"][0])

    def test_deterministic_dynamics_need_no_seed(self):
        record = MODULE.mdp_randomness(
            mdp("integrator = steep\nnsteps = 50000\nemtol = 1000.0\n")
        )
        self.assertFalse(record["stochastic_dynamics"])
        self.assertTrue(record["seeds_recorded"])
        self.assertEqual(record["warnings"], [])


class ReplicateLabelTests(unittest.TestCase):
    def test_the_stage_plan_carries_the_replicate_it_belongs_to(self):
        plan = MODULE.build_stage_plan("md_prod", "md_prod", "cpu-fallback", 4, False, 3)
        self.assertEqual(plan["replicate"], 3)
        self.assertEqual(plan["plan_sha256"], MODULE.plan_hash(plan))

    def test_the_default_is_the_first_replicate(self):
        plan = MODULE.build_stage_plan("md_prod", "md_prod", "cpu-fallback", 4, False)
        self.assertEqual(plan["replicate"], 1)

    def test_a_replicate_index_below_one_is_refused(self):
        with self.assertRaises(MODULE.MDError):
            MODULE.build_stage_plan("md_prod", "md_prod", "cpu-fallback", 4, False, 0)


if __name__ == "__main__":
    unittest.main()
