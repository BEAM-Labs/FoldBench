"""Check the distributed task tables and the public evaluation launcher."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import pandas as pd

from evaluate import TARGET_TYPES
from task_score_summary import change_column_name, target_key_columns, target_metrics_summary


ROOT = Path(__file__).resolve().parents[1]


class BenchmarkTest(unittest.TestCase):
    def test_target_tables_match_both_commands(self):
        tables = {path.stem: path for path in (ROOT / "targets").glob("*.csv")}
        self.assertEqual(set(tables), set(TARGET_TYPES))
        self.assertEqual(set(tables), set(target_metrics_summary))
        for task, path in tables.items():
            with self.subTest(task=task):
                table = change_column_name(pd.read_csv(path))
                keys = target_key_columns(table.columns)
                expected = (["pdb_id", "chain_id"] if task.startswith("monomer_") else
                            ["pdb_id", "interface_chain_id_1", "interface_chain_id_2"])
                self.assertEqual(keys, expected)
                self.assertFalse(table.empty)
                self.assertFalse(table[keys].isna().any().any())
                self.assertFalse(table.duplicated(keys).any())

    def test_dna_dockq_and_denominator(self):
        task = "interface_protein_dna"
        example = ROOT / "examples" / "outputs" / "evaluation" / "Protenix"
        with TemporaryDirectory() as temporary:
            work = Path(temporary)
            targets = work / "targets"
            targets.mkdir()
            (targets / f"{task}.csv").write_text(
                "pdb_id,interface_chain_id_1,interface_chain_id_2\n"
                "8e3r-assembly1,A,C\nmissing-assembly1,A,C\n"
            )

            # Reuse only the OpenStructure output. DockQ must score the CIFs from scratch.
            evaluation = work / "evaluation" / "Protenix"
            detail = evaluation / "detail"
            detail.mkdir(parents=True)
            predictions = pd.read_csv(example / "prediction_reference.csv")
            selected = predictions.query("pdb_id == '8e3r-assembly1' and sample == 0")
            self.assertEqual(len(selected), 1)
            selected.to_csv(evaluation / "prediction_reference.csv", index=False)
            shutil.copy(example / "detail" / "8e3r-assembly1_42_0_structure_ost.json", detail)

            env = dict(os.environ, TARGETS_DIR=str(targets), FOLDBENCH_OUTPUT_DIR=temporary,
                       GROUND_TRUTH_DIR=str(ROOT / "examples" / "ground_truths"),
                       PATH=str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"])
            for flags, expected in (([], 100.0), (["-d", "all-targets"], 50.0)):
                with self.subTest(flags=flags):
                    subprocess.run(["bash", "run.sh", *flags, "Protenix"], cwd=ROOT,
                                   env=env, check=True, timeout=90)
                    raw = pd.read_csv(evaluation / "raw" / f"{task}_dockqv2.csv").set_index("pdb_id")
                    self.assertAlmostEqual(raw.at["8e3r-assembly1", "dockq_score"], 0.692863, places=5)
                    self.assertEqual(raw.at["missing-assembly1", "dockq_status"], "missing_prediction")
                    summary = pd.read_csv(work / "summary_table.csv").set_index("metric")
                    self.assertEqual(summary.at["dockq_score_success_rate", "Protenix"], expected)


if __name__ == "__main__":
    unittest.main()
