import json
import shutil
import subprocess
import sys
import unittest
from importlib import import_module
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import pandas as pd

from evaluation.DockQv2.parsers import MMCIFParser
from evaluation.eval_by_dockqv2 import process_single_case, reformat_type
from task_score_summary import calculate_score_avg, calculate_success_rate, find_overlap_sample


ROOT = Path(__file__).resolve().parents[1]
ost = import_module("evaluation.eval_by_ost")


class EvaluationFollowupTest(unittest.TestCase):
    def test_shared_assembly_is_scored_once_and_missing_prediction_keeps_row(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "raw").mkdir()
            (root / "detail").mkdir()
            (root / "detail" / "assembly_42_0_structure_ost.json").write_text("{")
            prediction = root / "candidate.cif"
            prediction.touch()
            common = {"pdb_id": "assembly", "seed": 42, "sample": 0, "ranking_score": 0.9}
            targets = pd.DataFrame([
                dict(common, prediction_path=prediction, interface_chain_id_1="A", interface_chain_id_2="B"),
                dict(common, prediction_path=prediction, interface_chain_id_1="A", interface_chain_id_2="C"),
                dict(common, prediction_path=float("nan"), sample=1, interface_chain_id_1="A", interface_chain_id_2="B"),
            ])
            detail = {
                "status": "SUCCESS",
                "dockq_interfaces": [["A", "B", "X", "Y"], ["A", "C", "X", "Z"]],
                "dockq": [0.6, 0.4], "irmsd": [1, 2], "lrmsd": [3, 4],
                "lddt": 0.8, "tm_score": 0.7, "oligo_gdtts": 0.7, "rmsd": 1,
            }

            def score(prediction_path, reference_path, output, mode):
                Path(output).write_text(json.dumps(detail))
                return subprocess.CompletedProcess(args=[], returncode=0, stderr=b"")

            with patch.object(ost, "evaluate_structure", side_effect=score) as scorer:
                ost.eval_by_ost(targets, "interface_protein_protein", root, root, max_workers=2)
                scorer.assert_called_once()
                ost.eval_by_ost(targets, "interface_protein_protein", root, root, max_workers=2)
                scorer.assert_called_once()

            rows = pd.read_csv(root / "raw" / "interface_protein_protein_ost.csv")
            self.assertEqual(rows["interface_chain_id_2"].tolist(), ["B", "C", "B"])
            self.assertEqual(rows["dockq_score"].iloc[:2].tolist(), [0.6, 0.4])
            self.assertTrue(pd.isna(rows["dockq_score"].iloc[2]))
            self.assertEqual(rows["ranking_score"].iloc[2], 0.9)
            self.assertEqual(len(list((root / "detail").iterdir())), 1)

    def test_dockq_keeps_missing_prediction_row(self):
        row = {
            "pdb_id": "assembly", "seed": 42, "sample": 0,
            "interface_chain_id_1": "A", "interface_chain_id_2": "B",
            "ranking_score": 0.9, "prediction_path": float("nan"),
        }
        result = process_single_case((row, ".", ".", "structure"))
        self.assertEqual(result["ranking_score"], 0.9)
        self.assertIsNone(result["dockq_score"])

    def test_atom_site_only_prediction_keeps_polymer_chains(self):
        reference = ROOT / "examples" / "ground_truths" / "8e3r-assembly1.cif"
        source = reference.read_text()
        atom_block = source[source.index("_atom_site.group_PDB"):].split("\n#\n", 1)[0]
        with reference.open() as handle:
            expected = MMCIFParser(QUIET=True).get_structure("reference", handle)
        with TemporaryDirectory() as temporary:
            prediction = Path(temporary) / "atom-only.cif"
            prediction.write_text(f"data_prediction\nloop_\n{atom_block}\n#\n")
            with prediction.open() as handle:
                observed = MMCIFParser(QUIET=True).get_structure("prediction", handle)
        self.assertEqual(
            [(chain.id, chain.sequence, chain.is_het) for chain in observed],
            [(chain.id, chain.sequence, chain.is_het) for chain in expected],
        )

    def test_polymer_5cm_is_retained_as_dna_but_free_5cm_is_not(self):
        columns = (
            "group_PDB id type_symbol label_atom_id label_alt_id label_comp_id "
            "label_asym_id label_entity_id label_seq_id pdbx_PDB_ins_code "
            "Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv auth_seq_id "
            "auth_asym_id pdbx_PDB_model_num"
        ).split()
        rows = [
            "ATOM 1 C C1' . DC A 1 1 ? 0 0 0 1 0 1 A 1",
            "HETATM 2 C C1' . 5CM A 1 2 ? 1 0 0 1 0 2 A 1",
            "HETATM 3 C C5M . 5CM A 1 2 ? 1 1 0 1 0 2 A 1",
            "HETATM 4 C C1' . 5CM B 2 . ? 2 0 0 1 0 1 B 1",
            "HETATM 5 C C1' . 5CM A 1 . ? 3 0 0 1 0 3 A 1",
        ]
        fields = [f"_atom_site.{column}" for column in columns]
        cif = StringIO("\n".join(["data_example", "loop_", *fields, *rows, "#"]))
        model = reformat_type(MMCIFParser(QUIET=True).get_structure("example", cif))
        self.assertEqual(list(model.child_dict), ["A"])
        self.assertEqual((model["A"].sequence, model["A"].type), ("CC", "na"))
        residue = model["A"][2]
        self.assertEqual(residue.resname, "5CM")
        self.assertIn("C5M", residue)

    def test_cli_keeps_integer_candidate_ids_when_a_prediction_is_missing(self):
        with TemporaryDirectory() as temporary:
            work = Path(temporary)
            targets = work / "targets"
            targets.mkdir()
            task = "interface_protein_protein"
            (targets / f"{task}.csv").write_text(
                "pdb_id,interface_chain_id_1,interface_chain_id_2\n"
                "8tuz-assembly1,A,C\nmissing-assembly1,A,B\n"
            )
            evaluation = work / "evaluation" / "Protenix"
            (evaluation / "detail").mkdir(parents=True)
            example = ROOT / "examples" / "outputs" / "evaluation" / "Protenix"
            predictions = pd.read_csv(example / "prediction_reference.csv")
            predictions.iloc[[0]].to_csv(evaluation / "prediction_reference.csv", index=False)
            cached = "8tuz-assembly1_42_0_structure_ost.json"
            shutil.copyfile(example / "detail" / cached, evaluation / "detail" / cached)
            subprocess.run(
                [sys.executable, "-B", "evaluate.py", "--targets_dir", str(targets),
                 "--evaluation_dir", str(evaluation.parent)],
                cwd=ROOT, check=True, capture_output=True,
            )
            rows = pd.read_csv(evaluation / "raw" / f"{task}_ost.csv")
            self.assertEqual(rows["dockq_score"].iloc[0], 0.486)
            self.assertTrue(pd.isna(rows["dockq_score"].iloc[1]))
            self.assertEqual([file.name for file in (evaluation / "detail").iterdir()], [cached])

    def test_header_only_cohort_writes_readable_raw_and_summary_tables(self):
        with TemporaryDirectory() as temporary:
            work = Path(temporary)
            targets = work / "targets"
            targets.mkdir()
            task = "interface_protein_dna"
            (targets / f"{task}.csv").write_text("pdb_id,interface_chain_id_1,interface_chain_id_2\n")
            evaluation = work / "evaluation" / "Protenix"
            evaluation.mkdir(parents=True)
            (evaluation / "prediction_reference.csv").write_text(
                "pdb_id,seed,sample,ranking_score,prediction_path\n"
            )
            subprocess.run(
                [sys.executable, "-B", "evaluate.py", "--targets_dir", str(targets),
                 "--evaluation_dir", str(evaluation.parent)],
                cwd=ROOT, check=True, capture_output=True,
            )
            for scorer in ("ost", "dockqv2"):
                rows = pd.read_csv(evaluation / "raw" / f"{task}_{scorer}.csv")
                self.assertTrue(rows.empty)
                self.assertIn("dockq_score", rows.columns)

            summary = work / "summary.csv"
            subprocess.run(
                [sys.executable, "-B", "task_score_summary.py", "--target_dir", str(targets),
                 "--evaluation_dir", str(evaluation.parent), "--output_path", str(summary)],
                cwd=ROOT, check=True, capture_output=True,
            )
            self.assertTrue(pd.read_csv(summary)["Protenix"].isna().all())

    def test_best_monomer_recognizes_both_metric_spellings(self):
        scores = pd.DataFrame({
            "pdb_id": ["a", "a", "b"], "ranking_score": [0.8, 0.9, float("nan")],
            "gdt_ts": [0.5, 0.8, float("nan")], "tm_score": [0.7, 0.6, float("nan")],
        })
        for metric, expected in (("gdt_ts", 0.8), ("tm_score", 0.7)):
            self.assertEqual(calculate_score_avg(scores, metric, "best"), expected)
            alias = metric.replace("_", "-")
            self.assertEqual(calculate_score_avg(scores.rename(columns={metric: alias}), alias, "best"), expected)

    def test_monomer_summary_treats_chains_within_one_assembly_as_separate_targets(self):
        scores = pd.DataFrame({
            "pdb_id": ["assembly"] * 4,
            "chain_id": ["A", "A", "B", "B"],
            "ranking_score": [0.9, 0.8, 0.9, 0.8],
            "lddt": [0.2, 0.6, 0.9, 0.8],
        })
        reference = pd.DataFrame({"pdb_id": ["assembly"], "chain_id": ["B"]})
        selected = find_overlap_sample(scores, reference)
        self.assertEqual(selected.chain_id.tolist(), ["B", "B"])
        self.assertAlmostEqual(calculate_score_avg(scores, "lddt", "rank"), 0.55)
        self.assertAlmostEqual(calculate_score_avg(scores, "lddt", "best"), 0.75)
        self.assertAlmostEqual(calculate_score_avg(selected, "lddt", "rank"), 0.9)

    def test_success_rate_denominators_use_assessable_targets_after_selection(self):
        scores = pd.DataFrame({
            "pdb_id": ["a", "a", "b", "c", "d"],
            "ranking_score": [0.9, 0.8, 0.8, 0.7, float("nan")],
            "dockq_score": [float("nan"), 0.9, 0.8, 0.1, float("nan")],
        })
        self.assertEqual(calculate_success_rate(scores, "dockq_score", "rank", 5), 50)
        self.assertAlmostEqual(calculate_success_rate(scores, "dockq_score", "best", 5), 200 / 3)
        self.assertEqual(calculate_success_rate(scores, "dockq_score", "rank", 5, denominator="all-targets"), 20)
        self.assertEqual(calculate_success_rate(scores, "dockq_score", "best", 5, denominator="all-targets"), 40)

    def test_summary_cli_applies_denominator_to_dockq_and_joint_ligand_scores(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            targets = root / "targets"
            targets.mkdir()
            evaluation = root / "evaluation"
            raw = evaluation / "Protenix" / "raw"
            raw.mkdir(parents=True)
            task_pairs = pd.DataFrame({
                "pdb_id": ["a", "b", "c", "d"],
                "interface_chain_id_1": ["A"] * 4,
                "interface_chain_id_2": ["B"] * 4,
            })
            scores = task_pairs.iloc[[0, 0, 1, 2]].reset_index(drop=True)
            scores["ranking_score"] = [0.9, 0.8, 0.7, 0.6]
            tables = {
                "interface_protein_protein": scores.assign(
                    dockq_score=[float("nan"), 0.9, 0.8, 0.1],
                    irmsd=1.0, lrmsd=1.0, lddt=0.8,
                ),
                "interface_protein_ligand": scores.assign(
                    ligand_success=[float("nan"), 1, 1, 0],
                    **{"lddt-lp": 0.8, "lddt-pli": 0.9},
                ),
            }
            for task, table in tables.items():
                task_pairs.to_csv(targets / f"{task}.csv", index=False)
                table.to_csv(raw / f"{task}_ost.csv", index=False)
            for options, rate in (([], 50), (["--success-denominator", "all-targets"], 25)):
                summary = root / "summary.csv"
                subprocess.run(
                    [sys.executable, "-B", "task_score_summary.py", "--target_dir", str(targets),
                     "--evaluation_dir", str(evaluation), "--output_path", str(summary), *options],
                    cwd=ROOT, check=True, capture_output=True,
                )
                result = pd.read_csv(summary).set_index(["target", "metric"])
                self.assertEqual(result.loc[("interface_protein_protein", "dockq_score_success_rate"), "Protenix"], rate)
                self.assertEqual(result.loc[("interface_protein_ligand", "rmsd_lddt-pli_success_rate"), "Protenix"], rate)
