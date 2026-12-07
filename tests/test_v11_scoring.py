import json
from importlib import import_module
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from evaluation.eval_by_dockqv2 import process_single_case
from evaluation.eval_by_ost import evaluate_structure, get_ligand_value, get_structure_value, ost_detail_path


class V11ScoringTest(unittest.TestCase):
    def test_ligand_success_needs_both_scores_on_one_pair(self):
        data = {
            "status": "SUCCESS",
            "reference_ligands": ["B.1."],
            "model_ligands": ["X.1.", "Y.1."],
        }
        for metric, scores in (("rmsd", (1.5, 3)), ("lddt_pli", (0.3, 0.95))):
            data[metric] = {"full_results": [
                {"reference_ligand": "B.1.", "model_ligand": model, "score": score}
                for model, score in zip(data["model_ligands"], scores)
            ]}
        with TemporaryDirectory() as temporary:
            path = Path(temporary) / "ligands.json"
            path.write_text(json.dumps(data))
            self.assertEqual(get_ligand_value(path, "A", "B")[-1], 0)
            data["lddt_pli"]["full_results"][0]["score"] = 0.9
            path.write_text(json.dumps(data))
            self.assertEqual(get_ligand_value(path, "A", "B")[-1], 1)

    def test_monomer_needs_no_dockq_payload_and_cache_names_are_scoped(self):
        data = {"status": "SUCCESS", "reference_chain": "A",
                "lddt": 0.8, "tm_score": 0.9, "oligo_gdtts": 0.7, "rmsd": 1.2}
        row = {"pdb_id": "test", "seed": 42, "sample": 0, "chain_id": "A"}
        with TemporaryDirectory() as temporary:
            path = Path(ost_detail_path(row, temporary, "monomer"))
            path.write_text(json.dumps(data))
            self.assertEqual(get_structure_value(path, "A", "A"),
                             (None, None, None, 0, 0.8, 0.9, 0.7, 1.2))
            self.assertNotEqual(str(path), ost_detail_path(dict(row, chain_id="B"), temporary, "monomer"))
            self.assertIn("8rpx-assembly1_duplex_A", ost_detail_path(
                dict(row, pdb_id="8rpx-assembly1"), temporary, "structure",
            ))

    def test_nucleic_acid_scoring_uses_the_assembly_map_or_stays_unresolved(self):
        with TemporaryDirectory() as temporary:
            prediction = Path(temporary) / "pred.cif"
            prediction.touch()
            row = {"pdb_id": "test", "seed": 42, "sample": 0,
                   "interface_chain_id_1": "A", "interface_chain_id_2": "F",
                   "prediction_path": str(prediction)}
            args = (row, temporary, temporary, "structure")
            dockq_module = import_module("evaluation.eval_by_dockqv2")
            with patch.object(dockq_module, "dockq") as scorer:
                self.assertEqual(process_single_case(args, require_assembly_map=True)["dockq_status"],
                                 "missing_assembly_mapping")
                scorer.assert_not_called()
                detail = Path(ost_detail_path(row, temporary, "structure"))
                detail.write_text(json.dumps({"status": "SUCCESS", "chain_mapping": {"A": "X", "F": "Y"}}))
                scorer.return_value = None
                process_single_case(args, require_assembly_map=True)
                self.assertEqual(scorer.call_args.kwargs["chain_mapping"], {"A": "X", "F": "Y"})

    def test_interface_metrics_survive_a_failure_in_rigid_scores(self):
        ost_module = import_module("evaluation.eval_by_ost")
        with TemporaryDirectory() as temporary:
            output = Path(temporary) / "detail.json"
            def score(command, **kwargs):
                if "--rigid-scores" in command:
                    return subprocess.CompletedProcess(command, 1)
                self.assertIn("--dockq", command)
                self.assertIn("--lddt", command)
                output.write_text(json.dumps({
                    "status": "SUCCESS", "dockq_interfaces": [["A", "B", "A", "B"]],
                    "dockq": [0.772], "lddt": 0.911,
                }))
                return subprocess.CompletedProcess(command, 0)
            with patch.object(ost_module, "ost_command", return_value=["ost", "compare-structures"]):
                with patch.object(ost_module.subprocess, "run", side_effect=score) as calls:
                    self.assertEqual(evaluate_structure("model.cif", "ref.cif", output, mode="structure").returncode, 0)
            self.assertEqual(calls.call_count, 2)
            self.assertEqual(json.loads(output.read_text())["rigid_scores_status"], "unavailable")
            self.assertEqual(get_structure_value(output, "A", "B")[0], 0.772)
