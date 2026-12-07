import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from evaluation.eval_by_ost import get_structure_value


class OstReferenceInterfaceTest(unittest.TestCase):
    def read_scores(self, interfaces, dockq, chain_pair):
        detail = {
            "dockq_interfaces": interfaces,
            "dockq": dockq,
            "irmsd": [1.1 + i for i in range(len(dockq))],
            "lrmsd": [2.2 + i for i in range(len(dockq))],
            "lddt": 0.81,
            "tm_score": 0.82,
            "oligo_gdtts": 0.83,
            "rmsd": 3.0,
        }
        with TemporaryDirectory() as directory:
            output = Path(directory) / "ost.json"
            output.write_text(json.dumps(detail))
            return get_structure_value(output, *chain_pair)

    def test_later_model_chain_match_cannot_overwrite_reference_interface(self):
        scores = self.read_scores(
            [["A", "B", "B", "A"], ["A", "C", "B", "D"], ["B", "D", "A", "C"]],
            [0.9403, 0.0170, 0.0119],
            ("A", "B"),
        )
        self.assertEqual(scores, (0.9403, 1.1, 2.2, 3, 0.81, 0.82, 0.83, 3.0))

    def test_earlier_model_chain_match_is_skipped_and_pair_order_is_irrelevant(self):
        scores = self.read_scores(
            [["A", "F", "B", "F"], ["B", "F", "A", "F"]],
            [0.546, 0.859],
            ("F", "B"),
        )
        self.assertEqual(scores[:3], (0.859, 2.1, 3.2))

    def test_unmapped_interface_preserves_only_global_scores(self):
        scores = self.read_scores([["C", "D", "C", "E"]], [0.5], ("C", "E"))
        self.assertEqual(scores, (None, None, None, 1, 0.81, 0.82, 0.83, 3.0))
