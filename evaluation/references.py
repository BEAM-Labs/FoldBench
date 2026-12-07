"""Select coherent coordinates for reference assemblies with a known ambiguity."""

import hashlib
import os
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio.PDB import MMCIFIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict


REFERENCE_8RPX = "8rpx-assembly1"
REFERENCE_8RPX_SHA256 = "232e4be71f67bdbc8c0a94cdadadb67af1c59e25e75db0ba9024491377813cec"


def reference_revision(pdb_id):
    return "_duplex_A" if pdb_id.lower() == REFERENCE_8RPX else ""


@lru_cache(maxsize=None)
def reference_for_scoring(ground_truth, pdb_id, detail_dir):
    source = Path(ground_truth) / f"{pdb_id}.cif"
    revision = reference_revision(pdb_id)
    if not revision:
        return str(source)
    if hashlib.sha256(source.read_bytes()).hexdigest() != REFERENCE_8RPX_SHA256:
        raise ValueError("8RPX requires the original FoldBench reference assembly for duplex selection")

    directory = Path(detail_dir) / "references"
    directory.mkdir(parents=True, exist_ok=True)
    destination = directory / f"{pdb_id}{revision}.cif"
    if destination.is_file():
        return str(destination)

    cif = MMCIF2Dict(str(source))
    chain_key, alt_key = "_atom_site.label_asym_id", "_atom_site.label_alt_id"
    labels = cif[chain_key]
    alts = cif[alt_key]
    strands = {"F", "G"}
    if any({alt for chain, alt in zip(labels, alts) if chain == strand} != {"A", "B"} for strand in strands):
        raise ValueError("Unexpected 8RPX alternate-conformer annotations")
    keep = [i for i, (chain, alt) in enumerate(zip(labels, alts)) if chain not in strands or alt == "A"]
    for key, values in cif.items():
        if key.startswith("_atom_site."):
            cif[key] = [values[i] for i in keep]
    cif[alt_key] = [alt if chain not in strands else "." for chain, alt in zip(cif[chain_key], cif[alt_key])]

    with TemporaryDirectory(dir=directory) as temporary:
        staged = Path(temporary) / destination.name
        writer = MMCIFIO()
        writer.set_dict(cif)
        writer.save(str(staged))
        os.replace(staged, destination)
    return str(destination)
