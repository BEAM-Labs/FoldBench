import json
import os
import subprocess
import traceback
from concurrent.futures import ThreadPoolExecutor, as_completed
from shlex import quote
from tempfile import TemporaryDirectory
from urllib.parse import quote as encode_chain

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from tqdm import tqdm

OST_COMPARE_LIGAND_STRUCTURE = r"""
ost compare-ligand-structures \
-m {model_file} \
-r {reference_file} \
--fault-tolerant \
--lddt-pli --rmsd --full-results \
-o {output_path}
"""

OST_COMPARE_STRUCTURE = r"""
    ost compare-structures \
        -m {model_file} \
        -r {reference_file} \
        -o {output_path} \
        --fault-tolerant \
        --min-pep-length 4 \
        --min-nuc-length 4 \
        --lddt --rigid-scores --tm-score --dockq \
"""

OST_METRICS = {
    "structure": ("dockq_score", "irmsd", "lrmsd", "len_dockq", "lddt", "tm_score", "gdt_ts", "rmsd"),
    "ligand": ("rmsd", "lddt-lp", "lddt-pli", "ligand_success"),
}
OST_METRICS["monomer"] = OST_METRICS["structure"]

def get_structure_value(output_path, native_chain_id_1, native_chain_id_2):
    """Read metrics for the requested reference pair and the scored assembly."""
    try:
        with open(output_path) as handle:
            data = json.load(handle)
    except (OSError, ValueError):
        return (None,) * 8
    if data.get("status", "SUCCESS") != "SUCCESS":
        return (None,) * 8

    reference_pair = {native_chain_id_1, native_chain_id_2}
    interface_scores = (None,) * 3
    for index, interface in enumerate(data.get("dockq_interfaces") or ()):
        # The first two IDs identify the reference interface.
        if len(interface) >= 2 and set(interface[:2]) == reference_pair:
            arrays = [data.get(key) or [] for key in ("dockq", "irmsd", "lrmsd")]
            interface_scores = tuple(values[index] if index < len(values) else None for values in arrays)
            break
    globals_ = tuple(data.get(key) for key in ("lddt", "tm_score", "oligo_gdtts", "rmsd"))
    return (*interface_scores, len(data.get("dockq") or ()), *globals_)


def _ligand_pairs(data, metric):
    expected = {
        (reference, model)
        for reference in data['reference_ligands']
        for model in data['model_ligands']
    }
    rows = data[metric]['full_results']
    pairs = {(entry['reference_ligand'], entry['model_ligand']): entry for entry in rows}
    if pairs.keys() != expected or len(pairs) != len(rows):
        raise ValueError(
            "OpenStructure returned invalid ligand pair identifiers. "
            "Use an OpenStructure action with corrected --full-results output."
        )
    return pairs


def _ligand_values(data, target_chain, evaluated_chains=None):
    chains = tuple(dict.fromkeys(evaluated_chains or (target_chain,)))
    chain_index = {chain: i for i, chain in enumerate(chains)}
    model_index = {name: i for i, name in enumerate(data['model_ligands'])}
    shape = len(chains), len(model_index)
    index = chain_index[target_chain]

    def evaluated_pairs(metric):
        return {pair: entry for pair, entry in _ligand_pairs(data, metric).items()
                if entry['score'] is not None and pair[0].rsplit('.', 2)[0] in chain_index}

    def coordinates(pair):
        reference, model = pair
        return chain_index[reference.rsplit('.', 2)[0]], model_index[model]

    def assign(scores, maximize):
        finite = np.isfinite(scores)
        scale = max(1, np.abs(scores[finite]).max(initial=0))
        preference = scores / scale if maximize else -scores / scale
        weights = np.zeros((shape[0], shape[1] + shape[0]))
        weights[:, :shape[1]] = np.where(finite, 2 * shape[0] + 1 + preference, -np.inf)
        rows, columns = linear_sum_assignment(weights, maximize=True)
        return {row: column for row, column in zip(rows, columns) if column < shape[1]}

    def assigned_entry(pairs, maximize):
        scores = np.full(shape, np.nan)
        entries = {}
        direction = 1 if maximize else -1
        for pair, entry in pairs.items():
            cell = coordinates(pair)
            score = entry['score']
            if cell not in entries or direction * score > direction * scores[cell]:
                scores[cell] = score
                entries[cell] = entry
        return entries.get((index, assign(scores, maximize).get(index)), {})

    pair_rmsd = evaluated_pairs('rmsd')
    pair_pli = evaluated_pairs('lddt_pli')
    rmsd = assigned_entry(pair_rmsd, maximize=False)
    pli = assigned_entry(pair_pli, maximize=True)
    scores = np.full(shape, np.nan)
    for pair in pair_rmsd.keys() & pair_pli.keys():
        cell = coordinates(pair)
        passed = pair_rmsd[pair]['score'] < 2.0 and pair_pli[pair]['score'] > 0.8
        if np.isnan(scores[cell]) or passed:
            scores[cell] = int(passed)
    success = assign(np.where(scores == 1, scores, np.nan), maximize=True)
    successful = int(index in success) if np.isfinite(scores[index]).any() else None
    rmsd_pose = rmsd or pair_rmsd.get((pli.get('reference_ligand'), pli.get('model_ligand')), {})
    return rmsd.get('score'), rmsd_pose.get('lddt_lp'), pli.get('score'), successful


def get_ligand_value(output_path, native_chain_id_1, native_chain_id_2, evaluated_chains=None):
    try:
        with open(output_path) as handle:
            data = json.load(handle)
    except FileNotFoundError:
        return None, None, None, None
    if data.get('status') != 'SUCCESS':
        return None, None, None, None
    return _ligand_values(data, native_chain_id_2, evaluated_chains)


def evaluate_structure(
    pred,
    reference,
    outdir: str,
    executable: str = "/bin/bash",
    mode="ligand",
    reference_chain=None,
) -> None:
    """Evaluate the structure."""
    if mode == 'ligand':
        result = subprocess.run(
            OST_COMPARE_LIGAND_STRUCTURE.format(
                model_file=quote(str(pred)),
                reference_file=quote(str(reference)),
                output_path=quote(str(outdir)),
                ),
                shell=True,  # noqa: S602
                check=False,
                executable=executable,
                capture_output=True,
            )
    elif mode == "monomer":
        command = [
            "ost", "compare-structures", "-m", str(pred), "-r", str(reference), "-o", str(outdir),
            "--fault-tolerant", "--min-pep-length", "4", "--min-nuc-length", "4",
            "--lddt", "--rigid-scores", "--tm-score", "--reference-chain", str(reference_chain),
        ]
        result = subprocess.run(command, check=False, capture_output=True)
    else:
        result = subprocess.run(
            OST_COMPARE_STRUCTURE.format(
                model_file=quote(str(pred)),
                reference_file=quote(str(reference)),
                output_path=quote(str(outdir)),
                ),
                shell=True,  # noqa: S602
                check=False,
                executable=executable,
                capture_output=True,
            )
    return result

def ost_detail_path(row, detail_path, mode):
    if mode == "ligand":
        mode = "ligand_pairs"
    elif mode == "monomer":
        mode = f"monomer_{encode_chain(str(row['chain_id']), safe='')}"
    return os.path.join(detail_path, f"{row['pdb_id']}_{row['seed']}_{row['sample']}_{mode}_ost.json")


def has_prediction(path):
    return isinstance(path, (str, os.PathLike)) and os.path.isfile(path)


def complete_ost_detail(path, mode):
    try:
        with open(path) as handle:
            data = json.load(handle)
    except (OSError, ValueError):
        return False
    if not isinstance(data, dict) or data.get("status", "SUCCESS") != "SUCCESS":
        return False
    if mode == "ligand":
        try:
            _ligand_pairs(data, "rmsd")
            _ligand_pairs(data, "lddt_pli")
        except (KeyError, ValueError):
            return False
        return True
    if mode == "monomer":
        return "reference_chain" in data and "lddt" in data
    return "dockq_interfaces" in data


def ost_evaluation(args):
    row, ground_truth_path, detail_path, mode= args

    pdb_id = row["pdb_id"]
    prediction_path = row["prediction_path"]

    if not has_prediction(prediction_path):
        return
    output_path = ost_detail_path(row, detail_path, mode)
    if complete_ost_detail(output_path, mode):
        return

    native_path = os.path.join(ground_truth_path, f'{pdb_id}.cif')
    try:
        with TemporaryDirectory(dir=detail_path) as staging:
            temporary_output = os.path.join(staging, "ost.json")
            process = evaluate_structure(
                prediction_path, native_path, temporary_output, mode=mode,
                **({"reference_chain": row["chain_id"]} if mode == "monomer" else {}),
            )
            if process.returncode != 0 or not complete_ost_detail(temporary_output, mode):
                print(f"OpenStructure failed for {output_path}: {process.stderr.decode(errors='replace').strip()}")
                return
            os.replace(temporary_output, output_path)
    except OSError:
        print(f"Error while scoring {output_path}")
        print(traceback.format_exc())

def ost_get_result(args, ligand_targets=None):
    row, _, detail_path, mode = args
    if 'interface_chain_id_1' in row.keys() and 'interface_chain_id_2' in row.keys():
        interface_chain_id_1 = row["interface_chain_id_1"]
        interface_chain_id_2 = row["interface_chain_id_2"]
    elif 'native_chain_id_1' in row.keys() and 'native_chain_id_2' in row.keys():
        interface_chain_id_1 = row["native_chain_id_1"]
        interface_chain_id_2 = row["native_chain_id_2"]
    elif 'chain_id' in row.keys():
        interface_chain_id_1 = row["chain_id"]
        interface_chain_id_2 = row["chain_id"]
    output_path = ost_detail_path(row, detail_path, mode)
    available = has_prediction(row["prediction_path"])
    result = dict(row)
    fields = OST_METRICS[mode]

    try:
        if not available:
            scores = (None,) * len(fields)
        elif mode == "ligand":
            chains = ligand_targets.get(row["pdb_id"]) if ligand_targets is not None else None
            scores = get_ligand_value(output_path, interface_chain_id_1, interface_chain_id_2, chains)
        else:
            scores = get_structure_value(output_path, interface_chain_id_1, interface_chain_id_2)
        result.update(zip(fields, scores))
        return result
    except Exception:
        print(f"Error when reading OpenStructure scores from {output_path}")
        print(traceback.format_exc())
        result.update(dict.fromkeys(fields))
        return result



def eval_by_ost(target_df,target_type,evaluation_dir,ground_truth_dir,max_workers = 64):

    detail_path = os.path.join(evaluation_dir, 'detail')
    os.makedirs(detail_path, exist_ok=True)

    mode = ''
    
    if target_type.startswith("monomer_"):
        mode = "monomer"
    elif target_type in ["interface_protein_protein", "interface_antibody_antigen", "interface_protein_peptide", "interface_protein_dna", "interface_protein_rna"]:
        mode = "structure"
    elif target_type == "interface_protein_ligand":
        mode = "ligand"
    
    ligand_targets = None
    if mode == "ligand":
        column = "interface_chain_id_2" if "interface_chain_id_2" in target_df else "native_chain_id_2"
        ligand_targets = target_df.groupby("pdb_id")[column].unique().apply(list).to_dict()

    tasks = []
    for index, row in target_df.iterrows():
        tasks.append((
                row,
                ground_truth_dir,
                detail_path,
                mode
            ))
    
    scoring_tasks = {}
    for task in tasks:
        row = task[0]
        prediction = row["prediction_path"]
        if not has_prediction(prediction):
            continue
        path = ost_detail_path(row, detail_path, mode)
        previous = scoring_tasks.setdefault(path, task)
        if previous is not task and not os.path.samefile(previous[0]["prediction_path"], prediction):
            raise ValueError(f"Different prediction files would use the same OpenStructure detail path: {path}")

    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = [executor.submit(ost_evaluation, task) for task in scoring_tasks.values()]
        for future in tqdm(as_completed(futures), total=len(futures)):
            future.result()

    # Keep the input order so equal ranking scores have a consistent winner.
    results = [None] * len(tasks)
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        future_to_index = {
            executor.submit(ost_get_result, task, ligand_targets): index for index, task in enumerate(tasks)
        }
        for future in tqdm(as_completed(future_to_index), total=len(tasks)):
            results[future_to_index[future]] = future.result()

    results = [result for result in results if result is not None]
    print(f"Total results for {target_type}: {len(results)}")
    df = pd.DataFrame(results) if results else pd.DataFrame(
        columns=target_df.columns.union(OST_METRICS[mode], sort=False),
    )
    df.to_csv(os.path.join(evaluation_dir,'raw',f"{target_type}_ost.csv"), index=False)
