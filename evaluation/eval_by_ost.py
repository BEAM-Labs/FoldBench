import json
import os
import subprocess
import traceback
from concurrent.futures import ThreadPoolExecutor, as_completed
from shlex import quote
from tempfile import TemporaryDirectory

import pandas as pd
from tqdm import tqdm

OST_COMPARE_LIGAND_STRUCTURE = r"""
ost compare-ligand-structures \
-m {model_file} \
-r {reference_file} \
--fault-tolerant \
--lddt-pli --rmsd \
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
    "ligand": ("rmsd", "lddt-lp", "lddt-pli"),
}

def get_structure_value(output_path,native_chain_id_1,native_chain_id_2):
    """Read interface metrics for the requested reference chains."""
    dockq = None
    irmsd = None
    lrmsd = None
    len_dockq = None
    lddt = None
    tm_score = None
    gdt_ts = None
    rmsd = None
    try:
        with open(output_path, 'r') as f:
            data = json.load(f)
        if data.get("status", "SUCCESS") != "SUCCESS":
            raise ValueError("OpenStructure did not report success")
        

        reference_pair = {native_chain_id_1, native_chain_id_2}
        for i, interface in enumerate(data['dockq_interfaces']):
            # OpenStructure lists the reference chains before the mapped model chains.
            if len(interface) >= 2 and set(interface[:2]) == reference_pair:
                dockq = data['dockq'][i]
                irmsd = data['irmsd'][i]
                lrmsd = data['lrmsd'][i]
                break
        len_dockq = len(data['dockq'])
        lddt = data['lddt']
        tm_score = data['tm_score']
        gdt_ts = data['oligo_gdtts']
        rmsd = data['rmsd']
    except FileNotFoundError:
        print(f"FileNotFoundError: {output_path}")  # Return None if the file does not exist
    finally:
        return dockq,irmsd,lrmsd,len_dockq,lddt,tm_score,gdt_ts,rmsd

def get_ligand_value(output_path,native_chain_id_1,native_chain_id_2):

    # Load the CSV file
    rmsd = None
    lddt_lp = None
    lddt_pli = None
    try:
        with open(output_path, 'r') as f:
            data = json.load(f)
        if data.get("status", "SUCCESS") != "SUCCESS":
            raise ValueError("OpenStructure did not report success")
        
        for item in data['rmsd']['assigned_scores']:
            reference_ligand_name = item['reference_ligand']
            #  native_chain_id_2 is ligand by default
            if native_chain_id_2 == reference_ligand_name.split('.')[0]:
                rmsd = item['score']
                lddt_lp = item['lddt_lp']
        
        for item in data['lddt_pli']['assigned_scores']:
            reference_ligand_name = item['reference_ligand']
            #  native_chain_id_2 is ligand by default
            if native_chain_id_2  == reference_ligand_name.split('.')[0]:
                lddt_pli = item['score']
    
    except FileNotFoundError:
        print(f"FileNotFoundError: {output_path}")  # Return None if the file does not exist
    finally:
        return rmsd,lddt_lp,lddt_pli

def evaluate_structure(
    pred,
    reference,
    outdir: str,
    executable: str = "/bin/bash",
    mode = 'ligand' # all, structure, ligand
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
    elif mode == 'structure':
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
    return os.path.join(detail_path, f"{row['pdb_id']}_{row['seed']}_{row['sample']}_{mode}_ost.json")


def has_prediction(path):
    return isinstance(path, (str, os.PathLike)) and os.path.isfile(path)


def complete_ost_detail(path):
    try:
        with open(path) as handle:
            data = json.load(handle)
    except (OSError, ValueError):
        return False
    if not isinstance(data, dict) or data.get("status", "SUCCESS") != "SUCCESS":
        return False
    return "dockq_interfaces" in data or {"rmsd", "lddt_pli"} <= data.keys()


def ost_evaluation(args):
    row, ground_truth_path, detail_path, mode= args

    pdb_id = row["pdb_id"]
    prediction_path = row["prediction_path"]

    if not has_prediction(prediction_path):
        return
    output_path = ost_detail_path(row, detail_path, mode)
    if complete_ost_detail(output_path):
        return

    native_path = os.path.join(ground_truth_path, f'{pdb_id}.cif')
    try:
        with TemporaryDirectory(dir=detail_path) as staging:
            temporary_output = os.path.join(staging, "ost.json")
            process = evaluate_structure(prediction_path, native_path, temporary_output, mode=mode)
            if process.returncode != 0 or not complete_ost_detail(temporary_output):
                print(f"OpenStructure failed for {output_path}: {process.stderr.decode(errors='replace').strip()}")
                return
            os.replace(temporary_output, output_path)
    except OSError:
        print(f"Error while scoring {output_path}")
        print(traceback.format_exc())

def ost_get_result(args):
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
            scores = get_ligand_value(output_path, interface_chain_id_1, interface_chain_id_2)
        else:
            scores = get_structure_value(output_path, interface_chain_id_1, interface_chain_id_2)
        result.update(zip(fields, scores))
        return result
    except Exception:
        print(f"Error when reading OpenStructure scores from {output_path}")
        print(traceback.format_exc())
        return None



def eval_by_ost(target_df,target_type,evaluation_dir,ground_truth_dir,max_workers = 64):

    detail_path = os.path.join(evaluation_dir, 'detail')
    os.makedirs(detail_path, exist_ok=True)

    mode = ''
    
    if target_type in ["interface_protein_protein","interface_antibody_antigen","interface_protein_peptide","interface_protein_dna","interface_protein_rna","monomer_dna","monomer_rna","monomer_protein"]:
        mode = "structure"
    elif target_type == "interface_protein_ligand":
        mode = "ligand"
    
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
            executor.submit(ost_get_result, task): index for index, task in enumerate(tasks)
        }
        for future in tqdm(as_completed(future_to_index), total=len(tasks)):
            results[future_to_index[future]] = future.result()

    results = [result for result in results if result is not None]
    print(f"Total results for {target_type}: {len(results)}")
    df = pd.DataFrame(results) if results else pd.DataFrame(
        columns=target_df.columns.union(OST_METRICS[mode], sort=False),
    )
    df.to_csv(os.path.join(evaluation_dir,'raw',f"{target_type}_ost.csv"), index=False)
