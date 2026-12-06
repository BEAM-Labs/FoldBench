import itertools
from functools import partial
import pandas as pd
from tqdm import tqdm
import json
import os
from multiprocessing import Pool
import traceback
import subprocess
import numpy as np
from scipy.optimize import linear_sum_assignment
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed,TimeoutError
import pandas as pd
from tqdm import tqdm
import traceback
import json
import os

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

def get_structure_value(output_path,native_chain_id_1,native_chain_id_2):

    # Load the CSV file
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
        

        for i,interface in enumerate(data['dockq_interfaces']):
            if native_chain_id_1 in interface and native_chain_id_2 in interface:
                dockq = data['dockq'][i]
                irmsd = data['irmsd'][i]
                lrmsd = data['lrmsd'][i]
                # breakpoint()
        len_dockq = len(data['dockq'])
        lddt = data['lddt']
        tm_score = data['tm_score']
        gdt_ts = data['oligo_gdtts']
        rmsd = data['rmsd']
    except FileNotFoundError:
        print(f"FileNotFoundError: {output_path}")  # Return None if the file does not exist
    finally:
        return dockq,irmsd,lrmsd,len_dockq,lddt,tm_score,gdt_ts,rmsd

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
    mode = 'ligand' # all, structure, ligand
) -> None:
    """Evaluate the structure."""
    if mode == 'ligand':
        result = subprocess.run(
            OST_COMPARE_LIGAND_STRUCTURE.format(
                model_file=str(pred),
                reference_file=str(reference),
                output_path=os.path.join(outdir),
                ),
                shell=True,  # noqa: S602
                check=False,
                executable=executable,
                capture_output=True,
            )
    elif mode == 'structure':
        result = subprocess.run(
            OST_COMPARE_STRUCTURE.format(
                model_file=str(pred),
                reference_file=str(reference),
                output_path=os.path.join(outdir),
                ),
                shell=True,  # noqa: S602
                check=False,
                executable=executable,
                capture_output=True,
            )
    return result

def ost_evaluation(args):
    row, ground_truth_path, detail_path, mode= args

    pdb_id = row["pdb_id"]
    seed = row["seed"]
    sample = row["sample"]
    prediction_path = row["prediction_path"]

    cache_mode = 'ligand_pairs' if mode == 'ligand' else mode
    output_path = f'{detail_path}/{pdb_id}_{seed}_{sample}_{cache_mode}_ost.json'
    if os.path.exists(output_path):
        if mode != 'ligand':
            return "exist"
        try:
            with open(output_path) as handle:
                cached = json.load(handle)
        except json.JSONDecodeError:
            cached = {}
        if cached.get('status') == 'SUCCESS':
            try:
                _ligand_pairs(cached, 'rmsd')
                _ligand_pairs(cached, 'lddt_pli')
            except (KeyError, ValueError):
                pass
            else:
                return "exist"

    if not os.path.exists(prediction_path):
        print(f"prediction_path is None for {pdb_id} with seed {seed} and sample {sample}")
        return "prediction_path is None"
    
    native_path = os.path.join(ground_truth_path, f'{pdb_id}.cif')
    
    try:
        evaluate_structure(
            pred = prediction_path,
            reference = native_path,
            outdir = output_path,
            mode = mode
        )
    except BaseException as e:
        print(f"Error when calculating dockq for {pdb_id} with seed {seed} and sample {sample}")
        print(traceback.format_exc())
        return "Error when calculating dockq"

def ost_get_result(args, ligand_targets=None):
    
    row, ground_truth_path, detail_path, mode= args

    pdb_id = row["pdb_id"]
    if 'interface_chain_id_1' in row.keys() and 'interface_chain_id_2' in row.keys():
        interface_chain_id_1 = row["interface_chain_id_1"]
        interface_chain_id_2 = row["interface_chain_id_2"]
    elif 'native_chain_id_1' in row.keys() and 'native_chain_id_2' in row.keys():
        interface_chain_id_1 = row["native_chain_id_1"]
        interface_chain_id_2 = row["native_chain_id_2"]
    elif 'chain_id' in row.keys():
        interface_chain_id_1 = row["chain_id"]
        interface_chain_id_2 = row["chain_id"]
    seed = row["seed"]
    sample = row["sample"]
    prediction_path = row["prediction_path"]
    
    cache_mode = 'ligand_pairs' if mode == 'ligand' else mode
    output_path = f'{detail_path}/{pdb_id}_{seed}_{sample}_{cache_mode}_ost.json'

    if not os.path.exists(prediction_path):
        print(f"prediction_path is None for {pdb_id} with seed {seed} and sample {sample}")
        return "prediction_path is None"


    result = {
            **row,
        }

    try:
        if mode == 'ligand':
            rmsd, lddt_lp, lddt_pli, ligand_success = get_ligand_value(
                output_path, interface_chain_id_1, interface_chain_id_2, ligand_targets.get(pdb_id) if ligand_targets else None
            )
            result.update({
                'rmsd': rmsd,
                'lddt-lp': lddt_lp,
                'lddt-pli': lddt_pli,
                'ligand_success': ligand_success,
            })
        elif mode == 'structure':
            dockq_ost,irmsd,lrmsd,len_dockq,lddt,tm_score,gdt_ts,rmsd = get_structure_value(output_path,interface_chain_id_1,interface_chain_id_2)
            result.update({
                'dockq_score': dockq_ost,
                'irmsd':irmsd,
                'lrmsd':lrmsd,
                'len_dockq':len_dockq,
                'lddt':lddt,
                'tm_score':tm_score,
                'gdt_ts':gdt_ts,
                'rmsd':rmsd
            })

        return result
    except BaseException as e:
        print(f"Error when calculating dockq for {pdb_id} with seed {seed} and sample {sample}")
        print(traceback.format_exc())
        return None



def eval_by_ost(target_df,target_type,evaluation_dir,ground_truth_dir,max_workers = 64):

    detail_path = os.path.join(evaluation_dir, 'detail')
    if not os.path.exists(detail_path):
        os.makedirs(detail_path)

    mode = ''
    
    if target_type in ["interface_protein_protein","interface_antibody_antigen","interface_protein_peptide","interface_protein_dna","interface_protein_rna","monomer_dna","monomer_rna","monomer_protein"]:
        mode = "structure"
    elif target_type == "interface_protein_ligand":
        mode = "ligand"
    ligand_targets = None
    if mode == 'ligand':
        column = 'interface_chain_id_2' if 'interface_chain_id_2' in target_df else 'native_chain_id_2'
        ligand_targets = target_df.groupby('pdb_id')[column].unique().apply(list).to_dict()
    
    tasks = []
    for index, row in target_df.iterrows():
        tasks.append((
                row,
                ground_truth_dir,
                detail_path,
                mode
            ))
    
    results_ost = []
    # evaluation by ost
    with ThreadPoolExecutor(max_workers=max_workers) as executor:

            scoring_tasks = tasks
            if mode == 'ligand':
                scoring_tasks = {
                    (task[0]['pdb_id'], task[0]['seed'], task[0]['sample']): task for task in tasks
                }.values()
            future_to_task = {executor.submit(ost_evaluation, task): task for task in scoring_tasks}
            for future in tqdm(as_completed(future_to_task), total=len(future_to_task)):
                try:
                    result = future.result(timeout=20)
                    if result is not None:
                        results_ost.append(result)
                except TimeoutError:
                    print("this took too long...")
                    task = future_to_task[future]
                    future.cancel()
                except Exception as e:
                    task = future_to_task[future]
                    print(f"Error occurred for task: {task}")
                    print(traceback.format_exc())
                    future.cancel()
    
    results = []
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        future_to_task = {executor.submit(ost_get_result, task, ligand_targets): task for task in tasks}

        for future in tqdm(as_completed(future_to_task), total=len(tasks)):
            try:
                result = future.result(timeout=20)
                if result is not None:  
                    results.append(result)
            except TimeoutError:
                print("this took too long...")
                task = future_to_task[future]
                future.cancel()#
            except Exception as e:
                task = future_to_task[future]
                print(f"Error occurred for task: {task}")
                print(traceback.format_exc())
                future.cancel()

    print(f"Total results for {target_type}: {len(results)}")
    df = pd.DataFrame(results)
    df.to_csv(os.path.join(evaluation_dir,'raw',f"{target_type}_ost.csv"), index=False)
