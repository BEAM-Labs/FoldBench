import pandas as pd
import os
import glob
import argparse

import numpy as np

metric_max = ['dockq_score','lddt-lp','lddt-pli','gdt-ts','gdt_ts','tm-score','tm_score','lddt']
metric_min = ['irmsd','lrmsd','rmsd']
SUCCESS_DENOMINATORS = ("scored", "all-targets")

target_metrics_summary = {}
target_metrics_summary['interface_protein_ligand'] = {'rmsd_lddt-pli_success_rate': [], 'lddt-lp': [], 'lddt-pli': []}
target_metrics_summary['interface_protein_protein'] = {'dockq_score_success_rate': [], 'irmsd': [], 'lrmsd': [], 'lddt': []}
target_metrics_summary['interface_antibody_antigen'] = {'dockq_score_success_rate': [], 'irmsd': [], 'lrmsd': [], 'lddt': []}
target_metrics_summary['interface_protein_dna'] = {'dockq_score_success_rate': [], 'irmsd': [], 'lrmsd': [], 'lddt': []}
target_metrics_summary['interface_protein_rna'] = {'dockq_score_success_rate': [], 'irmsd': [], 'lrmsd': [], 'lddt': []}
target_metrics_summary['interface_protein_peptide'] = {'dockq_score_success_rate': [], 'irmsd': [], 'lrmsd': [], 'lddt': []}
target_metrics_summary['monomer_protein'] = {'gdt-ts': [], 'tm-score': [], 'rmsd': [], 'lddt': []}
target_metrics_summary['monomer_dna'] = {'gdt-ts': [], 'tm-score': [], 'rmsd': [], 'lddt': []}
target_metrics_summary['monomer_rna'] = {'gdt-ts': [], 'tm-score': [], 'rmsd': [], 'lddt': []}


def change_column_name(df):
    if 'native_chain_id_1' in df.columns and 'native_chain_id_2' in df.columns:
        df.rename(columns={'native_chain_id_1': 'interface_chain_id_1', 'native_chain_id_2': 'interface_chain_id_2'}, inplace=True)
    return df

def find_overlap_sample(df, ref_df):

    if 'interface_chain_id_1' in df.columns and 'interface_chain_id_2' in df.columns:
        df_tuples = list(zip(df['pdb_id'], 
                        df['interface_chain_id_1'], 
                        df['interface_chain_id_2']))


        ref_df_tuples = list(zip(ref_df['pdb_id'], 
                                ref_df['interface_chain_id_1'], 
                                ref_df['interface_chain_id_2']))
    else:
        df_tuples = list(zip(df['pdb_id']))
        ref_df_tuples = list(zip(ref_df['pdb_id']))

    

    common_tuples = set(df_tuples).intersection(set(ref_df_tuples))


    if 'interface_chain_id_1' in df.columns and 'interface_chain_id_2' in df.columns:
        mask = [tuple(row) in common_tuples for row in df[['pdb_id', 'interface_chain_id_1', 'interface_chain_id_2']].values]
    else:
        mask = [tuple(row) in common_tuples for row in df[['pdb_id']].values]

    
    return df.loc[mask]

# Get best prediction for each target
def get_best_rows(df, metric, metric_type):
    column = "ranking_score" if metric_type == "rank" else metric
    keys = ["pdb_id"]
    if {"interface_chain_id_1", "interface_chain_id_2"} <= set(df.columns):
        keys.extend(("interface_chain_id_1", "interface_chain_id_2"))
    values = df.dropna(subset=[column]).groupby(keys, sort=False)[column]
    if metric_type == "rank" or metric in metric_max:
        return df.loc[values.idxmax()]
    if metric in metric_min:
        return df.loc[values.idxmin()]
    raise ValueError(f"Unknown metric {metric!r}")

def calculate_success_rate(df, metric, metric_type, expected_targets=None, *, denominator="scored"):
    """Measure interface success over scored targets or all requested targets."""
    if denominator not in SUCCESS_DENOMINATORS:
        raise ValueError(f"Unknown success-rate denominator {denominator!r}")
    target_columns = ['pdb_id']
    if {'interface_chain_id_1', 'interface_chain_id_2'} <= set(df.columns):
        target_columns.extend(('interface_chain_id_1', 'interface_chain_id_2'))

    if metric == 'rmsd_lddt-pli' and 'ligand_success' in df:
        scored = df['ligand_success'].isin((0, 1))
        score = df['ligand_success'].eq(1)
    elif metric == 'rmsd_lddt-pli':
        rmsd = pd.to_numeric(df['rmsd'])
        lddt_pli = pd.to_numeric(df['lddt-pli'])
        scored = np.isfinite(rmsd) & np.isfinite(lddt_pli)
        score = rmsd.lt(2.0) & lddt_pli.gt(0.8)
    elif metric in ('dockq_score', 'rmsd'):
        values = pd.to_numeric(df[metric])
        scored = np.isfinite(values)
        score = values.ge(0.23) if metric == 'dockq_score' else values.lt(2.0)
    else:
        raise ValueError(f"Unknown success metric {metric!r}")

    scored = scored.fillna(False)
    score = (scored & score).fillna(False)
    if metric_type == 'rank':
        selected = get_best_rows(df, metric, metric_type).index
        successes = score.loc[selected].sum()
        scored_targets = scored.loc[selected].sum()
    elif metric == 'rmsd_lddt-pli' and 'ligand_success' not in df:
        # Preserve the legacy minimum-RMSD selection for pre-pose-aware score files.
        selected = get_best_rows(df.loc[scored], 'rmsd', metric_type).index
        successes = score.loc[selected].sum()
        scored_targets = len(selected)
    else:
        per_target = df.assign(success=score, scored=scored).groupby(target_columns)[['success', 'scored']].any()
        successes = per_target['success'].sum()
        scored_targets = per_target['scored'].sum()

    if denominator == 'scored':
        total = scored_targets
    else:
        total = expected_targets if expected_targets is not None else len(df[target_columns].drop_duplicates())
    return 100 * successes / total if total else float('nan')


def calculate_score_avg(df, metric, metric_type):
    """
    Calculate success rate based on a metric and threshold.
    
    Args:
        df (pd.DataFrame): Input dataframe
        threshold (float): Threshold value for success
    Returns:
        float: Success rate
    """

    best_rows = get_best_rows(df, metric,metric_type)
    avg_score = best_rows[metric].mean()


        
    return avg_score

def process_csv_files(evaluation_dir, target_dir, output_path, models, targets, metric_type, *,
                      success_denominator="scored"):

    results = {}
    
    # Process interface files
    for model in models:
        results[model] = {}

        for target in targets:
            result_path = os.path.join(evaluation_dir,model,'raw',f"{target}_ost.csv")
            # 
            if not os.path.exists(result_path):
                print(f'{result_path} not found')
                continue
            target_path = os.path.join(target_dir, f"{target}.csv")

            result_df = pd.read_csv(result_path)
            result_df = change_column_name(result_df)
            if target == "interface_protein_ligand" and "ligand_success" not in result_df:
                raise ValueError(f"{result_path} lacks ligand_success. Run the v1.1 evaluator before summarizing.")

            target_df = pd.read_csv(target_path)
            target_df = change_column_name(target_df)
            print(f'{target} num: {len(target_df)}')

            result_df = find_overlap_sample(result_df,target_df)

            results[model][target] = {}
            success_options = {"expected_targets": len(target_df), "denominator": success_denominator}

            # Process pp interface: dockq success_rate,irmsd,lrmsd,lddt
            if target in ["interface_protein_protein", "interface_protein_peptide", "interface_antibody_antigen","interface_protein_dna", "interface_protein_rna"]:
                   
                results[model][target]['lddt'] = calculate_score_avg(result_df, 'lddt',metric_type)
                
                
                if target in ["interface_protein_dna", "interface_protein_rna"]:
                    if os.path.exists(os.path.join(evaluation_dir,model,'raw', f"{target}_dockqv2.csv")):
                        result_path_dockqv2 = os.path.join(evaluation_dir,model,'raw', f"{target}_dockqv2.csv")
                        result_df_dockqv2 = pd.read_csv(result_path_dockqv2)
                        result_df_dockqv2 = change_column_name(result_df_dockqv2)
                        result_df_dockqv2 = find_overlap_sample(result_df_dockqv2,target_df)
                        results[model][target]['dockq_score_success_rate'] = calculate_success_rate(
                            result_df_dockqv2, 'dockq_score', metric_type, **success_options,
                        )
                        results[model][target]['irmsd'] = calculate_score_avg(result_df_dockqv2, 'irmsd',metric_type)
                        results[model][target]['lrmsd'] = calculate_score_avg(result_df_dockqv2, 'lrmsd',metric_type)
                else:
                    results[model][target]['dockq_score_success_rate'] = calculate_success_rate(
                        result_df, 'dockq_score', metric_type, **success_options,
                    )
                    results[model][target]['irmsd'] = calculate_score_avg(result_df, 'irmsd',metric_type)
                    results[model][target]['lrmsd'] = calculate_score_avg(result_df, 'lrmsd',metric_type)

            # Process pl interface: rmsd_lddt-pli success_rate,lddt-lp,lddt-pli
            elif target in ["interface_protein_ligand"]:
                results[model][target]['rmsd_lddt-pli_success_rate'] = calculate_success_rate(
                    result_df, 'rmsd_lddt-pli', metric_type, **success_options,
                )
                results[model][target]['lddt-lp'] = calculate_score_avg(result_df, 'lddt-lp',metric_type)
                results[model][target]['lddt-pli'] = calculate_score_avg(result_df, 'lddt-pli',metric_type)

            # Process monomer: gdt_ts,tm-score,rmsd,lddt
            elif target in ["monomer_dna", "monomer_rna", "monomer_protein"]:
                if 'gdt_ts' in result_df.columns:
                    results[model][target]['gdt-ts'] = calculate_score_avg(result_df, 'gdt_ts',metric_type)
                elif 'gdt-ts' in result_df.columns:
                    results[model][target]['gdt-ts'] = calculate_score_avg(result_df, 'gdt-ts',metric_type)
                if 'tm-score' in result_df.columns:
                    results[model][target]['tm-score'] = calculate_score_avg(result_df, 'tm-score',metric_type)
                elif 'tm_score' in result_df.columns:
                    results[model][target]['tm-score'] = calculate_score_avg(result_df, 'tm_score',metric_type)
                
                results[model][target]['rmsd'] = calculate_score_avg(result_df, 'rmsd',metric_type)
                results[model][target]['lddt'] = calculate_score_avg(result_df, 'lddt',metric_type)
        
    return results

if __name__ == "__main__":
    
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--evaluation_dir", required=False, default='./examples/outputs/evaluation', help="The dir with the evaluation files.",
    )
    parser.add_argument(
        "--target_dir", required=False, default='./examples/targets', help="The dir with the target files.",
    )
    parser.add_argument(
        "--output_path", required=False, default='./examples/outputs/summary_table.csv', help="output path",
    )
    parser.add_argument(
        "--algorithm_names", required=False, default= ['Protenix'], nargs='+', help="models to evaluate",
    )
    parser.add_argument(
        "--targets", nargs='+', choices=target_metrics_summary,
        help="Task names. Defaults to all supported target CSVs in --target_dir.",
    )
    parser.add_argument(
        "--metric_type", choices=("rank", "best"), default="rank",
    )
    parser.add_argument(
        "--success-denominator", choices=SUCCESS_DENOMINATORS, default="scored",
        help="Denominator for interface success rates (default: scored targets).",
    )
    args = parser.parse_args()
    targets = args.targets or [
        task for task in target_metrics_summary
        if os.path.isfile(os.path.join(args.target_dir, f"{task}.csv"))
    ]
    if not targets:
        parser.error(f"No supported target CSVs in {args.target_dir}")
    for task in targets:
        path = os.path.join(args.target_dir, f"{task}.csv")
        if not os.path.isfile(path):
            parser.error(f"Target CSV does not exist: {path}")
    results = process_csv_files(
        args.evaluation_dir, args.target_dir, args.output_path,
        args.algorithm_names, targets, args.metric_type, success_denominator=args.success_denominator,
    )

    rows = []
    for target in targets:
        for metric in target_metrics_summary[target]:
            values = {
                model: results[model].get(target, {}).get(metric)
                for model in args.algorithm_names
            }
            if any(value is not None for value in values.values()):
                rows.append({"target": target, "metric": metric, **values})
    df_wide = pd.DataFrame(rows, columns=["target", "metric", *args.algorithm_names]).round(2)
    
    # Save the wide format DataFrame
    df_wide.to_csv(args.output_path, index=False)

    # Print the table in a nicely formatted way
    print("\nResults Summary:")
    print("=" * 80)
    
    # Group by target and print each group
    for target in df_wide['target'].unique():
        print(f"\n{target.upper()}")
        print("-" * 80)
        
        # Get rows for this target
        target_df = df_wide[df_wide['target'] == target]
        
        # Print header
        header = "Metric".ljust(20)
        for model in args.algorithm_names:
            header += f"{model}".rjust(15)
        print(header)
        print("-" * 80)
        
        # Print each metric row
        for _, row in target_df.iterrows():
            metric_str = str(row['metric']).ljust(20)
            for model in args.algorithm_names:
                value = row[model]
                if pd.isna(value):
                    metric_str += "N/A".rjust(15)
                else:
                    metric_str += f"{value:.2f}".rjust(15)
            print(metric_str)
    
    print("\n" + "=" * 80)
