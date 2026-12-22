#!/usr/bin/env bash
set -euo pipefail

recalculate=false
success_denominator=scored
usage="Usage: ./run.sh [-r] [-d scored|all-targets] [algorithm] [gpu_id]"
while getopts ":rd:" option; do
    case "$option" in
        r) recalculate=true ;;
        d) success_denominator="$OPTARG" ;;
        *) echo "$usage" >&2; exit 2 ;;
    esac
done
shift "$((OPTIND - 1))"
if (( $# > 2 )) || [[ "$success_denominator" != scored && "$success_denominator" != all-targets ]]; then
    echo "$usage" >&2
    exit 2
fi
algorithm="${1:-}"
gpu_id="${2:-0}"

af3_input_json="${AF3_INPUT_JSON:-./examples/alphafold3_inputs.json}"
targets_dir="${TARGETS_DIR:-./examples/targets}"
ground_truth_dir="${GROUND_TRUTH_DIR:-./examples/ground_truths}"
output_root="${FOLDBENCH_OUTPUT_DIR:-./examples/outputs}"

mkdir -p "$output_root"
output_root="$(cd "$output_root" && pwd -P)"
evaluation_root="$output_root/evaluation"

run_inference() (
    set -e
    input_json="$(realpath -e "$af3_input_json")"
    image="$algorithm_dir/container.sif"
    if [[ ! -f "$image" ]]; then
        echo "Build the container before running inference: $image" >&2
        exit 1
    fi
    command -v apptainer >/dev/null

    if "$recalculate"; then
        rm -rf -- "$input_dir" "$prediction_dir" "$evaluation_dir"
    fi
    mkdir -p "$input_dir" "$prediction_dir" "$evaluation_dir" "$output_root/times"
    scratch="$(mktemp -d "$output_root/.inference.XXXXXX")"
    trap 'rm -rf -- "$scratch"' EXIT
    apptainer overlay create --size 2048 --sparse "$scratch/overlay.img"
    # Use the same output paths on the host and in the container. The model
    # writes prediction_path entries that the host evaluator opens directly.
    { time apptainer exec --nv --overlay "$scratch/overlay.img" \
        --bind "$input_json:/algo/alphafold3_inputs.json:ro" \
        --bind "$output_root:$output_root" --pwd /algo "$image" \
        bash -e ./make_predictions.sh /algo/alphafold3_inputs.json \
        "$input_dir" "$prediction_dir" "$evaluation_dir" "$gpu_id"; } \
        2> "$output_root/times/${algorithm_name}.log"
)

models=()
for algorithm_dir in algorithms/*; do
    algorithm_name="${algorithm_dir##*/}"
    if [[ ! -f "$algorithm_dir/make_predictions.sh" || ( -n "$algorithm" && "$algorithm" != "$algorithm_name" ) ]]; then
        continue
    fi

    prediction_dir="$output_root/prediction/$algorithm_name"
    input_dir="$output_root/input/$algorithm_name"
    evaluation_dir="$evaluation_root/$algorithm_name"
    if "$recalculate" || [[ ! -s "$evaluation_dir/prediction_reference.csv" ]]; then
        echo "Running inference: $algorithm_name"
        run_inference
    fi

    echo "Evaluating predictions: $algorithm_name"
    python evaluate.py --targets_dir "$targets_dir" --evaluation_dir "$evaluation_root" \
        --algorithm_name "$algorithm_name" --ground_truth_dir "$ground_truth_dir"
    models+=("$algorithm_name")
done

if (( ${#models[@]} == 0 )); then
    echo "No matching algorithms with make_predictions.sh: ${algorithm:-all}" >&2
    exit 1
fi
python task_score_summary.py --evaluation_dir "$evaluation_root" --target_dir "$targets_dir" \
    --algorithm_names "${models[@]}" --output_path "$output_root/summary_table.csv" \
    --success-denominator "$success_denominator"
