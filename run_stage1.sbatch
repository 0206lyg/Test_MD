#!/bin/bash
#SBATCH --job-name=sema_stage1
#SBATCH --account=ardekani
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=7-00:00:00
#SBATCH --output=sema_stage1_%j.out

# From the Test_MD checkout on Negishi, submit an array or two separate jobs.
# sbatch --array=0-1 run_stage1.sbatch pair
# sbatch run_stage1.sbatch aa trial1
# sbatch run_stage1.sbatch hybrid trial1
set -eo pipefail
usage() {
    cat <<'HELP'
sbatch --array=0-1 run_stage1.sbatch pair [NAME] [options]
sbatch run_stage1.sbatch aa|hybrid NAME [options]
sbatch run_stage1.sbatch compare NAME [--discard-ps 0]
Use the same new NAME and options for both arms. The second finisher compares them.
Options: --production-ns 1 --nvt-ps 100 --npt-ps 500 --stride-ps 2
         --seed 1729 --discard-ps 0
Resubmit a clean wall-time stop with the same model, NAME, options and --resume.
HELP
}
case ${1:-} in
    -h|--help) usage; exit 0 ;;
    aa|hybrid|pair|compare) mode=$1; shift ;;
    *) usage >&2; exit 2 ;;
esac
[[ -n ${SLURM_JOB_ID:-} && ${SLURM_NTASKS:-1} == 1 ]] || {
    echo 'Submit with sbatch and one task per job.' >&2; exit 2;
}
if [[ $mode == pair ]]; then
    case ${SLURM_ARRAY_TASK_ID:-} in
        0) mode=aa ;;
        1) mode=hybrid ;;
        *) usage >&2; exit 2 ;;
    esac
    if [[ $# == 0 || $1 == -* ]]; then set -- "array_$SLURM_ARRAY_JOB_ID" "$@"; fi
fi
[[ ${1:-} =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,79}$ ]] || {
    echo 'Supply a short pair name without spaces or slashes.' >&2; exit 2;
}
name=$1; shift
if [[ -z ${MD_ROOT:-} && -f ${SLURM_SUBMIT_DIR:-.}/tools/stage1/run.py ]]; then
    export MD_ROOT="${SLURM_SUBMIT_DIR:-$PWD}"
fi
export MD_ROOT="${MD_ROOT:-$HOME/MD}"
source "$MD_ROOT/env.sh" prep
python_bin="$MD_PREP_PREFIX/bin/python3"
source "$MD_ROOT/env.sh" md
set -u
[[ -w "$MD_SCRATCH_ROOT" && -d "$MD_SCRATCH_ROOT" ]] || {
    echo "Not writable: $MD_SCRATCH_ROOT" >&2; exit 1;
}
pair="$MD_SCRATCH_ROOT/stage1_$name"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLBACKEND=Agg PYTHONNOUSERSITE=1
echo "Stage 1 $mode, pair $name, results directory: $pair"
exec env -u SLURM_TRES_PER_TASK srun --ntasks=1 --cpus-per-task="$OMP_NUM_THREADS" --cpu-bind=cores \
    "$python_bin" -E -s -u "$MD_ROOT/tools/stage1/run.py" "$mode" "$pair" "$@"
