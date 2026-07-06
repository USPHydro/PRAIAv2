#!/bin/bash -v
#SBATCH --partition=LocalQ
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --time=100:00:00
#SBATCH --job-name=runPRAIA

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-40}
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_PROC_BIND=spread
export OMP_PLACES=cores
export OMP_DYNAMIC=false
export OMP_MAX_ACTIVE_LEVELS=1

echo "SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-unset}"
echo "OMP_NUM_THREADS=$OMP_NUM_THREADS"
echo "OMP_PLACES=$OMP_PLACES"
echo "OMP_PROC_BIND=$OMP_PROC_BIND"

start_time=$(date +%s)
srun ./build/PRAIA $1 
end_time=$(date +%s)
elapsed_time=$((end_time - start_time))
echo "Tempo decorrido: $elapsed_time segundos"
