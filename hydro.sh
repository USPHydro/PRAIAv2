#!/bin/bash
#SBATCH --partition=SP3
#SBATCH --ntasks=1            # number of tasks / mpi processes
#SBATCH --cpus-per-task=20     # Number OpenMP Threads per process
#SBATCH -J aloca-20-cpu
#SBATCH --time=01:02:00         # Se voce nao especificar, o default é 8 horas. O limite é 192 horas (8 dias)

echo $SLURM_JOB_ID              #ID of job allocation
echo $SLURM_SUBMIT_DIR          #Directory job where was submitted
echo $SLURM_JOB_NODELIST        #File containing allocated hostnames
echo $SLURM_NTASKS              #Total number of cores for job

start_time=$(date +%s)
#srun /PRAIA configs/ampt_em2.cfg
srun ./PRAIA configs/gubser.cfg
#srun /PRAIA configs/bjorken.cfg
end_time=$(date +%s)
elapsed_time=$((end_time - start_time))
echo "Tempo decorrido: $elapsed_time segundos"
