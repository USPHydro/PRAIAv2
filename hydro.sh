#!/bin/bash
#SBATCH --partition=LocalQ
#SBATCH --ntasks=1            # number of tasks / mpi processes
#SBATCH --cpus-per-task=80     # Number OpenMP Threads per process
#SBATCH -J hydro
#SBATCH --time=100:00:00

echo $SLURM_JOB_ID              #ID of job allocation
echo $SLURM_SUBMIT_DIR          #Directory job where was submitted
echo $SLURM_JOB_NODELIST        #File containing allocated hostnames
echo $SLURM_NTASKS              #Total number of cores for job

start_time=$(date +%s)
#srun /PRAIA configs/ampt_em2.cfg
srun ./PRAIA configs/gubser.cfg
#srun ./PRAIA configs/bjorken.cfg
end_time=$(date +%s)
elapsed_time=$((end_time - start_time))
echo "Tempo decorrido: $elapsed_time segundos"
