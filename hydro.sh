#!/bin/bash -v 
#SBATCH --partition=LocalQ
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --time=100:00:00
#SBATCH --job-name hydro2d

echo $SLURM_JOB_ID
echo $SLURM_SUBMIT_DIR
echo $SLURM_JOB_NODELIST
echo $SLURM_NTASKS

start_time=$(date +%s)
#srun /storage/home/vfrancao/UspHydro/PRAIA/PRAIA /storage/home/vfrancao/UspHydro/PRAIA/configs/ampt_em2.cfg
srun /storage/home/vfrancao/UspHydro/PRAIA/PRAIA /storage/home/vfrancao/UspHydro/PRAIA/configs/gubser.cfg
#srun /storage/home/vfrancao/UspHydro/PRAIA/PRAIA /storage/home/vfrancao/UspHydro/PRAIA/configs/bjorken.cfg
end_time=$(date +%s)
elapsed_time=$((end_time - start_time))
echo "Tempo decorrido: $elapsed_time segundos"