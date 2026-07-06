#!/bin/bash

set -euo pipefail

cfg_file=${1:-configs/gubser.cfg}
workdir=/home/vfrancao/PRAIAv2

cd "$workdir"

export OMP_NUM_THREADS=${_CONDOR_NPROCS:-40}
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_PROC_BIND=spread
export OMP_PLACES=cores
export OMP_DYNAMIC=false
export OMP_MAX_ACTIVE_LEVELS=1

echo "CONDOR_CLUSTER=${ClusterId:-unset}"
echo "CONDOR_PROCESS=${ProcId:-unset}"
echo "_CONDOR_NPROCS=${_CONDOR_NPROCS:-unset}"
echo "OMP_NUM_THREADS=$OMP_NUM_THREADS"
echo "OMP_PLACES=$OMP_PLACES"
echo "OMP_PROC_BIND=$OMP_PROC_BIND"
echo "CONFIG=$cfg_file"

if [ ! -x ./build/PRAIA ]; then
    echo "Erro: executavel ./build/PRAIA nao encontrado ou sem permissao de execucao." >&2
    exit 1
fi

if [ ! -f "$cfg_file" ]; then
    echo "Erro: arquivo de configuracao '$cfg_file' nao encontrado." >&2
    exit 1
fi

start_time=$(date +%s)
set +e
./build/PRAIA "$cfg_file"
status=$?
set -e
end_time=$(date +%s)
elapsed_time=$((end_time - start_time))

echo "Tempo decorrido: $elapsed_time segundos"
exit $status
