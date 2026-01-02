export OMP_PROC_BIND=spread
export OMP_PLACES=threads
export OMP_NUM_THREADS=40

start_time=$(date +%s)

#./PRAIA ./configs/ampt_em2.cfg
./PRAIA ./configs/gubser.cfg
#./PRAIA ./configs/bjorken.cfg


end_time=$(date +%s)
elapsed_time=$((end_time - start_time))
echo "Tempo decorrido: $elapsed_time segundos"