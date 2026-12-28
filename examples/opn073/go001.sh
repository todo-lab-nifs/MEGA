#!/bin/bash

#PBS -N opn073
#PBS -P NIFS26KISC031
#PBS -q B_S
#PBS -l select=4:ncpus=24:ngpus=1:mem=124gb
#PBS -l walltime=01:00:00
export OMP_STACKSIZE=4G
export OMP_NUM_THREADS=16
export HSA_XNACK=1
export UCX_LOG_LEVEL=error

SRC_DIR=/home/todo/MEGA_OPEN
INPUT_DIR=/home/todo/MEGA_OPEN/opn073
# RUN_DIR=/data/todo/opn073/${PBS_JOBID}
RUN_DIR=/data/todo/opn073
EXE=mega2027_open1_kti_gpuphi-4mpi.go

  mkdir -p "$RUN_DIR"
  cd "$RUN_DIR"
  cp "$SRC_DIR/$EXE" .
  cp "$INPUT_DIR/opn073_001.in" ./fort.1
  cp /data/todo/241216.eql062.lendian.d ./fort.60
  cp "$INPUT_DIR/kick.sh" .

  module load openmpi/5.0.7/rocm6.3.3_amdflang_afar

  mpirun -np 4 --cpus-per-rank 24 ./kick.sh 1> stdout 2> stderr

  mv ./fort.7  ./opn073_001.out
  mv ./fort.30 ./opn073_001.moments
  mv ./fort.31 ./opn073_001.harmonics
  mv ./fort.40 ./opn073_001.energy_phys.txt
  mv ./fort.41 ./opn073_001.energy_n.txt
