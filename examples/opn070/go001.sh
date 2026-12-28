#!/bin/bash

#PBS -N opn070
#PBS -P NIFS26KISC031
#PBS -q A_S
#PBS -l select=4:ncpus=256:mpiprocs=256:mem=752gb:ompthreads=1
#PBS -l walltime=03:00:00

SRC_DIR=/home/todo/MEGA_OPEN
INPUT_DIR=/home/todo/MEGA_OPEN/opn070
# RUN_DIR=/data/todo/opn070/${PBS_JOBID}
RUN_DIR=/data/todo/opn070
EXE=mega2027_open1_kti-1024mpi.go

# export F_UFMTENDIAN=60
export FORT1='./opn070_001.in'
export FORT7='./opn070_001.out'
export FORT30='./opn070_001.moments'
export FORT31='./opn070_001.harmonics'
export FORT40='./opn070_001.energy_phys.txt'
export FORT41='./opn070_001.energy_n.txt'
export FORT60='/data/todo/241216.eql062.lendian.d'

  mkdir -p "$RUN_DIR"
  cd "$RUN_DIR"
  cp "$SRC_DIR/$EXE" .
  cp "$INPUT_DIR/opn070_001.in" .
  module load intel/2026.1
  export I_MPI_DEBUG=4
  export I_MPI_OFI_PROVIDER=psm3

  mpirun -np 1024 "$RUN_DIR/$EXE"
