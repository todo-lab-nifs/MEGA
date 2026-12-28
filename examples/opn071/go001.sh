#!/bin/bash

#PBS -N opn071
#PBS -P NIFS26KISC031
#PBS -q A_S
#PBS -l select=4:ncpus=256:mpiprocs=256:mem=752gb:ompthreads=1
#PBS -l walltime=01:00:00

SRC_DIR=/home/todo/MEGA_OPEN
INPUT_DIR=/home/todo/MEGA_OPEN/opn071
# RUN_DIR=/data/todo/opn071/${PBS_JOBID}
RUN_DIR=/data/todo/opn071
EXE=mega2027_open1_kti_x86-1024mpi.go

# export F_UFMTENDIAN=60
export FORT1='./opn071_001.in'
export FORT7='./opn071_001.out'
export FORT30='./opn071_001.moments'
export FORT31='./opn071_001.harmonics'
export FORT40='./opn071_001.energy_phys.txt'
export FORT41='./opn071_001.energy_n.txt'
export FORT60='/data/todo/241216.eql062.lendian.d'

  mkdir -p "$RUN_DIR"
  cd "$RUN_DIR"
  cp "$SRC_DIR/$EXE" .
  cp "$INPUT_DIR/opn071_001.in" .
  module load intel/2026.1
  export I_MPI_DEBUG=4
  export I_MPI_OFI_PROVIDER=psm3

  mpirun -np 1024 "$RUN_DIR/$EXE"
