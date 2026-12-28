#!/bin/bash
ID=${OMPI_COMM_WORLD_RANK}

export ROCR_VISIBLE_DEVICES="${OMPI_COMM_WORLD_LOCAL_RANK}"

# memory for the arguments of the kernels is moved to the APU after the start of the run
(sleep 60; migratepages $$ 0 ${OMPI_COMM_WORLD_LOCAL_RANK}) > /dev/null 2>&1 &
exec ./mega2027_open1_kti_gpuphi-4mpi.go 1> stdout.$ID 2> stderr.$ID
