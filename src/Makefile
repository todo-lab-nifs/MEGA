FC = mpiifx

# FFLAGS = -O3 -qmkl -xgraniterapids -qopt-zmm-usage=high -qopenmp-simd -align array64byte -Bdynamic -fpic -mcmodel=medium -fpp -DMKL -DPRM1024MPI -DPTCL1MPI -DXEON6900P -DKTI
FFLAGS = -O3 -qmkl -xgraniterapids -qopt-zmm-usage=high -qopenmp-simd -align array64byte -Bdynamic -fpic -mcmodel=medium -fpp -DMKL -DPRM1024MPI -DPTCL1MPI -DXEON6900P

# module x86cpu (X86CPU), 2026-12-21
# FFLAGS = -O3 -qmkl -xgraniterapids -qopt-zmm-usage=high -qopenmp-simd -align array64byte -Bdynamic -fpic -mcmodel=medium -fpp -DMKL -DPRM1024MPI -DPTCL1MPI -DXEON6900P -DX86CPU -DKTI
# FFLAGS = -O3 -qmkl -xgraniterapids -qopt-zmm-usage=high -qopenmp-simd -align array64byte -Bdynamic -fpic -mcmodel=medium -fpp -DMKL -DPRM1024MPI -DPTCL1MPI -DXEON6900P -DX86CPU

# module x86cpu, MPI + OpenMP (256 processes x 4 threads), 2026-12-23
# FFLAGS = -O3 -qmkl -xgraniterapids -qopt-zmm-usage=high -qopenmp -align array64byte -Bdynamic -fpic -mcmodel=medium -fpp -DMKL -DPRM256MPI -DPTCL1MPI -DSMP4 -DXEON6900P -DX86CPU -DKTI
# LDFLAGS = -O3 -qmkl -qopenmp

# module x86cpu for the other x86 CPUs: -xCORE-AVX512 (AVX-512) or -march=core-avx2 (AVX2)
# FFLAGS = -O3 -qmkl -xCORE-AVX512 -qopt-zmm-usage=high -qopenmp-simd -align array64byte -Bdynamic -fpic -mcmodel=medium -fpp -DMKL -DPRM1024MPI -DPTCL1MPI -DX86CPU -DKTI

# module x86cpu with gfortran (FC = mpif90, LDFLAGS = -O3 -mcmodel=medium)
# FFLAGS = -O3 -march=native -mprefer-vector-width=512 -fopenmp-simd -cpp -ffree-line-length-none -fallow-argument-mismatch -mcmodel=medium -DPRM1024MPI -DPTCL1MPI -DX86CPU -DKTI

# FFLAGS = -O3 -qmkl -xgraniterapids -Bdynamic -fpic -mcmodel=medium -fpp -DMKL -DPRM1024MPI -DPTCL1MPI -DXEON6900P -DKTI
# FFLAGS = -O3 -qmkl -xgraniterapids -Bdynamic -fpic -mcmodel=medium -fpp -DMKL -DPRM1024MPI -DPTCL1MPI -DXEON6900P

LDFLAGS = -O3 -qmkl

LIBS = 
OBJS = mega2027_open1.o
BIN  = mega2027_open1-1024mpi.go
# BIN  = mega2027_open1_kti-1024mpi.go

.SUFFIXES: .f90 .o

#  default : a.out
all:$(BIN)

$(BIN) : $(OBJS)
	$(FC) $(LDFLAGS) -o $@ $(OBJS) $(LIBS)

.f90.o:
	$(FC) $(FFLAGS) -c $*.f90

clean :
	rm -f *.o $(BIN)
#	rm -f $(OBJS) $(OBJS:.o=.mod) $(BIN)

