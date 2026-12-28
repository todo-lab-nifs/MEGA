# MEGA

MEGA is a kinetic–magnetohydrodynamic (MHD) hybrid simulation code for magnetically confined plasmas, focusing on energetic-particle-driven instabilities, energetic particle transport, and kinetic effects of thermal ions and energetic particles.

MEGA supports large-scale parallel simulations using MPI and OpenMP, with optimized implementations for modern CPU and GPU architectures, including Intel® Xeon® 6980P processors and AMD Instinct™ MI300A APUs.

## What's New in Version 1.2.0

- Further performance optimization for Intel Xeon 6980P processors and AMD Instinct MI300A APUs.
- New optimized code branches and modules.
- Updated Makefiles and example jobs for Subsystems A and B of Plasma Simulator.
- Updated documentation and contributor information.

---

## Citation

If you use MEGA in your research, please cite the following publication:

Y. Todo et al., *Energetic particle driven Alfvén eigenmodes and associated energetic particle redistribution in a tokamak burning plasma*, Nuclear Fusion **65** (2025) 102003.  
https://doi.org/10.1088/1741-4326/ae059f

Additionally, please cite the software itself:

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17170100.svg)](https://doi.org/10.5281/zenodo.17170100)

---

## License

MEGA is distributed under the MIT License. See the [LICENSE](LICENSE) file for details.

---

## Compilation

### Subsystem A: Intel Xeon 6980P

Compile `mega2027_open1.f90` using the Intel Fortran compiler (`mpiifx`). The default `Makefile` is configured for flat MPI parallelization on Subsystem A of Plasma Simulator.

```bash
cd src
module load intel
make
```

For simulations with kinetic thermal ions, use:

```bash
make -f Makefile_kti
```

For the further optimized CPU implementation, use:

```bash
make -f Makefile_x86
```

The preprocessor options include `-fpp -DPRM1024MPI -DPTCL1MPI -DXEON6900P`.

| Macro | Description |
|---|---|
| `PRM1024MPI` | Domain decomposition using 1024 MPI processes |
| `PTCL1MPI` | No additional particle decomposition; other `PTCL*MPI` options enable particle decomposition |
| `XEON6900P` | Code branches and modules optimized for Intel Xeon 6980P |
| `KTI` | Simulations with kinetic thermal ions |
| `EXP_EQ` | Equilibrium data constructed using experimental plasma profiles and an EFIT equilibrium |
| `X86CPU` | Further optimized code branches and modules for Intel Xeon 6980P |

### Subsystem B: AMD Instinct MI300A

Compile `mega2027_open1.f90` using the AMD Fortran compiler (`amdflang`). `Makefile_amdgpu` is configured for hybrid MPI and OpenMP parallelization on Subsystem B of Plasma Simulator.

```bash
cd src
module load openmpi/5.0.7/rocm6.3.3_amdflang_afar
make -f Makefile_amdgpu
```

For the further optimized MI300A implementation, use:

```bash
make -f Makefile_gpuphi
```

For both Makefiles, ensure that `gpu.ver` is present in the compilation directory before building.

The preprocessor options include `-cpp -DPRM4MPI -DPTCL1MPI -DAMDGPU -DOPEN_MP -DSMP16`.

| Macro | Description |
|---|---|
| `PRM4MPI` | Domain decomposition using 4 MPI processes |
| `PTCL1MPI` | No additional particle decomposition; other `PTCL*MPI` options enable particle decomposition |
| `AMDGPU` | Code branches and modules optimized for MI300A |
| `OPEN_MP` | Enables OpenMP code branches |
| `SMP16` | Configuration with 16 OpenMP threads per MPI process |
| `KTI` | Simulations with kinetic thermal ions |
| `EXP_EQ` | Equilibrium data constructed using experimental plasma profiles and an EFIT equilibrium |
| `GPUPHI` | Further optimized MI300A code branches and modules, used together with `AMDGPU` |

MI300A is an accelerated processing unit (APU) integrating a CPU and a GPU with shared memory. In the example configuration, one MPI process runs on each MI300A, with 16 OpenMP threads on the CPU side.

### Limitations of `X86CPU` and `GPUPHI`

The further optimized implementations enabled by `X86CPU` and `GPUPHI` are subject to the following limitations:

| Feature or parameter | Supported configuration |
|---|---|
| Magnetic equilibrium | Axisymmetric equilibria only |
| Energetic-particle distribution | `type_a = 0, 1, 2, or 3` |
| Thermal-ion distribution (with `KTI`) | `type_i = 0` |
| Number of gyro points | `ngyro = 4` |
| Particle decomposition | `PTCL1MPI` only |

**Note:** Beam injection (`type_a = -5`) is not supported by these further optimized implementations. Use the original subroutines for simulations with beam injection.

### Other architectures

Optimized modules for the supercomputer Fugaku and NEC SX-Aurora TSUBASA are also available, enabled using `-DFUGAKU` and `-DAURORA`, respectively. The default module, `fx100`, is optimized for the Fujitsu PRIMEHPC FX100 supercomputer.

---

## Usage

### Example jobs

The `examples/` directory contains example jobs for an energetic-particle-driven Alfvén eigenmode (AE) on Subsystems A and B of Plasma Simulator.

| Example | Subsystem | Kinetic thermal ions | Makefile |
|---|---|---|---|
| `opn069` | A (CPU) | No | `Makefile` |
| `opn070` | A (CPU) | Yes | `Makefile_kti` |
| `opn071` | A (CPU) | Yes | `Makefile_x86` |
| `opn072` | B (APU) | Yes | `Makefile_amdgpu` |
| `opn073` | B (APU) | Yes | `Makefile_gpuphi` |

The examples `opn071` and `opn073` use the further optimized CPU and MI300A implementations, respectively. The two Subsystem B builds require `gpu.ver`.

### Equilibrium data

The file `equilibrium/241216.eql062.lendian.d` contains the equilibrium data used in the simulations presented in Figures 1 and 2 of Y. Todo et al., Plasma Physics and Controlled Fusion **63** (2021) 075018.

### Subsystem A examples: `opn069`, `opn070`, and `opn071`

- Each example uses 1024 MPI processes on four nodes (eight CPUs).
- The job script is `go001.sh`. Modify the script to suit your computing environment.
- Input parameters are provided in the corresponding `opn*_001.in` files.
- These examples focus on an n = 4 AE. The input parameter `PHIMODE=4.0d0` defines the toroidal angle range 0 ≤ φ < 2π / PHIMODE.
- The equilibrium file is `equilibrium/241216.eql062.lendian.d`.
- The source files are `mega2027_open1.f90` and `optimized_mod27JANv1.f90`.

### Subsystem B examples: `opn072` and `opn073`

- Each example uses four MPI processes on one node (four APUs).
- `opn072` uses `mega2027_open1.f90` and `optimized_mod27JANv1.f90`.
- `opn073` uses `mega2027_open1.f90` and `optimized_gpuphi27JANv1.f90`.

### Diagnostics

| Diagnostic | Program or input | Output |
|---|---|---|
| Time evolution of energy components | MEGA | `opn*_001.energy_phys.txt` |
| 2D figures in a poloidal plane | `opn*_001.moments` | `opn*_001.ks00100000.pdf` |
| Radial profile of the MHD velocity | `profile.f90`; input: `opn*_001.harmonics` | `opn*_001_kstep=0100000_n=+04-vrad.txt` |
| Time evolution of the radial MHD velocity | `evolve.f90`; input: `opn*_001.harmonics` | `opn*_evol_m=05_n=+04_l=087-vrad.txt` |

Example figures are provided in the `opn069`–`opn073` directories.

---

## Repository Structure

```text
MEGA/
├── src/           # Source files, Makefiles, and diagnostic tools
├── equilibrium/   # Equilibrium data
├── examples/      # Example input files and test cases
├── README.md      # This file
├── LICENSE        # License information
├── CITATION.cff   # Citation metadata
└── .zenodo.json   # Zenodo configuration
```

---

## Contributors

MEGA has been developed and optimized with contributions from:

- Yasushi Todo
- Masahiko Sato
- Hao Wang
- Ryosuke Seki
- Jialei Wang
- Hanzheng Li
- Zhe Chen

Contributions to individual code modifications are acknowledged in the source files.

---

## Contact

Lead Developer: **Yasushi Todo**  
Affiliation: *National Institute for Fusion Science*  
ORCID: [0000-0001-9323-8285](https://orcid.org/0000-0001-9323-8285)

For questions or collaboration inquiries, please open an issue on GitHub or contact the lead developer directly.

---

## A Brief Overview of MEGA

### Physical model

MEGA combines MHD (fluid) with energetic particles (PIC), optionally including kinetic thermal ions (PIC).

- `MHD`: fourth-order finite differences and a fourth-order Runge–Kutta method for time integration
- Energetic particles [and kinetic thermal ions]: δf PIC (particle-in-cell) method
- References  
  [1]	Y. Todo et al., Plasma Physics and Controlled Fusion 63 (2021) 075018.  
  [2]	Y. Todo et al., Nuclear Fusion 65 (2025) 102003. https://doi.org/10.1088/1741-4326/ae059f

### Programming language and parallelization

- Fortran 90, MPI (Message Passing Interface), and OpenMP
- Three-dimensional domain decomposition

### Coordinates and grid points

- Grid points are defined in cylindrical coordinates (R, &phi;, z)
- Magnetic flux coordinates (r, &phi;, &theta;) are also used for data analysis. 

### Important parameters specified in the source code

- mpi_proc_r (z, &phi;): number of subdomains in the R (z, &phi;) direction
- lr(z,phi)net: total number of grid points in the R (z, &phi;) direction
- `marker_a0_total`: total number of PIC particles for the energetic particles
- `marker_i0_total`: total number of PIC particles for the thermal ions
- `minor_r`: minor radius (normalized by rho_a=va/omega_a)
- `major_r`: major radius (defined in subroutine sgrid)
- simulation domain:  
  major_r - minor_r &leq; R &leq; major_r + minor_r  
  0 &leq; z &leq; 2*minor_r  
  phimode: 0 &leq; &phi; < 2&pi;/phimode  
- `lpara`: lpara=1 for flat MPI parallelization  
  lpara=number of threads for MPI + OpenMP parallelization
- `normalization`:  
  Velocity, time, and length are normalized by Alfvén velocity at the 
  magnetic axis (va), energetic particle cyclotron frequency (omega_a), 
  and gyroradius of an energetic particle moving at the Alfvén velocity (rho_a=va/omega_a),
  respectively.  
  In the simulation, the mass and charge of an energetic particle are set to unity (m_a=1, e_a=1), 
  and the magnetic field and Alfvén velocity at the magnetic axis are unity (b0=1, 
  va0=1).  
  The magnetic permeability is set to be unity. Then, the mass density at 
  the magnetic axis is unity. 

### Namelist input parameters

- `job_seq`: set `job_seq=1` for the initial job, `job_seq=2` for the first restart, and so on.  
- `kstep`: initial step number of the job; set `kstep=0` when starting a new simulation
- `ksmax`: final time step of the job  
- `etlim`: elapsed time limit for the main loop (s)  
- `kwchk`: step interval for subroutine write_check  
- `kwout`: step interval for write_data (for job restart)  
- `ksnapsh`: step interval for write_snapsh (2D data on a poloidal plane)  
- `kmovie`: step interval for write_movie (3D data for movie), not used  
- `dt`: time step size (with e_a*b0/m_a=1)  
- `phimode`: explained above for the simulation domain  
- `nu0`: viscosity normalized by va0*major_r  
- `eta0`: resistivity normalized by va0*major_r*mu_0 
        (with magnetic permeability=1)  
- `nu_n0`: diffusivity for MHD density  
- `chi0`: diffusivity for MHD pressure
- `flag_FLR`: finite Larmor radius (FLR) effects of energetic particles and thermal ions, .TRUE. or .FALSE.
- `flag_HM`: extended MHD (thermal-ion diamagnetic effects), .TRUE. or .FALSE
- `flag_BDP`: beam injection, .TRUE. or .FALSE.
- `type_a`: EP distribution function, 0: Maxwellian, 1: isotropic slowing down, 2: slowing down with mu=0, 3: anisotropic slowing down, -5: beam injection
- `clambda0`: for type_a=3
- `dclambda`: for type_a=3
- `hpower`: beam deposition power [MW] for flag_BDP=.TRUE.
- `sd_accl`: acceleration of slowing down time, not used
- `tmax0`: total simulation time [ms], for flag_BDP=.TRUE.
- `t_classic`: classical simulation period [ms], for flag_BDP=.TRUE.
- `t_mhd`: hybrid simulation period [ms], for flag_BDP=.TRUE.
- `beta_a0`: EP beta at the plasma center
- `scale_psi`: scale length of EP spatial profile
- `valpha`: maximum velocity for type_a=1, 2, 3, defined in the code
- `temp_a`: energetic particle temperature for type_a=0, defined in the code

### Subroutines called from the main program

- `start_mpi`: initialization of MPI processes with domain decomposition 
- `wall_clock`: measure elapsed time using `MPI_Wtime`
- `equi_solution`: read the equilibrium data 
- `sgrid`: construct simulation grid points
- `particle_parameters`: set up important parameters
- `equilibrium`: set up initial MHD equilibrium
- `flux_coordinates`: construct magnetic flux coordinates for data analysis
- `beam_deposit`: beam deposition profile for flag_BDP=.TRUE.
- `initial_particle`: distribute PIC particles
- `initial_mhd_balance`: neglect numerical error in the equilibrium data
- `injection`: beam injection for flag_BDP=.TRUE.
- `scattering`: pitch-angle scattering and energy diffusion of energetic particles for `flag_BDP=.TRUE.`
- `perturb_fluid(_random)`: introduce an initial perturbation to the MHD fluid
- `read_data`: read data from the previous job for restart
- `density_particle`: calculate energetic-particle pressures from the PIC particles
- `e_field`: calculate the electric field using Ohm's law
- write_check or dissipation_analysis: output step number, energy evolution
- `write_snapsh`: output 2D data on a poloidal plane
- `write_movie`: output 3D data for movie (currently commented out)
- `harmonics`: decompose data to Fourier modes on magnetic flux coordinates and output
- `write_data`: write all the data necessary for job restart
- `order_particle`: reorder particles to improve computational performance
- `satellite`: finite Larmor radius effects for flag_FLR=.TRUE.
- `push_particle`: advance energetic particles using the drift-kinetic equations of motion
- `bcptcl`: boundary condition of energetic particles
- `mhd`: MHD equations and time integration
- `com_particle`: transfer PIC particle data to neighboring MPI domains
- `switch_classic`: for type_a=-5 with beam injection
- `mhd_lowpass`: filter of toroidal mode number within |n|<=lphi_n for MHD
- `mhd_smoothing`: apply a numerical smoothing filter to MHD data every `ksmth` steps
- `end_mpi`: finalize the MPI environment
