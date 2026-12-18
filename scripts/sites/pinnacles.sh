# UC Merced Pinnacles cluster (detected from the SLURM cluster name).
# The build and all runs use the same compiler and MPI.
module purge
module load openmpi/4.1.8-gcc-11.5.0

# Defaults for "somafoam submit". Partitions: test (1 h), short (6 h),
# medium (1 day), long (3 days). Override with --partition and --time.
SLURM_PARTITION=short
SLURM_TIME=06:00:00
SLURM_CPUS=28

# Runs and tests on the BeeGFS project storage, which is not purged like
# /scratch and not limited like /data
SOMAFOAM_RUN_DIR=/mnt/borgstore/$USER/somafoam_runs
SOMAFOAM_SCRATCH=/mnt/borgstore/$USER/somafoam_tests

# PETSc for the optional linear solver libsomaPetsc (solver petsc;), the
# IBAMR install built with the same OpenMPI 4.1.8 and with hypre. It replaces
# a PETSC_DIR from the login shell, which may point at a PETSc without hypre;
# set SOMAFOAM_PETSC_DIR (and SOMAFOAM_PETSC_ARCH) to use another one.
if [ -n "$SOMAFOAM_PETSC_DIR" ]
then
    export PETSC_DIR="$SOMAFOAM_PETSC_DIR"
    export PETSC_ARCH="$SOMAFOAM_PETSC_ARCH"
elif [ -f /opt/unmanaged/ibamr/0.18.0/sfw/opt/packages/petsc-3.23.3/include/petscksp.h ]
then
    export PETSC_DIR=/opt/unmanaged/ibamr/0.18.0/sfw/opt/packages/petsc-3.23.3
    export PETSC_ARCH=
fi
