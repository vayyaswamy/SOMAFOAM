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

# PETSc for the optional linear solver libsomaPetsc (solver petsc;), built with the same OpenMPI 4.1.8 and hypre
if [ -z "$PETSC_DIR" ] && [ -f /opt/unmanaged/ibamr/0.18.0/sfw/opt/packages/petsc-3.23.3/include/petscksp.h ]
then
    export PETSC_DIR=/opt/unmanaged/ibamr/0.18.0/sfw/opt/packages/petsc-3.23.3
    export PETSC_ARCH=
fi
