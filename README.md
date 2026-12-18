# PANum
Package and simulation related to the project "Physics Adapted Numerical methods for two-phase flow".


# Installation
The recommended setup is the conda environment in `environment.yml`. It installs
FEniCSx (DOLFINx 0.10.x), MPI, the visualization and development tools, and
PANum itself as an editable install:

```bash
conda env create -f environment.yml
conda activate panum-env
```

After changing `environment.yml`, update the environment with:

```bash
conda env update -f environment.yml --prune
```

The environment also sets `FI_PROVIDER=tcp` and `MPICH_OFI_STARTUP_CONNECT=0`,
which work around MPI/OFI finalization errors with MPICH on macOS. Do not use
this environment on an HPC cluster with a fast interconnect, as these settings
force MPI to communicate over TCP.

## Without conda
If you already have FEniCSx 0.10.x installed, install PANum into that
environment with:

```bash
pip install -e .
```

On macOS, set `FI_PROVIDER=tcp` and `MPICH_OFI_STARTUP_CONNECT=0` yourself
before running any scripts.

# Tests
```bash
python -m pytest
```

# Important
Remember to .gitignore all simulation files that you produce (or simply save them outside the repository)