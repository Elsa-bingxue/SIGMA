# Installing SIGMA 0.3.3

The PyPI distribution is **sigma-omics** and the import package is **sigma_spatial**.
Use Python 3.10 or later; Python 3.11 is the recommended release-test environment.

## New environment

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install --prefer-binary "sigma-omics==0.3.3"
python -m pip check
python -c "import sigma_spatial; print(sigma_spatial.__version__)"
```

On Windows use `.venv\Scripts\activate` instead of `source`. No GPU is required.
PyTorch and PyTorch Geometric are ordinary package dependencies. For GPU execution,
use the [official PyTorch installer](https://pytorch.org/get-started/locally/) to select
a compatible CUDA build, then install SIGMA. Do not mix packages from unrelated
Python environments.

## Upgrade

```bash
python -m pip install --upgrade --prefer-binary "sigma-omics==0.3.3"
python -m pip check
```

Restart active notebooks or Python sessions. Confirm which package is loaded:

```python
import sigma_spatial
print(sigma_spatial.__version__)
print(sigma_spatial.__file__)
from sigma_spatial import continuous_signed_distance, update_interface_coordinate
```

If an old checkout is loaded, remove its editable installation or use a new virtual
environment. A source checkout containing experimental branches is not identical
to the published wheel even if an old version string matches.

## Source distribution

Extract the 0.3.3 source archive and run these commands from its directory:

```bash
python -m pip install --prefer-binary -e ".[dev]"
python -m pytest
python -m build
python -m twine check dist/*
```

For non-interactive test runs, set `MPLBACKEND=Agg`. A clean pip environment avoids
the conflicting OpenMP runtimes observed in a mixed Conda environment.

## Coordinate migration

The model's default distance mode remains `legacy`. Use `distance_mode="continuous"`
when fitting a new model, or `update_interface_coordinate` for a saved probability
field. See `continuous_distance.md`. Updating distances does not recompute existing
rankings, profiles or clusters. Keep the old outputs for reproducibility.

`--prefer-binary` selects compatible prebuilt dependencies when available. This avoids
unnecessary Numba/LLVM compilation on Intel macOS. The initial unrestricted resolver
attempt on the release-test machine failed while compiling those dependencies; the
recommended command therefore uses this flag.
