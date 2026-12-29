# Python-MUMPS

Python bindings for the [MUMPS](http://mumps-solver.org/): a parallel sparse direct solver.

## Scope

This package targets MUMPS packaged by conda-forge using Cython bindings. It
aims to provide a full wrapper of the MUMPS sequential API. Its primary target
OS is Linux.

Next steps include:

- Support for Windows and OSX
- Support for distributed (MPI) MUMPS

## Installation

`python-mumps` works with Python 3.12 and higher on Linux, Windows and Mac.

The recommended way to install `python-mumps` is using `mamba`/`conda`.

```bash
mamba install -c conda-forge python-mumps
```

`python-mumps` can be installed along with MUMPS by using spack
```
spack install py-python-mumps
```
Contrary to conda this allows to customize and build MUMPS and MPI along when building `python-mumps`.
This ensures that the installation is tailored to your machine with maximum performance.
However, this comes at the expense of a long, albeit automatic, installation.

`python-mumps` can also be installed from PyPI, however this is a more involved procedure
that requires separately installing the MUMPS library and a C compiler.

## Usage example

The following example shows how Python-MUMPS can be used to implement sparse diagonalization
with Scipy.

```python
import scipy.sparse.linalg as sla
from scipy.sparse import identity
import mumps


def sparse_diag(matrix, k, sigma, **kwargs):
    """Call sla.eigsh with mumps support.

    See scipy.sparse.linalg.eigsh for documentation.
    """
    class LuInv(sla.LinearOperator):
        def __init__(self, A):
            inst = mumps.Context()
            inst.analyze(A, ordering='pord')
            inst.factor(A)
            self.solve = inst.solve
            sla.LinearOperator.__init__(self, A.dtype, A.shape)

        def _matvec(self, x):
            return self.solve(x.astype(self.dtype))

    opinv = LuInv(matrix - sigma * identity(matrix.shape[0]))
    return sla.eigsh(matrix, k, sigma=sigma, OPinv=opinv, **kwargs)
```

## Low-level buffer ownership

Each low-level solver keeps its registered NumPy arrays alive until replacement
or solver destruction. Parameter views such as `solver.icntl` use one-based
indices. Accessing a view after the solver has been released raises
`ReferenceError`. This lets MPI ranks release their solvers together even
when one rank keeps a view.

Use contiguous, aligned arrays and writable output buffers. Keep the matrix
structure fixed between analysis and factorization. Do not resize registered
arrays, change their layout, or modify them while MUMPS runs. The wrapper
serializes individual calls and setters on one solver. Coordinate multi-step
operations on a shared context yourself.

With MPI, call `Context.set_matrix` and `Context.solve` on all ranks in the
same order. If rank zero fails to register the matrix or prepare a dense or
sparse right-hand side, every rank raises `ValueError` before entering MUMPS.

## Development

### Pixi

`python-mumps` recommends [pixi](https://pixi.sh/).

After installing pixi, use

```bash
pixi run test -v  # (Pytest arguments go after test)
```

This will also install the necessary dependencies.

### pre-commit

`python-mumps` uses [pre-commit](https://pre-commit.com/) to enforce code style. After installing it, run

```bash
pre-commit install
```

or if you want to use pre-commit provided by pixi, run

```bash
pixi run pre-commit install
```
