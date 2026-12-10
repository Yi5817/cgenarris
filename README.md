<h1 align="center">cgenarris</h1>

<p align="center">
<strong>Fast, MPI-parallel random structure generation for molecular crystals,<br>multi-component asymmetric units and 2D layers.</strong>
</p>

<p align="center">
<a href="https://github.com/Yi5817/cgenarris/actions/workflows/test.yml"><img src="https://github.com/Yi5817/cgenarris/actions/workflows/test.yml/badge.svg" alt="Tests"></a>
<img src="https://img.shields.io/badge/version-2.0.0-brightgreen.svg" alt="Version 2.0.0">
<a href="LICENSE"><img src="https://img.shields.io/badge/license-BSD--3--Clause-blue.svg" alt="License"></a>
<img src="https://img.shields.io/badge/C-gnu99-lightgrey.svg" alt="C gnu99">
<img src="https://img.shields.io/badge/MPI-parallel-orange.svg" alt="MPI">
<img src="https://img.shields.io/badge/Python-SWIG%20bindings-3776ab.svg" alt="Python bindings">
</p>

<p align="center">
<a href="#what-it-generates">What it generates</a> ·
<a href="#why-cgenarris">Why cgenarris</a> ·
<a href="#python-api">Python API</a> ·
<a href="#citation">Citation</a>
</p>

<p align="center">
<picture>
<source media="(prefers-color-scheme: dark)" srcset="assets/workflow-dark.gif">
<img src="assets/workflow.gif" width="760" alt="Animated walkthrough of one cgenarris generation attempt: read molecule, sample space group and cell, place on a Wyckoff position, apply symmetry, check vdW distances, write">
</picture>
</p>

---

Give **cgenarris** a molecule and a target volume, and it returns thousands of symmetry-distinct, physically sensible crystal packings. Give it several molecules, and it first packs them into random asymmetric units, the starting point for co-crystals, salts and solvates.

cgenarris is the structure-generation engine of [**Genarris**](https://github.com/Yi5817/Genarris), written in C for speed and parallel scaling. It builds the raw candidate pool for a crystal structure prediction (CSP) workflow in minutes rather than hours.

> [!NOTE]
> cgenarris is built to support [Genarris](https://github.com/Yi5817/Genarris), which includes it as a submodule and calls it through the Python API. For a complete CSP workflow (generation, rigid press, deduplication, energies, clustering), install Genarris.

## What it generates

| Mode | Input | Output |
|---|---|---|
| **Molecular crystals** | One molecule, `Z`, target cell volume | Random crystals in every compatible space group |
| **Asymmetric units** | Two or more molecules and a stoichiometry | Random multi-component clusters, ready to be packed into co-crystals, salts and solvates |
| **2D layers** | One molecule and the substrate lattice vectors | Random molecular monolayers in the compatible layer groups |

## Why cgenarris?

- **All 230 space groups, including special positions.** Molecules are placed on general *and* special Wyckoff positions whose site symmetry matches the molecule, so high-symmetry packings are not missed.
- **Multi-component crystals.** Two or more molecules are packed into random asymmetric units. A unit is kept only if its closest intermolecular contact lies in a chosen window of the van der Waals distance.
- **Layer groups for 2D materials.** Molecular monolayers are generated on a substrate by constraining the in-plane lattice to the substrate cell.
- **Physically meaningful filtering built in.** Every candidate is checked against a per-atom-pair van der Waals distance matrix, so you never post-process piles of overlapping structures.
- **Embarrassingly parallel.** Work is distributed across MPI ranks; throughput scales with the core count of your cluster.
- **Python API on a C engine.** Call the generators from Python through the `pygenarris_mpi` bindings, with NumPy arrays in and an mpi4py communicator for parallel runs.

## Python API

The SWIG bindings need SWIG, NumPy and mpi4py.

```bash
cd python
CC=mpicc python setup.py build_ext --inplace
```

```python
import pygenarris_mpi as pg

pg.mpi_generate_molecular_crystals_with_vdw_cutoff_matrix(...)  # molecular crystals
pg.generate_asymmetric_units(...)                               # asymmetric units
pg.mpi_generate_layer_with_vdw_cutoff_matrix(...)               # 2D layers
```

[`examples/asu/generate_asu_example.py`](examples/asu/generate_asu_example.py) is a runnable script that generates asymmetric units and reads them back as ASE `Atoms`:

```bash
cd examples/asu
mpirun -n 2 python generate_asu_example.py
```

<details>
<summary><strong>Repository layout</strong></summary>

```
include/cgenarris/   public headers (#include "cgenarris/crystal.h")
src/                 library sources and private headers
third_party/spglib/  vendored spglib
apps/                cgenarris_mpi.c, the control.in-driven executable
python/              SWIG bindings: pygenarris_mpi (setup.py) and rpack/ (rigid press)
tests/               ctest sources, pytest for the Python API, fixtures in tests/data/
examples/            runnable examples
```

</details>

## Citation

If cgenarris contributes to your research, please cite:

**Molecular crystals**

> Y. Yang, R. Tom, J. A. Wui, J. E. Moussa and N. Marom,
> Genarris 3.0: Generating Close-Packed Molecular Crystal Structures with Rigid Press,
> *J. Chem. Theory Comput*. **21**, 11318–11332 (2025).

> R. Tom, T. Rose, I. Bier, H. O'Brien, Á. Vázquez-Mayagoitia and N. Marom,
> *Genarris 2.0: A random structure generator for molecular crystals*,
> *Comput. Phys. Commun*. **250**, 107170 (2020).

**Layer groups and organic/inorganic interfaces**

> H. Ni, K. Larkin, W. Wen, S. Moayedpour, R. Tom, I. Bier, D. Dardzinski and N. Marom,
> Structure Prediction of Organic/Inorganic Interfaces with Genarris,
> *J. Chem. Theory Comput*. **22**, 4835–4853 (2026).

<details>
<summary>BibTeX</summary>

```bibtex
@article{genarris3,
  title   = {Genarris 3.0: Generating Close-Packed Molecular Crystal Structures with Rigid Press},
  author  = {Yang, Yi and Tom, Rithwik and Wui, Jose A. and Moussa, Jonathan E. and Marom, Noa},
  journal = {J. Chem. Theory Comput.},
  volume  = {21},
  number  = {21},
  pages   = {11318--11332},
  year    = {2025}
}

@article{genarris_interfaces,
  title   = {Structure Prediction of Organic/Inorganic Interfaces with Genarris},
  author  = {Ni, Haoran and Larkin, Kevin and Wen, Wen and Moayedpour, Saeed
             and Tom, Rithwik and Bier, Imanuel and Dardzinski, Derek and Marom, Noa},
  journal = {J. Chem. Theory Comput.},
  volume  = {22},
  number  = {9},
  pages   = {4835--4853},
  year    = {2026}
}

@article{genarris2,
  title   = {Genarris 2.0: A random structure generator for molecular crystals},
  author  = {Tom, Rithwik and Rose, Timothy and Bier, Imanuel and O'Brien, Harriet
             and V{\'a}zquez-Mayagoitia, {\'A}lvaro and Marom, Noa},
  journal = {Comput. Phys. Commun.},
  volume  = {250},
  pages   = {107170},
  year    = {2020}
}
```

</details>

## Contributors

| Name | Contribution | GitHub |
|------|-------------|--------|
| Rithwik Tom | Original author | [@ritwit](https://github.com/ritwit) |
| Yi Yang | Developer | [@Yi5817](https://github.com/Yi5817) |
| Haoran Ni | Layer group generator | [@haoran-ni](https://github.com/haoran-ni) |

Bug reports and pull requests are welcome. Open an [issue](https://github.com/Yi5817/cgenarris/issues) to get started.

## License

cgenarris is available under the [BSD-3-Clause License](LICENSE).
