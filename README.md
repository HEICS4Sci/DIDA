# DIDAF Artifact (A1)

This repository provides the implementation of the **DIDA** framework for large-scale ensemble data assimilation and forecasting.

## 📌 Overview
The codebase includes the following core components:

* **DA/NN**: Optimized FengWu inference engine (C and Fortran interfaces).
* **DA/LETKF, EnDNN**: LETKF solver and the main data assimilation pipeline.
* **LIB/GTC**: Multi-stage communication library for high-performance scaling.
* **DA/perlin**: Online ensemble generation via Perlin perturbations.

---

## 💻 Platform Support
The build and runtime environment are configured via the `sourceme` script, which sets up MPI compilers along with required BLAS/LAPACK and oneDNN dependencies.


### Precision Configuration
Floating-point precision can be toggled in `prec_config.inc`. Supported options:
* `real(4)` (**Default**): Single precision.
* `real(8)`: Double precision.

---

## 🛠 Installation

Follow these steps to build the system:

```bash
# Clone the repository
git clone https://github.com/Sandglass-vic/DIDA
cd DIDA

# Environment setup
source sourceme

# Compile the project
sh compile.sh
```
The executable `dida.exe` will be generated in the `build/` directory.

---

## 📊 Datasets
The workflow requires the following data (totaling approx. 28 GB):

1.  **Compressed Initial Seeds & Observations**: ~15 GB.
2.  **FengWu Model Parameters**: ~3 GB.

> The download link is provided in the Zenodo dataset: [DIDAF inputs and FengWu model](https://doi.org/10.5281/zenodo.19710983).

---

## ⚙️ Configuration
Execution is controlled via **Fortran Namelists**. You must configure the following paths in your input file:

| Parameter | Description |
| :--- | :--- |
| `init_root_path` | Directory containing initial seed states. |
| `obs_root_path` | Directory containing observational data. |
| `cfengwu_data_path` | Directory containing FengWu model parameters. |

Example configurations can be found in `test/namelists/`.

---

## 🚀 Execution
To launch a simulation:

```bash
source sourceme
cd test
sh run.sh
```

**Example Scenario:**
A 16-member case can be configured using `L1-25km-cfengwu-gtc-x86.input`. The `run.sh` script will:
1.  Parse the required **LETKF** and **FengWu** process counts from the namelist.
2.  Automatically submit the job to the system scheduler (e.g., Slurm).

---

## 📁 Output & Post-processing

### Outputs
Results are written to the configured output directory and include:
* `ambfield_*.nc`: Analysis mean fields.
* `axbfield_*.nc`: Ensemble spread fields.
* `timing.*` & `dida.summary`: Performance logs and execution breakdown.

### Post-processing
To calculate RMSE, use the provided Python script:
```bash
# Path: anal/vv/run.py
# Note: Ensure the "workdir" path in the main function is set to your output directory.
python anal/vv/run.py
```

---

## ⚠️ Notes
* **System Access**: The full experimental environment (**LineShine system**) is not publicly accessible.
* **HPC Requirements**: While the repository provides the complete implementation, performing large-scale runs (e.g., 10,240 members) requires access to a high-end HPC cluster.