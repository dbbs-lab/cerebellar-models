[![Build and Test](https://github.com/dbbs-lab/cerebellar-models/actions/workflows/branch.yml/badge.svg?branch=master)](https://github.com/dbbs-lab/cerebellar-models/actions/workflows/branch.yml)
[![Documentation Status](https://readthedocs.org/projects/cerebellar-models/badge/?version=latest)](https://cerebellar-models.readthedocs.io/en/latest/?badge=latest)
[![Code style: black](https://img.shields.io/badge/code%20style-black-000000.svg)](https://github.com/psf/black)
[![codecov](https://codecov.io/gh/dbbs-lab/cerebellar-models/graph/badge.svg?token=KBEE3D83YQ)](https://codecov.io/gh/dbbs-lab/cerebellar-models)

# DBBS Cerebellar models: Models of the cerebellum, using the BSB.
This repository provides the code, configuration and morphology data to reconstruct and simulate 
cerebellar cortex circuits using the [Brain Scaffold Builder](https://github.com/dbbs-lab/bsb) 
framework. These models are based on the iterative work of the [Department of Brain and Behavioral 
Sciences](https://dbbs.dip.unipv.it/en) (DBBS) of the university of Pavia. 

<h3>:closed_book: Read the documentation on  https://cerebellar-models.readthedocs.io/en/latest

## Installation
`cerebellar-models` is a package that contains implementation of connectivity or placement rules for BSB.
The `cerebellar-models` package requires Python 3.10+.

### Pre-requirements

BSB parallelizes the network reconstruction using MPI, and translates simulator instructions to 
the simulator backends with it as well, for effortless parallel simulation. 
To use MPI from Python the mpi4py package is required, which in turn needs a working MPI 
implementation installed in your environment.

On your local machine you can install OpenMPI:
```bash
sudo apt-get update && sudo apt-get install -y libopenmpi-dev openmpi-bin
```

Then, depending on the types of simulations, you want to perform you will need to install the 
simulator(s) of your interest. Please follow the instructions:
- For the [NEST](https://nest-simulator.readthedocs.io/en/stable/installation/index.html) simulator
- For the [NEURON](https://nrn.readthedocs.io/en/8.2.4/install/install.html) simulator

### Cerebellar-models installation

#### pip
Cerebellar-models can be installed from PyPI through `pip`:
```bash
pip install cerebellar-models
```

To include simulation support for NEST and/or NEURON, or the mean-field model pipeline:

```bash
    pip install cerebellar-models[nest]    # For NEST
    pip install cerebellar-models[neuron]  # For NEURON
    pip install cerebellar-models[mfm]     # For the mean-field model (cerebellar_models.MFM)
```

The `mfm` extra pulls the dependencies used by `cerebellar_models.MFM` / `MFM_pipeline`
(numpy&lt;2, scipy, pandas, pymoo, joblib, tqdm) for analytical-TF fitting, NSGA gain tuning
and master-equation simulation. Regenerating the *numerical* TFs from single-cell NEST runs
additionally needs the `nest` extra, so combine them: `pip install cerebellar-models[mfm,nest]`.

#### Developers
Developers best use pip's *editable* install. This creates a live link between the
installed package and the local git repository:

```bash
 git clone git@github.com:dbbs-lab/cerebellar-models
 cd cerebellar_models
 # do not forget to add the optional simulators supports / the mfm extra required.
 pip install -e .[nest]            # simulators
 pip install -e .[mfm]             # mean-field model pipeline
 pip install -e .[mfm,nest]        # both (e.g. to also regenerate numerical TFs)
```

## Contents

### Morphologies
Cerebellar cortex neuron morphology reconstructions used in our microcircuits are stored in the 
[morphologies](https://github.com/dbbs-lab/cerebellar-models/tree/master/configurations) folder. 
The folder contains also more information about each file.

### BSB configuration files for cerebellar cortex circuits
In this repository, the BSB configurations are stored in the 
[configurations](https://github.com/dbbs-lab/cerebellar-models/tree/master/configurations) folder. 
Sub-folders within `configurations` corresponds to different species reconstructions. Each specie 
have its default configuration to reconstruct the models as well as `extensions` that can be added 
to override or extend the default one. This includes the different simulation' paradigms.

## Building a circuit

Depending on the circuit you wish to obtain and/or simulate, the process will vary.
This package provides a command-line interface to generate the BSB configuration 
of the canonical circuits developed by the DBBS based on a few choices.

Assuming you are in the `cerebellar-models` folder, run the following command in your terminal:
```bash
cerebellar-models configure
```
Once you filled the forms provided by the command within your terminal, your BSB configuration
should be ready to be compiled:

```bash
bsb compile circuit.yaml -v4 --clear
```
This command will produce the desired circuit of the cerebellar cortex and store it in
an `.hdf5` file. This process might take a while depending on your machine.

## Running a simulation
As for the previous paragraph the following command might vary depending on your reconstruction and 
simulation. 

Assuming you are in the `cerebellar-models` folder, and you want to run the simulation `simulation_name`, 
run the following command in your terminal:
```bash
bsb simulate cerebellum.hdf5 simulation_name -o output_file_name -v4
```

## Mean-field model (MFM) pipeline

Beyond the spiking (BSB/NEST) circuit, this repository builds a **mean-field model** of
the cerebellar cortex (GrC, GoC, MLI, PC populations) in the semi-analytical
transfer-function formalism of Zerlaut & Destexhe (AdEx/EGLIF; El Boustani–Destexhe
second-order master equation), following Lorenzi et al. (2026) [1]. The reusable machinery
lives in the package [`cerebellar_models.MFM`](cerebellar_models/MFM) (install the
dependencies with the `mfm` extra); the [`MFM_pipeline/`](MFM_pipeline) folder drives it as
**five** numbered, self-contained steps:

<p align="center">
  <img src="docs/images/mfm_pipeline_overview.png" alt="auto-MFM: automated derivation of the cerebellar mean-field model from a spiking network" width="92%">
</p>

| step | folder | what it does |
|------|--------|--------------|
| **1. SNN** | `1_snn_simulations/` | run the spiking network across mossy-fibre drives (prerequisite the rest of the pipeline *reads*). `run_snn_sims.py`, `control_json.py`. |
| **2. Numerical TF** | `2_numerical_TFs/` | measure each population's transfer function (output rate vs presynaptic rates) from isolated single-cell simulations; `MLI_TF.py` fuses basket + stellate. → `output_TFs/`. |
| **3. Analytical TF** | `3_analytical_TFs/` | fit the semi-analytical (Zerlaut–Destexhe EGLIF) TF to each numerical template (`fitting_*.py`). → `output_analytical_TFs/`. |
| **4. Gain tuning** | `4_tuning_MFM/` | tune the per-connection synaptic gains so the recurrent mean-field reproduces the SNN response curves. → `output_MFM_tuning/MFM_<mz>_tuned/`. |
| **5. Simulate & validate** | `5_simulate_MFM/` | run the tuned model under mossy protocols and validate it against the SNN (grid + Purkinje Z+/Z- figures). → `output_MFM_sims/`. |

### Usage example

```bash
# full construction (steps 2→5, both microzones), self-contained under MFM_pipeline/output/
python MFM_pipeline/run_mfm_construction_full.py
```

See the [MFM pipeline documentation](https://cerebellar-models.readthedocs.io/en/latest/mfm-pipeline.html)
for the folder-by-folder layout, the orchestrator and path conventions, and the methodology.

> [1] Lorenzi, R., De Grazia, M., Kingshott, C. G. W., Palesi, F., D'Angelo, E., &
> Casellato, C. (2026). Automated derivation of mean field models from spiking neural
> networks for the simulation of brain dynamics. *Neural Networks*, 109872.

## Acknowledgements
This research has received funding from the European Union’s Horizon 2020 Framework
Program for Research and Innovation under the Specific Grant Agreement No. 945539
(Human Brain Project SGA3) and Specific Grant Agreement No. 785907 (Human Brain
Project SGA2) and from Centro Fermi project “Local Neuronal Microcircuits” to ED.
The project is also receiving funding from the Virtual Brain Twin Project under the 
European Union's Research and Innovation Program Horizon Europe under grant agreement
No 101137289.

We acknowledge the use of EBRAINS platform and Fenix Infrastructure resources, which are
partially funded from the European Union’s Horizon 2020 research and innovation
programme under the Specific Grant Agreement No. 101147319 (EBRAINS 2.0 Project) and 
through the ICEI project under the grant agreement No. 800858 respectively.
