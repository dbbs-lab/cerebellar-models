Mean-field model (MFM) pipeline
===============================

Beyond the spiking (BSB/NEST) circuit, this repository builds a **mean-field model** of the
cerebellar cortex (GrC, GoC, MLI, PC populations) in the semi-analytical transfer-function
formalism of Zerlaut & Destexhe (AdEx/EGLIF; El Boustani–Destexhe second-order master
equation). The reusable machinery lives in the package :mod:`cerebellar_models.MFM`; the
``MFM_pipeline/`` folder drives it as five numbered, self-contained steps. The multi-layer
cerebellar mean-field it builds on is introduced in Lorenzi *et al.* (2023) [Lorenzi2023]_,
and its automated derivation from the spiking network in Lorenzi *et al.* (2026) [Lorenzi2026]_.

Install the dependencies with the ``mfm`` extra (add ``nest`` as well to regenerate the
numerical TFs from single-cell NEST runs)::

    pip install -e .[mfm]
    pip install -e .[mfm,nest]

The five steps
--------------

.. list-table::
   :header-rows: 1
   :widths: 10 24 66

   * - step
     - folder
     - what it does
   * - **1. SNN**
     - ``1_snn_simulations/``
     - Run the spiking network across a sweep of mossy-fibre drives (prerequisite: the rest
       of the pipeline *reads* these recordings). ``run_snn_sims.py``, ``control_json.py``.
   * - **2. Numerical TF**
     - ``2_numerical_TFs/``
     - Measure each population's transfer function (output rate vs presynaptic rates) from
       isolated single-cell simulations. One script per cell; ``MLI_TF.py`` fuses basket +
       stellate. → ``output_TFs/``.
   * - **3. Analytical TF**
     - ``3_analytical_TFs/``
     - Fit the semi-analytical (Zerlaut–Destexhe EGLIF) TF to each numerical template
       (``fitting_*.py``): fluctuation moments μ_V, σ_V, τ_V plus a threshold polynomial
       (per-cell ``POLY_ORDER``). → ``output_analytical_TFs/``.
   * - **4. Gain tuning**
     - ``4_tuning_MFM/``
     - Tune the per-connection synaptic gains so the recurrent mean-field reproduces the SNN
       response curves. → ``output_MFM_tuning/MFM_<mz>_tuned/``.
   * - **5. Simulate & validate**
     - ``5_simulate_MFM/``
     - Run the tuned model under mossy protocols and validate it against the SNN (see
       `Usage example`_). → ``output_MFM_sims/``.

Usage example
-------------

Run the whole construction (steps 2→5, for both microzones) with the orchestrator; outputs
are written under ``MFM_pipeline/output/`` so a full run is self-contained::

    python MFM_pipeline/run_mfm_construction_full.py

Each numbered folder is also runnable on its own. For instance, once the model is tuned, run
the dynamic SNN validation and (re)plot the paper figures::

    # three protocols (poisson 4 Hz, sinusoidal 10 Hz, poisson 50 Hz) in SNN + MFM
    mpirun -n 8 python MFM_pipeline/5_simulate_MFM/run_validation_protocol.py --microzone Z-

    # combined 3-protocol grid, and the Purkinje Z+/Z- comparison (read the SNN back)
    python MFM_pipeline/5_simulate_MFM/plot_validation_grid.py --microzone Z-
    python MFM_pipeline/5_simulate_MFM/plot_pc_comparison.py

    # standalone free-running example (2nd order, tuned gains, 40 Hz Poisson drive)
    python MFM_pipeline/5_simulate_MFM/simulate_mfm.py

See also
--------

- API reference: :doc:`cerebellar_models/cerebellar_models.MFM`
- The ``MFM_pipeline/README.md`` in the repository for the step-by-step folder layout,
  the shared-path ``config.json`` and the output/env-var conventions.

References
----------

.. [Lorenzi2026] Lorenzi, R., De Grazia, M., Kingshott, C. G. W., Palesi, F., D'Angelo, E.,
   & Casellato, C. (2026). Automated derivation of mean field models from spiking neural
   networks for the simulation of brain dynamics. *Neural Networks*, 109872.

.. [Lorenzi2023] Lorenzi, R. M., Geminiani, A., Zerlaut, Y., De Grazia, M., Destexhe, A.,
   Gandini Wheeler-Kingshott, C. A., ... & D'Angelo, E. (2023). A multi-layer mean-field
   model of the cerebellum embedding microstructure and population-specific dynamics.
   *PLOS Computational Biology*, 19(9), e1011434.
