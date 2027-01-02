# Python API

The command line (`cytodxrx inspect`, `discover`, `apply`) calls these functions.

## The four steps

```{eval-rst}
.. autofunction:: cytodxrx.experiment_file.read_experiment_file
.. autofunction:: cytodxrx.inspect_design.inspect_experiment
.. autofunction:: cytodxrx.discover.discover_corrections
.. autofunction:: cytodxrx.plan.correction_plan.read_correction_plan
.. autofunction:: cytodxrx.plan.apply.apply_correction_plan
.. autofunction:: cytodxrx.plan.apply.apply_correction_plan_to_parquet
```

## Inputs

```{eval-rst}
.. automodule:: cytodxrx.experiment_file
   :members:
   :exclude-members: read_experiment_file

.. automodule:: cytodxrx.design
   :members:

.. automodule:: cytodxrx.experiment
   :members:

.. automodule:: cytodxrx.plate
   :members:

.. automodule:: cytodxrx.profiles_io
   :members:

.. automodule:: cytodxrx.tables
   :members:
```

## Design: layouts, identifiability and placement

```{eval-rst}
.. automodule:: cytodxrx.plate_layout
   :members:

.. automodule:: cytodxrx.position_effect_identifiability
   :members:

.. automodule:: cytodxrx.compound_placement
   :members:

.. automodule:: cytodxrx.inspect_design
   :members:
   :exclude-members: inspect_experiment
```

## Corrections

```{eval-rst}
.. automodule:: cytodxrx.corrections.control_columns
   :members:

.. automodule:: cytodxrx.corrections.cell_count
   :members:

.. automodule:: cytodxrx.corrections.tilt
   :members:

.. automodule:: cytodxrx.correction
   :members:

.. automodule:: cytodxrx.correction_registry
   :members:

.. automodule:: cytodxrx.correction_pipeline
   :members:
```

## Plans, tables and apply

```{eval-rst}
.. automodule:: cytodxrx.discover
   :members:
   :exclude-members: discover_corrections

.. automodule:: cytodxrx.plan.correction_plan
   :members:
   :exclude-members: read_correction_plan

.. automodule:: cytodxrx.correction_table
   :members:

.. automodule:: cytodxrx.plan.apply
   :members:
   :exclude-members: apply_correction_plan, apply_correction_plan_to_parquet

.. automodule:: cytodxrx.report
   :members:

.. automodule:: cytodxrx.replicate_check
   :members:
```

## Statistics and utilities

```{eval-rst}
.. automodule:: cytodxrx.decision_rules
   :members:

.. automodule:: cytodxrx.position_map
   :members:

.. automodule:: cytodxrx.held_out_position
   :members:

.. automodule:: cytodxrx.permutation_tests
   :members:

.. automodule:: cytodxrx.plate_scaling
   :members:

.. automodule:: cytodxrx.group_statistics
   :members:

.. automodule:: cytodxrx.corrections.quantile_matching
   :members:

.. automodule:: cytodxrx.config_checks
   :members:

.. automodule:: cytodxrx.atomic_files
   :members:

.. automodule:: cytodxrx.exceptions
   :members:
```

## Command line

```{eval-rst}
.. automodule:: cytodxrx.cli
   :members:
```

## Simulation

```{eval-rst}
.. automodule:: cytodxrx.simulation
   :members:
```

## Calibration

```{eval-rst}
.. automodule:: cytodxrx.calibration
   :members:
```

## Design study

```{eval-rst}
.. automodule:: cytodxrx.design_study
   :members:
```

## Benchmark

```{eval-rst}
.. automodule:: cytodxrx.benchmark
   :members:
```
