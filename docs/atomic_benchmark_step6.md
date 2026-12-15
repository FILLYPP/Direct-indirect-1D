# Atomic benchmark update 06: pipeline orchestration

Run from the repository root with the project's Python environment activated.

## Reprocess existing results (no PySCF execution)

```powershell
python benchmarks/atoms/run_benchmark.py analyze --input benchmarks/atoms/outputs/scf/pilot_cbs_h/energies.csv --analysis-name pipeline_v1
```

The pipeline snapshots the input and its metadata, runs the CBS screening (update 4.1), computes matched finite-basis and provisional CBS ionization energies, then produces the experimental benchmark. Each stage uses the same Python interpreter as the orchestrator. Results are written to `analyses/pipeline_v1/` beside the original input. No existing results are overwritten.

## New calculation (lightweight smoke test)

```powershell
python benchmarks/atoms/run_benchmark.py run --run-name pipeline_h --analysis-name v1 --atoms H --bases cc-pVDZ --methods UHF --guesses 1e --threads 2
```

All SCF options are forwarded to `calculate.py`. See `python benchmarks/atoms/calculate.py --help`. A run name and analysis name are mandatory. To resume an interrupted SCF run, repeat the exact command with `--resume`; settings, source code and library versions must match its original configuration. Failed finalized SCF cases are retained and not retried automatically. A nonzero SCF exit prevents automatic postprocessing. To inspect a finalized run containing failed cases, use `analyze` explicitly. A failed or interrupted analysis can be rerun under a new analysis name, without rerunning SCF.

## Outputs

- `source/`: snapshot of energies and source metadata.
- `cbs/`: fits, screening decisions and provenance.
- `ionization/`: matched finite-basis and CBS ionization data.
- `benchmark/`: metrics, coverage, matched CBS metrics, plots and provenance.
- `pipeline.json`: stage status, timestamps, input and script hashes, output artifact hashes, and case inventory summary.

Checkpoint-enabled inputs are read under the run lock. For legacy inputs, stop any writer before analysis. If the source metadata specifies atoms, bases and methods, the pipeline rejects incomplete case inventories. Without that metadata the expected inventory is unknown; reported coverage only describes the provided rows. Successful orchestration does not establish SCF stability, basis convergence or physical accuracy. CBS remains provisional; see updates 04 and 05. S/Ar grid tests and broad physical validation remain pending.

## Tests

`python -m unittest discover -s tests -v`

Seven new tests cover the real postprocessing pipeline using recorded hydrogen energies, input preservation and no overwrites, empty and incomplete sources, invalid names, failure propagation and resume argument forwarding. The actual SCF-to-analysis run must also be smoke-tested in an environment with PySCF.
