# LAICS Demes audit for the Kapopoulou validation

Status: **full simulation is gated**. The empirical DGN pipeline can proceed,
but the current LAICS executable must not yet be described as implementing the
published Zambia--West Africa demography faithfully.

Run the reproducible, non-simulation audit with:

```bash
python3 tools/audit_demes_parser.py
python3 -m unittest -v tests/test_demes_parser_audit.py
```

## Confirmed contracts

- Exact sampling is supported. With `RandomSample: 0`, each population value is
  parsed as `<standard> <inverted>`. Thus the empirical design is `pop0: "20
  20"` for Zambia and `pop1: "11 10"` for pooled West Africa. These counts do
  not set `InversionFrequency`.
- The SMC spatial range has an exclusive right endpoint. The inclusive dm3
  interval `3R:12,257,931-20,569,732` converts to the 0-based half-open genomic
  slice `[12,257,930, 20,569,732)` and the LAICS relative range
  `InversionRange: "0 8311802"`.

## Blocking discrepancies

1. **Exponential sizes are not implemented.** `epoch_start_size()` returns
   `epoch.start_size`; the parser never reads `epoch.end_size` or
   `size_function`. Its demographic schedule contains only discrete events at
   positive epoch end times, and C++ `demoChange()` applies step changes. The
   audit executes the exact current functions on an exponential
   `100 -> 1000` fixture: LAICS passes present size `100` and emits no
   demographic event (`0 0 0`). A valid Demes YAML therefore does not imply
   LAICS simulated Demes exponential growth.

2. **Small migration rates are rounded away.** Migration matrices are rounded
   to five decimal places before the active and arrangement-adjusted schedules
   are derived. Python's current behavior maps `1e-6` and `2e-6` to zero and
   maps `6e-6` to `1e-5`. This directly affects the scale reported for the
   Kapopoulou model.

3. **Backward migration receives an additional context-size ratio.** The ARG
   path multiplies the Demes matrix entry by the source/destination arrangement
   context-size ratio (`q1/q2`); the SMC path precomputes the same adjustment.
   Demes migration rates already specify backward parental-source
   probabilities for the documented row/column convention. The extra ratio
   changes the demographic model and needs a derivation and a targeted test
   before use.

4. **Population-size ploidy needs resolution.** Legacy LAICS input documents
   its population sizes as summing to `2N`, while coalescence uses
   `frequency * population_size` as the chromosome-context size. Kapopoulou's
   inferred `Ne` values are diploid effective individuals. Passing them
   verbatim may cause a factor-of-two mismatch; this must be decided and tested,
   not silently assumed.

5. **The model file is absent.** The handoff names
   `demes_dmel_kapopoulou2018.yaml`, but that file was not supplied alongside
   the handoff and manifest. Consequently, exact numeric values, asymmetric
   migration direction, epoch boundaries, and the translation against the
   paper cannot yet be audited end to end.

6. **Arrangement metadata in tree output needs checking downstream.** Sample
   construction is deterministic (population then standard/inverted), but the
   current tree-sequence node writer does not preserve the chromosome's
   inversion field as self-describing metadata. Downstream statistics must
   assert the expected node ID slices or the writer should be extended before
   production simulations.

## Required resolution before full runs

- Obtain and version the provisional Kapopoulou Demes YAML and its provenance.
- Implement continuous exponential size evaluation, or document and validate a
  deliberately discretized approximation with an accuracy tolerance.
- Preserve migration rates without five-decimal rounding and validate both
  directions against the published parameterization.
- Resolve whether the extra context-size migration conversion is part of the
  intended LAICS inversion model or double-adjusts Demes rates.
- Resolve the `Ne` versus gene-copy size convention and add a coalescence-time
  regression test.
- Supply cited/provisional inversion frequency, age, recombination, gene
  conversion, and seed values independently of sample counts.

Until these are addressed, simulation output may be useful for software
diagnostics but not as a faithful Kapopoulou-model comparison.
