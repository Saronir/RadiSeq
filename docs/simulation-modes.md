# Explicit simulation modes and SDD-free WGS

Development update — 2026-12-19. This is an incremental change on top of the native SDD/edit-map and INDUCE-seq integration. It does not replace the underlying sequencing or mutation engines.

## Quick start

```sh
make -j8
export RADISEQ_DATA_DIR="$PWD/radiSeqData"
cp examples/modes/mutagen-wgs.txt my-run.txt
# Edit the reference and output paths, cell count, coverage and mutation rates.
./RadiSeq my-run.txt
```

Use an unused output directory for each run. An existing `output/temp` directory is rejected rather than reused and removed. Each run uses a unique staging directory and an exclusive lock; existing outputs are protected from overwrite. See [release safety](release-safety.md). Paths in parameter files are resolved relative to the working directory. Reference inputs for WGS must be uncompressed `.fa` files; unpack `.fa.gz` first. Example rates and coverage are illustrative, not recommendations for a particular radiation dose.

## Protocol/model matrix

| Protocol | SDD damage | MutaGen | Meaning |
|---|---|---|---|
| WGS | False | False | Undamaged control |
| WGS | True | False | WGS with SDD strand breaks and base damage |
| WGS | False | True | WGS with generated or replayed mutations |
| INDUCE | True | False | Sequencing of captured DSB ends |
| INDUCE | True | False | With `generate_reads=False`: capture/DSB analysis only |
| WGS | True | True | Unsupported, rejected |
| INDUCE | False | Either | Unsupported, rejected |
| INDUCE | True | True | Unsupported, rejected |

All example files are in [`examples/modes`](../examples/modes/). `single_or_bulk_sequencing`, `do_paired_end_sequencing`, read error profiles, coverage, worker configuration and compression controls remain as before for WGS. INDUCE is single-end, uses its own fragment and retention distributions, and does not use the WGS coverage target. `mutation_edit_maps` and `sdd_edit_maps` remain internal representation toggles, not biological activation flags.

## Standalone chromosome organization

For a new run without an SDD, specify `genome_ploidy` explicitly. The FASTA is scanned for record identities and lengths before building the template. No dummy SDD is generated. Record order matters; the program does not infer chromosome identity or sex from names, reorder records, or remove alternate contigs. Supply only the desired reference sequences.

| Setting | Values | Default |
|---|---|---|
| `genome_ploidy` | `haploid`, `diploid` | Required without SDD |
| `chromosome_order` | `paired`, `grouped` | `paired` |
| `unpaired_chromosomes` | Number of final FASTA records included once in a diploid layout | 0 |
| `number_chromo` | Optional check of total chromosome copies | inferred if omitted or 0 |

Examples for FASTA records A, B, X, Y:

- Haploid (`unpaired_chromosomes=0`): A, B, X, Y.
- Diploid paired (`unpaired_chromosomes=2`): A, A, B, B, X, Y.
- Diploid grouped (`unpaired_chromosomes=2`): A, B, A, B, X, Y.
- Fully paired diploid (`unpaired_chromosomes=0`): A, A, B, B, X, X, Y, Y (paired order).

For canonical human XY GRCh38 input, supply exactly chr1–22, X, Y in that order, with `genome_ploidy=diploid`, `unpaired_chromosomes=2`, and either diploid order. The total is 46 chromosome copies. For XX, supply chr1–22 and X (no Y), using `unpaired_chromosomes=0` to duplicate every record. This is a duplicated-reference model: distinct haplotype sequences, arbitrary per-contig copy numbers, and automatic reference assembly identity detection are not added in this release. Internal chromosome labels retain the existing numbered/copy naming convention, including the legacy `chrXY_` labels for singleton records. The same FASTA ordering, copy layout and reference sequence must be used for replay; the JSON is not yet checksum-bound to the reference.

SDD-based runs retain chromosome layout inference from the SDD header. Do not supply standalone layout parameters alongside an SDD. Legacy WGS SDD genome-length tolerance is now calculated in floating point; a previously accepted mismatch may correctly be rejected. Equal lengths no longer produce a misleading warning. The tolerance remains a whole-genome check, not an assembly identity check. Existing per-chromosome SDD safeguards are unchanged.

## Migration and validation rules

New mode switches are deliberately commented out in the bundled default file; they do not override old user configurations. Explicit protocol selection supersedes the bundled legacy `induce_seq=False` default. If both `sequencing_protocol` and `induce_seq` are given in the user file, they must agree. `INDUCE-seq` is accepted as an alias of `INDUCE`; values and new booleans are case insensitive. The INDUCE parameter overlay may configure model settings but cannot set the new mode/layout switches or disable the protocol.

If a switch is omitted, it is inferred from the effective legacy settings: `induce_seq` for protocol, supplied SDD exposures for damage, and positive mutation rates or a JSON path for MutaGen. A zero-exposure SDD can still supply the chromosome layout for a legacy control or mutation simulation. Explicit `enable_sdd_damage=True` requires at least one SDD exposure. Explicit `enable_sdd_damage=False` requires omitting `sddFilePath` (or setting it to `none` or `""`), using the independent FASTA layout, and disabling SDD merging and dose adjustment. Explicit `enable_mutagen=False` requires clearing mutation frequencies, replay path and mutated-cell count. To activate MutaGen, provide positive indel or SV mean or a replay path, and a valid mutated-cell count within the sample. A replay JSON describes one cell: use `number_of_cells_to_mutate=1`; explicit replay also requires both generation rates zero. Legacy rate+replay settings retain the replay behavior. An INDUCE run cannot have MutaGen or a nonzero mutated-cell count. WGS cannot use `generate_reads=False`; `compress_output=False` is supported in both sequencing protocols.

These checks intentionally reject ambiguous combinations that previously could silently select SDD-damaged cells instead of mutated cells. A legacy MutaGen run with a real damage SDD is therefore **not** silently accepted. The two models need an agreed biological ordering and coordinate transform before composition is supported. The program prints resolved protocol, active models, mode origin, layout source, chromosome count and mapping at startup and in `Run_summary_report.txt` when enabled.

## WGS population sampling correction

The WGS driver now samples distinct biological cell IDs without replacement, even when undamaged cells share one template. The first `min(number of SDD exposures, sample population size)` IDs represent damaged cells; the remainder are undamaged in SDD WGS. Previously the damaged population was capped at the requested sequencing count before sampling, making some available damaged cells inaccessible. Now only selected damaged genomes are built, in exposure order, with sparse per-cell weight storage. In MutaGen WGS, the first `number_of_cells_to_mutate` IDs represent mutated cells; other cells share the reference template. Output order follows the selected ID order, and the run summary reports the selected IDs. Mixed damaged/control populations and multi-cell controls may have different fixed-seed outputs than older builds because the sampling logic is corrected. INDUCE still processes the first eligible SDD exposures up to the requested count, rather than adopting WGS population sampling. No changes to its capture probabilities or DSB model are intended.

## Validation and review

```sh
make test
make integration-modes
make integration-replay
make integration-induce
make integration-simulation
```

The new `integration-modes` suite uses miniature synthetic references to exercise: identical FASTQs for explicit XY controls and legacy dummy-SDD controls; identical MutaGen generation metadata and FASTQ plus saved JSON replay; grouped chromosome ordering; haploid and fully paired diploid including one chromosome; unique cell IDs and selecting from all SDD exposures; new INDUCE protocol without the old alias and coordinate-only execution; contradictory configurations; and floating-point genome-length tolerance. It tests synthetic data, not biological accuracy on GRCh38. The existing replay/INDUCE suites remain applicable. No new external bioinformatics tool dependency is introduced.

Manual review: `source/parameter_handler.cpp` (`resolve_protocol`, `resolve_models`, `finalize_simulation_mode`); `source/sddfile_handler.cpp` (`initialize_reference_layout`); `source/fastafile_handler.cpp` (generalized singleton count and grouped copy order); `source/radiSeqSimulator.cpp` (mode dispatch, length validation and population sampling); `source/fileio.cpp` and `source/induce_seq.cpp` (summary); `tests/integration/test_simulation_modes.py` (positive and negative cases). The subsequent [release safety update](release-safety.md) adds transactional output, cache/reference identity and per-chromosome validation. Full sanitizer coverage and scientific validation of combined models remain release gates. Use a fresh output directory. Do not merge without checking upstream integration and rerunning tests on the actual branch.
