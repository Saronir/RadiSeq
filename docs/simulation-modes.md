# Choosing a simulation and its inputs

[Build and first run](../README.md) · [Output safety and replay](release-safety.md)

Put one `name = value` assignment per line. A `#` starts a comment. Names are
case-sensitive. Paths are relative to the working directory, including paths in an
INDUCE overlay. Keep the [bundled defaults](../radiSeqData/NGSDefaultParameters.txt)
unchanged and override only the settings your run needs.

## Choose a protocol and model

| Template | `sequencing_protocol` | `enable_sdd_damage` | `enable_mutagen` |
| --- | --- | --- | --- |
| [Control](../examples/modes/control-wgs.txt) | WGS | False | False |
| [SDD damage](../examples/modes/sdd-wgs.txt) | WGS | True | False |
| [Generate mutations](../examples/modes/mutagen-wgs.txt) | WGS | False | True |
| [Replay mutations](../examples/modes/mutagen-replay.txt) | WGS | False | True |
| [INDUCE reads](../examples/modes/induce-seq.txt) | INDUCE | True | False |
| [INDUCE truth only](../examples/modes/induce-truth-only.txt) | INDUCE | True | False |

Use all three switches in new files. Existing files can omit them. RadiSeq infers the
protocol from `induce_seq`, damage from populated SDD exposures, and mutations from
positive frequencies or `input_mutations_path`. An explicit protocol must agree with
an explicitly supplied `induce_seq`. A zero-exposure SDD may still define the layout
in legacy controls or mutation runs. Explicit SDD damage requires a populated SDD.

SDD damage and MutaGen cannot run together. When disabling MutaGen, clear the mutation
frequencies, mutated cell count and replay path. When disabling SDD explicitly, omit
`sddFilePath` and turn off merging and dose adjustment.

## Reference and population

Set `reference_genome_FASTAfile` to the uncompressed `.fa` file for your model. The value
`default` looks for `Human_reference_genome.fa` in `radiSeqData/`. Supply this file yourself
if you choose that option. Use unique record identifiers and the intended record order.

**Without SDD**, specify `genome_ploidy`. Every FASTA record is used. Diploid mode
duplicates each source sequence except the final `unpaired_chromosomes` records, which
appear once. It does not infer sex, remove alternate contigs or infer distinct haplotypes.

| Input records A, B, X, Y | `chromosome_order` | `unpaired_chromosomes` | Resulting copies |
| --- | --- | ---: | --- |
| `haploid` | paired | 0 | A, B, X, Y |
| `diploid` | paired | 2 | A, A, B, B, X, Y |
| `diploid` | grouped | 2 | A, B, A, B, X, Y |
| `diploid` | paired | 0 | A, A, B, B, X, X, Y, Y |

The defaults are `paired` and `0`. For the human XY templates, provide records 1–22,
X and Y in that order with two singleton records. For XX, provide 1–22 and X with zero
singletons. `number_chromo` is an optional check on the resolved copy count.

**With SDD**, omit these standalone layout settings. RadiSeq infers chromosome order
from the SDD sizes. Choose `sdd_reference_length_policy = exact` when lengths match.
The default `tolerance` applies `acceptable_difference_in_seq_length_percent` (10) to
each chromosome. See [reference checks](release-safety.md#reference-checks).

`number_of_cells_in_sample` sets the population size. WGS samples
`number_of_cells_to_sequence` distinct biological IDs without replacement.
The first IDs correspond to available SDD exposures or to the requested mutated cells.
Other IDs use the undamaged template. To sequence every affected cell in a sample, request
the whole population. The manifest records the selected IDs in output order.

## Whole-genome sequencing

Use `single_or_bulk_sequencing = Single` for separate cell files or `Bulk` for pooled reads.
`total_read_coverage` accepts fractional values and applies to the entire run. For four
single cells at 0.1× nominal coverage each, request 0.4. The target uses the modeled genome
length with chromosome copies. Integer rounding and complete pairs affect the final count.
Aligned depth on a haploid reference can differ from this target.

| Setting | Default | Use |
| --- | --- | --- |
| `do_paired_end_sequencing` | True | Set False to emit R1 only |
| `coverage_distribution` | Uniform | Single-cell WGS also supports MDA |
| `degree_of_GC_bias` | 0 | Set a positive slope to favor bins near the reference GC fraction |
| `bin_size_for_GC_bias_estimation` | 10000 | Bases per GC bin |
| `fraction_of_other_oriented_read_pairs` | 0 | Fraction outside the usual inward orientation |
| `read_artifacts_rate` | 0 | Read artifact probability |
| `read1_insertion_error_rate`, `read1_deletion_error_rate` | 0.00002, 0.00011 | R1 indel probabilities |
| `read2_insertion_error_rate`, `read2_deletion_error_rate` | 0.00009, 0.00023 | R2 indel probabilities |

The legacy parameters `maximum_errors_in_reads` and `max_fraction_unknown_bases_in_reads`
are still parsed. The current read generator does not filter reads by either cutoff.

Paired WGS uses a beta distribution with `min_DNA_fragment_length` (200 bp),
`mode_DNA_fragment_length` (400 bp), `max_DNA_fragment_length` (800 bp) and
`beta_of_beta_distribution` (4.5). The mode must lie strictly between the bounds.
You can supply `fragment_size_distribution_path` instead, using the
[bundled example](../radiSeqData/FragmentSizeDist_bulkCell.txt) for its two-column format.

[View the WGS overview](../figures/radiSeq%20Simulator.svg) or
[compare fragment distribution shapes](../figures/Beta_distributions.png).

### Sequencer profiles

`illumina_sequencer` defaults to HiSeqX. Maximum read lengths are 100 bp for HiSeq1000
and HiSeq2000, 125 bp for HiSeq2500_v125, 150 bp for HiSeq2500_v150 and HiSeqX,
and 151 bp for NovaSeq6000. `read_length = 0` selects the built-in maximum.
Larger requests are capped with a warning.

For `illumina_sequencer = Custom`, provide a positive read length covered by every
profile, `custom_read1_quality_profile_path` and, for paired reads,
`custom_read2_quality_profile_path`. To build profiles from existing compressed reads,
run the profiler once per mate, using a new output filename.

```sh
./RadiSeqProfiler -f reads_R1.fastq.gz -o profile_R1.txt
./RadiSeqProfiler -f reads_R2.fastq.gz -o profile_R2.txt
```

### SDD inputs

Set `sddFilePath` to one SDD or a comma-separated list. Set
`merge_damages_from_multiple_particles = True` and `number_of_particles_to_merge` to
the number of files to combine corresponding exposures. Files must agree on chromosome
layout. The shortest exposure list limits the result. `primary_particles_simulated`
optionally gives the particle names in file order.

`adjust_damages_with_actual_dose = True` requires one file per SDD in
`actual_dose_delivered_data`, with actual doses listed in exposure order. An exposure
above the expected dose can be thinned. Lower doses do not generate extra damage.
The [installation example](../example_test/TestParameters.txt) uses both options.

### MutaGen

For generation, set `number_of_cells_to_mutate` and at least one positive per-cell
Poisson mean, `indel_frequency` or `structural_variation_frequency`. Leave
`input_mutations_path = none`. For structural variants, use the four proportions in
[the example settings](../radiSeqData/MutaGenDelInsParameters.txt). Choose length ranges
that fit your chromosomes. The human template allows translocations up to 100,000 bp,
which can be too large for short test contigs.

| Event | Proportion of structural variants | Length limits in bp |
| --- | --- | --- |
| Short indel | Uses its own mean | `min_indel_length`, `max_indel_length` |
| Long deletion | `proportion_long_deletions` | `min_long_deletion_length`, `max_long_deletion_length` |
| Balanced inversion | `proportion_balanced_inversions` | `min_balanced_inversion_length`, `max_balanced_inversion_length` |
| Balanced translocation | `proportion_balanced_translocations` | `min_balanced_translocation_length`, `max_balanced_translocation_length` |
| Deletion–insertion | `proportion_delins` | `min_delins_length`, `max_delins_length` |

The example frequencies illustrate the input format. They do not constitute a dose model.
`proportion_indels` is deprecated and ignored.

For replay, set `number_of_cells_to_mutate = 1`, set both frequencies to zero and point
`input_mutations_path` to the original cell JSON. Keep the original reference bytes
and copy layout. [Reference identity](release-safety.md#mutation-replay) explains
`require_reference_identity` and older files.

## INDUCE-seq

RadiSeq processes the first eligible SDD exposures up to the requested count, pairing
nearby opposite-strand breaks within each chromosome. It blunts the ends, samples fragments,
applies capture and size filters, then optionally generates single-end reads.
WGS coverage does not control capture. CSV positions are one-based and chromosome indices
are zero-based.

Settings in the main file override the [INDUCE defaults](../radiSeqData/InduceSeqDefaultParameters.txt).
An optional `induce_seq_parameters_path` file overrides model settings last. Keep protocol
and chromosome layout in the main file.

| Setting | Default | Use |
| --- | --- | --- |
| `generate_reads` | True | False skips FASTA and quality profiles. Enable the desired CSVs below |
| `output_dsbs` | False | Write blunted DSB ends |
| `output_sequenced_dsbs` | False | Write captured fragments, orientation and read IDs |
| `DSB_threshold_in_bp` | 10 | Maximum separation for paired opposite-strand breaks |
| `dsb_end_fragment_size_distribution_path` | default | Fragment lengths including P5 |
| `P5_adapter_length` | 58 | Adapter length subtracted from the insert |
| `P7_adapter_sequence` | bundled | Adapter read-through sequence with `I` index placeholders |
| `maximum_overlap_fragment_generation` | 0.3 | Threshold used when neighboring fragments overlap |
| `probability_of_sequencing_multiplier` | 0.2 | Flat capture probability before length filtering |
| `probability_of_sequencing_path` | default | Length-dependent retention table |
| `remove_strands_with_SSBs` | True | Filter captured strands containing single-strand breaks |
| `induce_seq_genome_fasta_path` | empty | Optional [persistent reference cache](release-safety.md#induce-cache) |

The legacy name `induce_seq_probability_of_sequencing_path` is an alias of
`probability_of_sequencing_path`.

## Output and resources

Use a new `output_directory_path`. `output_FASTQ_filename_prefix` defaults to `CELL`
and must be a filename prefix without path separators. `make_summary_report` controls
the text summary. The completion manifest is always written on success.

| Setting | Default | When to change it |
| --- | --- | --- |
| `random_seed` | 0 | Set a positive seed to reproduce a run. Zero records an automatically chosen effective seed |
| `compress_output` | True | False writes plain FASTQ |
| `gzip_compression_level` | 3 | Choose 0–9 for gzip |
| `total_thread_budget` | 0 | Set a positive cap including the coordinator, for example 8 |
| `number_of_threads` | 1 | At budget zero this counts WGS read workers or total INDUCE threads |
| `segment_memory_budget_mib` | 512 | WGS segment payload limit. Increase if a single segment will not fit. Zero disables the limit |

Most runs can leave the remaining [pipeline controls](maintenance.md#resource-controls)
unchanged. The segment budget excludes output buffers, mapped pages and other process memory.
