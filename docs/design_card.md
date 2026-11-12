# Design card: varoryx (variantcalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| bcftools | 0.822 | 0.786 |
| clair3 | 0.594 | 0.619 |
| deepvariant | 0.706 | 0.667 |
| gatk | 0.478 | 0.476 |
| freebayes | 0.600 | 0.500 |

bcftools explains the largest share of this tool's components alone (0.786).

## Outside the library

RUS is 0.048: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.048; counting them as unexplained gives 0.238.

The reference tools score 0.083 to 0.333 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: bcftools 0.083, clair3 0.286, deepvariant 0.083, gatk 0.292, freebayes 0.333. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.048, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| variant_filtering | `variant_filtering/rule_filters/strand_and_position_bias_tests/unlisted` | published_in_field | The GATK recalibration of DePristo et al. (2011) uses strand bias as an annotation, and the protocol of Van der Auwera et al. (2013) uses annotations such as FS, MQRankSum and ReadPosRankSum; Pinto et al. (2026) describe a samtools strand-bias filter and VarScan2 filters on strand support and read position; the VarScan manual lists a strand filter that ignores variants with more than 90 percent support on one strand. | src/vo.cpp:495-506; src/vo.cpp:503-506; src/vo.cpp:1035-1053 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| candidate_discovery | Accepted indels seed repeat-extended local windows that absorb nearby candidate events; SNVs outside those windows take a separate pileup path, and failed window calls have no pileup fallback. | No family/method fits event-triggered regional routing: activity_score_regions requires a per-position non-reference activity score, while allele_count_and_fraction_threshold covers the preceding proposals but not the window-routing mechanism. |
| local_haplotype_construction | Support-ranked candidate events are deduplicated by their individually edited window sequences, and compatible event subsets are spliced into the reference to enumerate haplotypes, rejecting shared starts and touching or overlapping event extents. | No family/method fits combinatorial reference editing from candidate events: it is neither de Bruijn assembly nor MSA consensus, and read_allele_windows requires literal multi-base alleles observed in reads rather than enumerated event combinations. Sequence-equivalence collapse is part of this construction, not leftmost allele normalization. |
| read_likelihood | Read-haplotype likelihood surrogates use the maximum affine-gap alignment-path score, with mismatch-excess tempering and an additive relative-likelihood floor determined by MAPQ and retained depth. | No family/method fits this maximum-path whole-read likelihood surrogate: alignment_likelihood and pair_hmm_read_haplotype explicitly sum over alignments, whereas this dynamic program maximizes. The pileup base_quality_error_model does not capture gapped whole-segment scoring. Its repeat-context indel penalty choice is mapped separately because that specific method fits. |

Slots in which the mapping found no component: phasing.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 119 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 baadd703ec48.
- Reference library: variantcalling_sota_v1 (bcftools, clair3, deepvariant, gatk, freebayes).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
