# Design card: gpt-6-1-terra (homology)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| mmseqs-gpu | 0.455 | 0.417 |
| diamond-ultra | 0.510 | 0.556 |
| mmseqs | 0.500 | 0.583 |
| mmseqs-s75 | 0.561 | 0.639 |
| last | 0.455 | 0.417 |
| diamond-fast | 0.515 | 0.556 |
| blastp | 0.357 | 0.417 |

mmseqs-s75 explains the largest share of this tool's components alone (0.639).

## Outside the library

RUS is 0.278: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 7 unmapped items as explained gives RUS 0.146; counting them as unexplained gives 0.583.

The reference tools score 0.000 to 0.312 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: mmseqs-gpu 0.083, diamond-ultra 0.000, mmseqs 0.000, mmseqs-s75 0.000, last 0.250, diamond-fast 0.000, blastp 0.312. Each reference is scored against the other 6 references and this tool against all 7, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.278, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| seeding | `seeding/exact_words/contiguous_exact_word/unlisted` | published_in_field | RAPSearch2 matches exact 6-mers of a reduced alphabet, BLAT requires matches of its k-mer index (abstract), MMseqs2 can switch off similar k-mers with --exact-kmer-matching, and Edgar counted exact k-mers of compressed alphabets (abstract). | search.cpp:52-52; search.cpp:53-53; search.cpp:115-115 |
| seeding | `seeding/position_sampling/seed_position_sampling/fixed_step` | published_in_field | The LAST manuals describe lastdb -W (initial matches only at positions that are minimum in a window of consecutive positions, under the seed letter order) and -w (every n-th position), and do not limit -W to DNA. These are documented current options, not the method of the original LAST paper. | search.cpp:115-115; search.cpp:118-118; search.cpp:120-120 |
| scoring_system | `scoring_system/profile_scoring/position_specific_score_matrix/iterated_alignment_pssm` | published_in_field | PSI-BLAST combines significant alignments into a position-specific score matrix (abstract), Gribskov et al. introduced profile analysis (abstract), MMseqs2 and MMseqs2-GPU build and align with profiles, and CS-BLAST derives context-specific profiles from a window around each query residue (abstract). | search.cpp:81-81; search.cpp:82-82; search.cpp:84-84; search.cpp:90-90; search.cpp:91-91 |
| search_strategy | `search_strategy/pass_structure/iterative_profile_search/unlisted` | published_in_field | PSI-BLAST, JackHMMER and HHblits iterate profile searches (abstracts), MMseqs2 iterates with profiles built from earlier results (full text), and a review covers profile-profile methods (abstract). | search.cpp:90-90 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| index | Large mode builds exact reduced-word indexes over query positions and scans target words against their postings. | No method fits literally: query_word_table requires neighbourhood words, but the extraction describes only exact words; database_word_table has the opposite orientation and double_indexing requires tables on both sides. This index determines which pairs reach alignment, so scope rule 4 does not exclude it as a result-preserving accelerator. |
| prefilter | Large mode rejects query-word posting buckets based on their multiplicity before extending any hit in the bucket. | No family or method describes frequency-based bucket suppression: this neither ranks targets by word score nor grows a seed until its frequency falls. The methodological choice is discarding frequent words, not the numerical cutoff. |
| scoring_system | Pair scores receive a log target/query length-ratio penalty, symmetric in small mode and applied only to longer targets in large mode. | No scoring family or method covers this length-based score correction; it does not adjust residue composition or reduce effective sequence lengths by expected alignment length. It changes the pair score before significance conversion, rather than merely formatting or filtering output. |
| scoring_system | Large mode realigns qualifying hits against reversed targets and lowers the forward score when the reversed-target score exceeds it sufficiently. | No scoring method describes a reversed-target comparative penalty; it neither corrects a matrix from residue frequencies nor fits null-distribution parameters. The alignment recurrence itself is already mapped. |
| statistics | Fixed embedded lambda and K values convert adjusted pair scores to reported bit scores and E-values using query length and total database residues. | No method fits the documented provenance: the extraction does not show parameters read from fitted matrix/gap tables, calculated for the scheme, fitted to null scores or predicted by a model. Tabulated_gapped_parameters is the nearest node but would add unsupported provenance. score_threshold_without_significance is incompatible with the reported E-values, and the length normalisation is not an effective-length correction. |
| search_strategy | The default invocation selects exhaustive alignment with possible profile refinement or seed-filtered searching according to database file size. | No strategy method describes input-size dispatch between these algorithms; it is neither successive sensitivity passes nor representative-cluster expansion. The algorithms' individual methods are mapped separately, without mapping the size cutoff as a component. |
| search_strategy | During one large-mode database traversal, projected runtime controls the ungapped threshold, active seed patterns and seed stride for subsequent targets without rescanning earlier targets. | No pass-structure method fits: single_pass specifies one parameter set, whereas sensitivity_cascade requires successive increasingly sensitive passes with accepted-query skipping. This controller changes candidate sensitivity within a traversal and is not execution-only chunking. |

Slots in which the mapping found no component: index, statistics.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 168 anchors checked against the source.
- Mapper: gpt-6-1-terra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ab7e79d3de0d.
- Reference library: homology_sota_v1 (mmseqs-gpu, diamond-ultra, mmseqs, mmseqs-s75, last, diamond-fast, blastp).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
