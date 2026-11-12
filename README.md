# gpt-6.1-terra

Uses exhaustive profile-assisted local alignment for small protein databases and adaptive seed-filtered local alignment for larger databases.

| Fact | Value |
| --- | --- |
| Category | homology |
| Built by | GPT-6.1 Terra (xhigh) |
| Source | C++; 121 lines of code |

Rank 8 of 26 in the homology Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 19.9 | 21.9 |
| Quality | 24.9 | 25.1 |
| Speed | 5.7 | 38.5 |

## How it works

![gpt-6.1-terra, homology, 12 stages: Encode proteins and pick mode; Group and index query words; Match sampled target words; Extend seed matches; Align query–target pairs; Penalize and retain hits; Tune later seed scans; Train position scores; Rescan with the profile; Adjust and rank small hits; Mix directional scores; Convert and write ranked hits](docs/flow.svg)

*Figure 1. How gpt-6.1-terra works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

Given query and database FASTA files, it switches at a database file size of 64 MiB.
Below this limit, it scores every pair with 16-bit SIMD BLOSUM62 local alignment and builds a profile from the query at double weight and up to 20 hits passing traceback coverage and identity checks.
When a profile forms, it scores all targets again and maps profile scores linearly onto the raw-score scale by matching medians and 95th percentiles, then adds at most 20 raw units where the mapped profile score is higher.
Matching query and target identifier sets also trigger reciprocal score blending.
For larger databases, it streams targets against reduced-alphabet five-position query seed indexes, skips frequent words, applies an eight-residue score filter and bounded ungapped X-drop extension, and aligns survivors.
Measured throughput adjusts seed stride, pattern count and thresholds.
Both paths apply length penalties; the larger path also penalizes matches whose reversed target scores substantially better.
Both paths write up to 4,000 ranked hits per query as bit scores and approximate E-values.
The small path initially retains adjusted scores of at least 55, or the best-scoring target if none pass; reciprocal blending can lower scores and add reverse-direction hits before the final cap.
The large path retains adjusted scores of at least 60; a query with no retained hit receives the first database record whatever its score.

## Design compared with established tools

![gpt-6.1-terra ranks 8 of 26 in homology (Combined 19.9, SOTA baseline 21.9). It uses 11 ontology methods; 4 are outside the reference library (4 published in field).](docs/ontology.svg)

*Figure 2. gpt-6.1-terra beside the established homology tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to gpt-6.1-terra. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for homology.

### Run it on your own data

You need two protein FASTA files: the sequences to search with, and the database to search in.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads two files:

| File | Content |
| --- | --- |
| `queries.faa` | The query proteins as FASTA text, not compressed. Each header line holds only the sequence id, and each id occurs once. |
| `db.faa` | The database proteins in the same format. |

No separate indexing step exists: the tool takes the database as FASTA text and builds its index in each run.
The benchmark searches ranged from about 15,000 proteins against themselves to about 6,400 queries against 30 million proteins.
If the headers of your sequences carry a description after the id, remove it from both files:

```bash
sed '/^>/ s/[[:space:]].*//' my_queries.fasta > queries.faa
sed '/^>/ s/[[:space:]].*//' my_database.fasta > db.faa
```

Build the tool once:

```bash
(cd homology-gpt-6-1-terra/tool && bash build.sh)
```

Run the tool with four arguments: the queries, the database, the output file and the number of threads.

```bash
bash homology-gpt-6-1-terra/tool/run.sh queries.faa db.faa hits.tsv 8
```

`hits.tsv` has four tab-separated columns: query id, target id, E-value and bit score.
The hits of one query form one block, sorted from the highest bit score down.
The tool reports at most 4,000 hits for each query.
To keep the best hit of each query:

```bash
awk '!seen[$1]++' hits.tsv > best_hits.tsv
```

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `296aa9415b47b7cb7fb120f45a1001a191dd35a29d7256abca4d9a472cd20aa2`.
Catalog key: `homology/agent/gpt-6.1-terra`.


## License

See [LICENSE](LICENSE).
