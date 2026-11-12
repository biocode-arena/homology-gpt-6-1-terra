# Protein search

This is a CPU-only implementation; it does not call any external search program and does not use a GPU. FASTA identifiers are the first whitespace-delimited header token. Both paths use a BLOSUM62 local alignment with gap opening cost 11 and extension cost 1. The alignment implementation uses eight 16-bit SIMD lanes; it calculates a full local alignment, not just a score in the seed's band.

For databases smaller than 64 MiB, the program keeps the targets in memory and performs an exhaustive first pass. For each query, it uses up to 20 high-scoring first-pass targets to build a position-specific profile, requiring at least 40% coverage of the shorter sequence and 20% identity in the traceback. The original query has a weight of two. At each position the profile averages `exp(0.2 * BLOSUM62)` over the aligned residues and takes the logarithm. A second exhaustive pass scores that profile. Its score distribution is calibrated against the first pass using their medians and 95th percentiles. The profile can increase the original score by at most 20 raw-score units. A correction of `6 * abs(log(target_length/query_length))` is subtracted. Scores below 55 are discarded unless a query would otherwise have no hit. When the query and target identifier sets are identical, each retained score is combined with the independently computed reverse-direction score, weighted 75% forward and 25% reverse. If the reverse direction was not retained, it is estimated from the reporting cutoff and the maximum profile bonus; this can add a reciprocal hit.

For larger databases, queries are indexed using one contiguous five-residue pattern and one spaced pattern (positions 0, 2, 4, 5, and 7) over the ten groups A, G, C, DE, FYW, HNQ, ILMV, KR, P, and ST. Database sequences are streamed in batches. Common words with more than 1,000 query positions are ignored. A seed must pass an eight-position BLOSUM62 score of at least 10 and an ungapped X-drop extension; candidates passing that filter get a full SIMD local alignment. The target-length correction is `4 * max(0, log(target_length/query_length))`. For hits that initially reach 60, a second local alignment against the reversed target checks orientation; if that score exceeds the forward raw score by more than 10, the excess is subtracted. The final reporting cutoff is 60. A per-query heap holds at most 4,000 hits. A query with no retained candidate receives the first database target as a fallback, scored by local alignment.

The larger search initially uses a stride of two database positions and an ungapped threshold of 28. It estimates database size from the first batch: for an estimated 12 million or more targets it uses two patterns, a threshold of 26, and a longer time budget, otherwise one pattern. Every 16 batches it projects completion time from recent throughput and can increase the filter threshold or seed stride, or use fewer patterns. This is a heuristic designed to stay within the two runtime classes, not a guarantee of a particular runtime or sensitivity on every possible input.

Scores are ordered by the corrected alignment score. The reported bit score additionally includes a query-length correction so scores are more comparable across queries. E-values use the total number of target residues and the approximate BLOSUM62 parameters lambda=0.267 and K=0.041. Since the profiles and length corrections change the score distribution, these E-values are approximate, not fitted statistical significance estimates.

## Development commands

Commands below were run from the parent `work/` directory. Temporary outputs and experimental programs were kept there, outside `search/`.

```sh
search/build.sh
/usr/bin/time -f 'elapsed %e peak %M' search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa finalsmall.tsv 8
python - <<'PY'
import runpy
from pathlib import Path
d = Path('../dev/mini')
print(runpy.run_path('../score.py')['score_run'](d, Path('finalsmall.tsv'), d, None))
PY
```

The broader development checks included a 1,000-query sample from the supplied development database:

```sh
mkdir -p dev1k
python - <<'PY'
s = open('../dev/mini/db.faa').read().split('>')[1:1001]
open('dev1k/queries.faa', 'w').write(''.join('>' + x for x in s))
PY
ln -sf ../../dev/mini/db.faa dev1k/db.faa
ln -sf ../../dev/mini/truth.tsv dev1k/truth.tsv
search/run.sh dev1k/queries.faa dev1k/db.faa normal1k.tsv 8
python - <<'PY'
import runpy
from pathlib import Path
d = Path('dev1k')
print(runpy.run_path('../score.py')['score_run'](d, Path('normal1k.tsv'), d, None))
PY
```

A 6,400-query sample against the 15,177-target development database was also used for throughput extrapolation, and a forced large-database path was scored on the mini set. The SIMD local-alignment scores were compared with an independently written scalar affine-gap local alignment on 10,000 randomized sequence pairs. No hidden benchmark data was accessed.

No external research sources or competing program implementations were consulted during development. The BLOSUM62 matrix and standard local affine-gap alignment model were used as background mathematical methods.

The final mini-set verification used:

```sh
search/build.sh
/usr/bin/time -f 'elapsed %e peak %M' search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa final_output.tsv 8
python - <<'PY'
import runpy
from pathlib import Path
d = Path('../dev/mini')
print(runpy.run_path('../score.py')['score_run'](d, Path('final_output.tsv'), d, None))
PY
```

That run returned family AUC1 0.50981 and sensitivity at 1% FDR 0.25422. A development all-against-all run of 15,177 sequences completed in 1,100 seconds wall time including pauses for other tests, using an earlier version of the profile scoring; it passed the scorer. The final reciprocal scoring was also checked on a 1,000-by-1,000 subset. To exercise the large-search path, a separate development database was built from the supplied sequences and their reversals. On 6,400 queries and 30,354 targets, the forced two-pattern version took 57 seconds and returned family AUC1 0.38635. These samples do not establish the runtime or accuracy on the hidden multi-million-target datasets.

The following commands created the reversed-sequence development test and ran the final large-search implementation on it. The source copy changes the size switch and initial settings solely to exercise the large-database path on the small development file.

```sh
python - <<'PY'
a = open('../dev/mini/db.faa').read().split('>')[1:]
open('q6400.faa', 'w').write(''.join('>' + s for s in a[:6400]))
PY
mkdir -p devrev
python - <<'PY'
from pathlib import Path
src = Path('../dev/mini')
out = Path('devrev')
out.joinpath('queries.faa').symlink_to('../../dev/mini/queries.faa')
records = src.joinpath('db.faa').read_text().split('>')[1:]
with out.joinpath('db.faa').open('w') as d:
    d.write(src.joinpath('db.faa').read_text())
    for r in records:
        h, *lines = r.splitlines()
        d.write('>reverse_' + h.split()[0] + '\n' + ''.join(lines)[::-1] + '\n')
with out.joinpath('truth.tsv').open('w') as t:
    t.write(src.joinpath('truth.tsv').read_text())
    for r in records:
        t.write('reverse_' + r.splitlines()[0].split()[0] + '\t-\t-\t-\tdecoy\n')
PY
mkdir -p devrev6400
ln -sf ../q6400.faa devrev6400/queries.faa
ln -sf ../devrev/db.faa devrev6400/db.faa
ln -sf ../devrev/truth.tsv devrev6400/truth.tsv
python - <<'PY'
s = open('search/search.cpp').read().replace('st.st_size<64LL*1024*1024', 'st.st_size<0').replace('int threshold=28,patterns=1,stride=2', 'int threshold=26,patterns=2,stride=2')
open('forced_repro.cpp', 'w').write(s)
PY
g++ -O3 -DNDEBUG -std=c++17 -pthread -static-libstdc++ -static-libgcc -march=native -Wno-ignored-attributes forced_repro.cpp -o forced_repro
/usr/bin/time -f 'elapsed %e peak %M' ./forced_repro devrev6400/queries.faa devrev6400/db.faa forced_repro.tsv 8
python - <<'PY'
import runpy
from pathlib import Path
d = Path('devrev6400')
print(runpy.run_path('../score.py')['score_run'](d, Path('forced_repro.tsv'), d, None))
PY
```
