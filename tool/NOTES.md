# VarOryx 0.1.0

A germline small-variant caller for diploid human samples from Illumina,
PacBio HiFi or Oxford Nanopore reads aligned to GRCh38.  Everything is written
from scratch: the BGZF/BAM reader, the FASTA reader, the pileup genotyper, the
local haplotype re-aligner and the VCF writer.  No variant caller or
bioinformatics library is called, linked, vendored or copied.

```
variantcaller/run.sh <reads.bam> <ref.fa> <out.vcf> <threads>
```

`run.sh` builds the binary on first use if `bin/varoryx` is missing;
`build.sh` (one `g++ -O3` call, a few seconds) is the normal compile step.

## Pipeline

```
reads.bam --bgzf.py--> raw BAM byte stream --> varoryx (C++17) --> out.vcf
             (zlib, 3 threads)                  (threads-1 workers)
```

* **`bgzf.py`** streams the BAM: it walks the BGZF block headers, inflates the
  deflate members with `zlib` in a small thread pool (the zlib module drops the
  GIL during inflate) and writes the concatenated uncompressed BAM to stdout in
  file order.  This is the only use of Python at run time; it reaches ~280 MB/s
  of output on one core and is never the bottleneck.
* **`src/vo.cpp`** does everything else: BAM record framing, read decoding,
  candidate generation, genotyping and VCF output.  The reference FASTA is read
  in a side thread while the BAM header is parsed.

### Platform detection

The platform is read from the first `@RG` line that carries `PL`
(`PACBIO`/`HIFI`, `ONT`/`NANOPORE`, anything else or missing → Illumina) and
selects a parameter set: base-quality cap, candidate fractions, affine gap
penalties, the tolerated per-read mismatch rate and the indel quality floor.

### Tiling and threading

The BAM is coordinate-sorted, so the reader thread cuts it into 100 kb tiles.
A tile is closed when a read starts more than 250 bp past its end, and reads
that reach into the next tile are copied forward, so every tile owns all reads
overlapping it regardless of read length (this is what makes 500 kb ONT reads
safe).  Raw record bytes are copied into the tile buffer, and the per-tile
worker decodes them; tiles are processed by `threads-1` workers and a writer
thread emits their text in tile order.  A variant is emitted only if its
position falls inside the tile, so no record is duplicated or lost at a
boundary and the output is sorted by construction.  Reads flagged unmapped,
secondary, duplicate or QC-fail are dropped; supplementary alignments are
kept (they carry real sequence of the clipped part of a long read).  The
long-CIGAR `CG:B,I` extension is honoured.

### Read weights (mapping quality, mismatch load)

Two per-read numbers drive everything downstream:

* `wmq = 1 - 10^(-MAPQ/10)` (floored at 0.10) feeds a **mismapping mixture**:
  with probability `pmix` the read does not belong at the locus at all and its
  base is uninformative (`P = 0.25` per base, or a flat likelihood ratio
  between haplotypes).  There is no hard MAPQ cut-off, so MAPQ 1-20 reads in
  segmental duplications still contribute, just less.
* `wn` down-weights reads whose mismatch count exceeds the platform's expected
  rate: `wn = 0.5^(excess / decay)`.  Paralogue-derived reads carry several
  extra mismatches and lose most of their vote; this is what keeps
  low-mappability regions from inventing clustered heterozygous SNVs.

`pmix` has a floor `eps` that **scales with the local depth**
(`eps = 0.04 * DP / 35`, clamped to [0.004, 0.25]; the haplotype path uses
0.005 * R / 35).  A deep pileup can afford to distrust a
single discordant read (which is what fixes "homozygous called heterozygous"
errors at 35x); a 10x pileup cannot, because there the cap on per-read evidence
would destroy recall.  This single change was worth +0.02 F1 at 10x.

### SNV candidates and the pileup genotyper

Per tile the reader walks every read once and accumulates per-position base
counts (quality >= `min_bq`), depth, MAPQ-0 depth and a hash of indel
observations from the CIGAR.  A position becomes an SNV candidate when an
alternate base has at least `min_alt` observations (1, or 2 for HiFi) and
>= `snv_frac` of the depth (0.10 Illumina, 0.12 HiFi, 0.15 ONT).

Candidates that are *not* inside an active window are genotyped directly from
the pileup.  Up to two alternate alleles are kept, and all diploid genotypes
over the allele set get a log-likelihood

```
GL(a,b) = sum_reads wn * log10( 0.5 P(base|a) + 0.5 P(base|b) )
P(base|x) = (1-pmix) * (base==x ? 1-e : e/3) + pmix * 0.25
```

with `e` from the (capped) base quality.  Priors are `0`, `het_prior` (-2.5)
and `hom_prior` (-3.1) in log10, plus `het_prior` again for a second alternate
allele.  `QUAL = -10 log10 P(hom-ref | data)` from the normalised posterior,
`GQ` is the margin to the second-best genotype, and the genotype is the
posterior mode (a hom-ref mode means no record).

A SNV in a cluster of 5 or more candidate sites within 30 bp whose alternate
fraction is below 0.45 is written with `FILTER=Cluster`: that combination is
the signature of reads mismapped from a paralogue.

A two-sided Fisher exact test on (alt fwd, alt rev; ref fwd, ref rev) gives a
strand-bias phred; above 25 the record is written with `FILTER=StrandBias`,
which keeps it out of the score.  The two populations separate cleanly on the
dev slice: of 1342 true positives one is above 25 and none above 35, while 8 of
the 9 remaining false positives are above 25 (median 46).

### Active windows: local haplotype re-alignment

Every indel candidate (>= `min_alt` observations and >= `ind_frac` of the
depth: 0.06 Illumina, 0.12 HiFi, 0.30 ONT) opens a window.  The high ONT
threshold is what its homopolymer indel noise demands; a repeat-context
dependent threshold was tried and was worse on every test set, because repeats
are exactly where the real indels are.  The window is padded by the
indel length and then **extended over its repeat context**: for unit sizes 1-6
the tandem repeat containing the candidate is walked out (up to 60 bp each
side) so the whole homopolymer or STR is inside.  Overlapping windows merge up
to 220 bp.  SNV candidates inside a window are handled by the window, not by
the pileup.

For a window the caller

1. keeps the up to 6 best-supported events (indels and SNVs) in it, after
   dropping events that spell the same haplotype as a better supported one (in
   a repeat the aligner reports one indel at several placements, and keeping
   both splits the evidence and invents `1/2` calls),
2. builds the haplotype set: the reference segment (window + 25-30 bp flank)
   with every non-overlapping subset of those events applied (<= 64),
3. extracts, for every read that spans the window core, the query segment that
   covers the flanked window in reference coordinates,
4. scores read against haplotype with a banded affine-gap Viterbi alignment in
   log10 space (match/mismatch from the base quality), then
5. picks the diploid haplotype pair maximising
   `sum_reads log10(0.5 P(r|h1) + 0.5 P(r|h2)) + prior`.

Two details matter a lot:

* **End anchoring.** The haplotype's leading/trailing bases may be left
  unaligned for free *only* on a side where the read itself does not reach the
  window edge.  With free ends everywhere (the first version) a reference read
  could drop the inserted bases at the haplotype end at no cost, which erased
  the distinction between a reference and an insertion haplotype; fixing this
  raised indel F1 from 0.93 to 0.97 on the dev slice.
* **Flank width.** The haplotype carries 45 bp (30 bp for long reads) of
  reference on each side of the window.  Going from 25 bp to 45 bp took the dev
  indel F1 from 0.988 to 0.998 and the 10x indel F1 from 0.920 to 0.940: the
  wider the common anchor, the less freedom a read has to explain an indel by
  sliding.
* **Context-dependent gap penalties.** The gap-open and gap-extend costs are
  per haplotype position: `go = max(go_min, go_base - go_slope*(copies-1))`
  where `copies` is the number of tandem copies of the best 1-4 bp unit at that
  reference position.  A one-base deletion inside a 10-mer homopolymer is
  therefore cheap to explain as an error, so homopolymer noise no longer
  produces indel calls, while a real indel still wins because half the reads
  need it.  On simulated ONT this moved indel precision from 0.30 to 0.88.

The prior over haplotype pairs charges `event_prior` (-1.5 log10) per variant
*position* in the pair, a smaller `allele_prior` (-0.6) for a second allele at
the same position, and -0.3 per homozygous event (0 for ONT, where noise biases
genotypes towards heterozygous).  Charging a full site prior
per allele (the first version) made multi-allelic STR genotypes (`1/2`, very
common in tandem repeats) lose to a homozygous call of one allele.

`QUAL` of an event is `10 * (best pair containing it - best pair without it)`,
`GQ` the margin between the best heterozygous and the best homozygous pair.
Records sharing a position are merged into one multi-allelic record
(the shorter REF is padded), so a `1/2` STR site is a single line.

### Output

VCF 4.2, one `chr20` contig, one sample, `GT:GQ:DP:AD`, INFO carrying the
pileup annotations (`AF`, `MQA`, `MQR`, `NMD`, `SB`, `ASF`, `ASR`, `DEA`,
`DER`, `NC`) for the SNVs that came from the pileup path.  `FILTER` is `PASS`
except for strand-biased records.  No GPU is used (none was allocated for this
run; the caller is CPU-only and finishes chr20 in well under two minutes).

## Measured on the development slice (chr20:10-11 Mb)

Proxy scorer (`sc.py`, not in the tool directory): SNVs matched by position,
allele set and genotype; indels by net length, allele copy number and a 25 bp
position tolerance, which stands in for the haplotype-aware comparison.  hap.py
is not installed in the sandbox, so these numbers are a proxy, not the official
F1.  To check that the tolerance is not flattering the indel numbers, `sc2.py`
re-scores the indels by local haplotype equivalence instead (an 81 bp reference
window rewritten by the truth allele has to equal the same window rewritten by
the call, plus the same copy number).  It returns exactly the same counts for
the 35x, 10x, HiFi and noisy-ONT sets and one call less for the clean-ONT set,
so the indel matching is not the lenient part.

| set | SNP F1 | INDEL F1 | mean | wall | peak RSS |
|---|---|---|---|---|---|
| dev 35x Illumina | 0.9989 | 0.9980 | 0.9985 | 0.47 s | 290 MB |
| dev subsampled to ~10x | 0.9539 | 0.9405 | 0.9472 | 0.33 s | 150 MB |
| simulated HiFi 35x | 0.9982 | 0.9900 | 0.9941 | 0.34 s | 256 MB |
| simulated ONT 32x, ~4% error | 0.9915 | 0.7884 | 0.8899 | 0.40 s | 296 MB |
| simulated ONT 32x, ~1.4% error | 0.9922 | 0.9530 | 0.9726 | 0.40 s | 290 MB |

On the 35x slice what is left is 1 false positive SNV, 2 missed SNVs and 1
missed indel out of 1605 truth records.  The ONT indel threshold was chosen to
be the safer of the two error levels: lowering it to 0.2 would give 0.966 indel
F1 on the cleaner ONT set but 0.62 on the noisier one.

(1 Mb slice, 8 threads.  SNP numbers for the two long-read rows and all indel
numbers of the simulated rows are optimistic, see the note below.)

The work is linear in the number of reads, so whole chr20 at 35x should take
well under two minutes (BGZF inflation of a ~900 MB BAM is ~15 s of it) and
stay around 0.5 GB of RSS.

The long-read numbers come from reads simulated by `simlr.py` (development
only, outside the tool): the two haplotypes of the dev truth, 14-20 kb reads,
platform error models (ONT ~4% with homopolymer-biased indels, HiFi ~0.3%) and
the alignment the simulation itself implies.  Simulated alignments place gaps
more consistently than minimap2 or pbmm2 do, so the real long-read indel
numbers will be lower; the point of the simulation was to exercise the
long-read code paths (soft/hard clips, supplementary records, single-end reads,
platform detection, tens-of-kb reads crossing tiles) and to tune the ONT error
model.

## Commands run during development

```sh
# build
sh variantcaller/build.sh

# dev slice
./variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa scratch/out.vcf 8
python3 -I sc.py ../dev/mini/truth.vcf.gz scratch/out.vcf ../dev/mini/confident.bed

# ~10x subsample, and a BAM with a 30 Mb coverage gap (empty-tile path)
python3 -I subs.py  ../dev/mini/reads.bam scratch/low.bam 0.29
python3 -I shift.py ../dev/mini/reads.bam scratch/gap.bam

# BAM dialect tests (long CIGAR in a CG tag, =/X operations)
python3 -I cgtest.py scratch/ont2.bam scratch/cg.bam 1599
python3 -I eqxtest.py ../dev/mini/reads.bam scratch/eqx.bam

# simulated long reads
python3 -I simlr.py ../dev/mini/ref.fa ../dev/mini/truth.vcf.gz scratch/hifi.bam PACBIO 35 7
python3 -I simlr.py ../dev/mini/ref.fa ../dev/mini/truth.vcf.gz scratch/ont.bam  ONT     32 11
./variantcaller/run.sh scratch/ont.bam ../dev/mini/ref.fa scratch/ont.vcf 8

# a 12 Mb scaling / worst-case input
python3 -I rep10.py ../dev/mini/reads.bam scratch/big.bam 12

# parameter sweeps (the binary takes -key value overrides after the platform)
./sw2.sh scratch/low.bam ILLUMINA "-eps 0.02" "-eps 0.04" "-ep -1.5"

# strict indel re-scoring
PYTHONPATH=. python3 sc2.py ../dev/mini/truth.vcf.gz scratch/out.vcf \
    ../dev/mini/confident.bed ../dev/mini/ref.fa

# output contract check with the scorer's own validator
python3 -c "import score, pathlib; score.validate_vcf(pathlib.Path('scratch/out.vcf'),
            score.read_contig(pathlib.Path('../dev/mini/ref.fa'),'chr20'))"
```

## References consulted

Only the task description and my own experiments; no network lookups were
needed.  The modelling ideas are the standard ones in the literature: pileup
genotype likelihoods with per-base error terms (as in the MAQ/samtools model),
local re-assembly and read-to-haplotype likelihoods (as in GATK
HaplotypeCaller and DeepVariant's realigner), a mismapping mixture term, and
repeat-context-dependent gap penalties for homopolymer indel errors.  No code
from those tools was read or copied for this implementation.

## Safety limits

Real chr20 contains regions (centromere, segmental duplications) where almost
every read mismatches the reference.  A stress test (the dev reads re-placed at
chr20:60.5 Mb, so every position looks variant) showed such a region can soak
up unbounded time, so the caller has hard limits: a per-tile alignment budget
(1.2e9 DP cells, ~30x what a normal tile uses) after which the remaining
windows of that tile are skipped, at most 8000 pileup candidate sites and
400k distinct indel observations per tile, at most 400 reads of evidence per
pileup site and 80 read segments per window, 100 MB of raw records per tile,
and a window length cap of 220 bp.  With those limits the stress case finishes
in 1.3 s instead of running for minutes, and the dev results are unchanged.
Scaling: 12 Mb and 24 Mb inputs built the same way (3.1 M and 6.3 M records of
mostly reference-mismatching reads, the worst case for the window machinery)
took 13 s and 26 s of wall time at 8 threads and 1.4 GB of RSS, which bounds
whole chr20 at about 70 s and 1.5 GB even in that pathological regime; real
chr20 data should be closer to 30 s and 0.5 GB.
Records that cannot be aligned to a valid position (position past the end of
the contig, zero-length sequence, unmapped, secondary, duplicate, QC-fail) are
dropped.

Two BAM dialects that the hidden long-read sets can contain were tested by
rewriting the dev inputs: every record converted to the long-CIGAR `CG:B,I`
form (what htslib writes past 65535 CIGAR operations, reachable by a 500 kb ONT
read) and every `M` operation rewritten as `=`.  Both produce byte-identical
output to the original BAM.  Soft clips, hard-clipped supplementary records and
MAPQ 0-60 variation are part of the simulated long-read sets.
