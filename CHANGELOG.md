# Changelog

What changed for someone who runs PyFIN. Mechanism is in
[`docs/CURRENT_ALGORITHM.md`](docs/CURRENT_ALGORITHM.md); benchmark numbers are
not recorded here.

## Unreleased (to become 1.0.0)

### A reported value changed

- **The `tpm` column of `scores.tsv` now defaults to the direct-RNA
  convention**, `1e6 * abundance / sum(abundances)`. It used to divide by
  transcript length first, the short-read convention. Pass
  `--tpm-length-normalize` to get the old column. The assembly
  (`assembly.gtf`, which models are reported, their abundance) is identical
  either way; only this column -- in `scores.tsv` and, when it is written, in
  `scores.unfiltered.tsv` -- and the TPM figures inside `abundance_refit.json`
  differ.

- **Fusion junctions are placed on splice sites, and the signal no longer
  discards fusion molecules** (`--fusion`; it always has the signal, since
  `--signal` is required). The signal check used to let every position within
  3 bases of a junction compete, and dropped a molecule's path when another
  position scored lower. On the whole K562 rep4 run1 library that removed the
  BCR:e14>ABL1:e2 positive control: four of its five molecules lost their vote
  to positions next to the annotated junction, three of which are not splice
  sites. Now only annotated splice sites and canonical motifs compete, as for
  assembly's own candidates; the signal chooses among them or moves a junction
  onto an annotated site, a moved path must validate again against the read
  and stay competitive with its best path, and no molecule loses its vote.
  On the same library: 69 models in 48 events, the same events the sequence
  alone gives (the earlier rule: 64 models in 43 events), with BCR-ABL1 on
  five molecules. Three models changed shape: two BAG6>SLC44A4 models became
  one, and a CT45A9 readthrough became two, one of them now named
  CT45A10:e4>CT45A9:e5. `fusions.tsv` can report `signal_moved_coordinates`,
  a chain `splice_site_resolved`. `--fusion-signal-junction-rule veto` keeps
  the earlier rule; on that library its 14 tables and FASTAs were
  byte-identical to the previous code's.

- **The molecules of one fusion edge agree on its breakpoint** (`--fusion`;
  `--no-fusion-cohort-snap` switches it off). One rearrangement gives every
  molecule the same junction, but where the junction sits in a homopolymer the
  reads place it a few bases apart. After the signal step a molecule's
  placement now moves to one within `--fusion-junction-tolerance` that at least
  two molecules and more than twice its own hold, as assembly's junction snap
  does; placements spelling the same sequence are pooled, never moved
  between, and share one decision whether to move, and a moved path must
  validate again against its read.
  `fusion_reads.jsonl` records each move (`cohort_snap`), a chain can be
  `cohort_resolved`. A fused-transcript model that groups nearby placements now
  takes as its record the member whose RNA most molecules hold (it used to
  prefer annotation agreement, then length), written at the most canonical of its members'
  placements that leave its sequence unchanged; this part applies with the
  snap off too. On MCF7 rep4 run1: 167 models in 127 events became 147 in 119,
  no molecule was lost, the molecules at their edge's commonest placement went
  from 59% to 72% (edges with at least five molecules), and RPS6KB1>VMP1 is
  reported at its GT-AG junction on 111 unique molecules (79 before).
  BCR-ABL1 on K562 rep4 run1 is unchanged (five molecules). With the snap
  off, every model keeps its molecules; 19 of MCF7's 167 models and 4 of
  K562's 69 are written at a different member's placement -- the one most
  molecules hold, which is usually but not always the canonical one
  (HBA2:e3 moves from GT-TA to GT-AG, BCAS4:e1>BCAS3:e24 from GT-AC to
  AG-TT).

- **An annotated model that ends with no read mass is no longer reported.**
  Which models are kept is decided before the final abundance refit; the
  refit then renormalises every read over the kept models and can move all of
  a model's mass to its siblings. That model was still written, with
  `abundance "0.0000"` and `num_reads "0"`: about ten annotated models per
  library on our whole-genome runs with the full annotation, never a novel
  one, none without an annotation. Under `real-drna` and
  `real-drna-precision` such a model is now removed after the refit
  (`require_gtf_positive_mass` is part of the profile;
  `--no-require-gtf-positive-mass` keeps the old output). No other model's
  abundance changes, and `abundance_refit.json` gains three fields saying how
  many were removed. A model the refit leaves with a positive mass below the
  floor is still reported: the floors apply before the refit. This describes
  the profile as shipped. The gate also requires positive mass *before* the
  refit, which the profile's floor of 1.0 already does; with
  `--min-gtf-abundance 0` that half now acts, and an annotated candidate
  without any read mass is no longer passed through. With
  `--no-post-selection-refit`, or a quantifier other than `m2_em`, there is
  no refit and at the profile's floor nothing is removed.

- **A novel transcript is grouped with its gene.** Every novel model used to
  be written as a gene of its own, `gene_id` equal to its `transcript_id`: a
  new isoform of a known gene was not counted with that gene, and the
  isoforms of an unannotated locus were as many genes. Now a novel model
  takes the `gene_id` of the annotated gene it shares a splice junction with,
  or failing that whose exons it overlaps on its strand (a gene id the
  annotation puts on several chromosomes is not used), and the remaining
  novel models are grouped into loci named `novel_gene_<hex>` by same-strand
  exonic overlap ([`docs/USAGE.md`](docs/USAGE.md) section 3.0). Only the
  `gene_id` of novel models and the `gene` lines of `assembly.gtf` change;
  transcripts, coordinates and abundances are the same.

No other change in this release is meant to alter what is assembled. What was
checked is under "Verification" below; what it does not cover is said there.

### Fixed

- **An extreme-depth interval no longer exhausts memory.** The signal
  tie-break handed every tied read of an interval to the signal backend in one
  call and kept all of its output. The mitochondrial genome of a deep library
  is one interval of more than 10^5 reads, and a run on it was killed at
  480 GB. The reads are now handed over in chunks that close at
  `m2_batch_pairs` (2000) read-candidate pairs. If a call to the backend fails,
  only the reads of that chunk fall back to one-by-one scoring; before, the
  whole interval did.
- **One unalignable read no longer costs a sample its poly(A) evidence, or its
  neighbours their junction scores.** The signal backend rejects a whole call
  when one read in it has a value it cannot take: a sequence with a base other
  than A/C/G/T/U or shorter than the pore's k-mer (5 nt on RNA002, 9 on
  RNA004), or a signal it cannot use (empty, a non-positive range or sampling
  rate). A rejected call switched the poly(A) evidence off for every read of
  the sample, and sent a whole chunk of the junction scoring to one-by-one
  scoring, which with the coverage gate (on by default) changes the outcome of
  the chunk's other reads. Sequences the backend would reject are now left out
  before batching: for the poly(A) estimate that is the read's own sequence,
  for the junction scoring the candidate slices it is compared with, so one
  can be affected without the other. A read whose signal is rejected is found
  by halving the call until it stands alone, and left out of both; every other
  read keeps the result of a batch call. A read left out has no poly(A) call,
  or, if it was tied, abstains on the signal; both are counted in a warning.
  On the bundled locus with one read's signal range set to 0, the previous
  code lost all 91 poly(A) calls and changed the junction records of three
  other tied reads; the new code loses that one read's evidence and nothing
  else. (Where the polyA+5' filter is switched on -- it is off in the default
  profile -- a sample that used to pass it untouched because of one such read
  is now filtered.)
- **A GPU fault during a run costs one batch a detour through the CPU** (CUDA
  build of krill 0.1.7 or later; junction scoring, poly(A) estimation and the
  fusion signal check). The batch that hit the fault is repeated on a CPU
  aligner, and the batches after it run on a newly built GPU aligner. A device
  that has failed three times in one process, or on which no aligner can be
  rebuilt, is given up: that process does the rest of its signal work on the
  CPU. Before, every later batch of the interval failed in turn and its reads
  quietly went without signal evidence. If the recovery fails, the usual
  handling of a backend failure applies: a junction batch falls back to
  scoring its reads one by one while an aligner is available and its ties
  abstain otherwise, and a failed poly(A) batch still switches the poly(A)
  evidence off for the sample. See `docs/USAGE.md` section 2.4. With the CPU
  backend of the shipped images this path is never taken.
- **One signal aligner per worker.** The junction scoring built a new krill
  aligner for every interval. On a CUDA build each of those reserves its share
  of the device memory again; krill's own rule is one aligner, reused. Every
  worker process now builds one for the junction scoring and uses it for all
  its intervals, and gives it back when the interval work is over, before the
  sample-level poly(A) passes build theirs. With `--gpu-workers G` greater
  than one (krill 0.1.7 or later), each GPU worker takes `0.9 / G` of the free
  device memory instead of 0.9: before, the first worker left the second a
  tenth of the device. Results on the CPU are unchanged.
- **The `pyfin` command is installed.** Only `fin` was; every document used
  `pyfin`.
- **`pyslow5 >= 1.0` is required.** Older versions were allowed by the package
  metadata and silently dropped every read's signal.
- Messages logged by the command itself (the resolved profile, the run
  summary) were not shown when PyFIN was started as `python -m fin.cli`.
- **The fusion candidate limit is higher and can be set, and the genome
  search uses up to `--threads` processes** (`--fusion`). The fusion scan
  stops rather than analyse a subset when it nominates more molecules than
  its limit, and the limit was 100,000 with no way to change it from the
  command line. Nominated molecules were 1.2-3.1% of the primary reads in the
  eight libraries we measured, so a library of a few million reads would have
  failed -- after the assembly had finished. The default is now 500,000, the
  limit our whole-library runs were configured with,
  `--fusion-max-candidate-reads` changes it, and the error names that option.
  Memory was measured only up to 39,379 nominated molecules (MCF7, in a
  64 GB job); what the full limit needs is not known. The genome search of
  the nominated molecules ran in one process; it now forks up to `--threads`
  workers sharing one index, and the results do not depend on their number.
- **A fusion arm is named after its gene even when no isoform of the gene
  fits it** (`--fusion`). The gene symbol was taken only from annotated
  transcripts compatible with the arm, so an arm that skips an exon or uses a
  new junction showed the bare gene id: MCF7's ARFGEF2>SULF2 read
  `ARFGEF2:e1>ENSG00000196562.16:?`, and more than half of the reported
  models on our libraries had such an arm. The symbol now comes from the gene:
  in the `gene_names` and `junction_names` columns of `fusion_models.tsv`,
  and in the FASTA headers. Which isoforms are compatible, and the exon rank
  (`?` when none is), are unchanged. A label uses symbols only when every gene
  of the arm has its own; otherwise it lists the gene ids, as before.
- **A gzip-compressed annotation is read** (`--gtf annotation.gtf.gz`, the
  form GENCODE and Ensembl distribute). The input checks accepted it and the
  run then stopped with a `UnicodeDecodeError`. Compression is recognised from
  the file's content, so a compressed file without the `.gz` suffix is read
  too. The result is the one the uncompressed file gives.

### Added

- **Input checks before the run starts** (`--preflight`, on by default). A
  BAM without an index, a genome on different contig names or of a different
  build, an annotation that shares no contig name with the BAM, a signal file
  that holds none of the BAM's reads, a missing signal backend: each stops the
  run at once with the fix, instead of failing hours in or finishing with a
  result that only looks like biology. Partial mismatches (some contigs
  missing from the genome, some sampled reads without signal) are warnings.
  The output directory is not created until the checks pass. The checks cannot
  tell an annotation of another assembly build whose contig names match.
  `--no-preflight` skips them.
- **`--pore {auto,rna002,rna004}`.** RNA004 could not be selected from the
  command line before. `auto` (the default) reads the sequencing kit, or
  failing that the sampling rate, from the signal file. RNA004 support is
  **experimental**: see [`docs/RNA004_STATUS.md`](docs/RNA004_STATUS.md).
  krill 0.1.5 has no RNA004 poly(A) model; the start-up checks warn when the
  installed backend cannot estimate poly(A) tails for the chosen pore.
- **`--signal-format auto`** (the default) takes the format from the file name.
- **`run_summary.json`**: how many reads reached assignment, how many were in
  an alignment-score tie, how many of those ties the signal scored, how many
  models came out, the time and the peak memory of one process. It answers
  "did the signal score any junction?" without reading a log. It is written
  last, and an older one is removed when a run starts writing, so a run that
  failed part-way leaves none.
- `run_manifest.json` records the PyFIN version and the versions of krill,
  mappy, pysam, pyslow5, pod5, numpy and scipy.
- **`--version`**, printing the same versions.
- **`--help-all`.** `--help` now lists about thirty options, the ones a run
  needs; the experimental switches and diagnostics (more than a hundred) are
  under `--help-all`. They work exactly as before.
- A small real dataset with raw signal, `tests/data/sirv1_mini`, and
  end-to-end tests that run the whole command on it.

### Changed

- **`--fastq` is optional.** The assembly takes read sequences from the BAM
  and never read the FASTQ. With `--fusion` it is still used, to recover the
  sequence of hard-clipped supplementary alignments.
- **POD5 input is refused, with the conversion command.** The signal backend
  reads SLOW5/BLOW5 only; handed a POD5 it crashed. Convert once with
  `blue-crab p2s`.
- The output directory no longer receives one empty sub-directory per
  interval (a whole-genome run left about twelve thousand).
- **No more `logs/` directory.** Importing PyFIN, and every worker process of
  a run, used to create `./logs/fin_<timestamp>.log` in whatever directory it
  was started from; a whole-genome campaign accumulated gigabytes of them, and
  PyFIN could not start in a directory it could not write to. PyFIN now logs
  to the console only. Redirect it to keep a log
  (`pyfin ... > run.log 2>&1`).
- **krill 0.1.8** is the signal backend the images, CI and the install
  instructions pin. The benchmark was produced with 0.1.5. The two
  whole-genome runs repeated with 0.1.6, 0.1.7 and 0.1.8 gave the same
  assembly each time, and the rest were not repeated. 0.1.6 adds the RNA004
  poly(A) model; 0.1.7 reports a GPU fault instead of ending the process and
  sizes its automatic thread count from the CPUs the process may use; 0.1.8
  frees a failed GPU aligner's memory at the moment of the failure. 0.1.8 and
  0.1.7 return identical values in every output field on 241 reads of both
  chemistries.
- Python 3.10 or newer, on Linux x86-64: the signal backend ships wheels for
  CPython 3.10 to 3.12 only.
- The package is pure Python. `setup.py` no longer builds a CUDA extension;
  nothing had used it since DTW moved to the signal backend.

### Known limitations

These come from our whole-genome benchmark on fifteen SG-NEx RNA002 libraries
(truth: reference transcripts expressed in each library; the report is not
part of this repository yet). They are observations on that benchmark, not
general rankings.

- **No annotation at all (`de novo`).** Against StringTie3, recall was equal
  and precision about four points lower, in every library.
- **Deep libraries.** The precision difference to StringTie3 fell as the
  number of reads in a library rose, under every annotation condition tested.
- **RNA004** runs -- one small library was taken end to end -- and is not
  yet benchmarked.
- **Speed.** A Python loop calls the aligner (mappy) once for every read and
  every candidate of its interval. A whole-genome library takes hours on eight
  workers.
- **Memory with `--threads N`** is roughly N times the memory of one worker.
- **A CUDA build of the signal backend** chooses its CPU or GPU kernel per
  batch, so with it the chunking above, like the composition of an interval,
  can move a score. The shipped images use the CPU backend.

### Verification

- The test suite, including the end-to-end tests on real signal.
- A byte-level baseline of a small assembly (`assembly.gtf`, `scores.tsv`,
  `abundance_refit.json`) recorded before this series: with
  `--tpm-length-normalize` all three files still match it exactly.
- For the chunked signal scoring: on three loci of a real run, the previous
  code and the new code give the same `assembly.gtf` and `scores.tsv`, at the
  default chunk size and with chunks forced down to 1 and to 7 pairs.
- **The extreme-depth interval, reproduced.** The mitochondrial reads of the
  library that failed (135,103 reads, 349 candidates), under a 64 GB limit:
  the previous code was killed after 2 h 14 min at 63 GB and still growing;
  the new code finished with a peak of 6.7 GB. The whole library, which had
  failed in 144, 240 and 480 GB, then completed in 144 GB.
- **Whole-genome runs.** Six benchmark runs (two libraries, each with the
  full annotation, with none, and with a corrupted one) give the same
  `assembly.gtf` as before this series, compared as sets of gene and
  transcript records: chromosome, strand, span, the exon chain, and every
  attribute (abundance among them). The random identifiers of novel models
  and novel genes are normalised first, and the order of the records and the
  GTF source, score and phase columns are not compared. `scores.tsv` was not
  compared on these runs. Three of them were run again with chunks forced
  down to 64 pairs: the same.
- **A clean installation.** In fresh `python:3.10-slim`, `3.11-slim` and
  `3.12-slim` containers, with krill 0.1.8: the package and its dependencies
  install, the test suite passes, the wheel builds, and
  `scripts/smoke_test.sh` passes. The CPU image builds and passes the same
  smoke test; the GPU image was not built for this check.
- **RNA004**: one small library end to end; see
  [`docs/RNA004_STATUS.md`](docs/RNA004_STATUS.md).

- **GPU faults, provoked for real** (the krill 0.1.7 and the 0.1.8 CUDA build,
  one run each on one RTX 3090: the device reset under a running aligner,
  twice in one session). Each batch that
  hit a fault came back from the CPU with exactly the values a CPU-only run
  gives; every other batch, before and after, ran on the GPU and equalled a
  fault-free GPU session. With a fault in the middle of the poly(A) pass every
  read still got its call, the calls equalled a CPU-only run, and the pass was
  back on the GPU for the next batch. After a third fault the process stopped
  building GPU aligners.
- **The fusion cohort snap**, on eight whole libraries (MCF7, K562 x2,
  HCT116, H9 x2, HEYA8 x2) against the splice-site output before it: the
  same sequence-supported molecules on each, every molecule that was on a
  reported model still on at least one, and 1 to 21 more on one per library;
  models 167 -> 147 on MCF7, 69 -> 65 on K562 rep4,
  within two elsewhere; molecules on the known fusions BCAS4>BCAS3
  316 -> 317, ARFGEF2>SULF2 58 -> 60, RPS6KB1>VMP1 150 -> 151, BCR>ABL1 5 -> 5.
  With the snap switched off, MCF7 and K562 rep4 give the same models with the
  same molecules as before; only the record placement of the models listed
  above differs. Not covered: readings of one fusion further apart than the
  tolerance remain separate models. On MCF7 one RPS6KB1>VMP1 model, with 24
  unique molecules, spells three As where the GT-AG junction has five; its
  donor and acceptor are 4 and 2 bases from the GT-AG placement.

The comparisons with earlier output were made with one set of library
versions (krill 0.1.5; two of the whole-genome runs were repeated with krill
0.1.6, 0.1.7 and 0.1.8 and did not change), and in none of them did a batch
call to the signal backend fail. They therefore do not cover the path in
which a failed batch call sends its reads to one-by-one scoring, nor a whole
run on a CUDA build of the backend.
