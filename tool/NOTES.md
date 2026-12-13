# AuroraSmall 0.1.0

## Algorithm

AuroraSmall is a CPU germline diploid SNV and short-indel caller. It reads the first BAM read-group line carrying a PL field, chooses separate Illumina, PacBio HiFi, or Oxford Nanopore likelihood parameters, and defaults to Illumina if PL is absent. These are separate single-platform execution profiles; mixed libraries are not supported. No part runs on a GPU.

Python's standard-library gzip decoder streams the BAM once into an original C++17 reader. The reader selects chr20, rejects unmapped, secondary, supplementary, QC-failed, duplicate, and MAPQ-zero records, decodes packed bases and qualities, and supports the CG:B:I extended-CIGAR convention. A byte per base stores its base identity and capped quality. Unknown or zero-quality bases provide no nucleotide identity evidence. Long CIGARs have reference/query checkpoints every 32 operations, allowing local access without repeatedly traversing the full alignment. The FASTA is converted to uppercase. The index files are not required or read.

Overlapping 100 kb work intervals are processed with OpenMP. A quality-filtered pileup proposes SNP positions; candidate positions are then revisited to collect individual base observations. Read-name hashes identify fragments. Overlapping mates contribute one observation, with disagreements reducing its quality. The ten unordered diploid nucleotide genotypes are evaluated using base and mapping error probabilities, a variant prior, and a larger alternate-homozygote error allowance for stray reads. Relative mapping-quality disparities, clipped alignment edges, low-quality Illumina errors, and combined strand/quality or strand/clipping bias affect likelihoods or filters. Ordinary SNP calls require at least two alternate observations.

Uncertain SNPs can be reconsidered using a nearby confidently heterozygous SNP as a molecular tag. The anchor is chosen by shared-fragment count and distance, without choosing it to favor a particular target allele. Conditional read likelihoods are marginalized over the two phase orientations. This can rescue a single high-quality alternate observation when additional overlapping fragments and a confident neighboring heterozygote support the inference. The output remains unphased diploid GT; no population haplotypes or external variant catalog are used.

Insertions and deletions up to 100 bases are extracted from CIGARs and left-normalized against the reference. High-quality Illumina soft clips are also aligned back to nearby reference sequence to propose gaps. Candidate support is deduplicated by alignment. For long reads, similarly anchored insertions of the same length can propose an additional consensus sequence: observed alleles are aligned to a representative and their weighted base/gap votes form a new hypothesis. Actual read-to-haplotype likelihoods then decide whether this hypothesis is supported. This addresses insertion sequences whose read errors prevent several identical CIGAR alleles from recurring. Long-read candidate frequency thresholds reduce the number of error-only active regions, with an additional aggregate nonreference support threshold for ONT.

Nearby gaps and repeat intervals define active regions. Haplotype hypotheses include the reference, candidate alleles, compatible combinations of up to three gaps, repeated observed read sequences, and nearby SNP backgrounds. Candidate count and haplotype count are bounded. Long-read gap combinations require co-occurrence on reads. This is a small local haplotype search, not a whole-genome assembly.

Quality-weighted affine-gap dynamic programming compares read slices against each hypothesis. A slice anchored at both ends uses global alignment. Partial reads can skip the corresponding haplotype ends; added reference padding accommodates shifted alignments around deletions. High-quality short-read clips can extend these slices. Reads that cannot distinguish hypotheses remain ambiguous. Mapping errors and platform-specific indel error floors limit individual read evidence. ONT error allowances increase with homopolymer length and also account for longer tandem repeats; these numerical settings are heuristic, not fitted to an ONT development set. Fragment likelihoods are mixed equally for each diploid haplotype pair, combined with variant priors, and filtered by independent support. A narrow low-depth exception permits a single observation of a second indel length when both chromosomes are nonreference and the genotype has distinguishing evidence.

The selected pair of sequences is aligned to reference and decomposed into SNPs and anchored indels. Overlapping changes on the two chromosomes become multiallelic records. These local calls replace conflicting pileup SNPs. Records are sorted, contain one diploid sample, and use reference-derived REF alleles. QUAL and GQ are likelihood differences, not externally calibrated error probabilities. A filtered reference record is emitted only if no variants can be called.

## Workflow

Inputs are an aligned `reads.bam`, a chr20 `ref.fa`, an output VCF path, and a positive CPU thread count. `run.sh` invokes `driver.py`; `build.sh` compiles `caller.cpp` and its local headers using g++ and OpenMP. `caller.cpp` implements BAM/FASTA I/O, candidate pileups, work scheduling, normalization, and VCF output. `snv.hpp` implements fragment-based SNP likelihoods, and `phase.hpp` provides conditional SNP tagging. `haplotype.hpp` constructs insertion consensus sequences and constructs, compares, genotypes, and decomposes local haplotypes. `clips.hpp` proposes additional candidates from high-quality soft clips. `tool.json` declares the three CPU DNA profiles.

All production build products are written inside the tool directory. No downloads, installed bioinformatics tools, pretrained model, population variant list, or truth input is used by `run.sh`. The development-only scripts `evaluate.py`, `dev_subset.py`, `dev_inspect.py`, `dev_long_smoke.py`, and `dev_verify.py` are not called by the production workflow. Evaluation outputs, derived BAMs, and temporary sanitizer builds are kept outside the tool directory.

### Development commands

Commands were run from the supplied writable `work/` directory unless another working directory is stated. Sources changed between named checkpoints. The final verification commands appear after the early checkpoint commands.

```bash
cat ../TASK.md
cat ../score.py
variantcaller/build.sh
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa baseline.vcf 8 >baseline.stdout 2>baseline.log
python3 variantcaller/evaluate.py baseline.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed baseline
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa realign1.vcf 8 >realign1.stdout 2>realign1.log
python3 variantcaller/evaluate.py realign1.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed realign1
AURORA_DEBUG=1 /usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa realign2.vcf 8 >realign2.stdout 2>realign2.log
python3 variantcaller/evaluate.py realign2.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed realign2
AURORA_DEBUG=1 /usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa joint1.vcf 8 >joint1.stdout 2>joint1.log
python3 variantcaller/evaluate.py joint1.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed joint1
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa joint2.vcf 8 >joint2.stdout 2>joint2.log
python3 variantcaller/evaluate.py joint2.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed joint2
python3 variantcaller/dev_subset.py ../dev/mini/reads.bam dev10x.bam --fraction 0.2857142857 --seed 1
/usr/bin/time -v variantcaller/run.sh dev10x.bam ../dev/mini/ref.fa dev10x.vcf 8 >dev10x.stdout 2>dev10x.log
python3 variantcaller/evaluate.py dev10x.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed dev10x
python3 variantcaller/dev_subset.py ../dev/mini/reads.bam dev10x_seed2.bam --fraction 0.2857142857 --seed 2
python3 variantcaller/dev_subset.py ../dev/mini/reads.bam dev10x_seed3.bam --fraction 0.2857142857 --seed 3
```

The baseline VCF was checked with the supplied validator:

```bash
python3 - <<'PY'
import sys,pathlib
sys.path.insert(0,'..')
import score
score.validate_vcf(pathlib.Path('baseline.vcf'),score.read_contig(pathlib.Path('../dev/mini/ref.fa'),'chr20'))
print('VCF integrity OK')
PY
```

### Additional checkpoint commands

Each command below was executed during development; `variantcaller/build.sh` was rerun after source changes.

```bash
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa fragment1.vcf 8 >fragment1.stdout 2>fragment1.log
python3 variantcaller/evaluate.py fragment1.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed fragment1
/usr/bin/time -v variantcaller/run.sh dev10x.bam ../dev/mini/ref.fa dev10x_fragment1.vcf 8 >dev10x_fragment1.stdout 2>dev10x_fragment1.log
python3 variantcaller/evaluate.py dev10x_fragment1.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed dev10x_fragment1
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa partial1.vcf 8 >partial1.stdout 2>partial1.log
python3 variantcaller/evaluate.py partial1.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed partial1
/usr/bin/time -v variantcaller/run.sh dev10x.bam ../dev/mini/ref.fa dev10x_partial1.vcf 8 >dev10x_partial1.stdout 2>dev10x_partial1.log
python3 variantcaller/evaluate.py dev10x_partial1.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed dev10x_partial1
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa partial2.vcf 8 >partial2.stdout 2>partial2.log
python3 variantcaller/evaluate.py partial2.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed partial2
AURORA_DEBUG=1 /usr/bin/time -v variantcaller/run.sh dev10x.bam ../dev/mini/ref.fa dev10x_partial2.vcf 8 >dev10x_partial2.stdout 2>dev10x_partial2.log
python3 variantcaller/evaluate.py dev10x_partial2.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed dev10x_partial2
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa partial3.vcf 8 >partial3.stdout 2>partial3.log
python3 variantcaller/evaluate.py partial3.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed partial3
/usr/bin/time -v variantcaller/run.sh dev10x.bam ../dev/mini/ref.fa dev10x_partial3.vcf 8 >dev10x_partial3.stdout 2>dev10x_partial3.log
python3 variantcaller/evaluate.py dev10x_partial3.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed dev10x_partial3
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa clips1.vcf 8 >clips1.stdout 2>clips1.log
python3 variantcaller/evaluate.py clips1.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed clips1
/usr/bin/time -v variantcaller/run.sh dev10x.bam ../dev/mini/ref.fa dev10x_clips1.vcf 8 >dev10x_clips1.stdout 2>dev10x_clips1.log
python3 variantcaller/evaluate.py dev10x_clips1.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed dev10x_clips1
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa clips2.vcf 8 >clips2.stdout 2>clips2.log
python3 variantcaller/evaluate.py clips2.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed clips2
/usr/bin/time -v variantcaller/run.sh dev10x.bam ../dev/mini/ref.fa dev10x_clips2.vcf 8 >dev10x_clips2.stdout 2>dev10x_clips2.log
python3 variantcaller/evaluate.py dev10x_clips2.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed dev10x_clips2
/usr/bin/time -v variantcaller/run.sh dev10x_seed2.bam ../dev/mini/ref.fa seed2_clips2.vcf 8 >seed2_clips2.stdout 2>seed2_clips2.log
python3 variantcaller/evaluate.py seed2_clips2.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed seed2_clips2
/usr/bin/time -v variantcaller/run.sh dev10x_seed3.bam ../dev/mini/ref.fa seed3_clips2.vcf 8 >seed3_clips2.stdout 2>seed3_clips2.log
python3 variantcaller/evaluate.py seed3_clips2.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed seed3_clips2
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa phase1.vcf 8 >phase1.stdout 2>phase1.log
python3 variantcaller/evaluate.py phase1.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed phase1
/usr/bin/time -v variantcaller/run.sh dev10x.bam ../dev/mini/ref.fa dev10x_phase1.vcf 8 >dev10x_phase1.stdout 2>dev10x_phase1.log
python3 variantcaller/evaluate.py dev10x_phase1.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed dev10x_phase1
/usr/bin/time -v variantcaller/run.sh dev10x_seed2.bam ../dev/mini/ref.fa seed2_phase1.vcf 8 >seed2_phase1.stdout 2>seed2_phase1.log
python3 variantcaller/evaluate.py seed2_phase1.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed seed2_phase1
/usr/bin/time -v variantcaller/run.sh dev10x_seed3.bam ../dev/mini/ref.fa seed3_phase1.vcf 8 >seed3_phase1.stdout 2>seed3_phase1.log
python3 variantcaller/evaluate.py seed3_phase1.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed seed3_phase1
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa indexed.vcf 8 >indexed.stdout 2>indexed.log
python3 variantcaller/evaluate.py indexed.vcf ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed indexed
```

### Final relocation and verification commands

From `work/`:

```bash
python3 - <<'COPY'
import shutil
shutil.copytree('variantcaller','relocation check/variantcaller',dirs_exist_ok=True,ignore=shutil.ignore_patterns('aurora','__pycache__'))
COPY
python3 variantcaller/dev_subset.py ../dev/mini/reads.bam header_hifi.bam --platform PACBIO
python3 variantcaller/dev_subset.py ../dev/mini/reads.bam header_ont.bam --platform ONT
python3 variantcaller/dev_subset.py ../dev/mini/reads.bam header_nopl.bam --platform NONE
python3 variantcaller/dev_long_smoke.py ../dev/mini/reads.bam ../dev/mini/ref.fa long_hifi.bam --platform PACBIO
python3 variantcaller/dev_long_smoke.py ../dev/mini/reads.bam ../dev/mini/ref.fa long_ont.bam --platform ONT
python3 variantcaller/dev_long_smoke.py ../dev/mini/reads.bam ../dev/mini/ref.fa insertion_hifi.bam --platform PACBIO --insertion-test
python3 variantcaller/dev_long_smoke.py ../dev/mini/reads.bam ../dev/mini/ref.fa insertion_ont.bam --platform ONT --insertion-test
```

The last two `long_*.bam` parser inputs originally contained two primary reads and no marker. The later `probe_*.bam` inputs below add the marker and probe read. These script revisions were functional-test improvements, not accuracy measurements.

With working directory `work/relocation check`:

```bash
variantcaller/build.sh >build.log 2>&1
/usr/bin/time -v variantcaller/run.sh ../../dev/mini/reads.bam ../../dev/mini/ref.fa 'final calls.vcf' 8 >final.stdout 2>final.log
/usr/bin/time -v variantcaller/run.sh ../dev10x.bam ../../dev/mini/ref.fa final_seed1.vcf 8 >final_seed1.stdout 2>final_seed1.log
/usr/bin/time -v variantcaller/run.sh ../dev10x_seed2.bam ../../dev/mini/ref.fa final_seed2.vcf 8 >final_seed2.stdout 2>final_seed2.log
/usr/bin/time -v variantcaller/run.sh ../dev10x_seed3.bam ../../dev/mini/ref.fa final_seed3.vcf 8 >final_seed3.stdout 2>final_seed3.log
variantcaller/run.sh ../long_hifi.bam ../../dev/mini/ref.fa final_long_hifi.vcf 8 >final_long_hifi.stdout 2>final_long_hifi.log
variantcaller/run.sh ../long_ont.bam ../../dev/mini/ref.fa final_long_ont.vcf 8 >final_long_ont.stdout 2>final_long_ont.log
variantcaller/run.sh ../insertion_hifi.bam ../../dev/mini/ref.fa final_insertion_hifi.vcf 8 >final_insertion_hifi.stdout 2>final_insertion_hifi.log
variantcaller/run.sh ../insertion_ont.bam ../../dev/mini/ref.fa final_insertion_ont.vcf 8 >final_insertion_ont.stdout 2>final_insertion_ont.log
variantcaller/run.sh ../header_hifi.bam ../../dev/mini/ref.fa final_header_hifi.vcf 8 >final_header_hifi.stdout 2>final_header_hifi.log
variantcaller/run.sh ../header_ont.bam ../../dev/mini/ref.fa final_header_ont.vcf 8 >final_header_ont.stdout 2>final_header_ont.log
variantcaller/run.sh ../header_nopl.bam ../../dev/mini/ref.fa final_header_nopl.vcf 8 >final_header_nopl.stdout 2>final_header_nopl.log
cmp 'final calls.vcf' final_header_nopl.vcf
variantcaller/run.sh ../../dev/mini/reads.bam ../../dev/mini/ref.fa final_one_thread.vcf 1 >final_one_thread.stdout 2>final_one_thread.log
cmp 'final calls.vcf' final_one_thread.vcf
```

Back in `work/`:

```bash
python3 variantcaller/dev_long_smoke.py ../dev/mini/reads.bam ../dev/mini/ref.fa probe_hifi.bam --platform PACBIO
'relocation check/variantcaller/run.sh' probe_hifi.bam ../dev/mini/ref.fa probe_hifi.vcf 8 >probe_hifi.stdout 2>probe_hifi.log
python3 variantcaller/dev_long_smoke.py ../dev/mini/reads.bam ../dev/mini/ref.fa probe_ont.bam --platform ONT
'relocation check/variantcaller/run.sh' probe_ont.bam ../dev/mini/ref.fa probe_ont.vcf 8 >probe_ont.stdout 2>probe_ont.log
python3 variantcaller/evaluate.py 'relocation check/final calls.vcf' ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed final
python3 variantcaller/evaluate.py 'relocation check/final_seed1.vcf' ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed final_seed1
python3 variantcaller/evaluate.py 'relocation check/final_seed2.vcf' ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed final_seed2
python3 variantcaller/evaluate.py 'relocation check/final_seed3.vcf' ../dev/mini/truth.vcf.gz ../dev/mini/ref.fa ../dev/mini/confident.bed final_seed3
g++ -O1 -g -std=c++17 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer variantcaller/caller.cpp -o aurora_sanitize
python3 - <<'SANITIZE'
import gzip,os,subprocess
os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:8])
for bam,out in [('../dev/mini/reads.bam','sanitized_final.vcf'),('probe_ont.bam','sanitized_probe.vcf'),('insertion_ont.bam','sanitized_insertion.vcf')]:
 with open(out+'.log','w') as log:
  p=subprocess.Popen(['./aurora_sanitize','../dev/mini/ref.fa',out,'8'],stdin=subprocess.PIPE,stderr=log)
  with gzip.open(bam,'rb') as f:
   while block:=f.read(1048576):p.stdin.write(block)
  p.stdin.close()
  code=p.wait()
  if code:raise SystemExit(code)
 print(out,'sanitizers passed')
SANITIZE
mv variantcaller/aurora aurora_development_binary
python3 variantcaller/dev_verify.py ../score.py ../dev/mini/ref.fa --vcf-dir 'relocation check' --vcf sanitized_final.vcf sanitized_probe.vcf sanitized_insertion.vcf --probe probe_hifi.vcf probe_ont.vcf --insertion 'relocation check/final_insertion_hifi.vcf' 'relocation check/final_insertion_ont.vcf' --package variantcaller >final_verification.log
```

The sanitizer runs exited successfully without diagnostics. The relocation build succeeded without downloading anything; the build output remained inside its copied tool directory. The submitted package contains source and build instructions, with the development executable moved outside it.

## References

The [SAM/BAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf), especially the BAM record layout and section 4.2.2 on CG:B:I, was consulted for format behavior. [Li, 2011, *A statistical framework for SNP calling, mutation discovery, association mapping and population genetical parameter estimation from sequencing data*](https://academic.oup.com/bioinformatics/article/27/21/2987/217423) was consulted as background for genotype likelihoods and sequencing/mapping uncertainty. [Sereika et al., 2022, R10.4 sequencing and homopolymer accuracy](https://www.nature.com/articles/s41592-022-01539-7) provided background on run-length-dependent ONT errors; the caller's numerical parameters were not estimated from that paper's data. No competing caller or library implementation was copied, linked, or invoked.

## Development results

All sample-accuracy measurements used the supplied development slice or subsets derived from its read names. Separate synthetic functional checks used sequence taken from the supplied reference; no external dataset was used. `evaluate.py` compares normalized alternate alleles and their diploid dosage inside `confident.bed`, decomposing equal-length substitutions into SNPs. It is a local proxy: it does not implement hap.py/vcfeval's general haplotype equivalence. There are 1,356 scored SNP alleles and 251 scored indel alleles under this proxy; these are allele counts, not the official truth-record count.

| Checkpoint | SNP F1 | Indel F1 | Mean F1 | Wall seconds | Peak RSS KiB |
|---|---:|---:|---:|---:|---:|
| Initial pileup baseline | 0.994495 | 0.888889 | 0.941692 | 1.27 | 169060 |
| Repeat-spanning realignment | 0.994495 | 0.986028 | 0.990262 | 1.56 | 169432 |
| Joint local haplotypes | 0.996690 | 1.000000 | 0.998345 | 1.43 | 172524 |
| Padded partial reads and fragment SNP model (`partial3`) | 0.999631 | 1.000000 | 0.999816 | 1.63 | 171940 |
| Clip candidate recovery (`clips1`) | 0.999631 | 1.000000 | 0.999816 | 2.20 | 175024 |
| Final, fresh relocated build | 1.000000 | 1.000000 | 1.000000 | 2.50 | 146608 |

The clip-recovery change did not change scored calls in this slice and increased its runtime; it was retained to address candidate loss at clipped alignments outside this small development window. The full-depth `clips1` result had 1,356/1/0 SNP TP/FP/FN and 251/0/0 indel TP/FP/FN, with zero genotype mismatches under the proxy.

The first deterministic 2/7 fragment subset retained 74,755 of 261,762 BAM alignments, including records later filtered by the caller. The initial low-depth result was SNP F1 0.925292 and indel F1 0.844944. At `clips1`, these became 0.965051 and 0.918239 (mean 0.941645); its timed run was 0.99 seconds and 129064 KiB peak RSS. This is a simulated reduction of the supplied Illumina slice, not a measurement on the hidden difficult-region 10x set.

The final build had 1,356/0/0 SNP TP/FP/FN and 251/0/0 indel TP/FP/FN on the full slice, with zero genotype mismatches under the proxy. The three downsampling seeds gave the following final results; all use the same supplied sample and truth and are not independent validation cohorts:

| Approximate 10x subset | Retained BAM records | SNP F1 | Indel F1 | Mean F1 | Wall seconds | Peak RSS KiB |
|---|---:|---:|---:|---:|---:|---:|
| Seed 1 | 74755 | 0.965828 | 0.946281 | 0.956055 | 1.01 | 98976 |
| Seed 2 | 75210 | 0.961567 | 0.946721 | 0.954144 | 1.01 | 99992 |
| Seed 3 | 74928 | 0.954683 | 0.927536 | 0.941110 | 0.91 | 99160 |

Genotype mismatch counts in these subsets were respectively 20/2, 18/4, and 26/5 for SNP/indel alleles. These counts are not the official scorer's genotype-error-rate metric. Wall time and maximum RSS are the values reported by `/usr/bin/time -v` for the complete `run.sh` command, including reference loading, BAM decompression, and VCF writing. The filesystem cache was not flushed. Final timing used eight threads and a source-only copy rebuilt in a directory containing a space. Reducing the pileup data structure and indexing long CIGARs improved memory use; long-chromosome scaling was not measured.

### Functional verification

The supplied `validate_vcf` checker passed on the full-depth output, all three final subsets, all header/platform smoke outputs, and the reference-derived long-read tests. Additional checks require exactly two genotype indexes and zero REF mismatches. One-thread and eight-thread outputs were byte-identical, and removing the PL field produced the identical Illumina output.

Reference-derived parser tests contain two 500 kb reads, mixed soft/hard clips, a 75,004-operation CG CIGAR, a supplementary record, and a short probe read. A marker SNP requires all three primary reads to be processed to reach the caller's depth threshold. Both PACBIO and ONT modes recovered that SNP as 1/1 and retained three primary alignments. A separate constructed test has 35 reference-derived 20 kb reads, 17 with a 50-base insertion and two distinct sequence errors in each insertion observation. Both modes recovered the correct consensus insertion as 0/1. These are controlled functional tests, not measurements of real long-read calling accuracy. Header-only PACBIO/ONT copies of the Illumina BAM exercised nonempty platform-specific calling paths and were checked for VCF integrity only.

AddressSanitizer and UndefinedBehaviorSanitizer checks were run on the supplied full slice, the extended-CIGAR probe, and the noisy-insertion test. All three runs exited successfully without sanitizer diagnostics.

Official hap.py/vcfeval scores, whole-chr20 runtime and RAM, real HiFi and ONT accuracy, and comparisons against established callers have not been measured: those datasets and the official evaluation tools were not supplied. No superiority claim is inferred from this development proxy. The small window was used during tuning and is not an independent validation cohort.

## Limits

AuroraSmall is restricted to diploid germline small variants on chr20 and one platform per BAM. It does not call structural variants, copy-number changes, mosaicism, or somatic variants. It does not use other reference contigs to resolve ambiguous mapping and rejects supplementary alignments, losing some evidence around split long reads. MAPQ-zero evidence is excluded. Repeats without distinguishing read sequence remain difficult. Hypothesis caps, a 100-base gap-candidate limit, and bounded active-region sizes can miss long or complicated events. Low coverage can leave an allele unobserved or make its genotype uncertain.

Platform-specific long-read error settings are heuristic because no real long-read development data were supplied. ONT homopolymer length errors and systematic read errors may remain problematic. Local haplotype representations can differ from truth representations, so the exact-allele proxy can disagree with official scoring. All retained reads are held in RAM; whole-chromosome memory use was not measured. QUAL/GQ have not been calibrated as posterior error probabilities.
