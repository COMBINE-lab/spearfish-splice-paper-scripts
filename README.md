# Spliced genome mapping benchmark: scripts

Scripts that produce the benchmark of spliced genome mapping of long RNA-seq reads: this work
(the `genome-mapping` branch of spearfish), minimap2, bonefish and uLTRA.

Data and outputs live outside this repository, under the work directory `W` set in `config.sh`.
Nothing here holds results.

| Script | What it does |
|---|---|
| `config.sh` | paths, tool binaries, thread count |
| `fetch_mouse.sh` | GRCm39 + GENCODE vM39, checksums verified |
| `refs.sh <species>` | one reference layout per species; every tool's index, timed |
| `simulate.sh <species> <n> [sets]` | PBSIM3 reads from annotated transcripts, with genome truth |
| `run.sh <tool> <species> <set> <ann>` | one mapping run, timed and scored |
| `quick.sh` | the first quick pass: every tool on every set, about 200k reads each |
| `quant.sh <species> <set>` | quantification downstream of each mapper, against simulated truth |
| `baselevel.sh <species> <set>` | base-level alignments compared with minimap2's |
| `fetch_fly.sh`, `fly.sh` | the third species (*Drosophila melanogaster*, BDGP6.54): reference, simulation, every tool |
| `ablate.sh` | this work with one part of the method switched off at a time |
| `idxtime.sh <species>...` | build time, peak memory and size of each tool's index |
| `collect.py <W>` | all runs into `results/runs.tsv` and a Markdown summary |
| `eval/`, `sim/` | scoring and simulation helpers |

Experiments (the planned main results):

1. Accuracy on simulated reads by error profile and species: read placement, exact intron chains, junction precision and recall.
2. Exon recovery by exon length (internal exons and read-end blocks).
3. Known and novel junctions: each tool without annotation, with it, and with a fifth of the transcripts withheld.
4. Real reads of recent chemistries: junctions against the annotation.
5. Spike-ins: junction exactness and isoform quantification (not in the quick pass yet).
6. Quantification downstream of each mapper through one projection.
7. Speed and memory, with block-level and base-level output apart.
8. Base-level alignment against minimap2's.

`ann` is `none`, `full` or `held`. uLTRA needs an annotation, so it has no `none` runs.

## Mouse real read sets (first 200,000 reads of each run)

| name | run | notes |
|---|---|---|
| `mouse.cdna_r10` | SRR30838346 | ONT PCR cDNA, R10.4.1; short reads, lower quality |
| `mouse.cdna_r10q` | SRR34326024 | ONT R10.4.1, SMART-Seq cDNA with UMIs, native barcoding; adapters left on |
| `mouse.drna004` | SRR36616554 | ONT direct RNA004, unfiltered |
| `mouse.drna004q` | SRR36616554 | the same run, reads with mean quality >= 10 |
| `mouse.drna004m` | SRR40349758 | ONT direct RNA004, pass reads as deposited |
| `mouse.pacbio` | ERR14205080 | PacBio Kinnex, segmented reads before primer removal and refine |
| `mouse.pacbio_flnc` | ERR17701898 | PacBio Kinnex, full-length non-chimeric reads |
