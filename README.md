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
