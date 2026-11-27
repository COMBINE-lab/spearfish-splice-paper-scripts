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
| `ablate.sh` | this work with one part of the method switched off at a time; also the annotation given as its introns alone (`ref/human/introns.bed`, made by the script) |
| `discover.sh <species> <set>` | transcript discovery by IsoQuant from each mapper's alignments, scored by exact intron chain |
| `sim/addtails.py` | adds a poly(A) tail to every read of a simulated set |
| `idxtime.sh <species>...` | build time, peak memory and size of each tool's index |
| `collect.py <W>` | all runs into `results/runs.tsv` and a Markdown summary |
| `eval/`, `sim/` | scoring and simulation helpers |

## From a work directory to the paper's tables

Set `W` to a work directory with room for the references, reads and outputs, and set the tool
paths in `config.sh`. Not everything is fetched yet: the human reference, the spike-in genome,
the NanoSim models and the real read sets are linked from local paths in `refs.sh`, `full.sh`
and `config.sh`, and those paths have to be replaced by downloads from the accessions before
the repository is released. Every script skips what is already done, so each can be run again after an
interruption. Timing steps should run on an otherwise idle machine.

```sh
./fetch_mouse.sh && ./fetch_fly.sh   # references that are not downloaded by refs.sh
./full.sh                            # human and mouse: steps 1 to 8 below
./fly.sh                             # the third species
./ablate.sh                          # one part of the method off at a time
./collect.py $W                      # results/runs.tsv and results/summary.md
```

A snapshot for the paper is `$W/results/{runs.tsv,summary.md,versions.txt,tails.*.txt}`,
`$W/timing/` and `$W/ablate/summary.tsv` (as `ablation.tsv`), copied to `results/<spearfish
commit>/` in the paper's repository. There `make tables` writes every table from the snapshot
and `make figures` draws Figure 3 from it.

## One command per table and figure

Each command below produces the runs behind one table or figure; `collect.py $W` then puts them
in the snapshot. `<sp>` is `human`, `mouse` or `fly`, `<set>` one of `ont95 ont90 hifi ns_cdna
ns_drna` or a real read set, `<tool>` one of `sf mm2 bf ultra`, and `<ann>` one of `none full
held`. Table and figure names are the labels in the paper's source.

| Paper | Command (after `refs.sh <sp>` and the simulation of the set) |
|---|---|
| Fig. 3a; `tab:sim`, `tab:simmouse`, `tab:simfly` (exact intron chains) | `run.sh <tool> <sp> <set> <ann>` for every tool, simulated set and annotation |
| `tab:locus`, `tab:jprec`, `tab:jrec` and the fly tables of the same measures | the same runs; other columns of `runs.tsv` |
| Fig. 3b; `tab:exon` (exons by length) | the same runs for `human ont95` |
| `tab:novel`, `tab:novelmouse` (junctions outside the annotation) | the same runs with `<ann>` = `held` |
| `tab:real`, `tab:realcounts` (real reads) | `run.sh <tool> <sp> <real set> none` and `... full` |
| Genes and processed copies (numbers in the text) | `tails.sh mouse cdna_r10` |
| `tab:quant`, `tab:quantmouse`, `tab:quantfly`, `tab:spearman`, `tab:spearmanmouse` | `quant.sh <sp> <set>` for every simulated set |
| `tab:spike` (spike-ins) | `quant.sh sgnex cdna_uhrr` and `quant.sh sgnex cdna_lb` |
| `tab:ablation`, `tab:ablationexons`, `tab:ablationfly`, `tab:ablationcopy` | `ablate.sh` |
| Fig. 3c; `tab:time`, `tab:output` (time and memory) | `timing.sh human ont95.t100k 3 1 8 32`, and the same for `hifi.t100k`, `cdna_lb`, `pacbio` |
| `tab:index` (index construction) | `idxtime.sh human mouse` |
| `tab:discovery` (transcript discovery, IsoQuant) | `discover.sh human hifi` and `discover.sh human ns_cdna` |
| `tab:discoveryspike` (discovery on spike-ins) | `discover.sh sgnex cdna_uhrr` and `discover.sh sgnex cdna_lb` |
| `tab:tailed` (reads with poly(A) tails added) | `sim/addtails.py` for `hifi`, `ont95`, `ns_cdna` (sets `*_pa`), then `run.sh <tool> human <set>_pa none` and `... full` |
| `tab:base` (base-level alignments) | `run.sh sfb <sp> <set> none`, then `baselevel.sh <sp> <set>` |

The simulated sets come from `simulate.sh <sp> 500000 ont95 ont90 hifi` and
`simulate_nanosim.sh sim <sp> 500000`. The `.t100k` sets are the first 100,000 reads of a
simulated set (`full.sh`, step 7). Figures 1 and 2 are diagrams and are drawn by scripts in the
paper's repository.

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
