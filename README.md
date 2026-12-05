## Table of Contents

   * [What it does](#what-it-does)
   * [Input data](#input-data)
   * [Installation](#installation)
   * [Step 0: get and trim the reads](#step-0-get-and-trim-the-reads)
   * [Route 1: reference-guided](#route-1-reference-guided)
   * [Route 2: de novo](#route-2-de-novo)
   * [Outputs](#outputs)
   * [The example data](#the-example-data)
   * [FAQ](#faq)
   * [soi-wgdi subcommands](#soi-wgdi-subcommands)
   * [Per-chromosome trees](#per-chromosome-trees)
   * [Ks between subgenomes](#ks-between-subgenomes-ks)

## What it does

A polyploid lineage keeps several **subgenomes**: after a whole-genome duplication it carries
two, three or five copies of most genes, one copy per subgenome. For one reference species
those copies have already been assigned, and that assignment is the starting point here: the
file `pre-study/merged.alignment.csv`, described under *Input data*.

The question this repository answers is narrower than "are there several subgenomes": **does
a species known only from sequencing reads share that duplication?** If it does, its genes
should fall into the same subgenomes, i.e. each of its copies should be sister to the
corresponding copy of the reference instead of the sample's copies being sisters to each
other.

So the work is (i) to decide, for every reference gene family, which copy a read-derived
sequence of the sample belongs to, and (ii) to build trees that show whether that assignment
recovers the reference's subgenomes.

The name: "subgenome mapping" is that assignment — the sample's sequence evidence onto the reference
subgenomes, one sequence per matrix cell where the evidence allows it. It is not every gene: a gene
orthologous to several copies at once, or to none, stays unassigned (that is what the empty cells
and the `conflict` rows of the audit table are). Route 1 splits it into two steps and starts from
reads: the reads first compete for the reference copies (`compmap`), and the copies assembled from
those reads become matrix columns (`baitmap`). Route 2 assigns the sample's own assembled genes by
orthology (`orthomap`). Read mapping is a part of the mapping, not the whole of it. Two routes do (i) differently:

| route | idea | script |
|---|---|---|
| 1, reference-guided | reads compete for all copies of the reference; a read is assigned to at most one copy, that copy is assembled from those reads, and `baitmap` carries the result into the matrix | `pipeline-refguided.sh` |
| 2, de novo | the sample is assembled and annotated on its own, and its genes are assigned to the copies by orthology | `pipeline-denovo.sh` |

Route 1 keeps the per-copy depth, so it is the route that can test the duplication; route 2 never
uses the reference for assembly, only for the assignment afterwards. Both write the same matrix
format, so samples of both can end up in one tree.

```mermaid
flowchart TD
    A["species.design: run accession, species id, reference, WGS or HybSeq"] --> B["src/get_reads.sh<br/>reads/RUN_1.fastq.gz, RUN_2.fastq.gz"]
    B --> C["src/trim_reads.sh (fastp)<br/>reads/RUN_clean_1.fastq.gz, RUN_clean_2.fastq.gz"]
    C --> R1a
    C --> R2a

    subgraph R1["Route 1: reference-guided"]
        R1a["compmap<br/>every read competes for all copies of the reference"]
        R1b["HybPiper<br/>one assembly per copy, from that copy's reads"]
        R1c["baitmap<br/>those copies become new matrix columns"]
        R1a --> R1b --> R1c
    end

    subgraph R2["Route 2: de novo"]
        R2a["megahit<br/>assemble the sample from its own reads"]
        R2b["MetaEuk<br/>gene models, reference proteins as evidence"]
        R2c["OrthoFinder then orthomap<br/>each sample gene into its family x copy cell"]
        R2a --> R2b --> R2c
    end

    R1c --> M["one matrix: rows = gene families, columns = subgenome copies, cells = gene ids<br/>the reference assignment is already in it - that is the premise"]
    R2c --> M
    M --> T["soi-wgdi genetrees<br/>one tree per gene family (proteins)"]
    T --> S1["astral-hybrid<br/>subgenome tree"]
    T --> S2["iqtree2<br/>ML tree on the concatenation"]
    S1 --> O["species.reference-subgenome.*<br/>reference-subgenome.* (all samples of a reference)"]
    S2 --> O
```

Each step below is a loop over `species.design`; the two `pipeline-*.sh` are those loops plus one
combined tree per reference.

## Input data

One file drives everything, `species.design`: four columns, TAB separated, **no header, no
comments**, one line per sample:

```
SRR34069007	Triplochiton_scleroxylon	Reevesia_pubescens	WGS
ERR7599640	Ungeria_floribunda	Reevesia_pubescens	HybSeq
```

1. **col1, run accession** — locates the reads at ENA/NCBI. If you already have filtered reads,
   name them `reads/<col1>_clean_1.fastq.gz` and `_clean_2.fastq.gz` and skip Step 0 entirely.
   Single-end data is fine too: only `reads/<col1>_clean_1.fastq.gz` needs to exist, and every
   step then runs on that one file.
2. **col2, species id** — the label of this sample in the output. Matrix columns become
   `<species id>_<subgenome>`; de novo gene ids become `<species id>|g000001`. A species
   sequenced twice needs two ids (`_WGS`, `_1`, `_2`).
3. **col3, reference species** — whose subgenome copies are columns of the matrix. These
   copies are the baits (route 1) and the assignment target (route 2).
4. **col4, library type** — `WGS` or `HybSeq`; only printed with the log line, it tells the
   reader how far the assembly of route 2 can reach.

The reference side is the directory `pre-study/`:

| file | content |
|---|---|
| `merged.alignment.csv` | subgenome-assigned matrix, the output format of `wgdi -a`: one row per gene family, one **column per subgenome copy**, a cell = gene id or empty; it can be produced by the [subgenome_phasing pipeline](https://github.com/zhangrengang/subgenome_phasing_example) |
| `rename.list` | column names of that matrix, line *n* = column *n*, name = the second field (the first is just a running number) |
| `pep.faa` / `cds.fa` | proteins / CDS of every gene id that appears in the matrix |
| `all_species_gene.gff` | `contig  gene  start  end  strand` — only needed to split trees by chromosome |

col3 is not a free label — it is the **prefix of the copy columns in `rename.list`**: the copies
of a reference are the columns named `<col3>_<subgenome>` (the last `_` splits species from
subgenome), and the outgroup passed to the tree step is a column name exactly as written there.
With the example design that means `rename.list` must contain `Reevesia_pubescens_R`,
`Reevesia_pubescens_H` and `Theobroma_cacao`:

```
cut -f2 pre-study/rename.list | grep -E '^Reevesia_pubescens_|^Theobroma_cacao$'
```

For your own matrix, col3 and the outgroup are read **from these column names** — not guessed
from the species you happen to have sequenced.

The matrix decides which references a run can use: `merged.alignment.csv` must hold the copy
columns of the reference of every sample in the design. The example matrix has one reference
(*Reevesia pubescens*, `_R`/`_H`); a matrix built with several references works the same way —
all samples go into one matrix and one tree, each sample competing against its own reference.

Two naming conventions, and they are what the scripts themselves match on (not a requirement of
OrthoFinder or the tree tools):

- gene ids are `<species>|<gene id>` — the reference and outgroup proteins are filtered with
  `^>(<col3>|<outgroup>)\|`, so ids joined by `_` select nothing and the tree step silently gets
  an empty pep;
- a copy column is named `<species>_<subgenome>`, e.g. `Reevesia_pubescens_R` and
  `Reevesia_pubescens_H`. The species part is the name without its last `_<subgenome>`, and that
  is how the tree step decides which columns belong to this reference and to this sample; only
  the suffix is free (`_A/_B/_C` works the same way). A species without copies (the outgroup,
  `Theobroma_cacao`) is a single column matched by its full name.

## Installation

Two sources, and they do not overlap: the conda environment gives the **tools**, while
`soi-wgdi` itself is installed from the [SOI](https://github.com/zhangrengang/SOI) source tree
(`pip3 install .`), not from conda.

```
git clone https://github.com/zhangrengang/SOI.git
cd SOI
mamba env create -f OrthoIndex.yaml        # mafft, trimal, iqtree, orthofinder, blast, diamond…
mamba activate OrthoIndex
pip3 install .                             # soi-wgdi, from this checkout
```

The `soi` package on bioconda is a different, older snapshot and does not carry the subcommands
used here (`compmap`, `baitmap`, `orthomap`), so it is not an alternative to the `pip3`
step. Check the checkout you installed against these three names (here: 1.3.15):

```
python3 -c "from soi.__version__ import version; from soi.WGDI import Alignment; \
print(version, [n for n in ('compmap','baitmap','chrsplit','orthomap') if hasattr(Alignment,n)])"
# 1.3.15 ['compmap', 'baitmap', 'chrsplit', 'orthomap']
```

Everything the two routes need beyond that environment, in one conda call:

```
mamba install -n OrthoIndex -c bioconda bwa samtools spades exonerate aster megahit metaeuk
```

`astral-hybrid` (the species tree step) is one of the [ASTER](https://github.com/chaoszhang/ASTER)
binaries, shipped by the `aster` package.

That line installs current releases. The numbers in this README were produced with the versions
below — not pinned, so if your run disagrees, pin these first:

| tool | tested with | | tool | tested with |
|---|---|---|---|---|
| SOI (`soi-wgdi`) | 1.3.15 | | MEGAHIT | 1.2.9 |
| bwa | 0.7.17-r1188 | | MetaEuk | bba0d80 |
| samtools | 1.17 | | mafft | 7.515 |
| SPAdes (called by HybPiper) | 3.13.1 | | trimAl | 1.4.rev15 |
| exonerate | 2.2.0 | | IQ-TREE | 2.2.0.3 |
| HybPiper | 1.2 | | OrthoFinder | 3.1.5 (2.x results are read too) |
| ASTER (`astral-hybrid`) | v1.15.2.3 | | | |

Three of them are worth watching: HybPiper 1.2 is python2 and was written against SPAdes 3.x;
OrthoFinder 3 writes `Orthologues/<sp>.tsv` while 2.x writes `Orthologues_<sp>/` (`orthomap` reads
both, and the Results directory carries a date — let the glob pick it); ASTER ≥1.25 calls the same
weighted ASTRAL `wastral` and prints supports/branch lengths in another format.

Route 1 also needs [HybPiper](https://github.com/mossmatters/HybPiper) **1.x** — conda ships only
2.x, a different program. These steps use `reads_first.py --bwa --no-blast`,
`paralog_investigator.py` and the per-gene `<prefix>/<gene>/<prefix>/sequences/` layout that
`src/retrieve_copies.py` reads. Install 1.x from git, next to python2.7 + biopython:

```
git clone https://github.com/mossmatters/HybPiper.git
cd HybPiper && git checkout v1.2.0        # tested; v1.3.1 is the last 1.x
conda create -n hybpiper -c conda-forge -c bioconda python=2.7 biopython
export HYBPIPER=$PWD/bin                  # the directory holding reads_first.py
export PYTHON=/path/to/envs/hybpiper/bin/python
$PYTHON $HYBPIPER/reads_first.py --check-depend     # should not report missing dependencies
```

Nothing has to be made executable — both scripts are called through `$PYTHON`, and spades /
exonerate come from the OrthoIndex environment on `PATH`.

Step 0 uses only `curl`.

## Step 0: get and trim the reads

Download — for each run in the design, ask ENA (the SRA mirror) for its fastq links and fetch
them:

```
while read -r run sp ref dtype; do
	urls=$(curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${run}&result=read_run&fields=fastq_ftp&format=tsv" \
		| awk -F'\t' 'NR>1 && $2!="" {print $2}' | tr ';' '\n')
	i=0
	for u in $urls; do
		i=$((i+1))
		curl -s -L --retry 5 -C - -o reads/${run}_${i}.fastq.gz "https://${u}"
	done
done < species.design
```

Trim — adapters and low-quality 3' ends break both routes, so every run goes through fastp:

```
while read -r run sp ref dtype; do
	fastp --in1 reads/${run}_1.fastq.gz --in2 reads/${run}_2.fastq.gz \
		--out1 reads/${run}_clean_1.fastq.gz --out2 reads/${run}_clean_2.fastq.gz \
		--html reads/${run}.fastp.html --json reads/${run}.fastp.json \
		--cut_by_quality3 --cut_by_quality5 --n_base_limit 1 --length_required 60 \
		--correction --thread $ncpu
done < species.design
```

Single-end runs (one fastq) go through the same loop with `--in1/--out1` only; `src/trim_reads.sh` already does that. Both routes read the `*_clean_{1,2}.fastq.gz` files; the raw downloads stay next to them.
`src/get_reads.sh` and `src/trim_reads.sh` are these two loops plus an "already done, skip"
guard.

With the example design that gives `reads/SRR34069007_clean_{1,2}.fastq.gz` (WGS: 7.2 Gb + 6.7 Gb
download) and `reads/ERR7599640_clean_{1,2}.fastq.gz` (target capture, 0.3 Gb). Loaded runs are
large — if the reads are already filtered somewhere, link them as `*_clean_{1,2}.fastq.gz` and
start from the routes.

## Route 1: reference-guided

The point of this route is that **no read is allowed to support two copies**. Everything else
follows from that. Two variables are used by all steps below:

```
outgroup=Theobroma_cacao
ncpu=8
```

**Step 1 — competitive mapping.** Every CDS of the reference is a bait, including the families
that are incomplete there — a read has to compete with all copies, otherwise conserved genes pile
up on whichever bait exists. Only primary alignments are kept (a read pair lands on one reference
gene at most), and only genes whose copies are all present enter the bam:

```
while read -r run sp ref dtype; do
	r1=reads/${run}_clean_1.fastq.gz
	r2=reads/${run}_clean_2.fastq.gz
	[ -s "$r2" ] || r2=                 # single-end: one read file, mates stay unmapped
	soi-wgdi compmap pre-study/merged.alignment.csv pre-study/cds.fa \
		$r1 $r2 \
		colnames=pre-study/rename.list ref=$ref \
		prefix=out-refguided/$sp.$ref/$sp.$ref ncpu=$ncpu
done < species.design
```

The prefix decides where the bam of step 2 has to be, so keep the shape
`out-refguided/<species>.<reference>/<species>.<reference>`. Outputs in `out-refguided/$sp.$ref/`:

- `$sp.$ref.depth.tsv` — mean depth of every reference gene in every subgenome copy;
- `$sp.$ref.depth.pdf` — the same per copy. Read this first: if the copies are covered very
  unevenly, the sample either does not share the duplication or its reads are too shallow for
  this reference. An even profile proves nothing by itself;
- `$sp.$ref.target.cds` — baits of the retained genes, i.e. what step 2 assembles;
- `$sp.$ref.bam` — primary-only alignments of those baits.

**Step 2 — assemble each copy.** HybPiper runs with `--bwa --no-blast`, i.e. it reuses the bam
of step 1 instead of mapping again. Each bait becomes one gene directory with one SPAdes +
exonerate run, so every copy is assembled separately, from the reads that were assigned to it:

```
while read -r run sp ref dtype; do
	( cd out-refguided
	  touch dummy.fastq
	  $PYTHON $HYBPIPER/reads_first.py -r dummy.fastq -b $sp.$ref/$sp.$ref.target.cds \
		--prefix $sp.$ref --cpu $ncpu --bwa --no-blast
	  $PYTHON $HYBPIPER/paralog_investigator.py $sp.$ref )
	python3 src/retrieve_copies.py out-refguided/$sp.$ref
done < species.design
```

HybPiper must be started from the directory that *contains* `<prefix>/` and gets the bare
directory name as `--prefix` — that is why the loop starts with `cd out-refguided`.

HybPiper 2.x does the same job — `hybpiper assemble -t_dna $sp.$ref/$sp.$ref.target.cds --bwa
--start_from distribute_reads --prefix $sp.$ref` reuses the same bam, and its output layout is
unchanged, so `src/retrieve_copies.py` reads it as is. It is not the path these numbers come
from: 2.x wants python ≥3.9, `progressbar`, `pebble`, BBTools and exonerate 2.4.0 specifically,
and on this machine it stopped at that dependency check.

**Step 3 — `baitmap` every sample into one matrix.** There is no split by reference: every sample
goes into the same matrix (route 2 does the same through `orthomap`). `baitmap` appends one column
per copy of that sample's reference, sample after sample, carrying the previous matrix forward:

```
refs=$(awk '{print $3}' species.design | sort -u | tr '\n' ' ')
tag=$(echo $refs | tr ' ' '+')      # one reference: <ref>; several: <ref1>+<ref2>
ns=$(awk 'NF' species.design | wc -l)
aln=pre-study/merged.alignment.csv
cols=pre-study/rename.list
k=0
for sp in $(awk '{print $2}' species.design); do
	k=$((k+1))
	if [ $k -eq "$ns" ]; then
		ocsv=out-refguided/$tag-combined.alignment.csv
		ocol=out-refguided/$tag-combined.rename.list
	else
		ocsv=out-refguided/$tag.pass$k.alignment.csv
		ocol=out-refguided/$tag.pass$k.rename.list
	fi
	soi-wgdi baitmap $aln out-refguided/$sp.$ref.cds $sp colnames=$cols prefix=${ocsv%.alignment.csv}
	aln=$ocsv
	cols=$ocol
done
rm -f out-refguided/$tag.pass*
```

No `ref=` is needed: `compmap` wrote every bait id as `<ref>-<column>_XG<row>`, so `baitmap` takes
the part after the last `-` — `<column>_XG<row>` — and puts the sequence into row *row* of the new
column built from `rename.list` line *column*. The reference is in the ids, not in this call.

**Step 4 — subgenome tree.** The same three commands as route 2 step 5, on the matrix of step 3;
every column except the first (the anchor) enters the tree, and so do the pep of the reference(s),
the outgroup and every sample:

```
ind=$(seq -s, 2 $(wc -l < $cols))
refre=$(echo $refs | tr ' ' '|')      # several references: A|B|C, plus the outgroup
awk -v r="$refre" -v o="$outgroup" '/^>/{keep=($0 ~ ("^>(" r "|" o ")\\|"))} keep' pre-study/pep.faa > out-refguided/$tag-tree.pep.faa
for sp in $(awk '{print $2}' species.design); do
	cat out-refguided/$sp.$ref.pep >> out-refguided/$tag-tree.pep.faa
done

# 4a. one gene tree per family (mafft -> trimal -> iqtree), plus the concatenation
soi-wgdi genetrees out-refguided/$tag-combined.alignment.csv out-refguided/$tag-tree.pep.faa \
	colnames=$cols indice=$ind max_missing=0.5 ncpu=$ncpu tree_from=pep \
	outdir=out-refguided/$tag-subgenome.tmp \
	genetrees=out-refguided/$tag-subgenome.genetrees alignments=out-refguided/$tag-subgenome.alignments

# 4b. species tree from the gene trees
astral-hybrid --root $outgroup -t 8 -i out-refguided/$tag-subgenome.genetrees \
	> out-refguided/$tag-subgenome.astral-hyb

# 4c. ML tree on the concatenation (gappyout first). fasttree and iqtree answer the
#     same question from the same alignment -- run ONE of them
trimal -in out-refguided/$tag-subgenome.alignments -gappyout \
	> out-refguided/$tag-subgenome.alignments.trimal
#   iqtree (default in src/subgenome-tree.sh, MLTREE=iqtree):
iqtree2 -redo -s out-refguided/$tag-subgenome.alignments.trimal \
	-mset JTT -B 1000 -T $ncpu -o $outgroup \
	-pre out-refguided/$tag-subgenome.alignments.trimal.iqtree
#   ... or fasttree instead (MLTREE=fasttree):
#   fasttree out-refguided/$tag-subgenome.alignments.trimal \
#	| nw_reroot - $outgroup > out-refguided/$tag-subgenome.alignments.trimal.fasttree
```

What to look for: if the duplication is shared, the copies of a sample are **not** sisters — each
sits next to the corresponding reference subgenome. If they are sisters, that sample's copies do
not resolve into the reference subgenomes.

`pipeline-refguided.sh` is the two per-sample loops above (compmap, HybPiper), the `baitmap`
accumulation of step 3 and the tree of step 4; it calls `src/subgenome-tree.sh`, which is exactly
the 4a–4c block. One sample is enough — the loop
above degenerates to a single `baitmap`.

## Route 2: de novo

Here the sample is assembled and annotated on its own, and only then are its genes compared
with the reference — instead of assembling it on the reference baits as in route 1. Use it when
you want genes that are not limited to the reference baits (the sample's own assembly and
annotation), or when the sample is too divergent for the baits.

The three steps are separable:

- have an assembly → put it at `out-denovo/<species>/final.contigs.fa`, start at step 2;
- have gene models → write `out-denovo/<species>/<species>.pep` (ids `<species>|g…`), symlink it
  into `out-denovo/orthofinder-in/<species>.fasta`, start at step 3.

A `HybSeq` sample is treated like any other, but its reads cover only the captured genes, so its
assembly — and everything downstream — is limited to them.

**Step 1 — assembly.**

```
while read -r run sp ref dtype; do
	megahit_r1=reads/${run}_clean_1.fastq.gz
	if [ -s reads/${run}_clean_2.fastq.gz ]; then
		megahit -1 $megahit_r1 -2 reads/${run}_clean_2.fastq.gz -o out-denovo/$sp -t $ncpu
	else
		megahit -r $megahit_r1 -o out-denovo/$sp -t $ncpu        # single-end
	fi
done < species.design
```

**Step 2 — gene models.** MetaEuk predicts genes with the reference proteins as evidence, so
the genes found are the ones that can be compared with the reference copies. Protein and CDS
are then renumbered with one shared id series: one predicted gene carries the same id in both
files (`<species>|g000001` in `.pep` and in `.cds`), and the two files list the genes in the same
order. They stay in the sample's directory; the protein is linked into the OrthoFinder input
directory, one file per species named after the species:

```
while read -r run sp ref dtype; do
	awk -v r="$ref" '/^>/{keep=($0 ~ ("^>" r "\\|"))} keep' pre-study/pep.faa > out-denovo/$ref.evidence.faa
	metaeuk easy-predict out-denovo/$sp/final.contigs.fa out-denovo/$ref.evidence.faa \
		out-denovo/$sp/$sp.metaeuk out-denovo/$sp/tmp.metaeuk \
		--max-intron 50000 --metaeuk-tcov 0.4 --threads $ncpu
	mkdir -p out-denovo/orthofinder-in
	awk -v p="$sp" '/^>/{n++; printf ">%s|g%06d\n", p, n; next} {print}' \
		out-denovo/$sp/$sp.metaeuk.fas       > out-denovo/$sp/$sp.pep
	awk -v p="$sp" '/^>/{n++; printf ">%s|g%06d\n", p, n; next} {print}' \
		out-denovo/$sp/$sp.metaeuk.codon.fas > out-denovo/$sp/$sp.cds
	# a symlink, not a hardlink: step 2 can be re-run and rewrite $sp.pep, and only the
	# symlink follows the new file (a hardlink would silently keep the old inode)
	ln -sf ../$sp/$sp.pep out-denovo/orthofinder-in/$sp.fasta
done < species.design
```

**Step 3 — orthology.** One OrthoFinder run over the whole input directory — the proteins of every
reference in the design and the outgroup are added once, the sample files are already there from
step 2:

```
refs=$(awk '{print $3}' species.design | sort -u | tr '\n' ' ')
refre=$(echo $refs | tr ' ' '|')
tag=$(echo $refs | tr ' ' '+')          # one reference: <ref>; several: <ref1>+<ref2>
for r in $refs; do
	awk -v r="$r" '/^>/{keep=($0 ~ ("^>" r "\\|"))} keep' \
		pre-study/pep.faa > out-denovo/orthofinder-in/$r.fasta
done
awk -v o="$outgroup" '/^>/{keep=($0 ~ ("^>" o "\\|"))} keep' \
	pre-study/pep.faa > out-denovo/orthofinder-in/$outgroup.fasta
orthofinder -f out-denovo/orthofinder-in -t $ncpu
```

**Step 4 — assign genes to copies.** `soi-wgdi orthomap` turns the orthogroups into matrix
columns: a sample gene goes to at most one cell, a cell holds at most one gene, and the
reference genes keep their rows, so the matrix has the same shape as in route 1:

```
soi-wgdi orthomap pre-study/merged.alignment.csv out-denovo/orthofinder-in/OrthoFinder/Results_* \
	design=species.design colnames=pre-study/rename.list \
	out=out-denovo/$tag-orthomap.alignment.csv prefix=out-denovo/$tag-orthomap
```

It also writes `<prefix>.orthomap.tsv`, the audit table: one row per attempted assignment with
`status` (assigned / gene already used / cell already taken) and `kind` — `unique` = the sample
gene is orthologous to **one** reference copy, `same`/`conflict` = to several, so the cell is
decided by competition and ties by chance. The `unique` fraction is a result, not a quality flag:
a gene orthologous to both copies has no subgenome to be assigned to, which is what a sample
without the duplication looks like. Read it together with the number of families holding **two**
sample sequences (both sample columns filled in one row) and with the tree.

**Step 5 — subgenome tree.** The same three commands as route 1 step 4, on the orthomap
matrix; here the sample genes come from the de novo gene models, and every column except the
first (the anchor) goes into the tree:

```
aln=out-denovo/$tag-orthomap.alignment.csv
cols=out-denovo/$tag-orthomap.rename.list
ind=$(seq -s, 2 $(wc -l < $cols))

awk -v r="$refre" -v o="$outgroup" '/^>/{keep=($0 ~ ("^>(" r "|" o ")\\|"))} keep' \
	pre-study/pep.faa > out-denovo/$tag-tree.pep.faa
cat $(ls out-denovo/orthofinder-in/*.fasta | grep -vE "/($refre|$outgroup)\.fasta$") >> out-denovo/$tag-tree.pep.faa

soi-wgdi genetrees $aln out-denovo/$tag-tree.pep.faa \
	colnames=$cols indice=$ind max_missing=0.5 ncpu=$ncpu tree_from=pep \
	outdir=out-denovo/$tag-subgenome.tmp \
	genetrees=out-denovo/$tag-subgenome.genetrees alignments=out-denovo/$tag-subgenome.alignments
astral-hybrid --root $outgroup -t 8 -i out-denovo/$tag-subgenome.genetrees \
	> out-denovo/$tag-subgenome.astral-hyb
trimal -in out-denovo/$tag-subgenome.alignments -gappyout \
	> out-denovo/$tag-subgenome.alignments.trimal
# pick one: iqtree (below) or fasttree
iqtree2 -redo -s out-denovo/$tag-subgenome.alignments.trimal \
	-mset JTT -B 1000 -T $ncpu -o $outgroup \
	-pre out-denovo/$tag-subgenome.alignments.trimal.iqtree
# fasttree out-denovo/$tag-subgenome.alignments.trimal \
#	| nw_reroot - $outgroup > out-denovo/$ref-subgenome.alignments.trimal.fasttree
```



## Outputs

The two routes produce files with the same names (`<reference>-subgenome.*`), so they write to
different directories: route 1 to `out-refguided/`, route 2 to `out-denovo/`. Mixing them in one
directory would silently overwrite trees.

Route 1, in `out-refguided/`:

```
<species>.<reference>.depth.tsv/.depth.pdf       per-copy coverage of the reference genes
<species>.<reference>.cds/.pep                   assembled copies of this sample
<reference>-combined.alignment.csv/.rename.list  matrix with the columns of every sample
                                                (`<ref1>+<ref2>` if the design has several)
<reference>-subgenome.genetrees                  one tree per gene family
<reference>-subgenome.astral-hyb                 ASTRAL-hybrid subgenome tree
<reference>-subgenome.alignments*                protein concatenation (+ .trimal.iqtree.treefile,
                                                or .trimal.fasttree if MLTREE=fasttree)
```

Route 2, in `out-denovo/`:

```
<species>/final.contigs.fa                       assembly
<species>/<species>.pep/.cds/.gff                gene models, ids <species>|g000001…
<species>/<species>.metaeuk.*                    raw MetaEuk output (kept for tracing)
orthofinder-in/OrthoFinder/Results_*/            orthology
<reference>-orthomap.alignment.csv/.rename.list  matrix with the new columns
                                                (`<ref1>+<ref2>` if the design has several)
<reference>-orthomap.orthomap.tsv                assignment audit table
<reference>-subgenome.*                          subgenome tree
```

Trees are plain Newick. For figures use your own viewer (e.g.
[PhyTop](https://github.com/zhangrengang/phytop) or FigTree).

## The example data

`species.design` and `pre-study/` are a small real example: 300 gene families of the reference
*Reevesia pubescens* (its two subgenomes `_R` and `_H`), and two samples — *Triplochiton
scleroxylon* (`SRR34069007`, WGS, 7.2 + 6.7 Gb of sequence, ~5.9 GB on disk) and
*Ungeria floribunda* (`ERR7599640`, target capture, 0.3 Gb) — whose full runs are downloaded in step 0:

```
bash src/get_reads.sh species.design reads 4
bash src/trim_reads.sh species.design reads 8
bash pipeline-refguided.sh species.design 8
bash pipeline-denovo.sh species.design 8
```

Measured with `bash pipeline-refguided.sh` on the full design (594 baits = 297 families x R/H):

| | *Ungeria floribunda* | *Triplochiton scleroxylon* |
|---|---|---|
| subfamily of the sample | Helicteroideae (same as the reference) | Helicteroideae |
| library | HybSeq (target capture) | WGS |
| mean depth per subgenome copy | R 4.94x / H 5.25x | R 9.95x / H 14.70x |
| copies assembled (of 594 baits) | 198 | 568 |
| gene trees in the subgenome tree | 143 | 293 |
| topology | `(Ref_R, Ung_R)` and `(Ref_H, Ung_H)`, both pp = 1.000 | `(Tri_R, Tri_H)`, pp = 1.000, attached to one reference subgenome |

*Ungeria* resolves into the two reference subgenomes, *Triplochiton* keeps its copies together —
the two behaviours this pipeline is meant to separate. The combined tree of the same run:

```
(((Reevesia_R,Ungeria_R)1.000,((Triplochiton_R,Triplochiton_H)1.000,
   (Ungeria_H,Reevesia_H)1.000)1.000),Theobroma_cacao);     # lengths omitted, names shortened
```

Route 2 on the same sample: 50 gene models, 36 gene trees, 43 filled cells (R 20 / H 23) of which
only 6 families carry both copies; the audit table has 10 `unique` and 70 `conflict` links. One
sequence per family leaves nothing to assign uniquely, and the tree puts the two sample copies as
sisters, so this run cannot answer the question — see FAQ 4.

## FAQ

1. **The design file has no header and no comments.** A comment line would be read as a
   sample, and rows are read by position. Four TAB separated columns, as above.
2. **What are `_R` and `_H`?** The two subgenomes of the reference. A polyploid lineage keeps
   one copy of every gene per subgenome, so each copy is one matrix column named
   `<species>_<subgenome>`; the labels are free (`_A/_B/_C` works the same way), only the
   `<species>_<subgenome>` shape matters.
3. **Few genes assembled (route 1).** Look at `<species>.<reference>.depth.tsv` and
   `.depth.pdf` first: if the copies are covered very unevenly, the sample either does not
   share the duplication or its reads are too shallow for that reference. A target capture
   experiment covers only the captured genes.
4. **Almost no `unique` assignments (route 2).** Two readings, and the data separates them:
   the sample's genes may genuinely not be assignable to one copy — a gene orthologous to both
   copies is what "does not share the duplication" looks like — or the sample has the copies but
   its assembly merged the two homeologs. Count the rows where both sample columns are filled:
   if most families hold a single sequence, no assignment can be unique; if many hold two and
   still assign at random, the evidence is too thin (more families, a closer reference) and
   route 1 is the way to go.
5. **Re-running.** Neither pipeline checkpoints: steps overwrite their outputs (HybPiper itself
   skips genes it has already finished). Delete `out-refguided/` or `out-denovo/` for a clean run.
6. **Trees per chromosome.** `soi-wgdi chrsplit` splits the gene trees of
   `<prefix>-subgenome.tmp` by the chromosome of the reference genes in
   `all_species_gene.gff`; each part can be passed to `astral-hybrid` separately.

## soi-wgdi subcommands

Every call has the same shape — matrix first, then that subcommand's positional arguments, then
`key=value` options. An argument containing `=` is an option, so only the positional order
matters; `indice` counts from 1 and is the matrix column number, not the copy label.

```
soi-wgdi <subcommand> <alignment.csv> <positional ...> key=value ...
```

Only the five subcommands this repository calls are listed below; `soi-wgdi --help` and the
[SOI](https://github.com/zhangrengang/SOI) README cover the rest.

**compmap** — competitive mapping of reads against the reference copies.

```
soi-wgdi compmap <alignment.csv> <cds.fa> <read1.fq.gz> [<read2.fq.gz>] [options]
```

| option | default | meaning |
|---|---|---|
| `ref=` | required | reference species; its copy columns must be `<ref>_<copy>` |
| `prefix=` | stdout | writes `<prefix>.bait.fa/.bam/.kept.ids/.depth.tsv/.depth.pdf/.target.cds` |
| `all_genes=` | 0 | 0 = only genes whose every copy is present (bam, depth and target.cds alike); 1 = all genes |
| `min_frac=` | 1.0 | how many copies must be present: 1.0 = all, 0.8 = 4 of 5 |
| `ncpu=` | 8 | bwa/samtools threads |
| `title=` | none | title of the depth pdf (no title when omitted) |
| `copy_sep=` | `_` | separator between species and copy in the column names |

**baitmap** — append the assembled copies as new columns (`append_cols` is the old name).

```
soi-wgdi baitmap <alignment.csv> <seqfile .cds|.pep> <sample id> [options]
```

| option | default | meaning |
|---|---|---|
| `prefix=` | csv to stdout, no rename.list | writes `<prefix>.alignment.csv` + `<prefix>.rename.list` |
| `copy_sep=` | `_` | the copy is the part after the last separator in the ref column name |

Sequence ids must be `<sample>-<colnum>_XG<row>`, i.e. the bait ids `compmap` wrote.

**genetrees** — one gene tree per family, plus the concatenation.

```
soi-wgdi genetrees <alignment.csv> <pep.fa> [<cds.fa>] [options]
```

| option | default | meaning |
|---|---|---|
| `colnames=` | none — tips then come from the species part of the gene ids | `rename.list`; its column names become the tree tips |
| `indice=` | all columns | comma-separated 1-based columns to keep |
| `max_missing=` | 0.5 | drop families missing more than this fraction of taxa |
| `tree_from=` | `cds` | `pep` = protein alignment, iqtree `-mset JTT`; `cds` = pal2nal codon alignment, `-mset GTR` |
| `outdir=` | `genetrees` | per-family alignments and trees (the `.tmp` directory) |
| `genetrees=` | `sg.genetrees` | output gene trees, one Newick per line |
| `alignments=` | `sg.alignments` | concatenated alignment of the same families |
| `prefix=` | none | shorthand: sets the two above to `<prefix>.genetrees` / `.alignments` |
| `ncpu=` | 50 | parallel families |

`cds.fa` is only read when `tree_from=cds`; with `tree_from=pep` it can be omitted.

**orthomap** — fill the sample columns from orthology instead of from reads.

```
soi-wgdi orthomap <alignment.csv> <OrthoFinder Results dir> [options]
```

| option | default | meaning |
|---|---|---|
| `ref=` | all references of the design | one or several (`ref=A,B`); samples of each reference go into their own copy columns, usable rows are counted per reference |
| `design=` | none | `species.design`; only its rows with col3 == `ref`, and only species that have no column yet |
| `colnames=` | required | `rename.list` of that matrix |
| `out=` | `<alignment>-orthomap.csv` | output matrix |
| `prefix=` | `out` without `.csv` | side outputs: `<prefix>.rename.list`, `<prefix>.orthomap.tsv` |
| `all_genes=` | 0 | 0 = only rows where every ref copy is present; 1 = all rows |

**chrsplit** — split/merge the gene trees per reference chromosome (optional).

```
soi-wgdi chrsplit <alignment.csv> <all_species_gene.gff> <reference species> [options]
```

| option | default | meaning |
|---|---|---|
| `tmpdir=` | `<prefix>.tmp`, or `./tmp` without a prefix | the directory `genetrees` wrote its per-family files to |
| `anchor=` | the reference species argument | matrix column whose genes give the chromosome (e.g. `anchor=P_MK`) |
| `prefix=` | none | writes `<prefix>.<chrom>.genetrees` + `.alignments` |
| `colnames=` | required | must be the same matrix/colnames the `genetrees` run used, or the ids will not match |

It finds the per-family files by the matrix row id genetrees used (`XG<i>`), so both `tree_from`
modes work (`XG<i>.pep.aln.trimal*` or `XG<i>.cds.aln.trimal*`). The old order
(`chrsplit <alignment.csv> <tmpdir> <gff> <refsp>`) still parses.

## Per-chromosome trees

Does the assignment hold chromosome by chromosome? A genome-wide tree can hide the problem: one
subgenome split may be carried by a few chromosomes while others disagree (exchange between
subgenomes, or too few genes). `soi-wgdi chrsplit` splits the gene trees of a finished run by the
chromosome of the reference genes and lets you build one tree per chromosome.

It does not re-align or re-build anything: it reuses the per-family files the `genetrees` run left
in its tmp directory — `XG<i>.pep.aln.trimal` + `XG<i>.pep.aln.trimal.treefile` (`.cds.` when
`tree_from=cds`), one family per row. So that directory **must still exist** (do not delete
`<prefix>-subgenome.tmp` before this step), and the matrix and `rename.list` must be the ones that
run used. Given those plus a GFF that maps reference genes to chromosomes:

```
soi-wgdi chrsplit out-refguided/Reevesia_pubescens-combined.alignment.csv \
	pre-study/all_species_gene.gff Reevesia_pubescens \
	colnames=out-refguided/Reevesia_pubescens-combined.rename.list \
	tmpdir=out-refguided/Reevesia_pubescens-subgenome.tmp \
	prefix=out-refguided/Reevesia_pubescens-chr anchor=P_MK
```

The chromosome comes from one **anchor column** of the matrix — `anchor=<column name>`, the species whose
genes carry a chromosome in `all_species_gene.gff`. In the example matrix that is the first column,
`P_MK`; the reference species is not a column (its copies are `_R`/`_H`), so pass `anchor=P_MK`
explicitly. If you omit it, the positional reference-species argument is used as the anchor, and a
name that is not a column is rejected with the list of valid columns.

One tree per chromosome, from those per-chromosome gene trees:

```
for gt in out-refguided/Reevesia_pubescens-chr.*.genetrees; do
	pre=${gt%.genetrees}
	astral-hybrid --root $outgroup -t 8 -i $gt > $pre.astral-hyb
done
```

Outputs `out-refguided/<reference>-chr.<chrom>.genetrees`, `.alignments` and `.astral-hyb`. The
gene trees of a chromosome are re-concatenated from the same alignment files, so nothing is
re-aligned and the trees are directly comparable with the genome-wide one.

What to look for: in **every** chromosome the copies of a sample should sit next to the same
reference subgenome as in the genome-wide tree. A chromosome that instead groups the sample's copies
together (or attaches them to the other subgenome) means the assignment is not chromosome-wide —
either a real exchange/rearrangement or too few genes on that chromosome to resolve anything; report
the counts per chromosome, not just the genome-wide tree.

Only a chromosome-level reference makes this meaningful (in the example matrix every family is
anchored on `Pr1`, so the split yields a single tree — measured: 293 families, 7 skipped because
their anchor gene has no chromosome in `all_species_gene.gff`).

## Ks between subgenomes (`ks`)

The trees say *where* the copies attach; Ks says *how far apart* they are. That separates the two
things a shared tree can mean: if a sample really carries the same WGD, its two copies should be
about as diverged as the reference's two copies, and both should be clearly more diverged than the
orthologous pairs (reference copy vs sample copy).

```
soi-wgdi ks <alignment.csv> <cds.fa> <pep.faa> colnames=<rename.list> \
	col1=<column>[,<column>...] [col2=<column>[,<column>...]] \
	[prefix=<output>] [tmpdir=<dir>] [ncpu=1] [clean=1] [align_software=muscle|mafft]
```

| option | default | meaning |
|---|---|---|
| `col1=` | required | column(s) whose genes form the first side of every pair |
| `col2=` | `col1` | second side; omit it to pair columns **within** `col1` |
| `colnames=` | required | `rename.list` of that matrix |
| `prefix=` | derived from the columns | writes `<prefix>.ks` |
| `tmpdir=` | `<prefix>.tmp` | one sub-directory per column combination (`wgdi -ks` uses fixed temp names in its cwd) |
| `ncpu=` | 1 | combinations run in parallel |
| `clean=` | 1 | delete the tmp directory afterwards; `0` keeps it for inspection |
| `align_software=` | `muscle` | `mafft` also accepted |

`col1` × `col2` is a cross product (unordered, duplicates dropped); pairs come from rows where both
cells are non-empty. The `cds.fa`/`pep.faa` must hold **every gene id that can appear in a pair** —
for cross-species pairs that means concatenating both sets:

```
cat pre-study/cds.fa out-refguided/Ungeria_floribunda.Reevesia_pubescens.cds > ks/all.cds
cat pre-study/pep.faa out-refguided/Ungeria_floribunda.Reevesia_pubescens.pep > ks/all.pep

soi-wgdi ks out-refguided/Reevesia_pubescens-combined.alignment.csv ks/all.cds ks/all.pep \
	colnames=out-refguided/Reevesia_pubescens-combined.rename.list \
	col1=Reevesia_pubescens_R,Ungeria_floribunda_R \
	col2=Reevesia_pubescens_H,Ungeria_floribunda_H \
	prefix=ks/pairs ncpu=4
```

Output `<prefix>.ks`, one row per pair: `id1  id2  ka_NG86  ks_NG86  ka_YN00  ks_YN00  col1  col2`
(both the NG86 and the YN00 estimate; they agree closely in the example).

Measured on the example data (Ungeria against *Reevesia pubescens*):

| pair | n | median Ks |
|---|---|---|
| reference copy R × copy H (the WGD itself) | 299 | 0.211 |
| sample R × reference R (orthologs) | 92 | **0.099** |
| sample R × sample H (the sample's own copies) | 47 | **0.257** |
| sample R × reference H, reference R × sample H (cross-paralogs) | 93 / 94 | 0.236 / 0.241 |

Read it as: orthologs are the closest pairs (0.10), the reference's subgenome copies sit at 0.21,
and Ungeria's own two copies at 0.26 — i.e. as diverged as the reference's WGD copies, not a recent
species-specific duplication (that would show Ks far below 0.2).
