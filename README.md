# RepeatNet

**RepeatNet**: an *ab initio* centromeric satellite sequence detection algorithm from unassembled paired-end whole-genome shotgun (WGS) reads (Alkan et al., *Genome Research* 2011).

## External Downstream Tools

- **PHRAP** (or **SPAdes** for short reads) — assembling extracted read pairs into contigs
- **Tandem Repeats Finder (TRF)** — extracting candidate satellite monomer / HOR consensus sequences from assembled contigs
- **Graphviz (`neato` / `dot`)** *(optional)* — visualizing $k$-mer co-occurrence graphs and connected components

---

## Compilation

```bash
make            # optimized build (-O3 -Wall -Wextra) -> ./repeatnet
make debug      # AddressSanitizer + UBSan build for debugging
make clean      # remove ./repeatnet and build/
```

Run `./repeatnet --help` or `./repeatnet <command> --help` for full option summaries.

---

## Command Overview (`samtools`-style CLI)

```text
Usage: repeatnet <command> [options]

Pipeline commands:
  loadseq      index paired-end reads and build the double-sided k-mer .winlog
  makegraph    filter/merge .winlog and build the co-occurrence graph (.matrix/.viz)
  components   partition a .matrix graph into connected components
  fetchseq     extract read pairs (or clone names) belonging to a connected component

Utility commands:
  trim         remove k-mers in a component/file (and revcomps) from a .winlog
  encode       encode a 12-mer sequence into its 2-bit integer vertex ID
  decode       decode integer vertex IDs from a file back to 12-mer sequences
  help         display help for any subcommand
```

---

## Input Formats & Layouts

FASTA (`>`) and FASTQ (`@`) are **auto-detected** from the first non-whitespace character of each input file (no format flag needed; forward and reverse files can even differ in format).

### 1. Separate Forward and Reverse Files (`-f` / `--forward` and `-r` / `--reverse`)
Forward reads are in one file and reverse reads in another in matching order (the $i$-th record of `-f` is paired with the $i$-th record of `-r`). Read names do not need to follow any naming convention:
```bash
repeatnet loadseq -f reads.fwd.fa -r reads.rev.fa
```

### 2. Interleaved Single File (`-i` / `--input`)
Forward and reverse mates reside in the same file and are paired by hashing their root clone name after stripping mate tags. Supported header styles include:
- **Sanger / Trace Archive**: `>pair1.FORWARD.1` & `>pair1.REVERSE.1`, `>clone1.F` & `>clone1.R`, or `<digits>F` & `<digits>R`
- **Illumina**: `@SRR12345.1/1` & `@SRR12345.1/2`, or Casava 1.8+ `@instrument:... 1:N:0:...` & `@instrument:... 2:N:0:...`

```bash
repeatnet loadseq -i reads.fa
```

---

## Typical End-to-End Workflow

### Step 1: Index Double-Sided $k$-mers (`loadseq`)
```bash
# Separate forward/reverse files:
repeatnet loadseq -f reads.fwd.fa -r reads.rev.fa

# Or interleaved single file:
repeatnet loadseq -i test.fa
```
Generates `<prefix>.h11.winlog`, `<prefix>.h11.names`, and `<prefix>.h11.dump` (use `-o <prefix>` to customize `<prefix>`).

### Step 2: Simplify `.winlog` & Build Repeat Graph (`makegraph`)
```bash
repeatnet makegraph -w reads.fwd.fa.h11.winlog -m -c 100 -a 100
```
- `-m` (`--merge`, enabled by default; pass `-M` / `--no-merge` to disable) merges each 12-mer with its reverse complement because the source strand of WGS inserts is unknown.
- `-c 100` discards $k$-mer vertices occurring in fewer than 100 read pairs.
- `-a 100` keeps edges between pairs of $k$-mers that co-occur in at least 100 read pairs (alternatively, omit `-a` and pass `-e <float>` to threshold by normalized Sørensen–Dice edge weight).

*(Optional)* Visualize the graph with Graphviz:
```bash
neato -Tps -o graph.eps reads.fwd.fa.h11.winlog.h11.cut100.a100.merged.viz
```

### Step 3: Extract Connected Components (`components`)
```bash
repeatnet components -g reads.fwd.fa.h11.winlog.h11.cut100.a100.merged.matrix
```
Writes `component-1.{matrix,viz,txt}`, `component-2.{matrix,viz,txt}`, ..., plus `<matrix>.degrees`. Pick candidate satellite clusters (e.g., largest `component-N.txt` files).

### Step 4: Fetch Read Sequences for a Component (`fetchseq`)
```bash
# Fetch interleaved FASTA sequences (e.g., for PHRAP):
repeatnet fetchseq -C component-1.txt -f reads.fwd.fa -r reads.rev.fa -o component-1.fa

# Or write separate forward/reverse files (e.g., for SPAdes on FASTQ):
repeatnet fetchseq -C component-1.txt -f reads_1.fq -r reads_2.fq -1 comp1_1.fq -2 comp1_2.fq

# Or from an interleaved input file (writes to stdout if -o is omitted):
repeatnet fetchseq -C component-1.txt -i test.fa -o component-1.fa
```
*(Tip: pass `-F` / `--fasta` to convert FASTQ reads to FASTA for `phrap`, or `--clones-only` to output only the unique clone names.)*

Finally, assemble `component-1.fa` with **`phrap`** (or **`SPAdes`**) and run **`TRF`** on the resulting contigs to obtain candidate satellite monomer/HOR consensus sequences.

---

## What Is the `.winlog` File?

Because centromeric satellite arrays (megabases) are much larger than sequencing library inserts, both the forward and reverse reads of a centromeric clone lie inside the same tandem repeat array on opposite strands: a 12-mer $w$ on the forward read appears as its reverse complement $\overline{w}$ on the reverse read (a **"double-sided $k$-mer"**).

The **`.winlog` file** is RepeatNet's **mixed ASCII + binary inverted index of double-sided 12-mers**:
1. **Header (ASCII)**: Line 1 stores the $k$-mer window size (`12\n`).
2. **Body (Binary `int` records)**: For every 12-mer `code` ($0 \dots 4^{12}-1$) with at least one double-sided hit, `.winlog` stores `[int code][int count][int clone_id_1]...[int clone_id_count]`, where each `clone_id` is an integer read-pair index into `<prefix>.h<H>.names` (`0 .. nseq-1`).

Saving `.winlog` decouples expensive raw sequence parsing from graph exploration: you run `loadseq` **once**, and can then run `makegraph`, `fetchseq`, and `trim` repeatedly with different `-c` / `-a` / `-e` thresholds in seconds without re-reading the WGS FASTA/FASTQ files.

---

## Generated Files Reference

| File / Pattern | Command | Format | Description |
| :--- | :--- | :--- | :--- |
| `<prefix>.h<H>.winlog` | `loadseq` | Mixed ASCII + Binary | Double-sided $k$-mer inverted index: ASCII `<WS>\n` header followed by binary `[kmer_code][count][clone_id_1 ... clone_id_count]` records. |
| `<prefix>.h<H>.names` | `loadseq` | ASCII TSV | Read-pair ID lookup table: line 1 is total slot count `nseq`, followed by `<clone_id>\t<clone_name>` for every complete forward+reverse pair. |
| `<prefix>.h<H>.dump` | `loadseq` | ASCII TSV | Pre-merge double-sided $k$-mer summary: `<kmer_code>\t<clone_count>` for all 12-mers occurring on both ends of $\ge 1$ pair. |
| `<winlog>.histogram` | `makegraph` | ASCII text | Full pre-merge count array of $4^{12} = 16,777,216$ lines (line $i$ gives the double-sided clone count of 2-bit $k$-mer code $i$). |
| `<winlog>.h<H>.cut<C>.<aA\|eE>[.merged].matrix` | `makegraph` | Binary | Co-occurrence repeat graph: `[int num_edges][int WS]` header followed by `num_edges` triples `[int v1][int v2][int shared_clones]` ($v_1 < v_2$). |
| `<winlog>.h<H>.cut<C>.<aA\|eE>[.merged].viz` | `makegraph` | Graphviz DOT | Undirected graph (`graph G { v1 -- v2; }`) for visualization with `neato` or `dot`. |
| `<winlog>.h<H>.cut<C>.<aA\|eE>[.merged].edges` | `makegraph --edgehist` | ASCII text | Shared-clone co-occurrence weight (`eboth`) per emitted graph edge (one integer per line). |
| `<matrix>.degrees` | `components` | ASCII TSV | Vertex degree table (`<vertex_id>\t<degree>`) for every non-isolated vertex in the `.matrix` graph. |
| `component-<N>.matrix` | `components` | Binary | Subgraph `.matrix` file containing only the edges belonging to connected component `N` (`-p` customizes the `component` prefix). |
| `component-<N>.viz` | `components` | Graphviz DOT | Subgraph visualization (`subgraph clusterN { ... }`) for connected component `N` labeled with decoded 12-mer strings. |
| `component-<N>.txt` | `components` | ASCII text | Lexicographically sorted list of unique 12-mer DNA strings in connected component `N` (passed to `fetchseq -C`). |
| `<hub_file>.neighbors` | `components --getn` | ASCII text | Sorted, deduplicated integer vertex IDs of the queried hub vertex(es) in `<hub_file>` and their immediate graph neighbors. |
| `<out.fa>` / `<out_1.fq>`, `<out_2.fq>` | `fetchseq` | FASTA / FASTQ / Text | Extracted paired-end read sequences (interleaved via `-o`/`stdout`, split via `-1`/`-2`, forced FASTA via `-F`, or clone names via `--clones-only`) supporting a component. |
| `<prefix>-<kmerfile>.winlog` | `trim` / `makegraph --trim` | Mixed ASCII + Binary | Trimmed `.winlog` with all $k$-mers in `<kmerfile>` and their reverse complements removed for iterative satellite peeling. |
| `<prefix>-<kmerfile>.h<H>.dump` | `trim` / `makegraph --trim` | ASCII TSV | Updated `<kmer_code>\t<clone_count>` summary corresponding to the trimmed `.winlog`. |
| `<ids_file>.decoded` | `decode` | FASTA | Decoded 12-mer sequences (`><vertex_id>\n<12-mer>`) for integer vertex IDs listed in `<ids_file>`. |

---

## Citation

Alkan C, Cardone MF, Catacchio CR, Antonacci F, O'Brien SJ, Ryder OA, Purgato S, Zoli M, Della Valle G, Eichler EE, Ventura M. (2011). *Genome-wide characterization of centromeric satellites from multiple mammalian genomes.* **Genome Research**, 21(1):137–145. doi:`10.1101/gr.111278.110`
