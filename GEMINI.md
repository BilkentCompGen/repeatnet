# GEMINI.md — RepeatNet Project & Algorithm Reference

Reference documentation for AI agents and developers working on **RepeatNet**, grounded in both the modular C implementation (`src/`) and the original publication:

> **Alkan C, Cardone MF, Catacchio CR, Antonacci F, O'Brien SJ, Ryder OA, Purgato S, Zoli M, Della Valle G, Eichler EE, Ventura M.** (2011). *Genome-wide characterization of centromeric satellites from multiple mammalian genomes.* **Genome Research**, 21(1):137–145. doi:`10.1101/gr.111278.110`

---

## 1. Scientific Context & Core Algorithmic Model

Regional eukaryotic centromeres typically consist of megabase-scale tandem arrays of satellite DNA (e.g., ~171-bp alpha-satellite monomers and higher-order repeats [HORs] in primates, spanning 3–5 Mb) that are routinely omitted or collapsed in whole-genome assemblies. Unlike `HORdetect` (Alkan et al. 2007), which requires a known monomer consensus sequence, **RepeatNet** discovers tandem satellite repeats *ab initio* directly from unassembled paired-end whole-genome shotgun (WGS) reads.

### Biological Observation (Figure 1 of Alkan et al. 2011)
1. **Insert Containment**: Because centromeric tandem repeat arrays are much larger than sequencing library inserts (plasmids ~2 kb, fosmids ~40 kb, BACs, or short-insert NGS pairs), clones derived from centromeric arrays have **both** their forward and reverse end reads embedded within the same repetitive array.
2. **Double-Sided $k$-mers**: Since the two ends of a clone are sequenced from opposite strands, a $k$-mer $w$ appearing on the forward end read is expected to appear as its reverse complement $\overline{w}$ on the reverse end read.
3. **Collectively Overrepresented $k$-mer Graph**:
   - Pairwise sequence alignment of millions of WGS read pairs is computationally prohibitive.
   - Instead, RepeatNet extracts all overlapping $k$-mers ($k = 12$ by default, sliding by 1 bp) and records, for each $k$-mer $w$, the list of clones where $w$ appears on the forward read **and** $\overline{w}$ appears on the reverse read.
   - Because the source strand of each WGS clone is unknown, $w$ and $\overline{w}$ are merged as equivalent ($-m$ / `--merge`).
   - Low-frequency $k$-mers (paper cutoff: $< 100$ clones) are discarded.
   - Remaining $k$-mers become **vertices** in an undirected repeat graph. An **edge** is placed between two $k$-mers if their clone location lists overlap sufficiently (paper cutoff: $\ge 100$ shared clones).
   - An idealized exact tandem repeat of length $L$ produces a clique of $k$-mer vertices; real diverged/HOR satellite arrays produce dense subgraphs/clusters (e.g., multiple chromosome-specific or pancentromeric clusters as seen in horse and dog).
4. **Consensus Reconstruction (External Downstream Tools)**:
   - Clones carrying the $k$-mers of a selected cluster/subgraph are retrieved from the original sequence library, assembled into contigs using **`phrap`**, and analyzed with **Tandem Repeats Finder (`TRF`)** to extract candidate monomer/HOR consensus sequences.

---

## 2. Repository Structure & Build System

- `src/`: Modular C implementation of RepeatNet with a `samtools`-style subcommand CLI:
  - `src/repeatnet.c`: Top-level CLI dispatcher (`loadseq`, `makegraph`, `components`, `fetchseq`, `trim`, `encode`, `decode`, `help`).
  - `src/common.c` / `src/common.h`: Shared constants, data structures (`struct imatrix`, `struct wpair`), global state definitions, and common utilities (`fmt_path`, `elapsed_usec`, `myfopen`, `free_names_array`, `free_win_arrays`).
  - `src/readseq.c` / `src/readseq.h`: FASTA/FASTQ format auto-detection, interleaved & two-file paired-end sequence loading, header mate-tag parsing, `.names` I/O, and the `loadseq` and `fetchseq` subcommands.
  - `src/hash.c` / `src/hash.h`: 15 string hashing functions (`hash()`, `dek_str_hash()`) with linear-probing collision resolution and `--hashtest` benchmarking (`hashTest()`).
  - `src/kmer.c` / `src/kmer.h`: 2-bit $k$-mer encoding/decoding, double-sided window extraction (`do_end()`, `getWindow()`), `.winlog` serialization (`dumpwins()`, `loadwins()`), reverse-complement list merging (`compactwins()`, `merge()`), and the `trim`, `encode`, and `decode` subcommands.
  - `src/graph.c` / `src/graph.h`: Sorted clone-list intersection (`compare_wloc()`), co-occurrence graph construction (`compare()`, `makegraph`), binary `.matrix` loading & `--getn` star-subgraph lookup (`loadMatrix()`), and connected-component decomposition (`connCompPrefix()`, `components`).
- `Makefile`:
  - `make` — Release build (`-O3 -Wall -Wextra`, objects in `build/release/`, binary `./repeatnet`).
  - `make debug` — Sanitizer build (`-O1 -g -Wall -Wextra -fsanitize=address,undefined`, objects in `build/debug/`, binary `./repeatnet`).
  - `make clean` — Removes `./repeatnet` and `build/`.
- `README.md`: User-facing compilation and step-by-step pipeline guide.
- `AGENT.md`: Session notes from an earlier refactoring pass (CLI `getopt_long` migration, two-file input mode, FASTA/FASTQ auto-detection, initial memory/ASan fixes).
- `TODO.md`: Planned improvements (smart pairing fallback, removing globals, configurable `phrap`/`SPAdes` assembler via YAML, end-to-end automation).
- `hash.md`: Notes on the string hashing functions in `hash()` and how clone indices relate to `.names` and `.winlog`.
- `REVIEW.md`: Detailed code review findings against the 2011 paper and record of fixes.

---

## 3. Crucial Distinction: Two Separate Indexing Schemes

Do **not** confuse the clone hash table with $k$-mer vertex encoding:

1. **Graph Vertex IDs = Deterministic 2-Bit $k$-mer Codes (`0` to $4^{\text{WS}} - 1$)**:
   - Controlled by global `WS` (hardcoded to `12`, giving `wincnt` = $4^{12} = 16,777,216$).
   - Encoded MSB-first by `encode_window()` / `encode_window2()` (`A=0, C=1, G=2, T=3`) and decoded back to ASCII by `decode_window()`.
   - Reverse complement of a vertex ID is computed by `revcomp_encoded()`.
   - `repeatnet encode <KMER>` and `repeatnet decode <FILE>` convert between 12-mer strings and these integer vertex IDs.

2. **Clone / Read-Pair IDs = Integer Indices into `names[]` (`0` to `nseq - 1`)**:
   - **Interleaved single-file mode (`-i` / `--input`)**: Strips mate tags (`FORWARD`/`REVERSE`, `/1` & `/2`, Casava `1:N:...`/`2:N:...`, `.F`/`.R`, or Sanger `<digits>F`/`<digits>R`) via `end2clone()` / `parse_clone_name()`, hashes the root clone name via `hash(clone, clonecnt, hashtype)` (15 hash functions `0..14`, default `11` = DEK hash; open addressing with linear probing), and pairs forward/reverse mates at `forwards[index]` and `reverses[index]`.
   - **Positional two-file mode (`-f` / `--forward` + `-r` / `--reverse`)**: Does **not** call `hash()`; pairs the $i$-th record of forward and reverse files directly at sequential index `n = 0, 1, ..., npairs-1` (normalizing `fwdname` via `parse_clone_name(clone, fwdname, 0)` without stripping internal `'F'`/`'R'` characters).
   - Stored in `<prefix>.h<H>.names` and inside the per-$k$-mer linked lists `winlocs[code]` (`struct wpair { int id; struct wpair *next; }`).

---

## 4. Pipeline Subcommands, CLI Modes, and Data Flow

RepeatNet uses a `samtools`-style subcommand interface (`repeatnet <command> [options]`).

### Stage 1: Read Ingestion & Double-Sided $k$-mer Indexing (`loadseq`)
```bash
# Interleaved single file (FASTA or FASTQ auto-detected)
./repeatnet loadseq -i reads.fa [-o prefix] [-H 11]

# Separate forward and reverse files (paired by record position)
./repeatnet loadseq -f reads_1.fq -r reads_2.fq [-o prefix] [-H 11]
```
- **Key functions**: `loadseq()`, `detectFormat()`, `readSingleFasta()` / `readInterleavedFastq()` (both backed by `readInterleaved()` + `readSeqRecord()`), `readPaired()`, `do_end()`, `getWindow()`, `insert_wloc()`, `dumpwins()`.
- **Important trick in implementation**: When reading the reverse mate, RepeatNet **immediately reverse-complements the entire reverse read** (`rcomp()`) into `reverses[i]`. Thus, in `do_end()`, a $k$-mer $w$ on the forward read and $\overline{w}$ on the original reverse read have the **exact same 2-bit integer `code`**. `do_end(i, FORWARD)` stamps `windowflag[code] = i`, and `do_end(i, REVERSE)` checks `if (windowflag[code] == i)` to record `i` in `winlocs[code]` (deduplicating multiple hits within the same clone via head check `(*winloc)->id == index`).
- **Outputs**:
  - `<prefix>.h<H>.names` (ASCII): First line is `nseq`; subsequent lines are `<index>\t<clone_name>` for all complete forward+reverse pairs.
  - `<prefix>.h<H>.winlog` (Mixed ASCII + binary): First line is ASCII `<WS>\n` (`12\n`), followed by binary records `[int code][int count][int clone_id_1]...[int clone_id_count]` (written in **descending** `clone_id` order).
  - `<prefix>.h<H>.dump` (ASCII): `<code_id>\t<count>` for all $k$-mers with $\ge 1$ double-sided clone hit.

### Stage 2: Reverse-Complement Merging & Co-Occurrence Graph Construction (`makegraph`)
```bash
./repeatnet makegraph -w <prefix>.h11.winlog -m -c 100 -a 100 [--edgehist]
```
- **Key functions**: `makegraph()`, `do_loaded()`, `loadwins()`, `compare()`, `compactwins()`, `merge()`, `compare_wloc()`.
- **List sort-order invariant (`WINORDER`)**: Because `dumpwins()` writes lists in descending order and `loadwins()` prepends via `insert_wloc()`, `loadwins()` reverses the lists in memory to **ascending** order and sets global `WINORDER = ASCENDING`. Both `merge()` and `compare_wloc()` branch on `WINORDER` to perform linear-time sorted list merge/intersection.
- **Cutoffs**:
  - `-m` / `--merge` (enabled by default; disable via `-M` / `--no-merge`): Merges each $k$-mer `i` with `rci = revcomp_encoded(i)` into the smaller code `i < rci`.
  - `-c N` / `--ccut N`: Minimum double-sided clone frequency per vertex (`windowcnt[i] >= ccut`).
  - `-a N` / `--acut N`: Absolute shared-clone threshold (`eboth >= acut`). If `-a 0` (default), uses normalized Sørensen–Dice edge weight `2 * eboth / (e1 + e2) >= ecut` when `ecut > 0` (or any overlap `eboth > 0` when `ecut == 0`).
- **Outputs**:
  - `<winlog>.histogram` (ASCII): $4^{\text{WS}}$ lines giving `windowcnt[i]` before merging.
  - `<winlog>.h<H>.cut<C>.<aA|eE>[.merged].matrix` (Binary): `[int num_edges][int WS]` followed by `num_edges` triples `[int i][int j][int eboth]` with `i < j`.
  - `<winlog>.h<H>.cut<C>.<aA|eE>[.merged].viz` (Graphviz DOT): Undirected graph (`graph G { i -- j; }`).
  - `<winlog>.h<H>.cut<C>.<aA|eE>[.merged].edges` (ASCII, optional via `--edgehist`): `eboth` per emitted edge.

### Stage 3: Dense Subgraph / Component Extraction (`components`)
The codebase contains two mechanisms corresponding to different parts of the 2011 study:

1. **Connected Components (`components`, Gözde Aksay's `connCompPrefix()`)** — standard workflow in `README.md`, matching multi-cluster graphs like Figure 2C:
   ```bash
   ./repeatnet components -g <matrix_file> [-p component]
   ```
   - Outputs `<matrix_file>.degrees` (`vertex_id\tdegree`) and `component-<N>.{matrix,viz,txt}` (`1..K`) in the current working directory (removing contiguous stale `component-*` files from prior runs). `component-<N>.txt` lists the unique, lexicographically sorted decoded 12-mer strings in component `N`.

2. **Highest-Degree Star Subgraph (`components --getn`, Methods p. 143)** — selects target hub vertex ID(s) and their immediate neighbors:
   ```bash
   # 1. Inspect <matrix_file>.degrees to pick top-degree vertex
   # 2. Extract the hub vertex and its immediate neighbors:
   ./repeatnet components -g <matrix_file> --getn hub_vertex.id
   ```
   - Outputs `hub_vertex.id.neighbors` (sorted, deduplicated, including the queried hub vertex itself).

### Stage 4: Sequence Fetching & Iterative Trimming (`fetchseq`, `trim`)
```bash
# Directly extract supporting read pairs for a component (auto-encodes 12-mers or reads vertex IDs)
./repeatnet fetchseq -C component-1.txt -f reads_1.fq -r reads_2.fq -o component-1.fa -F
# Or split forward/reverse mates (e.g. for SPAdes):
./repeatnet fetchseq -C component-1.txt -f reads_1.fq -r reads_2.fq -1 comp1_1.fq -2 comp1_2.fq
# Or from interleaved reads:
./repeatnet fetchseq -C component-1.txt -i reads.fa -o component-1.fa
# Or output unique clone names only:
./repeatnet fetchseq -C component-1.txt -w <prefix>.h11.winlog --clones-only > candidate_clones.txt

# Optional: peel/remove discovered vertices (and their revcomps) from .winlog for iterative discovery
./repeatnet trim -w <prefix>.h11.winlog -k component-1.txt
```
- **Downstream**: Assemble extracted read pairs (`component-1.fa` or `comp1_{1,2}.fq`) with `phrap` or `SPAdes`, and identify tandem repeat consensus units with `TRF`.

---

## 5. Codebase Conventions & Design Notes

- **Standard POSIX Exit Codes**: All successful execution paths (including `--help` and `--encode`) exit with `0` (`EXIT_SUCCESS`), and all input/file/validation error paths exit with `1` (`EXIT_FAILURE`).
- **Global State**: Core structures (`names`, `forwards`, `reverses`, `winlocs`, `windowflag`, `windowcnt`, `interactions`, `WS`, `nseq`, `wincnt`, `WINORDER`, `EDGEHIST`, `collisions`) are declared `extern` in `src/common.h`, defined once in `src/common.c`, and freed cleanly prior to exit.
- **Reverse-Complement Clone & Sequence Retrieval**: `-m` (`--merge`, on by default) merges reverse-complement `winlocs` in memory during `makegraph`, without writing a merged `.winlog`. Both `fetchseq` and `dumpclones()` handle this automatically by expanding every queried $k$-mer / vertex ID `id` to `{id, revcomp_encoded(id)}` and deduplicating supporting clone IDs.
- **Read Naming Support**: `parse_clone_name()` and `isReverse()` support Sanger (`FORWARD`/`REVERSE`, `.F`/`.R`, and `<digits>F`/`<digits>R` in `-i` mode) as well as Illumina (`/1` & `/2` and Casava `1:N:...` & `2:N:...`) headers, while preserving internal `'F'`/`'R'` characters in SRA/Illumina read IDs in positional `-f`/`-r` mode.
