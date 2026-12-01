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
  - `src/repeatnet.c`: Top-level CLI dispatcher (`loadseq`, `makegraph`, `components`, `fetchseq`, `assemble`, `trim`, `encode`, `decode`, `help`).
  - `src/common.c` / `src/common.h`: Shared constants, sequencing modes (`seq_mode_t`), 64-bit sparse data structures (`struct imatrix`, `kmer_entry_t`, `kmer_table_t`, `u64_set_t`), the explicit re-entrant pipeline context (`repeatnet_ctx_t`, zero file-scope globals), and common utilities (`fmt_path`, `elapsed_usec`, `myfopen`, `splitmix64`, `repeatnet_ctx_init`, `repeatnet_ctx_destroy`).
  - `src/config.c` / `src/config.h`: Zero-dependency indentation-aware YAML configuration parser and data model (`repeatnet_config_t`, `assembler_spec_t`, `trf_spec_t`) mapping `--mode` values to configurable assembler profiles (`phrap`, `spades`, `hifiasm`, `flye`, or custom) and `TRF` parameters; paired with root `config.yaml`.
  - `src/assemble.c` / `src/assemble.h`: CLI subcommand (`repeatnet assemble`, `--init-config`, `--show-config`, `-y/--config`, `-m/--mode`, `-A/--assembler`) loading/validating YAML configuration and resolving downstream assembler + `TRF` invocations (subprocess execution stubbed as future work).
  - `src/readseq.c` / `src/readseq.h`: Transparent `zlib` gzip/plain-text (`0x1f 0x8b` magic) and FASTA/FASTQ format auto-detection, `--mode` (`sanger`, `illumina`, `hifi`, `ont`, `pacbio-clr`) sequence loading ($O(1)$-memory streaming for `illumina`, two-file `sanger`, and long reads; hashed pairing for single-file `sanger`), header mate-tag parsing, `.names` I/O, and the `loadseq` and `fetchseq` subcommands.
  - `src/hash.c` / `src/hash.h`: 15 string hashing functions (`hash()`, `dek_str_hash()`) with linear-probing collision resolution and `--hashtest` benchmarking (`hashTest()`).
  - `src/kmer.c` / `src/kmer.h`: 64-bit 2-bit $k$-mer encoding/decoding (`1 <= WS <= 31`), branchless bitwise `revcomp_encoded()`, rolling per-read scratch indexing (`index_paired_seqs()`, `index_long_seq()`), sparse `kmer_table_t` with flat `uint32_t` read-ID vectors, `.kindex`/`.kmers` serialization (`write_kindex_and_kmers()`, `load_kindex()`), reverse-complement merging (`compactwins()`), and the `trim`, `encode`, and `decode` subcommands.
  - `src/graph.c` / `src/graph.h`: Sorted `uint32_t` vector intersection (`compare_wloc_vec()`), 64-bit co-occurrence graph construction (`compare()`, `makegraph`), sparse 64-bit `.matrix` loading & `--getn` lookup (`loadMatrix()`), and coordinate-compressed DSU + CSR connected-component decomposition (`connCompPrefix()`, `components`).
- `Makefile`:
  - `make` — Release build (`-O3 -Wall -Wextra`, objects in `build/release/`, binary `./repeatnet`).
  - `make debug` — Sanitizer build (`-O1 -g -Wall -Wextra -fsanitize=address,undefined`, objects in `build/debug/`, binary `./repeatnet`).
  - `make clean` — Removes `./repeatnet` and `build/`.
- `README.md`: User-facing compilation and step-by-step pipeline guide.
- `AGENT.md`: Session notes from an earlier refactoring pass (CLI `getopt_long` migration, two-file input mode, FASTA/FASTQ auto-detection, initial memory/ASan fixes).
- `TODO.md`: Planned improvements (smart pairing fallback, removing globals, configurable `phrap`/`SPAdes` assembler via YAML, end-to-end automation).
- `hash.md`: Notes on the string hashing functions in `hash()` and how clone indices relate to `.names` and `.kindex`.
- `REVIEW.md`: Detailed code review findings against the 2011 paper and record of fixes.

---

## 3. Crucial Distinction: Two Separate Indexing Schemes

Do **not** confuse the clone hash table with $k$-mer vertex encoding:

1. **Graph Vertex IDs = Deterministic 64-Bit 2-Bit $k$-mer Codes (`uint64_t`, `0` to $4^{\text{WS}} - 1$)**:
   - Controlled by `-k` / `--kmer` (`WS`, `1 <= WS <= 31`, default `12`; `UINT64_MAX` is reserved as `KMER_EMPTY`).
   - Encoded MSB-first by `encode_kmer()` / `encode_window()` (`A=0, C=1, G=2, T=3`) and decoded back to ASCII by `decode_window()`.
   - Reverse complement of a 64-bit vertex ID is computed in 6 branchless SWAR bit-reversal operations by `revcomp_encoded()`.
   - Active $k$-mers are stored sparsely in `g_kmers` (`kmer_table_t`), where each entry owns a flat sorted `uint32_t *ids` vector (`4 bytes` per hit).
   - `repeatnet encode [-k K] <KMER>` and `repeatnet decode [-k K] <FILE>` convert between $k$-mer strings and 64-bit vertex IDs.

2. **Read / Clone IDs = `uint32_t` Indices into `.names` (`0` to `nseq - 1`)**:
   - **`--mode sanger` with `-i` (unordered/interleaved single file)**: Strips mate tags (`FORWARD`/`REVERSE`, `/1` & `/2`, Casava `1:N:...`/`2:N:...`, `.F`/`.R`, or Sanger `<digits>F`/`<digits>R`) via `end2clone()` / `parse_clone_name()`, hashes the root clone name via `hash(clone, clonecnt, hashtype)` (15 hash functions `0..14`, default `11` = DEK hash), pairs forward/reverse mates, and includes `.h<H>` in output filenames.
   - **`--mode illumina` (and two-file `--mode sanger` with `-f` + `-r`)**: Skips `hash()` completely; streams the $i$-th pair of `-f` and `-r` in **$O(1)$ sequence memory** at sequential index `0, 1, ..., npairs-1` and omits `.h<H>` from output filenames.
   - **`--mode hifi`, `--mode ont`, `--mode pacbio-clr` (`-i` unpaired long reads)**: Skips `hash()` completely; streams each long read in **$O(1)$ sequence memory** at sequential index `0, 1, ..., nreads-1` (omitting `.h<H>`) and records a read under a $k$-mer iff that $k$-mer occurs **$\ge 2$ non-overlapping times** (`win_start - first_pos >= WS`) within the read.

---

## 4. Pipeline Subcommands, CLI Modes, and Data Flow

RepeatNet uses a `samtools`-style subcommand interface (`repeatnet <command> [options]`).

### Stage 1: Read Ingestion & Sparse 64-Bit $k$-mer Indexing (`loadseq`)
```bash
# Illumina ordered paired-end files (streamed, no hash, omits .h<H>)
./repeatnet loadseq --mode illumina [-k 15] -f reads_1.fq -r reads_2.fq [-o prefix]

# Unpaired long reads: HiFi, ONT, or PacBio CLR (>= 2 non-overlapping copies/read)
./repeatnet loadseq --mode hifi [-k 21] -i reads.hifi.fq [-o prefix]

# Sanger interleaved single file (paired via hash(), writes <prefix>.h<H>.*)
./repeatnet loadseq --mode sanger [-k 12] -i reads.fa [-o prefix] [-H 11]
```
- **Key functions**: `loadseq()`, `stream_paired_reads()`, `stream_long_reads()`, `readInterleaved()`, `index_paired_seqs()`, `index_long_seq()`, `kmer_table_add_hit()`, `write_kindex_and_kmers()`.
- **Per-read scratch filter**: A generation-stamped per-read hash table (`kmer_scratch_t`) filters single-end / single-occurrence $k$-mers locally per read so single-copy genomic $k$-mers never enter the global sparse `kmer_table_t` (even at $k = 31$).
- **Outputs** (`.h<H>` included **only** when single-file `sanger` hash pairing is used):
  - `<prefix>[.h<H>].names` (ASCII): Line 1 is `nseq`; subsequent lines are `<id>\t<name>`.
  - `<prefix>[.h<H>].kindex` (Mixed ASCII + binary): Line 1 is ASCII `<WS>\n` (`1..31`), followed by sorted binary records `[uint64_t code][uint32_t count][uint32_t id_0]...[uint32_t id_{count-1}]` (ascending `code` and ascending `id`).
  - `<prefix>[.h<H>].kmers` (ASCII): `<uint64_t code>\t<uint32_t count>` for all active $k$-mers.

### Stage 2: Reverse-Complement Merging & Co-Occurrence Graph Construction (`makegraph`)
```bash
./repeatnet makegraph -x <prefix>.kindex -m -c 100 -a 100 [--edgehist]
```
- **Key functions**: `makegraph()`, `do_loaded()`, `load_kindex()`, `compactwins()`, `compare()`, `compare_wloc_vec()`.
- **Flat vector invariants**: All `kmer_entry_t.ids` arrays are maintained in strictly ascending `uint32_t` order, enabling linear-time deduplicating merge (`merge_entries()`) and cache-friendly two-pointer intersection with range/bound pruning (`compare_wloc_vec()`).
- **Outputs**:
  - `<kindex>.histogram` (ASCII): `<count>\t<num_kmers>` sorted by ascending `count`.
  - `<kindex>.cut<C>.<aA|eE>[.merged].matrix` (Binary): `[uint64_t num_edges][int WS]` followed by `num_edges` triples `[uint64_t i][uint64_t j][uint32_t eboth]` with `i < j`.
  - `<kindex>.cut<C>.<aA|eE>[.merged].viz` (Graphviz DOT): Undirected graph (`graph G { i -- j; }`).
  - `<kindex>.cut<C>.<aA|eE>[.merged].edges` (ASCII, optional via `--edgehist`): `eboth` per emitted edge.

### Stage 3: Dense Subgraph / Component Extraction (`components`)
1. **Connected Components (`components`, sparse coordinate-compressed DSU + CSR `connCompPrefix()`)**:
   ```bash
   ./repeatnet components -g <matrix_file> [-p component]
   ```
   - Coordinate-compresses all 64-bit vertex IDs appearing in `<matrix_file>` into `verts[0 .. V-1]`, runs Disjoint Set Union (path compression + union by rank), and groups edges and sorted vertices into CSR buckets to emit `<matrix_file>.degrees` and `component-<N>.{matrix,viz,txt}` (`1..K`) in $O((V + E) \log V)$ time and $O(V + E)$ RAM for any $1 \le k \le 31$.
2. **Highest-Degree Star Subgraph (`components --getn`)**:
   ```bash
   ./repeatnet components -g <matrix_file> --getn hub_vertex.id
   ```
   - Uses `u64_set_t` hash sets to output `hub_vertex.id.neighbors` (sorted, deduplicated 64-bit vertex IDs).

### Stage 4: Sequence Fetching & Iterative Trimming (`fetchseq`, `trim`)
```bash
# Illumina paired-end:
./repeatnet fetchseq --mode illumina -C component-1.txt -f reads_1.fq -r reads_2.fq -x <prefix>.kindex -1 comp1_1.fq -2 comp1_2.fq
# Long reads (HiFi / ONT / PacBio CLR):
./repeatnet fetchseq --mode hifi -C component-1.txt -i reads.hifi.fq -x <prefix>.kindex -o component-1.fq
# Interleaved Sanger:
./repeatnet fetchseq --mode sanger -C component-1.txt -i reads.fa -x <prefix>.h11.kindex -o component-1.fa
# Unique supporting read/clone names only:
./repeatnet fetchseq -C component-1.txt -x <prefix>.kindex --clones-only > candidate_reads.txt

# Iterative peeling of discovered k-mers (and revcomps) from .kindex:
./repeatnet trim -x <prefix>.kindex -k component-1.txt
```

---

## 5. Codebase Conventions & Design Notes

- **Standard POSIX Exit Codes**: All successful execution paths exit with `0` (`EXIT_SUCCESS`), and all validation/file/format error paths exit with `1` (`EXIT_FAILURE`).
- **Zero File-Scope Globals (`repeatnet_ctx_t`)**: All mutable pipeline state (`names`, `forwards`, `reverses`, `kmers`, `interactions`, `ws`, `nseq`, `edgehist`, `collisions`) lives inside `repeatnet_ctx_t` (`src/common.h`), initialized in `main()` via `repeatnet_ctx_init()`, passed explicitly to subcommands, and freed via `repeatnet_ctx_destroy()` prior to exit. Pure $k$-mer helpers (`decode_window`, `revcomp_encoded`, `index_paired_seqs`, `index_long_seq`, `write_kindex_and_kmers`) take `int ws` directly.
- **Reverse-Complement Retrieval**: `fetchseq` and `trim` automatically expand every queried $k$-mer / 64-bit vertex ID `id` to `{id, revcomp_encoded(id)}` in a sparse `u64_set_t` and track supporting reads in a compact bitset (`1 bit/read`).
