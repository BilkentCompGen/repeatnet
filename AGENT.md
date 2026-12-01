# AGENT.md — RepeatNet working notes

Context and session history for AI agents working on this repo. Keep this file
up to date as work progresses.

## What this project is

**RepeatNet**: an ab initio centromeric satellite detection algorithm implemented
in modular C under `src/` (`repeatnet.c`, `common.{c,h}`, `readseq.{c,h}`, `hash.{c,h}`,
`kmer.{c,h}`, `graph.{c,h}`). It takes paired-end reads, extracts
12-mer windows (k = `WS`, default 12), finds windows that occur on *both* ends
of the same clone/pair ("double-sided" windows), builds a co-occurrence graph
between windows across pairs, and extracts connected components (candidate
satellite families). See `README.md` for the biology and the full pipeline.

Downstream tools (external): PHRAP (assembly), TRF (consensus), Graphviz
(optional viz).

## Build

```
make            # gcc -O3 -Wall -Wextra (build/release/*.o) -> ./repeatnet
make debug      # -O1 -g -fsanitize=address,undefined (build/debug/*.o) -> ./repeatnet
make clean      # removes ./repeatnet and build/
```

`repeatnet --help` lists all options.

## Pipeline (typical run — `samtools`-style CLI)

1. `repeatnet loadseq --mode illumina -f reads_1.fq.gz -r reads_2.fq.gz` (or `--mode sanger -i test.fa`, `--mode hifi -i reads.hifi.fq.gz`)
   → `<prefix>[.h11].{kindex,names,kmers}`
2. `repeatnet makegraph -x <prefix>.kindex -m -a 100 -c 100`
   → `.cut100.a100.merged.{matrix,viz}`, `.histogram`
   (`-m` is enabled by default; pass `-M` / `--no-merge` for unmerged)
3. `repeatnet components -g <.matrix>`
   → `component-N.{matrix,viz,txt}`, `<.matrix>.degrees`
4. `repeatnet fetchseq -C component-1.txt -f reads.fwd.fa -r reads.rev.fa -o component-1.fa`
   (or `-i test.fa`, `-1 out_1.fq -2 out_2.fq`, `-F` for FASTA, `--clones-only` for clone IDs)
5. Utilities: `repeatnet trim`, `repeatnet encode <kmer>`, `repeatnet decode <file>`.

Exit codes follow standard POSIX conventions (`0` = success, `1` = error).

## Input formats (current state)

- **FASTA and FASTQ**, and **plain text and gzip/bgzip (`.gz`)** (via `zlib`),
  auto-detected independently per file (`0x1f 0x8b` magic bytes + first
  non-whitespace `>`/`@` character). No format or compression flags needed.
- **Interleaved** (`-i/--input`): forward+reverse mates in one file, paired by
  matching clone name (FORWARD/REVERSE tag stripped by `end2clone`, then
  hashed). Names of the two mates must share the clone-id part.
- **Two files** (`-f/--forward`, `-r/--reverse`): mates paired by position
  (i-th record of each file), no name matching. Formats detected per file, so
  FASTA-forward + FASTQ-reverse is allowed. Output files are named after the
  forward file.

## Key functions / architecture

- `main` — `samtools`-style subcommand dispatcher (`loadseq`, `makegraph`,
  `components`, `fetchseq`, `trim`, `encode`, `decode`, `help`).
- `loadseq`, `makegraph`, `components`, `fetchseq` — primary pipeline command
  entrypoints.
- `detectFormat(FILE*)` — peek first char → `FASTA_FMT`/`FASTQ_FMT`.
- `readSeqRecord` / `readSeqRecordEx` — generic single-record reader (FASTA and
  FASTQ; `readSeqRecordEx` optionally retains FASTQ quality strings for `fetchseq`).
- `readSingleFasta(in, hashtype)` / `readInterleavedFastq(in, hashtype)` —
  interleaved FASTA and FASTQ readers, sharing `readInterleaved` + `readSeqRecord`.
- `readPaired(fwd, rev)` — two-file mode.
- `hash()` — 15 selectable hash functions (types 0–14); default 11 (DEK).
- `encode_window2` / `decode_window` — 2-bit k-mer <-> int packing.
- `do_end` — extracts windows for one read end, records double-sided hits.
- `compare()` — builds the co-occurrence graph/matrix.
- `connComp()` — union-find-ish connected components (Gozde's code, `//gozde`).

## Work done in the sessions so far

### Session 1 — refactor for readability/efficiency + memory fixes
Established a byte-for-byte behavioral baseline first (synthetic paired FASTA,
captured md5s of winlog/names/dump/matrix/viz/components), then verified every
change against it. All outputs stayed identical.

Fixes:
- **Heap overflow** in `do_end`: window buffer was `malloc(WS)` but `getWindow`
  writes a `\0` at `window[WS]` → now `WS+1`.
- **`connComp` bug**: the "only v2 clustered" branch appended to
  `lastNodes[seq1Comp]` (stale) instead of `seq2Comp`.
- **Uninitialized `->next`** on newly malloc'd list/interaction nodes in
  `connComp` → caused an ASan SEGV on `--components` (present in original too);
  now every node is NULL-terminated on creation.
- **UB signed left-shift** in `decode_window` → shift on `unsigned`.
- **Uninitialized `names`** in `-t` hashtest path: `malloc`→`calloc`.
- Removed dead code (unreachable compare block in main, dead tails of
  `encode_window`/`revcomp_encoded`, `mds()` stub, unused locals), fixed a
  leaked `malloc`, added missing `fclose`s, fixed a `%ld`/`int` format bug.
- **Efficiency**: `compare()` was O(4^WS²) scanning all ~16.7M window slots
  squared; now collects the few active windows first and compares only those
  (i<j order preserved) → ~3× faster even on tiny data, scales with window
  space. Hoisted `strlen` out of loops in `hash()` and `end2clone`.

### Session 2 — two-file input + getopt overhaul
- Added two-file mode (`-f`/`-r`, positional pairing).
- Replaced the hand-rolled `if/strcmp` argv loop with `getopt_long`; added
  `--help`. **Breaking CLI change**: hash-type flag moved `-h` → `-H/--hash`
  (`-h` was ambiguous with help). Long options added for every stage.
- Verified interleaved FASTA output still byte-identical.

### Session 3 — FASTA/FASTQ autodetection
- Added `detectFormat`, generalized reader to `readSeqRecord`, added
  `readInterleavedFastq`, made `readPaired` detect per-file.
- Verified: FASTQ interleaved, FASTQ two-file, and mixed FASTA/FASTQ all produce
  window histograms identical to the FASTA baseline. Adversarial qualities
  (starting with `@`/`+`, containing `@ + ! I ~`) and multi-line wrapping parse
  correctly. ASan/UBSan clean on all paths.

### Session 4 — Paper review (`GEMINI.md` / `REVIEW.md`) + full bug-fix pass
- Added `GEMINI.md` (algorithm & data-format reference) and `REVIEW.md` (full
  code review against Alkan et al., *Genome Research* 2011).
- Resolved all 14 Critical, High, Medium, and Low findings from `REVIEW.md`:
  - `dumpclones()` (#1): merges `winlocs[i]` and `winlocs[revcomp_encoded(i)]`
    on the fly (respecting `WINORDER`, deduplicating shared clone IDs, and
    guarding palindromes/bounds/`--loadnames`).
  - `merge()` (#2): subtracts duplicate shared clones (`windowcnt[i] += windowcnt[rci] - dup`)
    and clears `winlocs[rci] = NULL`.
  - `connComp()` (#3, #11): preserves bridge edge `newInterNode` when merging two
    components, writes sorted unique `component-N.txt` directly from `components[tmp]`
    (removing `system("...sort -u...")` and cleaning stale `component-*` files),
    and frees all component allocations.
  - `getWindow()` & `--encode` (#4, #8, #14): fixed `win_end > glen` off-by-one,
    enforced `ACGTacgt` whitelist, and validated `--encode` length == `WS`.
  - `--getn` in `loadMatrix()` (#5): replaced premature-breaking linear scan with
    bitmap lookup that handles multiple hubs and includes queried hub vertices.
  - `compare()` (#6): enabled `-m` by default (added `-M`/`--no-merge`), used
    `eboth >= acut` (`>=` cutoff matching paper), and formatted `.a<A>` vs `.e<E>`.
  - `parse_clone_name()` / `end2clone()` / `isReverse()` (#7): preserved internal
    `'F'`/`'R'` characters in `-f`/`-r` IDs (e.g. `SRR123456.1`), fixed bounds on
    `FORWARD`/`REVERSE` tags without trailing dots, and added Illumina `/1` & `/2`
    and Casava `1:N:...` & `2:N:...` header pairing.
  - Unified `readSingleFasta` and `hashTest` onto `readSeqRecord` (#9), replaced
    fixed `SEQ_LENGTH` buffers and `trimwins` `sprintf` UB (#10), switched timers
    to 64-bit `long` `elapsed_usec()` (#12), standardized POSIX exit codes `0`/`1`
    (#13), fixed ELFhash mask & `--hashtest` bounds, freed global arrays before
    exit (LSan clean), and updated `README.md` & `hash.md` (#14).

### Session 5 — `samtools`-style subcommand CLI + `fetchseq` + `README.md` file table
- Restructured CLI around `samtools`-style subcommands (`loadseq`, `makegraph`,
  `components`, `fetchseq`, plus `trim`, `encode`, `decode`, `help`).
- Implemented `fetchseq` to directly read `component-N.txt` (or vertex-ID files),
  stream `.winlog` to identify all supporting pairs (across both forward and
  reverse-complement $k$-mer orientations), and stream out the raw paired-end
  sequences (interleaved `-o`/`stdout`, split `-1`/`-2`, forced FASTA `-F`, or
  `--clones-only`).
- Expanded `README.md` with `.winlog` format documentation and a full reference
  table covering every file generated by RepeatNet.

### Session 6 — Modularize into `src/` C and H files
- Split monolithic `repeatnet.c` (removed from root) into cohesive modules in `src/`:
  - `src/repeatnet.c` — `samtools`-style subcommand CLI dispatcher & top-level `usage()`.
  - `src/common.{c,h}` — shared constants, structs, single definitions of globals,
    and path/timing/memory helpers.
  - `src/readseq.{c,h}` — FASTA/FASTQ auto-detection, interleaved & paired readers,
    header mate-tag parsing, `.names` I/O, `loadseq`, and `fetchseq`.
  - `src/hash.{c,h}` — 15 clone-name hash functions, `dek_str_hash`, and `hashTest`.
  - `src/kmer.{c,h}` — 2-bit $k$-mer encoding/decoding, double-sided window indexing,
    `.winlog` load/dump/merge/trim, and `trim`/`encode`/`decode` subcommands.
  - `src/graph.{c,h}` — sorted list intersection, `compare()`, `loadMatrix()`,
    `connCompPrefix()`, `makegraph`, and `components`.
- Updated `Makefile` with separate `build/release/` and `build/debug/` object
  directories, `-MMD -MP` header dependency tracking, and mode stamps so switching
  between `make` and `make debug` never mixes sanitized and non-sanitized `.o` files.

### Session 7 — `--mode` (`sanger`/`illumina`/`hifi`/`ont`/`pacbio-clr`) + 64-bit sparse scalability overhaul
- Added `-m, --mode <sanger|illumina|hifi|ont|pacbio-clr>` to `loadseq` and `fetchseq`,
  plus `-k, --kmer <1..31>` (default `12`) to `loadseq`, `encode`, and `decode`.
- Implemented $O(1)$-sequence-memory streaming with reusable record buffers (`readSeqRecordBuf`)
  for `illumina` (and two-file `sanger`) ordered pairs as well as `hifi`, `ont`, and `pacbio-clr`
  unpaired long reads (requiring $\ge 2$ non-overlapping occurrences per read via a generation-stamped
  per-read scratch hash table `kmer_scratch_t`).
- Omitted `.h<H>` from output filenames whenever hash pairing is skipped (retained only for
  single-file `sanger` hash pairing).
- Replaced dense $4^{\text{WS}}$ arrays and `struct wpair` linked lists across the pipeline with:
  - Sparse 64-bit `kmer_table_t` + flat sorted `uint32_t` read-ID vectors (`4 bytes/hit`),
  - Branchless 6-op SWAR 64-bit `revcomp_encoded()`,
  - 64-bit `.kindex` (renamed from `.winlog`) and `.matrix` binary formats (`k <= 31`),
  - Coordinate-compressed DSU + CSR connected components in `src/graph.c`,
  - Dynamic bitsets + `u64_set_t` in `fetchseq` and `trim`, and throttled `stderr` progress (`10,000` records),
  - Transparent `zlib` gzip/bgzip and plain-text auto-detection in `src/readseq.c`.

### Session 8 — Explicit `repeatnet_ctx_t` context struct (zero file-scope globals)
- Removed all `extern` / file-scope mutable globals across `src/`, encapsulating
  pipeline state in `repeatnet_ctx_t` (`src/common.h`) with `repeatnet_ctx_init()`
  and `repeatnet_ctx_destroy()` (`src/common.c`), and parameterized pure $k$-mer
  functions (`decode_window`, `revcomp_encoded`, `index_paired_seqs`,
  `index_long_seq`, `write_kindex_and_kmers`) explicitly with `int ws`.

### Session 9 — YAML configuration (`config.yaml`) + `repeatnet assemble` subcommand stub
- Added `src/config.{h,c}` (zero-dependency YAML parser + `repeatnet_config_t` embedded in
  `repeatnet_ctx_t`) and root `config.yaml` configuring mode-to-assembler mappings (`phrap`,
  `spades`, `hifiasm`, `flye`, or custom profiles with full binary paths/flags) and `TRF` parameters.
- Added `src/assemble.{h,c}` (`repeatnet assemble`, `-y/--config`, `--init-config`,
  `--show-config`, `-m/--mode`, `-A/--assembler`), leaving downstream subprocess execution
  as future work.

## How to verify changes (recipe used)

1. `make debug` and run the affected mode (with full ASan + LSan + UBSan active);
   verify exit status `0` on valid runs and `1` on invalid inputs.
2. Generate synthetic paired reads where forward and the reverse-complement of
   the reverse read share a common motif (so windows are double-sided and
   co-occur across pairs). Seed fixed.
3. The **window→count summary (`.kmers`, formerly `.dump`)** is independent of how pairs are
   indexed, so it must match across interleaved/two-file and FASTA/FASTQ for the
   same underlying reads — the primary cross-check.

## Known remaining issues / not done

- Zero compiler warnings under `gcc -O3 -Wall -Wextra` and `make debug`, and zero
  leaks under LeakSanitizer.
- Future architectural/scalability enhancements remain in `TODO.md` and Part 4 of
  `REVIEW.md` (streaming read pairs in $O(1)$ memory, flat `uint32_t` vectors
  instead of `struct wpair` linked lists, configurable `-k`, encapsulating globals
  into a context struct, and built-in `phrap`/`SPAdes` + `TRF` automation).

## Conventions when editing

- Keep code `-Wall -Wextra` and ASan/LSan/UBSan clean.
- Use standard POSIX exit codes (`0` = success, `1` = error).
