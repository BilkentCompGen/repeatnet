# RepeatNet Code Review (`REVIEW.md`)

**Reviewed against**: Alkan C, Cardone MF, Catacchio CR, et al. (2011). *Genome-wide characterization of centromeric satellites from multiple mammalian genomes.* **Genome Research**, 21(1):137–145.  
**Scope**: [repeatnet.c](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c), [README.md](file:///home/calkan/code/bilkentcompgen/repeatnet/README.md), [AGENT.md](file:///home/calkan/code/bilkentcompgen/repeatnet/AGENT.md), [TODO.md](file:///home/calkan/code/bilkentcompgen/repeatnet/TODO.md), [hash.md](file:///home/calkan/code/bilkentcompgen/repeatnet/hash.md), and [Makefile](file:///home/calkan/code/bilkentcompgen/repeatnet/Makefile).

---

## Executive Summary

RepeatNet's core double-sided $k$-mer indexing design is clever and faithful to the central insight of Alkan et al. (2011): pre-reverse-complementing reverse mate reads on ingestion ([repeatnet.c:L633](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L633), [L817](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L817), [L876](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L876)) reduces forward/$k$-mer vs. reverse/$\overline{k\text{-mer}}$ matching in `do_end()` to an $O(1)$ integer stamp lookup (`windowflag[code] == index`), and the recent refactoring sessions documented in [AGENT.md](file:///home/calkan/code/bilkentcompgen/repeatnet/AGENT.md) already resolved several memory errors, added `getopt_long` and FASTQ/two-file support, and sped up `compare()` by restricting pairwise comparisons to active windows.

However, a deep audit against the 2011 paper and across the newly added NGS/FASTQ paths uncovered **several critical and high-severity algorithmic, data-integrity, and memory-safety bugs**:

1. **[FIXED] `--clones` previously dropped ~50% of supporting clones for merged $k$-mers** because `-m` (`--merge`) merges reverse complements only transiently in RAM during `--compare`, while `dumpclones()` queried the unmerged `.winlog` for only one strand code. `dumpclones()` now merges `winlocs[i]` and `winlocs[revcomp_encoded(i)]` on the fly.
2. **[FIXED] Reverse-complement merging (`merge()`) previously overcounted `windowcnt[i]`** whenever a clone contained both $w$ and $\overline{w}$ (explaining the historical comment `something's wrong with counter`) and left a dangling pointer in `winlocs[rci]`.
3. **[FIXED] `connComp()` (`--components`) previously dropped and leaked every bridge edge that merged two components**, causing `component-N.matrix` and `component-N.viz` to lose graph edges and potentially render disconnected subgraphs.
4. **[FIXED] `getWindow()` previously had an off-by-one boundary check (`win_end >= glen`)** that discarded the final 12-mer of every forward and reverse read.
5. **[FIXED] `end2clone()` previously corrupted non-Sanger read names even in positional two-file mode (`-f`/`-r`)** by stripping the first `'F'` or `'R'` character (e.g., turning `SRR12345` into `SR12345`), scanned out-of-bounds if `.FORWARD`/`.REVERSE` lacked a trailing dot, and could not pair standard Illumina `/1` & `/2` or Casava interleaved FASTQ headers.
6. **[FIXED] Lowercase `'n'` or IUPAC ambiguity bases (`R, Y, S, W, K, M, ...`) previously triggered `assert(0)`** in `cindex()`, CRLF (`\r\n`) files crashed the legacy `readSingleFasta()` reader on the second record, and fixed `SEQ_LENGTH` buffers risked stack overflows.

---

## Part 1: Algorithmic Alignment & Discrepancies vs. Alkan et al. (2011)

### 1. `[CRITICAL — FIXED]` `--clones` Loses Reverse-Complement Clones After `-m` (`--merge`)
- **Location**: [repeatnet.c:L1545-L1546](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1545-L1546), [L1647-L1670](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1647-L1670), [L1915-L1974](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1915-L1974), and [README.md:L79-L88](file:///home/calkan/code/bilkentcompgen/repeatnet/README.md#L79-L88).
- **Paper specification** (Methods, p. 143):
  > *"After all end-sequences are processed, we merge the counters and location lists of all pairs of $k$-mers that are a reverse complement of each other. This is necessary because the source strands of the WGS are unknown and the merged $k$-mers in this step are equivalent... Next, we retrieve the clone list and corresponding sequences of all $k$-mers in the selected subgraph."*
- **What happened before the fix**:
  1. Stage 1 writes **unmerged** location lists to `<prefix>.h11.winlog`: clones inserted in one strand orientation are stored under `i = encode(w)`, while clones inserted in the opposite strand orientation are stored under `rci = encode(rc(w))`.
  2. Stage 2 (`--loadwin ... -m --compare`) calls `compactwins()` **in memory only**, merging `winlocs[rci]` into `winlocs[i]` (where `i < rci`) and zeroing `windowcnt[rci] = 0`. Consequently, only the canonical smaller code `i` appears in `.merged.matrix` and `component-N.txt`.
  3. Stage 4 (`--loadwin ... --loadnames ... --clones component-N.ids`) reloads the **unmerged** `.winlog` and called `dumpclones()`, which neither called `compactwins()` nor looked up `revcomp_encoded(i)`.
- **Resolution**: `dumpclones()` ([repeatnet.c:L1915-L1974](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1915-L1974)) now looks up both `i` and `rci = revcomp_encoded(i)`, merges their sorted `winlocs` lists on the fly (respecting `WINORDER` across both standard and `--trim`-reversed `.winlog` files), deduplicates clones present in both orientations, avoids double-dumping palindromic 12-mers (`rci == i`) or repeated IDs via `dumped_win[]`, validates `--loadnames` and vertex bounds, and clears `winlocs[rci] = NULL` in `merge()` ([repeatnet.c:L1751](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1751)).

---

### 2. `[HIGH — FIXED]` `merge()` Overcounts `windowcnt[i]` on Shared Clones & Leaves Dangling `winlocs[rci]`
- **Location**: [repeatnet.c:L1557-L1643](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1557-L1643).
- **Details**:
  - During `merge(i, rci)`, when the same clone ID existed in both `winlocs[i]` and `winlocs[rci]`, the merged linked list kept a single copy of that clone ID while `windowcnt[i] += windowcnt[rci]` unconditionally added the raw counts (`|L_i| + |L_rci|` instead of `|L_i ∪ L_rci|`), inflating `windowcnt[i]` against `ccut` and depressing normalized Dice `eweight`. `freewins(winlocs[rci])` also left `winlocs[rci]` non-`NULL`.
- **Resolution**: `merge()` now counts shared clone IDs (`dup++`) in both `ASCENDING` and `DESCENDING` branches, updates `windowcnt[i] += windowcnt[rci] - dup;`, and clears `winlocs[rci] = NULL;`.

---

### 3. `[HIGH — FIXED]` `connComp()` Drops and Leaks Every Component-Merging Bridge Edge
- **Location**: [repeatnet.c:L2035-L2055](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L2035-L2055).
- **Details**:
  In `connComp()`, when an edge `(v1, v2, w)` joined two distinct existing components (`seqComp[v1] != seqComp[v2]`), `interNodes[seq2Comp]` was spliced onto `lastInterNodes[seq1Comp]`, while `newInterNode` itself was leaked and omitted from `component-N.matrix` and `component-N.viz`.
- **Resolution**: `newInterNode` is now linked immediately after `lastInterNodes[seq2Comp]` and recorded as the new `lastInterNodes[seq1Comp]`.

---

### 4. `[HIGH — FIXED]` Off-by-One in `getWindow()` Drops the Last $k$-mer of Every Read
- **Location**: [repeatnet.c:L1149-L1172](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1149-L1172).
- **Paper specification** (Figure 1B,E, p. 138):
  > *"RepeatNet considers all possible overlapping $k$-mers (sliding by 1 bp) that can be generated from the reads... This graph includes 20 vertices for 20 $k$-mer pairs that can be generated from a 31-mer repeat structure [for $k=12$, $31 - 12 + 1 = 20$]."*
- **Details**:
  `getWindow()` previously tested `if (win_end >= glen) return 0;`, discarding the final $k$-mer (`win_start == glen - WS`, `win_end == glen`) of every forward and reverse read.
- **Resolution**: Updated the boundary guard to `if (win_end > glen) return 0;`, extracting all `glen - WS + 1` overlapping windows per read.

---

### 5. `[MEDIUM — FIXED]` Subgraph Selection Strategy: Paper's Highest-Degree Star vs. Connected Components (`--components`) & `--getn` Bugs
- **Location**: [repeatnet.c:L1776-L1884](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1776-L1884) (`loadMatrix`) and [L2050-L2264](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L2050-L2264) (`connComp`).
- **Comparison with the Paper**:
  - **Methods (p. 143 & Fig. 1E)** describes a **1-hop star subgraph heuristic** (highest-degree vertex + immediate neighbors), while **Results (p. 139–140 & Fig. 2C)** and **[README.md](file:///home/calkan/code/bilkentcompgen/repeatnet/README.md)** use **connected components** (`--components` / `connComp()`) plus `--trim` for iterative peeling.
- **Resolution of `--getn` bugs**: Replaced the premature-breaking $O(|E| \cdot Q)$ linear scan in `loadMatrix()` with $O(1)$ bitmap lookups (`is_query[]` / `in_neighbors[]`) that handle multiple query vertices cleanly and emit a sorted, deduplicated `<file>.neighbors` list that includes the queried hub vertex(es) as well.

---

### 6. `[MEDIUM — FIXED]` Opt-In `-m` Default, Strict Inequality `>` on `-a 100`, and CLI Parsing Quirks
- **Location**: [repeatnet.c:L207](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L207), [L279-L287](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L279-L287), [L1509-L1600](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1509-L1600).
- **Resolution**:
  1. Enabled reverse-complement merging (`MERGE = 1`) by default to match the paper's strand-equivalence requirement, while keeping `-m` / `--merge` backwards-compatible and adding `-M` / `--no-merge` to opt out.
  2. Changed edge thresholding to `eboth >= acut` when `acut > 0` (and `eweight >= ecut` when `ecut > 0`), matching the paper's *"at least 100 clones"* ($\ge 100$).
  3. Formatted output filenames with `.a<acut>` when `-a` is used and `.e<ecut*100>` when `-e` is used.
  4. Parsed `ccut` with `atoi` instead of `atof`.

---

## Part 2: Input Parsing, Mate Pairing, and Crash Bugs

### 7. `[CRITICAL — FIXED]` `end2clone()` Corrupts Non-Sanger Read IDs (Even in `-f`/`-r` Mode), Reads Out-of-Bounds, and Cannot Pair Standard Illumina Headers
- **Location**: [repeatnet.c:L759-L890](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L759-L890), [L1072-L1150](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1072-L1150).
- **Resolution**:
  - Replaced legacy `end2clone()` with `parse_clone_name(clone, end, sanger_digit_fallback)` and updated `isReverse()`:
    1. Safely strips `FORWARD`/`REVERSE` tags at any offset (including offset `0` or headers without a trailing dot) without out-of-bounds reads.
    2. Parses Illumina `/1` & `/2` suffixes, Illumina Casava 1.8+ space-delimited `1:N:...` & `2:N:...` mate tags, and explicit `.F`/`.R` or `_F`/`_R` suffixes.
    3. Restricts the legacy Sanger `<digits>F`/`<digits>R` fallback strictly to interleaved `-i` mode (and only after a digit), preserving internal `'F'`/`'R'` characters in SRA/Illumina IDs (such as `SRR123456.1` or `H7R2JDSXX`) intact.

---

### 8. `[HIGH — FIXED]` Lowercase `'n'` and Any Ambiguous Base (`R, Y, S, W, K, M, ...`) Crash via `assert(0)`
- **Location**: [repeatnet.c:L274-L283](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L274-L283) and [L1149-L1172](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1149-L1172).
- **Details**:
  `getWindow()` previously only rejected uppercase `'N'` and `'O'`, allowing lowercase `'n'` and IUPAC ambiguity codes (`R, Y, S, W, K, M, B, D, H, V, X`) into `cindex()` where they triggered `assert(0)`.
- **Resolution**: `getWindow()` now enforces an explicit `A/C/G/T/a/c/g/t` whitelist, and `--encode` validates its input string gracefully before calling `encode_window()`.

---

### 9. `[HIGH — FIXED]` Legacy `readSingleFasta()` & `my_fgets()` Crash on CRLF Files, Long Headers, and Unpaired Inputs
- **Location**: [repeatnet.c:L492-L598](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L492-L598) and [L825-L945](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L825-L945).
- **Details**:
  Legacy `readSingleFasta()` + `my_fgets()` crashed on CRLF (`\r\n`) files (inserting `'\n'` at `thisseq[0]` on records after the first), read uninitialized `str[i]`, overflowed `SEQ_LENGTH` (150-byte) header/sequence buffers, leaked overwritten same-orientation mates, and risked `SIGFPE` (`% 0`) or infinite probing loops on empty/full hash tables.
- **Resolution**: Unified `readSingleFasta()` and `readInterleavedFastq()` onto a shared `readInterleaved()` implementation backed by `readSeqRecord()` (and updated `hashTest()` similarly), removed `my_fgets()`, freed duplicate same-orientation mates before replacement, guarded `clonecnt == 0` / `nseq <= 0`, and added a full-table probe guard in `hash()`.

---

### 10. `[HIGH — FIXED]` Fixed-Size Path/Name Buffers (`SEQ_LENGTH = 150`), `sprintf` Overlap UB, and Missing Null/Bounds Checks
- **Location**: [repeatnet.c:L125-L142](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L125-L142), [L1326-L1445](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1326-L1445), [L1670-L1925](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1670-L1925), [L2172-L2256](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L2172-L2256).
- **Details**:
  Fixed `char[150]`/`char[200]` path and clone-name buffers risked stack overflows on long paths/headers; `trimwins()` had both a `< 7`-char underflow (`fname2[strlen(fname) - 7]`) and Undefined Behavior from self-overlapping `sprintf(fname2, ..., fname2, ...)`; `loadNames()` lacked a `NULL` file check and used fixed 150-byte `%s`; `loadMatrix()` used fixed `nsearch[5000]` and leaked `FILE *degrees`.
- **Resolution**: Removed `SEQ_LENGTH`, added dynamic `fmt_path()` formatting across all stages, fixed `trimwins()` prefix stripping and file closing without self-overlapping `sprintf`, made `loadNames()` stream arbitrary-length clone names via `myfopen()` + `calloc`, dynamically grew `nsearch` and closed `degrees` in `loadMatrix()`, and added header/record bounds checks in `loadwins()`, `loadMatrix()`, and `decode_wins()`.

---

### 11. `[MEDIUM — FIXED]` Fragile `system()` Call in `connComp()`
- **Location**: [repeatnet.c:L2202-L2285](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L2202-L2285).
- **Resolution**: Eliminated `system("for i in \`ls component*txt\`...")` by collecting each component's vertex IDs directly from `components[tmp]`, sorting in C with `qsort` (where ascending 2-bit MSB-first integer order matches ASCII lexicographical order), writing unique decoded 12-mers directly to `component-%d.txt`, removing contiguous stale `component-*` files from prior runs, and freeing all component lists.

---

### 12. `[MEDIUM — FIXED]` Signed 32-Bit Integer Overflow (UB) in Microsecond Timers
- **Location**: [repeatnet.c:L125-L128](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L125-L128).
- **Resolution**: Replaced all `(int)(tv_sec * 1000000 + tv_usec)` casts with a 64-bit `long elapsed_usec()` helper (`(end->tv_sec - start->tv_sec) * 1000000L + (end->tv_usec - start->tv_usec)`).

---

### 13. `[MEDIUM — FIXED]` Non-Standard POSIX Exit Codes Break Automated Workflows
- **Location**: [repeatnet.c:L225-L535](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L225-L535), [L1886-L1894](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1886-L1894).
- **Resolution**: Standardized all normal completion paths (`--help`, `--encode`, `--decode`, `--loadmatrix`, `--loadwin`, `--hashtest`, and Stage 1 indexing) to return `0` and all error paths (missing/invalid arguments, missing files in `myfopen()`, malformed binary inputs) to exit/return `1`.

---

### 14. `[LOW — FIXED]` Minor Code & Documentation Issues
1. **[hash.md](file:///home/calkan/code/bilkentcompgen/repeatnet/hash.md)**: Corrected Section 3.C to distinguish 2-bit encoded $k$-mer vertex IDs from `hash()` clone indices.
2. **[README.md](file:///home/calkan/code/bilkentcompgen/repeatnet/README.md)**: Fixed `--clones component-30.ids` typo, updated `.a100` filename examples, removed unused `--loadnames` from `--components`, and documented Illumina header support.
3. **ELFhash mask ([repeatnet.c:L1003-L1010](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1003-L1010))**: Replaced truncated 36-bit `0XFF0000000L` into `unsigned int` with `unsigned long g = sum & 0xF0000000UL`.
4. **`--hashtest` bounds ([repeatnet.c:L368-L372](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L368-L372))**: Validated `4 <= N <= 15` so `minhash`/`mincolhash` are always initialized.
5. **`--encode` length validation ([repeatnet.c:L296-L301](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L296-L301))**: Enforced `strlen(encodearg) == WS`.
6. **Dead code & leaks**: Removed unused `makecolors()`, `alloc_node()`, `alloc_component()`, `struct Node`, and `struct Component`, avoided reopening `fname` in `decode_wins()`, replaced `pow(4, WS)` with exact `1 << (2 * WS)`, and freed global window/name arrays before exit (100% LeakSanitizer clean).

---

## Part 4: Scalability & Modernization Recommendations (`[IMPLEMENTED]`)

The 2011 paper notes (p. 142) that RepeatNet is directly applicable to next-generation sequencing libraries. Scaling from ~1–3.4M Sanger reads to $10^8+$ Illumina pairs and long-read (PacBio HiFi, ONT, PacBio CLR) WGS datasets motivated four architectural upgrades — **all now implemented** in `src/`:

1. **`[IMPLEMENTED]` Platform-Aware `--mode` (`sanger`, `illumina`, `hifi`, `ont`, `pacbio-clr`) & $O(1)$-Memory Read Streaming**:
   - Added `-m, --mode` to `loadseq` and `fetchseq` ([readseq.c](file:///home/calkan/code/bilkentcompgen/repeatnet/src/readseq.c)).
   - `illumina` (and two-file `sanger`) streams forward and reverse files in lockstep with reusable record buffers (`readSeqRecordBuf()` + `getc_unlocked()`) in **$O(1)$ sequence memory**, writing `.names` on the fly without hash-table pairing and omitting `.h<H>` from output filenames.
   - `hifi`, `ont`, and `pacbio-clr` stream unpaired long reads in **$O(1)$ sequence memory** without hash pairing (omitting `.h<H>`), qualifying a read for a $k$-mer when it contains **$\ge 2$ non-overlapping occurrences** (`win_start - first_pos >= WS`) via a generation-stamped per-read scratch table (`kmer_scratch_t`).
2. **`[IMPLEMENTED]` Flat Dynamic `uint32_t` Vectors & CSR Graph Decomposition**:
   - Replaced 32-byte pointer-chasing `struct wpair` linked lists with contiguous sorted `uint32_t *ids` vectors (`4 bytes/hit`, **8× memory reduction**) inside `kmer_entry_t` ([common.h](file:///home/calkan/code/bilkentcompgen/repeatnet/src/common.h), [kmer.c](file:///home/calkan/code/bilkentcompgen/repeatnet/src/kmer.c)), with cache-friendly two-pointer intersection and range/bound pruning in `compare_wloc_vec()` ([graph.c](file:///home/calkan/code/bilkentcompgen/repeatnet/src/graph.c)).
   - Replaced dense $4^{\text{WS}}$ arrays and linked-list component merging in `components` with coordinate-compressed 64-bit vertex tables, Disjoint Set Union (DSU), and CSR buckets (`connCompPrefix()`).
3. **`[IMPLEMENTED]` Parameterized 64-Bit $k$-mers (`-k` / `--kmer` up to $k = 31$) & Bitwise `revcomp_encoded()`**:
   - Generalized `WS` to `1 <= k <= 31` (`uint64_t` 2-bit codes) backed by a sparse open-addressing $k$-mer index (`kmer_table_t`) and 64-bit `.kindex` (formerly `.winlog`) / `.matrix` records, plus branchless 6-op SWAR bit-reversal in `revcomp_encoded()` ([kmer.c](file:///home/calkan/code/bilkentcompgen/repeatnet/src/kmer.c)).
4. **`[IMPLEMENTED]` Throttled `stderr` Progress Reporting**:
   - Throttled `\r` progress updates across `loadseq` and `hashTest` to every `PROGRESS_STEP` (`10,000`) records plus completion, eliminating millions of unbuffered `write()` syscalls on large WGS runs.
5. **`[IMPLEMENTED]` Explicit Re-Entrant Context Struct (`repeatnet_ctx_t`, Zero File-Scope Globals)**:
   - Removed all `extern` / file-scope mutable globals (`names`, `forwards`, `reverses`, `nseq`, `WS`, `g_kmers`, `collisions`, `interactions`, `EDGEHIST`) across `src/`.
   - Packaged pipeline state into `repeatnet_ctx_t` ([common.h](file:///home/calkan/code/bilkentcompgen/repeatnet/src/common.h)) with deterministic lifecycle helpers `repeatnet_ctx_init()` and `repeatnet_ctx_destroy()` ([common.c](file:///home/calkan/code/bilkentcompgen/repeatnet/src/common.c)), passed explicitly through every subcommand and module, and made $k$-mer helpers (`decode_window()`, `revcomp_encoded()`, `index_paired_seqs()`, `index_long_seq()`, `write_kindex_and_kmers()`) pure functions parameterized by `int ws`.

6. **`[IMPLEMENTED — CONFIG & CLI STUB]` YAML Assembler + `TRF` Configuration & `repeatnet assemble` Subcommand**:
   - Added zero-dependency YAML configuration module ([config.h](file:///home/calkan/code/bilkentcompgen/repeatnet/src/config.h), [config.c](file:///home/calkan/code/bilkentcompgen/repeatnet/src/config.c)) and default [config.yaml](file:///home/calkan/code/bilkentcompgen/repeatnet/config.yaml) mapping `sanger`, `illumina`, `hifi`, `ont`, and `pacbio-clr` modes to configurable assembler profiles (`phrap`, `spades`, `hifiasm`, `flye`, or custom full binary paths/flags) and `TRF` parameters.
   - Wired up `repeatnet assemble` ([assemble.h](file:///home/calkan/code/bilkentcompgen/repeatnet/src/assemble.h), [assemble.c](file:///home/calkan/code/bilkentcompgen/repeatnet/src/assemble.c)) with `-y/--config`, `--init-config`, `--show-config`, `-m/--mode`, and `-A/--assembler`, leaving downstream subprocess execution as future work.

---

## Status Summary & Remaining Roadmap

- **All 14 code review findings (#1–#14), all Part 4 scalability & modernization items, `zlib` gzip/bgzip auto-detection, `.kindex` indexing, full `repeatnet_ctx_t` global-state encapsulation, and YAML configuration + `repeatnet assemble` CLI scaffolding are now implemented** (compiling with zero warnings under `gcc -O3 -Wall -Wextra` and running cleanly under AddressSanitizer, UndefinedBehaviorSanitizer, and LeakSanitizer).
- **Remaining future work**:
  - Implement downstream assembler + `TRF` execution inside `repeatnet assemble` ([assemble.c](file:///home/calkan/code/bilkentcompgen/repeatnet/src/assemble.c)).
