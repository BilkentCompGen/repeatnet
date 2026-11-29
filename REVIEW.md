# RepeatNet Code Review (`REVIEW.md`)

**Reviewed against**: Alkan C, Cardone MF, Catacchio CR, et al. (2011). *Genome-wide characterization of centromeric satellites from multiple mammalian genomes.* **Genome Research**, 21(1):137–145.  
**Scope**: [repeatnet.c](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c), [README.md](file:///home/calkan/code/bilkentcompgen/repeatnet/README.md), [AGENT.md](file:///home/calkan/code/bilkentcompgen/repeatnet/AGENT.md), [TODO.md](file:///home/calkan/code/bilkentcompgen/repeatnet/TODO.md), [hash.md](file:///home/calkan/code/bilkentcompgen/repeatnet/hash.md), and [Makefile](file:///home/calkan/code/bilkentcompgen/repeatnet/Makefile).

---

## Executive Summary

RepeatNet's core double-sided $k$-mer indexing design is clever and faithful to the central insight of Alkan et al. (2011): pre-reverse-complementing reverse mate reads on ingestion ([repeatnet.c:L633](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L633), [L817](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L817), [L876](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L876)) reduces forward/$k$-mer vs. reverse/$\overline{k\text{-mer}}$ matching in `do_end()` to an $O(1)$ integer stamp lookup (`windowflag[code] == index`), and the recent refactoring sessions documented in [AGENT.md](file:///home/calkan/code/bilkentcompgen/repeatnet/AGENT.md) already resolved several memory errors, added `getopt_long` and FASTQ/two-file support, and sped up `compare()` by restricting pairwise comparisons to active windows.

However, a deep audit against the 2011 paper and across the newly added NGS/FASTQ paths uncovered **several critical and high-severity algorithmic, data-integrity, and memory-safety bugs**:

1. **[FIXED] `--clones` previously dropped ~50% of supporting clones for merged $k$-mers** because `-m` (`--merge`) merges reverse complements only transiently in RAM during `--compare`, while `dumpclones()` queried the unmerged `.winlog` for only one strand code. `dumpclones()` now merges `winlocs[i]` and `winlocs[revcomp_encoded(i)]` on the fly.
2. **Reverse-complement merging (`merge()`) overcounts `windowcnt[i]`** whenever a clone contains both $w$ and $\overline{w}$ (explaining the historical comment `// CALKAN: Jun 13, 12:37pm. something's wrong with counter` at [repeatnet.c:L1498-L1499](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1498-L1499)); note that the dangling `winlocs[rci]` pointer after `freewins()` has now been cleared to `NULL`.
3. **`connComp()` (`--components`) drops and leaks every bridge edge that merges two components**, causing `component-N.matrix` and `component-N.viz` to lose graph edges and potentially render disconnected subgraphs.
4. **`getWindow()` has an off-by-one boundary check (`win_end >= glen`)** that discards the final 12-mer of every forward and reverse read.
5. **`end2clone()` corrupts non-Sanger read names even in positional two-file mode (`-f`/`-r`)** by stripping the first `'F'` or `'R'` character (e.g., turning `SRR12345` into `SR12345`), scans out-of-bounds if `.FORWARD`/`.REVERSE` lacks a trailing dot, and cannot pair standard Illumina `/1` & `/2` interleaved FASTQ headers.
6. **Any lowercase `'n'` or IUPAC ambiguity base (`R, Y, S, W, K, M, ...`) triggers `assert(0)`** in `cindex()`, and CRLF (`\r\n`) files crash the legacy `readSingleFasta()` reader on the second record.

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

### 2. `[HIGH]` `merge()` Overcounts `windowcnt[i]` on Shared Clones & Leaves Dangling `winlocs[rci]`
- **Location**: [repeatnet.c:L1672-L1754](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1672-L1754) (note historical comment at [repeatnet.c:L1498-L1499](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1498-L1499): `// CALKAN: Jun 13, 12:37pm. // something's wrong with counter`).
- **Details**:
  - During `merge(i, rci)`, when the same clone ID exists in both `winlocs[i]` and `winlocs[rci]` (e.g., due to inverted repeats, local sequence symmetry, or sub-repeats on both strands of long Sanger reads), lines 1702–1707 and 1737–1742 correctly keep only a single copy of that clone ID in the merged linked list `winlocs[i]`.
  - However, line 1751 computes:
    ```c
    freewins(winlocs[rci]);
    windowcnt[i] += windowcnt[rci];
    windowcnt[rci] = 0;
    ```
  - **Bug A (Counter inflation)**: `windowcnt[i]` becomes $|L_i| + |L_{\text{rci}}|$ instead of the true union size $|L_i \cup L_{\text{rci}}|$. A clone containing both $w$ and $\overline{w}$ double-sided is counted **twice** toward the `-c 100` (`ccut`) threshold, and in normalized edge-weight mode (`-e`), `e1 = windowcnt[i]` is inflated relative to `eboth = |L_i \cap L_j|`, depressing `eweight = 2 * eboth / (e1 + e2)`.
  - **Bug B (Dangling pointer / Use-After-Free)**: `freewins(winlocs[rci])` frees the list without setting `winlocs[rci] = NULL;`. If `--compare` is invoked with `-c 0`, or if `trimwins()` runs after `compactwins()`, `winlocs[rci] != NULL` evaluates true and dereferences freed memory.
- **Fix**: Count overlaps `dup` in the `else` (equal-ID) branch of `merge()`, set `windowcnt[i] += windowcnt[rci] - dup;`, and set `winlocs[rci] = NULL;`.

---

### 3. `[HIGH]` `connComp()` Drops and Leaks Every Component-Merging Bridge Edge
- **Location**: [repeatnet.c:L2043-L2129](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L2043-L2129).
- **Details**:
  In `connComp()`, a `newInterNode` representing the current edge `(v1, v2, w)` is allocated at line 2043 before branching on the clustering state of `v1` and `v2`. In four of the five branches, `newInterNode` is appended to the component's `interNodes` list. However, in the fourth branch — when `v1` and `v2` already belong to **two different** components (`seqComp[v1] != seqComp[v2]`, lines 2100–2120):
  ```c
  //arrange interaction nodes
  lastInterNodes[seq1Comp] -> next = interNodes[seq2Comp];
  lastInterNodes[seq1Comp] = lastInterNodes[seq2Comp];
  interNodes[seq2Comp] = NULL;
  lastInterNodes[seq2Comp] = NULL;
  ```
  `newInterNode` itself is **never appended** to `lastInterNodes[seq1Comp]` and is leaked!
- **Impact**:
  - `component-N.txt` still contains all vertices (since `v1` and `v2` were already endpoints of earlier edges in `seq1Comp` and `seq2Comp`).
  - However, **every edge that merged two sub-components is missing from `component-N.matrix` and `component-N.viz`**. When a single bridge edge joined two sub-clusters, visualizing `component-N.viz` in Graphviz displays two **disconnected** components inside what claims to be a single connected component, and `dumped` edge counts are under-reported.
- **Fix**: Append `newInterNode` after splicing `interNodes[seq2Comp]`:
  ```c
  lastInterNodes[seq1Comp]->next = interNodes[seq2Comp];
  lastInterNodes[seq2Comp]->next = newInterNode;
  lastInterNodes[seq1Comp] = newInterNode;
  ```

---

### 4. `[HIGH]` Off-by-One in `getWindow()` Drops the Last $k$-mer of Every Read
- **Location**: [repeatnet.c:L1268-L1290](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1268-L1290) and [L1309](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1309).
- **Paper specification** (Figure 1B,E, p. 138):
  > *"RepeatNet considers all possible overlapping $k$-mers (sliding by 1 bp) that can be generated from the reads... This graph includes 20 vertices for 20 $k$-mer pairs that can be generated from a 31-mer repeat structure [for $k=12$, $31 - 12 + 1 = 20$]."*
- **Details**:
  `do_end()` loops `while (i < flen - WS + 1)` (`i = 0 .. flen - WS`), which intends to extract `flen - WS + 1` windows. Inside `getWindow()`, however:
  ```c
  win_end = win_start + WS;
  if (win_start >= glen)
    return 0;
  if (win_end >= glen)
    return 0;
  ```
  When `win_start == glen - WS` (the final valid $k$-mer ending at `glen - 1`), `win_end == glen`, so `win_end >= glen` triggers and **discards the last $k$-mer of every forward and reverse read** (extracting only $31 - 12 = 19$ windows on a 31-bp sequence instead of 20). Note: changing this to `win_end > glen` will intentionally change `.winlog`/`.dump` relative to legacy byte-exact baselines because the previously skipped 3'-terminal base of each read will now participate.

---

### 5. `[MEDIUM]` Subgraph Selection Strategy: Paper's Highest-Degree Star vs. Connected Components (`--components`) & `--getn` Bugs
- **Location**: [repeatnet.c:L1814-L1880](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1814-L1880) (`loadMatrix`) and [L1984-L2201](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1984-L2201) (`connComp`).
- **Comparison with the Paper**:
  - **Methods (p. 143 & Fig. 1E)** describes a **1-hop star subgraph heuristic**: select the single vertex with the highest degree and all of its immediate neighbors (noting Fratkin et al. 2006 maximum-density subgraphs as a slower $O(nm \log(n^2/m))$ alternative, formerly an empty `mds()` stub in initial commits).
  - **Results (p. 139–140 & Fig. 2C)** and **[README.md](file:///home/calkan/code/bilkentcompgen/repeatnet/README.md)** instead use **connected components** (`--components` / `connComp()`, implemented by G. Aksay) to isolate multiple distinct satellite families simultaneously (e.g., red vs. green clusters in horse; 4 clusters in dog), paired with `--trim` (`trimwins()`) for iterative peeling.
  - Connected components work well when `-c` and `-a` cleanly separate families, but are vulnerable to single-edge chimeric bridging (merging two distinct repeat families via one shared $k$-mer or chimeric clone).
- **Bugs in `--getn` (the code path supporting the paper's neighbor-extraction heuristic, [repeatnet.c:L1860-L1869](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1860-L1869))**:
  ```c
  for (k=0;k<cnt;k++){ 
    if (i==nsearch[k]){
      fprintf(nfile, "%d\n", j);
      break;
    }
    else if (j==nsearch[k]){
      fprintf(nfile, "%d\n", i);
      break;
    }
  }
  ```
  1. Because of `break;`, if `nsearch` contains multiple query vertices and edge `(i, j)` connects `nsearch[0]` and `nsearch[1]`, `j` is emitted for `nsearch[0]` and the loop breaks before emitting `i` for `nsearch[1]`.
  2. The query vertex `nsearch[k]` itself is not written to `<file>.neighbors`, so feeding `<file>.neighbors` directly to `--clones` omits the hub vertex unless manually concatenated.

---

### 6. `[MEDIUM]` Opt-In `-m` Default, Strict Inequality `>` on `-a 100`, and CLI Parsing Quirks
- **Location**: [repeatnet.c:L161](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L161), [L242](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L242), [L1548-L1560](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1548-L1560), [L1612-L1617](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1612-L1617).
- **Details**:
  1. **Merging default**: The paper treats reverse-complement merging as an unconditional algorithmic requirement because WGS clone strand is unknown, whereas `MERGE` defaults to `0` in `repeatnet.c` unless `-m` / `--merge` is explicitly passed.
  2. **Edge cutoff off-by-one**: The paper states *"overlap by at least 100 clones"* ($\ge 100$) and [README.md:L60](file:///home/calkan/code/bilkentcompgen/repeatnet/README.md#L60) says *"removes ... edges with <100 weight value"*, whereas line 1616 tests `if (eweight > thiscut)`, requiring $\ge 101$ clones when `-a 100` is passed.
  3. **Output filename scaling**: Lines 1553–1569 format `(int)(thiscut * 100)` into `.e%d` (designed for fractional Dice weights `ecut` in `[0, 1]`), turning `-a 100` into `.e10000` in output filenames.
  4. **Type mismatch in option parsing**: Line 242 parses integer `ccut` using `ccut = atof(optarg);` instead of `atoi`/`strtol`.

---

## Part 2: Input Parsing, Mate Pairing, and Crash Bugs

### 7. `[CRITICAL]` `end2clone()` Corrupts Non-Sanger Read IDs (Even in `-f`/`-r` Mode), Reads Out-of-Bounds, and Cannot Pair Standard Illumina Headers
- **Location**: [repeatnet.c:L880-L883](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L880-L883), [L1075-L1131](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1075-L1131), [L1160-L1183](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1160-L1183).
- **Details**:
  1. **Silent read-name corruption in `-f`/`-r` two-file mode**:
     In `readPaired()` ([repeatnet.c:L882](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L882)), `end2clone(clone, fwdname)` is called unconditionally even though pairing is positional. When `fwdname` does not contain `"FORWARD"` or `"REVERSE"` (e.g., SRA/Illumina read IDs like `SRR123456.1` or `A00123:45:FLOWCELL:...`), `end2clone()` falls through to lines 1114–1126 and **deletes the first `'F'` or `'R'` character anywhere in the read name** (`SRR123456.1` $\to$ `SR123456.1`)! When the user later runs `--clones` to retrieve those read IDs from the original FASTQ/FASTA file, **none of the corrupted names match the input file**.
     *(Note also line 1118: `else if (end[i] != 'F' || end[i] != 'R')` is a logical tautology that is always true.)*
  2. **Out-of-bounds read / infinite loop on `"FORWARD"`/`"REVERSE"` headers**:
     - Line 1094 (`while (end + i + 1 != pass)`) assumes at least one character precedes `FORWARD`/`REVERSE`. If a header starts with `FORWARD...` (`pass == end`), `end + i + 1` starts at `end + 1 != pass` and writes past buffer bounds until crash.
     - Line 1102 (`while (end[i] != '.') i++;`) assumes a `'.'` **always follows** `FORWARD`/`REVERSE` (e.g., `pair1.FORWARD.1`). If a header ends at `pair1.FORWARD` (no trailing dot), `i` scans past the `'\0'` terminator into arbitrary memory.
  3. **Interleaved FASTQ (`-i`) cannot pair standard Illumina headers**:
     `readInterleavedFastq()` relies on `end2clone()` and `isReverse()`. Standard Illumina interleaved FASTQ headers (`@read/1` + `@read/2`, or `@instrument:... 1:N:0:...` + `@instrument:... 2:N:0:...`) are not stripped to a common clone prefix by `end2clone()` and are not recognized by `isReverse()`, resulting in `Remaining pairs: 0` (as noted in [TODO.md:L3](file:///home/calkan/code/bilkentcompgen/repeatnet/TODO.md#L3)).

---

### 8. `[HIGH]` Lowercase `'n'` and Any Ambiguous Base (`R, Y, S, W, K, M, ...`) Crash via `assert(0)`
- **Location**: [repeatnet.c:L1224-L1244](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1224-L1244) (`cindex`) and [L1278-L1284](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1278-L1284) (`getWindow`).
- **Details**:
  `getWindow()` filters invalid windows with:
  ```c
  if (genome[i] == 'N' || genome[i] == 'O')
    return 0;
  ```
  - Lowercase `'n'` (standard in soft-masked FASTA) passes `getWindow()`, enters `cindex('n')`, gets uppercased to `'N'`, and hits `default: assert(0);`, aborting the entire program.
  - Any IUPAC ambiguity code (`R, Y, S, W, K, M, B, D, H, V, X`) common in Sanger trace archives likewise aborts the process.
- **Fix**: Replace the `getWindow()` check with an explicit whitelist (`A, C, G, T, a, c, g, t`).

---

### 9. `[HIGH]` Legacy `readSingleFasta()` & `my_fgets()` Crash on CRLF Files, Long Headers, and Unpaired Inputs
- **Location**: [repeatnet.c:L496-L667](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L496-L667) and [L939-L955](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L939-L955).
- **Details**:
  Because `readSingleFasta()` was left untouched to preserve legacy interleaved FASTA behavior, several severe bugs remain in it:
  1. **CRLF (`\r\n`) crash**: `my_fgets()` breaks on `'\r'`, leaving `'\n'` unread in `fastaFile`. On every record after the first (`cnt != 0`), line 608 (`thisseq[i++] = ch;`) unconditionally inserts that leftover `'\n'` as the **first character of `thisseq`**, which later hits `assert(0)` in `cindex('\n')`.
  2. **Uninitialized read & 1-byte stack overflow in `my_fgets()`**:
     - Line 944: `if (str[i-1] == ' ' || str[i] == '\t')` reads **uninitialized `str[i]`** (typo for `str[i-1] == '\t'`).
     - Line 942 & 954: `while (i < length ...)` followed by `str[i] = 0;` writes `str[SEQ_LENGTH]` — a 1-byte stack buffer overflow on `char myname[SEQ_LENGTH]` whenever a FASTA header is $\ge 150$ characters.
     - Furthermore, any characters beyond byte 150 of a long header line remain in the stream and are read into `thisseq` as DNA bases, overflowing `maxlen` and crashing `cindex()`.
  3. **Pass 1 vs. Pass 2 whitespace mismatch**: Pass 1 (`!isspace(ch)`, line 526) excludes spaces/tabs when computing `maxlen`, whereas Pass 2 (`ch != '>' && ch != '\r' && ch != '\n'`, line 619) copies spaces/tabs into `thisseq`, overflowing `malloc(maxlen + 1)`.
  4. **Hash table edge cases (both `readSingleFasta` and `readInterleavedFastq`)**:
     - Empty input file (`clonecnt == 0`) causes division-by-zero `SIGFPE` at `index = sum % nseq` ([repeatnet.c:L1061](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1061)).
     - Duplicate same-orientation reads for the same clone overwrite `forwards[index]` / `reverses[index]` without freeing the prior allocation (memory leak).
     - If all records produce distinct `clone` keys (e.g., unpaired reads), the hash table reaches 100% load factor (`clonecnt` unique keys in `clonecnt` slots), degrading linear probing to $O(N^2)$ and risking an infinite loop on any probe miss.
- **Recommendation**: Replace `readSingleFasta()` with `readSeqRecord(..., FASTA_FMT, ...)` (identical to `readInterleavedFastq()`, which yields byte-identical `.names`, `.winlog`, and `.dump` for well-formed FASTA while eliminating all `my_fgets` and `SEQ_LENGTH` bugs), check `clonecnt > 0`, and size the hash table to `2 * clonecnt + 1`.

---

## Part 3: Memory Safety, Undefined Behavior, and Pipeline Robustness

### 10. `[HIGH]` Fixed-Size Path/Name Buffers (`SEQ_LENGTH = 150`), `sprintf` Overlap UB, and Missing Null/Bounds Checks
- **Unbounded `strcpy` / `sprintf` on file paths**:
  - `fname`, `fname2`, `namefile`, `forwardfile`, `reversefile`, and `trimwinfile` are `char[150]` ([repeatnet.c:L136-L140](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L136-L140), [L168](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L168)). All `getopt_long` branches use unchecked `strcpy(..., optarg)` ([repeatnet.c:L235-L254](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L235-L254)), and `compare()` appends `.h11.cut100.e10000.merged.matrix` (+33 bytes) into `char fname2[150]`. Standard absolute paths easily overflow 150 bytes.
- **`trimwins()` Undefined Behavior & Buffer Underflow** ([repeatnet.c:L2236-L2259](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L2236-L2259)):
  - Line 2237: `fname2[strlen(fname) - 7] = 0;` — if `strlen(fname) < 7`, writes out-of-bounds before `fname2`.
  - Line 2259: `sprintf(fname2, "%s-%s.h%d.dump", fname2, trimwinfile, hashtype);` — passing `fname2` as both destination and source to `sprintf` is Undefined Behavior in C99/C11 (`-Wrestrict`).
- **`loadNames()` Vulnerabilities** ([repeatnet.c:L1942-L1961](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1942-L1961)):
  - Uses `fopen()` without checking for `NULL`.
  - Allocates `names` with `malloc` instead of `calloc`, leaving empty hash-table slots uninitialized.
  - Reads clone names with unbounded `fscanf(in, "%d %s", &i, thisname)` into `char thisname[150]`, even though `readSeqRecord()` can write arbitrarily long clone names into `.names`.
- **Null-pointer dereference in `dumpclones()`** ([repeatnet.c:L1933](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1933)):
  - Running `--loadwin X --clones Y` without `--loadnames` dereferences `names == NULL` (`SIGSEGV`). Also lacks bounds validation on vertex ID `i` (`0 <= i < wincnt`).
- **`loadMatrix()` Fixed Buffer & Leaked `FILE*`** ([repeatnet.c:L1800-L1883](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1800-L1883)):
  - `int nsearch[5000]` overflows if `--getn` input exceeds 5,000 lines.
  - `degrees = fopen(name, "w")` at line 1876 is never `fclose()`d (potentially leaving buffered output unflushed if embedding or extending the process).

---

### 11. `[MEDIUM]` Fragile `system()` Call in `connComp()`
- **Location**: [repeatnet.c:L2196](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L2196):
  ```c
  system("for i in `ls component*txt`; do sort -u $i > tmp; mv tmp $i; done");
  ```
- **Issues**:
  1. **Completely redundant**: `connComp()` *already* constructs the exact deduplicated vertex linked list `components[tmp]` in memory ([repeatnet.c:L2050-L2115](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L2050-L2115)), then ignores it when writing `component-%d.txt` (dumping duplicated endpoints of every edge in `interNodes[tmp]` instead) and spawns a shell to `sort -u` them!
  2. **Stale files & race conditions**: Uses hardcoded `./tmp` in the working directory (corrupting concurrent runs or overwriting an existing `./tmp` file), does not clean up `component-*` files from prior runs with larger component counts, and hits command-line expansion limits when a noisy graph yields thousands of components.
- **Fix**: Iterate `components[tmp]` directly to write unique decoded $k$-mers (sorting an in-memory integer array with `qsort` if lexicographical order is desired) and delete the `system()` call entirely.

---

### 12. `[MEDIUM]` Signed 32-Bit Integer Overflow (UB) in Microsecond Timers
- **Location**: [repeatnet.c:L327-L329](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L327-L329), [L350](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L350), [L381](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L381), [L403](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L403), [L418](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L418), [L2199](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L2199).
- **Details**:
  Expressions of the form:
  ```c
  ((int)(end.tv_sec*1000000+end.tv_usec)-(int)(start.tv_sec*1000000+start.tv_usec))
  ```
  truncate 64-bit epoch microseconds (~$1.76 \times 10^{15}$) to signed 32-bit `int` (implementation-defined) and subtract two signed `int`s, triggering **Undefined Behavior (signed integer overflow under `-fsanitize=undefined`)** whenever the 32-bit microsecond clock wraps across `INT_MAX` (every ~71.6 minutes) or when any stage exceeds ~35.8 minutes.
- **Fix**: Compute `(end.tv_sec - start.tv_sec) * 1000000L + (end.tv_usec - start.tv_usec)` in `long`.

---

### 13. `[MEDIUM]` Non-Standard POSIX Exit Codes Break Automated Workflows
- **Location**: [repeatnet.c:L182](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L182), [L255-L256](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L255-L256), [L263](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L263), [L270](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L270), [L284](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L284), [L296](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L296), [L303](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L303), [L314](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L314), [L461](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L461), [L687](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L687), [L1892](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1892).
- **Details**:
  Normal execution paths `return 1`, while missing arguments `return 0` and missing files in `myfopen()` call `exit(0)` (whereas `detectFormat()` calls `exit(1)`). Under `bash -e`, `make`, Snakemake, or Nextflow, every successful `repeatnet` step aborts the pipeline while missing-file errors silently succeed. When automating the pipeline ([TODO.md:L9](file:///home/calkan/code/bilkentcompgen/repeatnet/TODO.md#L9)), standardizing on `EXIT_SUCCESS` (`0`) and `EXIT_FAILURE` (`1`) is strongly recommended.

---

### 14. `[LOW]` Minor Code & Documentation Issues
1. **Inaccuracy in [hash.md:L51-L52](file:///home/calkan/code/bilkentcompgen/repeatnet/hash.md#L51-L52)**: States that graph vertices correspond to indices returned by `hash()`. In fact, `hash()` only indexes clone names (`0 .. nseq-1`); graph vertices are deterministic 2-bit encoded $k$-mers (`0 .. 4^WS - 1` via `encode_window2()`).
2. **Typo in [README.md:L87](file:///home/calkan/code/bilkentcompgen/repeatnet/README.md#L87)**: Uses `--clones component-30.id` instead of `component-30.ids` (created on line 80); also passes `--loadnames` on line 72 (`--components`), where `names[]` is unused.
3. **ELFhash constant truncation** ([repeatnet.c:L1014-L1016](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1014-L1016)): `0XFF0000000L` is a 36-bit constant assigned to 32-bit `unsigned int a` (standard ELF hash mask is 32-bit `0xF0000000UL`).
4. **`--hashtest` with `N <= 3`** ([repeatnet.c:L318-L338](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L318-L338)): Prints uninitialized `minhash` and `mincolhash`, and `hashTest()` ([repeatnet.c:L476](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L476)) hashes raw sequence lines in addition to headers using `char dummy[150]`.
5. **`--encode` input validation** ([repeatnet.c:L261-L263](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L261-L263)): Does not verify `strlen(encodearg) == WS`; strings $> 15$ bp invoke shift UB on 32-bit `int`, and strings $< 12$ bp silently left-pad with `'A'` (`00`).
6. **Unused/leaked allocations**: `makecolors()` ([repeatnet.c:L2134](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L2134), [L2289-L2309](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L2289-L2309), including typo `"darkslategary"`), dead helpers `alloc_node()` / `alloc_component()`, and twice-opened `fname` in `--decode` ([repeatnet.c:L286](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L286), [L1904](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L1904)).

---

## Part 4: Scalability & Modernization Recommendations (NGS / Short Reads)

The 2011 paper notes (p. 142) that RepeatNet is directly applicable to next-generation paired-end libraries (and [TODO.md](file:///home/calkan/code/bilkentcompgen/repeatnet/TODO.md) plans Illumina + SPAdes support). Scaling from ~1–3.4M Sanger reads (Table 1 of the paper) to $10^8+$ Illumina read pairs exposes four bottlenecks:

1. **Stream Read Pairs Instead of Loading the Entire Library Into RAM**:
   `main()` loads **all** `forwards[i]` and `reverses[i]` strings into memory before iterating `i = 0 .. nseq-1` and immediately `free()`ing each pair right after `do_end()` ([repeatnet.c:L415-L426](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L415-L426)). In `-f`/`-r` mode (and properly interleaved `-i` mode), pairs can be streamed one-by-one in **$O(1)$ sequence memory**, writing clone names directly to `.names` as pairs arrive.
2. **Replace Linked Lists (`struct wpair`) with Compact Dynamic Arrays / CSR**:
   Each `(kmer, clone)` node in `winlocs` currently costs 32 bytes on 64-bit Linux (`16-byte struct` + `16-byte allocator metadata`) and incurs pointer-chasing cache misses during `compare_wloc()`. Flat dynamic `uint32_t` vectors reduce memory by **8×** (4 bytes/hit) and accelerate sorted-array intersection via SIMD/cache-friendly linear scans.
3. **Parameterize $k$-mer Size (`-k` / `--kmer`) with 64-Bit Codes**:
   `WS` is hardcoded to `12` ($4^{12} = 16.7\text{M}$) and stored in 32-bit `int` (`pow(4, WS)` overflows signed `int` at `WS >= 16`). Exposing `-k` (e.g., up to $k=15$ with direct indexing or $k \le 31$ with hash/sort-based counting) and computing `revcomp_encoded()` with bitwise operations (`~code` + 2-bit reversal) rather than string conversion will improve specificity on deep short-read WGS datasets.
4. **Throttle Per-Read `stderr` Progress Syscalls**:
   `fprintf(stderr, "\r...")` runs on **every** read in ingestion, compaction, and window insertion ([repeatnet.c:L360](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L360), [L412](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L412), [L808](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L808), [L889](file:///home/calkan/code/bilkentcompgen/repeatnet/repeatnet.c#L889)). Updating every `10,000` records eliminates millions of unbuffered `write()` syscalls.

---

## Suggested Fix Priority

1. **Data-accuracy fixes (Immediate)**:
   - ~~Fix `dumpclones()` to retrieve both `i` and `revcomp_encoded(i)` (Finding #1) and verify `names != NULL`.~~ *(Done)*
   - Fix `merge()` duplicate counter subtraction (Finding #2; `winlocs[rci] = NULL` done).
   - Append `newInterNode` in `connComp()`'s component-merge branch and write `component-N.txt` directly from `components[tmp]` instead of `system("...sort -u...")` (Findings #3 & #11).
   - Fix `end2clone()`/`isReverse()` so `-f`/`-r` does not strip `'F'`/`'R'` from arbitrary IDs, add `/1` & `/2` + space-delimited Illumina header support, and fix bounds checks (Finding #7).
2. **Crash & UB fixes (Short-term)**:
   - Reject all non-`ACGTacgt` characters in `getWindow()` and fix `win_end > glen` (Findings #4 & #8 — re-baselining test outputs accordingly).
   - Unify `readSingleFasta()` onto `readSeqRecord()`, replace fixed `SEQ_LENGTH` buffers with dynamic strings/`snprintf`, fix `trimwins()` `sprintf` UB, and fix `long` timing math (Findings #9, #10, #12).
3. **Architecture & Automation (Medium-term, aligned with `TODO.md`)**:
   - Encapsulate globals into a context `struct`, stream paired reads in $O(1)$ memory, standardize POSIX exit codes (`0` = success), and integrate component read extraction + `phrap`/`SPAdes` + `TRF` execution.
