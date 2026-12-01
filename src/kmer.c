#include "kmer.h"

#include <ctype.h>
#include <getopt.h>
#include <limits.h>
#include <string.h>

static const char BIT2BASE[4] = {'A', 'C', 'G', 'T'};

int base2bit(unsigned char ch) {
  switch (ch) {
  case 'A': case 'a': return 0;
  case 'C': case 'c': return 1;
  case 'G': case 'g': return 2;
  case 'T': case 't': return 3;
  default:            return -1;
  }
}

uint64_t encode_kmer(const char *seq, int len) {
  uint64_t code = 0;
  int i;
  for (i = 0; i < len; i++) {
    int b = base2bit((unsigned char)seq[i]);
    code = (code << 2) | (uint64_t)(b & 3);
  }
  return code;
}

uint64_t encode_window(const char *window) {
  return encode_kmer(window, (int)strlen(window));
}

void decode_window(uint64_t code, int ws, char *window) {
  int i;
  for (i = 0; i < ws; i++) {
    int shift = 2 * (ws - 1 - i);
    window[i] = BIT2BASE[(code >> shift) & 3ULL];
  }
  window[ws] = 0;
}

/* Branchless 64-bit 2-bit-crumb complement + reversal for 1 <= ws <= 31 */
uint64_t revcomp_encoded(uint64_t code, int ws) {
  uint64_t x = ~code;
  x = ((x & 0x3333333333333333ULL) << 2)  | ((x >> 2)  & 0x3333333333333333ULL);
  x = ((x & 0x0F0F0F0F0F0F0F0FULL) << 4)  | ((x >> 4)  & 0x0F0F0F0F0F0F0F0FULL);
  x = ((x & 0x00FF00FF00FF00FFULL) << 8)  | ((x >> 8)  & 0x00FF00FF00FF00FFULL);
  x = ((x & 0x0000FFFF0000FFFFULL) << 16) | ((x >> 16) & 0x0000FFFF0000FFFFULL);
  x = (x << 32) | (x >> 32);
  return x >> (64 - 2 * ws);
}

void decode_wins(FILE *in, int ws, const char *fname) {
  uint64_t id;
  uint64_t max_code = 1ULL << (2 * ws);
  char decoded[KMER_MAX + 4];
  FILE *out;
  char *name;

  name = fmt_path("%s.decoded", fname);
  out = myfopen(name, "w");
  free(name);

  while (fscanf(in, "%" SCNu64, &id) == 1) {
    if (id >= max_code)
      continue;
    decode_window(id, ws, decoded);
    fprintf(out, ">%" PRIu64 "\n%s\n", id, decoded);
  }
  fclose(out);
}

int parse_kmer_or_id_token(const char *tok, int ws_len, uint64_t *out_id) {
  int i;
  uint64_t max_code;

  if (tok[0] == 0 || tok[0] == '>' || tok[0] == '#')
    return 0;
  max_code = 1ULL << (2 * ws_len);

  if (isdigit((unsigned char)tok[0])) {
    char *endp = NULL;
    unsigned long long v = strtoull(tok, &endp, 10);
    if (endp != tok && *endp == 0 && (uint64_t)v < max_code) {
      *out_id = (uint64_t)v;
      return 1;
    }
    return 0;
  }
  if ((int)strlen(tok) == ws_len) {
    for (i = 0; i < ws_len; i++) {
      if (base2bit((unsigned char)tok[i]) < 0)
        return 0;
    }
    *out_id = encode_kmer(tok, ws_len);
    return 1;
  }
  return 0;
}

/* ---------------- Sparse 64-bit k-mer table ---------------- */

void kmer_table_init(kmer_table_t *t, size_t initial_entries) {
  size_t ecap = 1024;
  size_t bcap = 2048;
  while (ecap < initial_entries)
    ecap <<= 1;
  while (bcap < ecap * 2)
    bcap <<= 1;

  t->entries = (kmer_entry_t *) malloc(ecap * sizeof(kmer_entry_t));
  t->nentries = 0;
  t->ecap = ecap;
  t->buckets = (size_t *) calloc(bcap, sizeof(size_t));
  t->nbuckets = bcap;
}

void kmer_table_free(kmer_table_t *t) {
  size_t i;
  if (t->entries != NULL) {
    for (i = 0; i < t->nentries; i++)
      free(t->entries[i].ids);
    free(t->entries);
    t->entries = NULL;
  }
  free(t->buckets);
  t->buckets = NULL;
  t->nentries = 0;
  t->ecap = 0;
  t->nbuckets = 0;
}

void kmer_table_rebuild_index(kmer_table_t *t) {
  size_t bcap = 2048;
  size_t mask, i;

  while (bcap < (t->nentries + 1) * 2)
    bcap <<= 1;

  free(t->buckets);
  t->buckets = (size_t *) calloc(bcap, sizeof(size_t));
  t->nbuckets = bcap;
  mask = bcap - 1;

  for (i = 0; i < t->nentries; i++) {
    size_t pos = (size_t)splitmix64(t->entries[i].code) & mask;
    while (t->buckets[pos] != 0)
      pos = (pos + 1) & mask;
    t->buckets[pos] = i + 1;
  }
}

ssize_t kmer_table_find(const kmer_table_t *t, uint64_t code) {
  size_t mask, pos;
  if (t->nbuckets == 0 || t->nentries == 0)
    return -1;
  mask = t->nbuckets - 1;
  pos = (size_t)splitmix64(code) & mask;
  while (t->buckets[pos] != 0) {
    size_t idx = t->buckets[pos] - 1;
    if (t->entries[idx].code == code)
      return (ssize_t)idx;
    pos = (pos + 1) & mask;
  }
  return -1;
}

void kmer_table_add_hit(kmer_table_t *t, uint64_t code, uint32_t read_id) {
  size_t mask, pos, idx;
  kmer_entry_t *e;

  if (t->nbuckets == 0)
    kmer_table_init(t, 1024);

  if ((t->nentries + 1) * 2 > t->nbuckets)
    kmer_table_rebuild_index(t);

  mask = t->nbuckets - 1;
  pos = (size_t)splitmix64(code) & mask;
  while (t->buckets[pos] != 0) {
    size_t cur = t->buckets[pos] - 1;
    if (t->entries[cur].code == code) {
      e = &t->entries[cur];
      if (e->cnt > 0 && e->ids[e->cnt - 1] == read_id)
        return;
      if (e->cnt >= e->cap) {
        e->cap = e->cap ? e->cap * 2 : 4;
        e->ids = (uint32_t *) realloc(e->ids, (size_t)e->cap * sizeof(uint32_t));
      }
      e->ids[e->cnt++] = read_id;
      return;
    }
    pos = (pos + 1) & mask;
  }

  /* Insert new active k-mer */
  if (t->nentries >= t->ecap) {
    t->ecap *= 2;
    t->entries = (kmer_entry_t *) realloc(t->entries, t->ecap * sizeof(kmer_entry_t));
  }
  idx = t->nentries++;
  e = &t->entries[idx];
  e->code = code;
  e->cap = 4;
  e->cnt = 1;
  e->ids = (uint32_t *) malloc(4 * sizeof(uint32_t));
  e->ids[0] = read_id;
  t->buckets[pos] = idx + 1;
}

static int cmp_kmer_entry_code(const void *a, const void *b) {
  uint64_t ca = ((const kmer_entry_t *)a)->code;
  uint64_t cb = ((const kmer_entry_t *)b)->code;
  return (ca > cb) - (ca < cb);
}

void kmer_table_sort_by_code(kmer_table_t *t) {
  if (t->nentries > 1)
    qsort(t->entries, t->nentries, sizeof(kmer_entry_t), cmp_kmer_entry_code);
  kmer_table_rebuild_index(t);
}

/* ---------------- Per-read scratch hash map ---------------- */

void kmer_scratch_init(kmer_scratch_t *scr) {
  scr->cap = 1024;
  scr->slots = (local_kmer_slot_t *) calloc(scr->cap, sizeof(local_kmer_slot_t));
  scr->gen = 0;
}

void kmer_scratch_free(kmer_scratch_t *scr) {
  free(scr->slots);
  scr->slots = NULL;
  scr->cap = 0;
  scr->gen = 0;
}

static void kmer_scratch_next_read(kmer_scratch_t *scr, size_t max_windows) {
  size_t need = 1024;
  while (need < max_windows * 4)
    need <<= 1;

  if (need > scr->cap) {
    free(scr->slots);
    scr->cap = need;
    scr->slots = (local_kmer_slot_t *) calloc(scr->cap, sizeof(local_kmer_slot_t));
    scr->gen = 1;
    return;
  }

  scr->gen++;
  if (scr->gen == 0) {
    memset(scr->slots, 0, scr->cap * sizeof(local_kmer_slot_t));
    scr->gen = 1;
  }
}

void index_paired_seqs(kmer_table_t *tab, kmer_scratch_t *scr, int ws,
                       const char *fwd, const char *rev_rc, uint32_t pair_id) {
  size_t flen = strlen(fwd);
  size_t rlen = strlen(rev_rc);
  uint64_t kmer_mask = (1ULL << (2 * ws)) - 1ULL;
  size_t tbl_mask;
  uint32_t gen;
  uint64_t code;
  int run;
  size_t p;

  if (flen < (size_t)ws || rlen < (size_t)ws)
    return;

  kmer_scratch_next_read(scr, flen - (size_t)ws + 1);
  tbl_mask = scr->cap - 1;
  gen = scr->gen;

  /* Pass 1: record distinct k-mers present on the forward read */
  code = 0;
  run = 0;
  for (p = 0; p < flen; p++) {
    int b = base2bit((unsigned char)fwd[p]);
    if (b < 0) {
      run = 0;
      code = 0;
      continue;
    }
    code = ((code << 2) | (uint64_t)b) & kmer_mask;
    if (++run >= ws) {
      size_t slot = (size_t)splitmix64(code) & tbl_mask;
      while (scr->slots[slot].gen == gen && scr->slots[slot].code != code)
        slot = (slot + 1) & tbl_mask;
      if (scr->slots[slot].gen != gen) {
        scr->slots[slot].code = code;
        scr->slots[slot].gen = gen;
        scr->slots[slot].state = 0;
      }
    }
  }

  /* Pass 2: check reverse-complemented mate; emit each shared k-mer once */
  code = 0;
  run = 0;
  for (p = 0; p < rlen; p++) {
    int b = base2bit((unsigned char)rev_rc[p]);
    if (b < 0) {
      run = 0;
      code = 0;
      continue;
    }
    code = ((code << 2) | (uint64_t)b) & kmer_mask;
    if (++run >= ws) {
      size_t slot = (size_t)splitmix64(code) & tbl_mask;
      while (scr->slots[slot].gen == gen) {
        if (scr->slots[slot].code == code) {
          if (scr->slots[slot].state == 0) {
            scr->slots[slot].state = 1;
            kmer_table_add_hit(tab, code, pair_id);
          }
          break;
        }
        slot = (slot + 1) & tbl_mask;
      }
    }
  }
}

void index_long_seq(kmer_table_t *tab, kmer_scratch_t *scr, int ws,
                    const char *seq, uint32_t read_id) {
  size_t slen = strlen(seq);
  uint64_t kmer_mask = (1ULL << (2 * ws)) - 1ULL;
  size_t tbl_mask;
  uint32_t gen;
  uint64_t code = 0;
  int run = 0;
  size_t p;

  /* Require >= 2 non-overlapping occurrences, so length must be >= 2 * ws */
  if (slen < (size_t)(2 * ws))
    return;

  kmer_scratch_next_read(scr, slen - (size_t)ws + 1);
  tbl_mask = scr->cap - 1;
  gen = scr->gen;

  for (p = 0; p < slen; p++) {
    int b = base2bit((unsigned char)seq[p]);
    if (b < 0) {
      run = 0;
      code = 0;
      continue;
    }
    code = ((code << 2) | (uint64_t)b) & kmer_mask;
    if (++run >= ws) {
      int32_t win_start = (int32_t)(p - (size_t)ws + 1);
      size_t slot = (size_t)splitmix64(code) & tbl_mask;
      while (scr->slots[slot].gen == gen && scr->slots[slot].code != code)
        slot = (slot + 1) & tbl_mask;

      if (scr->slots[slot].gen != gen) {
        scr->slots[slot].code = code;
        scr->slots[slot].gen = gen;
        scr->slots[slot].state = win_start;
      } else if (scr->slots[slot].state != INT32_MAX &&
                 (win_start - scr->slots[slot].state) >= ws) {
        scr->slots[slot].state = INT32_MAX;
        kmer_table_add_hit(tab, code, read_id);
      }
    }
  }
}

/* ---------------- .kindex I/O & Merging ---------------- */

void write_kindex_and_kmers(const kmer_table_t *t, int ws, const char *kindex_path,
                            const char *kmers_path) {
  FILE *kindex = myfopen(kindex_path, "w");
  FILE *kmers_fp = myfopen(kmers_path, "w");
  size_t i;

  fprintf(kindex, "%d\n", ws);
  for (i = 0; i < t->nentries; i++) {
    const kmer_entry_t *e = &t->entries[i];
    if (e->cnt == 0 || e->ids == NULL)
      continue;
    fwrite(&e->code, sizeof(uint64_t), 1, kindex);
    fwrite(&e->cnt, sizeof(uint32_t), 1, kindex);
    fwrite(e->ids, sizeof(uint32_t), e->cnt, kindex);
    fprintf(kmers_fp, "%" PRIu64 "\t%" PRIu32 "\n", e->code, e->cnt);
  }

  fclose(kindex);
  fclose(kmers_fp);
}

void load_kindex(repeatnet_ctx_t *ctx, FILE *kindex) {
  char ch;
  uint64_t max_code;

  kmer_table_free(&ctx->kmers);

  if (fscanf(kindex, "%d", &ctx->ws) != 1 ||
      ctx->ws < KMER_MIN || ctx->ws > KMER_MAX ||
      fscanf(kindex, "%c", &ch) != 1) {
    fprintf(stderr, "Error: malformed .kindex header (expected k in %d..%d).\n",
            KMER_MIN, KMER_MAX);
    exit(1);
  }

  max_code = 1ULL << (2 * ctx->ws);
  kmer_table_init(&ctx->kmers, 4096);

  while (!feof(kindex)) {
    uint64_t code;
    uint32_t cnt;
    kmer_entry_t *e;

    if (fread(&code, sizeof(uint64_t), 1, kindex) != 1)
      break;
    if (fread(&cnt, sizeof(uint32_t), 1, kindex) != 1 || code >= max_code) {
      fprintf(stderr, "Error: malformed .kindex record.\n");
      exit(1);
    }

    if (ctx->kmers.nentries >= ctx->kmers.ecap) {
      ctx->kmers.ecap *= 2;
      ctx->kmers.entries = (kmer_entry_t *) realloc(
          ctx->kmers.entries, ctx->kmers.ecap * sizeof(kmer_entry_t));
    }
    e = &ctx->kmers.entries[ctx->kmers.nentries++];
    e->code = code;
    e->cnt = cnt;
    e->cap = cnt ? cnt : 1;
    e->ids = (uint32_t *) malloc((size_t)e->cap * sizeof(uint32_t));

    if (cnt > 0 && fread(e->ids, sizeof(uint32_t), cnt, kindex) != cnt) {
      fprintf(stderr, "Error: truncated .kindex record.\n");
      exit(1);
    }

    /* Ensure ascending sort order of read/clone IDs */
    if (cnt >= 2 && e->ids[0] > e->ids[cnt - 1]) {
      uint32_t lo = 0, hi = cnt - 1;
      while (lo < hi) {
        uint32_t tmp = e->ids[lo];
        e->ids[lo] = e->ids[hi];
        e->ids[hi] = tmp;
        lo++;
        hi--;
      }
    }
  }

  kmer_table_sort_by_code(&ctx->kmers);
  printf("read WS %d\tactive k-mers %zu\n", ctx->ws, ctx->kmers.nentries);
}

static int cmp_u32(const void *a, const void *b) {
  uint32_t va = *(const uint32_t *)a;
  uint32_t vb = *(const uint32_t *)b;
  return (va > vb) - (va < vb);
}

void do_loaded(repeatnet_ctx_t *ctx, FILE *in, const char *fname) {
  FILE *histogram;
  char *fname2;
  uint32_t *counts = NULL;
  size_t n = 0, i;

  fprintf(stdout, "Loading kindex...");
  fflush(stdout);

  load_kindex(ctx, in);

  fname2 = fmt_path("%s.histogram", fname);
  histogram = myfopen(fname2, "w");
  free(fname2);

  if (ctx->kmers.nentries > 0) {
    counts = (uint32_t *) malloc(ctx->kmers.nentries * sizeof(uint32_t));
    for (i = 0; i < ctx->kmers.nentries; i++) {
      if (ctx->kmers.entries[i].cnt > 0)
        counts[n++] = ctx->kmers.entries[i].cnt;
    }
    qsort(counts, n, sizeof(uint32_t), cmp_u32);
    i = 0;
    while (i < n) {
      size_t j = i + 1;
      while (j < n && counts[j] == counts[i])
        j++;
      fprintf(histogram, "%" PRIu32 "\t%zu\n", counts[i], j - i);
      i = j;
    }
    free(counts);
  }

  fclose(histogram);
  fprintf(stdout, "\nWindows loaded.\n");
}

static void merge_entries(kmer_entry_t *dst, kmer_entry_t *src) {
  const uint32_t *a = dst->ids;
  const uint32_t *b = src->ids;
  uint32_t na = dst->cnt;
  uint32_t nb = src->cnt;
  uint32_t *merged = (uint32_t *) malloc(((size_t)na + (size_t)nb) * sizeof(uint32_t));
  uint32_t ia = 0, ib = 0, out = 0;

  while (ia < na && ib < nb) {
    if (a[ia] < b[ib]) {
      merged[out++] = a[ia++];
    } else if (b[ib] < a[ia]) {
      merged[out++] = b[ib++];
    } else {
      merged[out++] = a[ia];
      ia++;
      ib++;
    }
  }
  while (ia < na)
    merged[out++] = a[ia++];
  while (ib < nb)
    merged[out++] = b[ib++];

  free(dst->ids);
  free(src->ids);
  dst->ids = merged;
  dst->cnt = out;
  dst->cap = na + nb;
  src->ids = NULL;
  src->cnt = 0;
  src->cap = 0;
}

void compactwins(repeatnet_ctx_t *ctx) {
  size_t i;

  fprintf(stdout, "Merging...");
  for (i = 0; i < ctx->kmers.nentries; i++) {
    kmer_entry_t *e = &ctx->kmers.entries[i];
    uint64_t rccode;
    ssize_t rc_idx;

    if (e->cnt == 0)
      continue;
    rccode = revcomp_encoded(e->code, ctx->ws);
    if (rccode <= e->code)
      continue;
    rc_idx = kmer_table_find(&ctx->kmers, rccode);
    if (rc_idx < 0 || ctx->kmers.entries[rc_idx].cnt == 0)
      continue;
    merge_entries(e, &ctx->kmers.entries[rc_idx]);
  }
  fprintf(stdout, "\nMerged.\n");
}

static void build_trim_set(const char *trimwinfile, int ws_len, u64_set_t *drop) {
  FILE *tf = myfopen(trimwinfile, "r");
  char tok[256];

  u64_set_init(drop, 256);
  while (fscanf(tf, "%255s", tok) == 1) {
    uint64_t vid;
    if (tok[0] == '>') {
      int c;
      while ((c = fgetc(tf)) != EOF && c != '\n')
        ;
      continue;
    }
    if (parse_kmer_or_id_token(tok, ws_len, &vid)) {
      u64_set_insert(drop, vid);
      u64_set_insert(drop, revcomp_encoded(vid, ws_len));
    }
  }
  fclose(tf);
}

static void derive_trimmed_paths(const char *kindexfile, const char *trimwinfile,
                                 int hashtype, int has_hash_flag,
                                 char **out_kindex, char **out_kmers) {
  size_t flen = strlen(kindexfile);
  size_t plen = (flen >= 7 && strcmp(kindexfile + flen - 7, ".kindex") == 0)
                    ? (flen - 7)
                    : flen;
  const char *base_trim = strrchr(trimwinfile, '/');
  base_trim = base_trim ? (base_trim + 1) : trimwinfile;

  *out_kindex = fmt_path("%.*s-%s.kindex", (int)plen, kindexfile, base_trim);
  if (has_hash_flag)
    *out_kmers = fmt_path("%.*s-%s.h%d.kmers", (int)plen, kindexfile, base_trim, hashtype);
  else
    *out_kmers = fmt_path("%.*s-%s.kmers", (int)plen, kindexfile, base_trim);
}

void trimwins(repeatnet_ctx_t *ctx, const char *fname, int hashtype,
              int has_hash_flag, const char *trimwinfile) {
  u64_set_t drop;
  char *outname = NULL, *kmersname = NULL;
  FILE *kindex, *kmers_fp;
  size_t i;

  printf("Trimming...\n");
  if (trimwinfile == NULL || trimwinfile[0] == 0) {
    fprintf(stderr, "Error: --trim requires a vertex ID or k-mer file.\n");
    repeatnet_ctx_destroy(ctx);
    exit(1);
  }

  build_trim_set(trimwinfile, ctx->ws, &drop);
  derive_trimmed_paths(fname, trimwinfile, hashtype, has_hash_flag, &outname, &kmersname);

  kindex = myfopen(outname, "w");
  kmers_fp = myfopen(kmersname, "w");
  free(outname);
  free(kmersname);

  fprintf(kindex, "%d\n", ctx->ws);
  for (i = 0; i < ctx->kmers.nentries; i++) {
    const kmer_entry_t *e = &ctx->kmers.entries[i];
    if (e->cnt == 0 || e->ids == NULL)
      continue;
    if (u64_set_contains(&drop, e->code))
      continue;
    fwrite(&e->code, sizeof(uint64_t), 1, kindex);
    fwrite(&e->cnt, sizeof(uint32_t), 1, kindex);
    fwrite(e->ids, sizeof(uint32_t), e->cnt, kindex);
    fprintf(kmers_fp, "%" PRIu64 "\t%" PRIu32 "\n", e->code, e->cnt);
  }

  fclose(kindex);
  fclose(kmers_fp);
  u64_set_free(&drop);
}

/* ---------------- Utility CLI subcommands ---------------- */

void usage_trim(void) {
  fprintf(stderr,
"Usage:   repeatnet trim -x <file.kindex> -k <ids_or_kmers.txt> [-H N]\n"
"\n"
"Write a trimmed .kindex and .kmers with the vertex IDs (or k-mers) in\n"
"<ids_or_kmers.txt> and their reverse complements removed.\n"
"\n"
"Options:\n"
"  -x, --kindex FILE      input .kindex file\n"
"  -k, --kmers FILE       file of vertex IDs or k-mer strings to remove\n"
"  -H, --hash N           optional hash tag for output .kmers filename\n"
"  -h, --help             show this help message\n");
}

void usage_encode(void) {
  fprintf(stderr,
"Usage:   repeatnet encode [-k INT] <k-mer>\n"
"\n"
"Print the 64-bit 2-bit-packed integer vertex ID for a k-mer (1 <= k <= 31).\n"
"\n"
"Options:\n"
"  -k, --kmer INT         validate that <k-mer> has exact length INT\n"
"  -h, --help             show this help message\n");
}

void usage_decode(void) {
  fprintf(stderr,
"Usage:   repeatnet decode [-k INT] <ids_file>\n"
"\n"
"Decode 64-bit integer vertex IDs in <ids_file> to FASTA (<ids_file>.decoded).\n"
"\n"
"Options:\n"
"  -k, --kmer INT         k-mer length used to encode IDs (default: 12; 1..31)\n"
"  -h, --help             show this help message\n");
}

int cmd_trim(repeatnet_ctx_t *ctx, int argc, char **argv) {
  char *winfile = NULL;
  char *kmerfile = NULL;
  int hashtype = 11;
  int has_hash_flag = 0;
  FILE *winfp, *winout, *kmersout;
  char *outname = NULL, *kmersname = NULL;
  u64_set_t drop;
  char ch;
  uint64_t max_code;
  uint32_t *buf = NULL;
  uint32_t buf_cap = 0;

  static const struct option long_opts[] = {
    {"kindex",  required_argument, 0, 'x'},
    {"winlog",  required_argument, 0, 'x'},
    {"loadwin", required_argument, 0, 'x'},
    {"kmers",   required_argument, 0, 'k'},
    {"trim",    required_argument, 0, 'k'},
    {"hash",    required_argument, 0, 'H'},
    {"help",    no_argument,       0, 'h'},
    {0, 0, 0, 0}
  };

  optind = 1;
  int opt;
  while ((opt = getopt_long(argc, argv, "x:w:k:H:h", long_opts, NULL)) != -1) {
    switch (opt) {
    case 'x':
    case 'w': winfile = optarg; break;
    case 'k': kmerfile = optarg; break;
    case 'H': hashtype = atoi(optarg); has_hash_flag = 1; break;
    case 'h': usage_trim(); return 0;
    default:  usage_trim(); return 1;
    }
  }
  if (winfile == NULL && optind < argc)
    winfile = argv[optind++];
  if (kmerfile == NULL && optind < argc)
    kmerfile = argv[optind++];

  if (winfile == NULL || kmerfile == NULL) {
    usage_trim();
    return 1;
  }

  winfp = myfopen(winfile, "r");
  if (fscanf(winfp, "%d", &ctx->ws) != 1 ||
      ctx->ws < KMER_MIN || ctx->ws > KMER_MAX ||
      fscanf(winfp, "%c", &ch) != 1) {
    fprintf(stderr, "Error: malformed .kindex header in %s\n", winfile);
    fclose(winfp);
    return 1;
  }
  max_code = 1ULL << (2 * ctx->ws);

  build_trim_set(kmerfile, ctx->ws, &drop);
  derive_trimmed_paths(winfile, kmerfile, hashtype, has_hash_flag, &outname, &kmersname);

  winout = myfopen(outname, "w");
  kmersout = myfopen(kmersname, "w");
  free(outname);
  free(kmersname);

  fprintf(winout, "%d\n", ctx->ws);
  while (!feof(winfp)) {
    uint64_t code;
    uint32_t cnt;
    if (fread(&code, sizeof(uint64_t), 1, winfp) != 1)
      break;
    if (fread(&cnt, sizeof(uint32_t), 1, winfp) != 1 || code >= max_code) {
      fprintf(stderr, "Error: malformed .kindex record in %s\n", winfile);
      fclose(winfp);
      fclose(winout);
      fclose(kmersout);
      free(buf);
      u64_set_free(&drop);
      return 1;
    }
    if (u64_set_contains(&drop, code)) {
      if (fseek(winfp, (long)cnt * (long)sizeof(uint32_t), SEEK_CUR) != 0) {
        uint32_t dummy, m;
        for (m = 0; m < cnt; m++)
          if (fread(&dummy, sizeof(uint32_t), 1, winfp) != 1)
            break;
      }
    } else {
      if (cnt > buf_cap) {
        buf_cap = cnt;
        buf = (uint32_t *) realloc(buf, (size_t)buf_cap * sizeof(uint32_t));
      }
      if (cnt > 0 && fread(buf, sizeof(uint32_t), cnt, winfp) != cnt) {
        fprintf(stderr, "Error: truncated .kindex record in %s\n", winfile);
        fclose(winfp);
        fclose(winout);
        fclose(kmersout);
        free(buf);
        u64_set_free(&drop);
        return 1;
      }
      fwrite(&code, sizeof(uint64_t), 1, winout);
      fwrite(&cnt, sizeof(uint32_t), 1, winout);
      if (cnt > 0)
        fwrite(buf, sizeof(uint32_t), cnt, winout);
      fprintf(kmersout, "%" PRIu64 "\t%" PRIu32 "\n", code, cnt);
    }
  }

  free(buf);
  u64_set_free(&drop);
  fclose(winfp);
  fclose(winout);
  fclose(kmersout);
  return 0;
}

int cmd_encode(repeatnet_ctx_t *ctx, int argc, char **argv) {
  int expected_k = 0;
  int opt, i, len;
  const char *kmer;

  static const struct option long_opts[] = {
    {"kmer", required_argument, 0, 'k'},
    {"help", no_argument,       0, 'h'},
    {0, 0, 0, 0}
  };

  optind = 1;
  while ((opt = getopt_long(argc, argv, "k:h", long_opts, NULL)) != -1) {
    switch (opt) {
    case 'k':
      expected_k = atoi(optarg);
      if (expected_k < KMER_MIN || expected_k > KMER_MAX) {
        fprintf(stderr, "Error: -k/--kmer must be between %d and %d.\n",
                KMER_MIN, KMER_MAX);
        return 1;
      }
      break;
    case 'h': usage_encode(); return 0;
    default:  usage_encode(); return 1;
    }
  }

  if (optind >= argc) {
    usage_encode();
    return 1;
  }

  kmer = argv[optind];
  len = (int)strlen(kmer);
  if (expected_k > 0 && len != expected_k) {
    fprintf(stderr, "Invalid length %d for '%s' (expected %d bp).\n",
            len, kmer, expected_k);
    return 1;
  }
  if (len < KMER_MIN || len > KMER_MAX) {
    fprintf(stderr, "Invalid length %d for '%s' (expected %d..%d bp).\n",
            len, kmer, KMER_MIN, KMER_MAX);
    return 1;
  }
  for (i = 0; i < len; i++) {
    if (base2bit((unsigned char)kmer[i]) < 0) {
      fprintf(stderr, "Invalid base '%c' in '%s' (expected A/C/G/T).\n",
              kmer[i], kmer);
      return 1;
    }
  }

  ctx->ws = len;
  printf("%" PRIu64 "\n", encode_kmer(kmer, len));
  return 0;
}

int cmd_decode(repeatnet_ctx_t *ctx, int argc, char **argv) {
  int opt;
  FILE *in;

  static const struct option long_opts[] = {
    {"kmer", required_argument, 0, 'k'},
    {"help", no_argument,       0, 'h'},
    {0, 0, 0, 0}
  };

  ctx->ws = KMER_DEFAULT;
  optind = 1;
  while ((opt = getopt_long(argc, argv, "k:h", long_opts, NULL)) != -1) {
    switch (opt) {
    case 'k':
      ctx->ws = atoi(optarg);
      if (ctx->ws < KMER_MIN || ctx->ws > KMER_MAX) {
        fprintf(stderr, "Error: -k/--kmer must be between %d and %d.\n",
                KMER_MIN, KMER_MAX);
        return 1;
      }
      break;
    case 'h': usage_decode(); return 0;
    default:  usage_decode(); return 1;
    }
  }

  if (optind >= argc) {
    usage_decode();
    return 1;
  }

  in = myfopen(argv[optind], "r");
  decode_wins(in, ctx->ws, argv[optind]);
  fclose(in);
  return 0;
}
