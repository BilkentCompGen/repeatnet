#include "common.h"
#include "kmer.h"

#include <stdarg.h>
#include <string.h>
#include <strings.h>

void repeatnet_ctx_init(repeatnet_ctx_t *ctx) {
  memset(ctx, 0, sizeof(*ctx));
  ctx->ws = KMER_DEFAULT;
  repeatnet_config_init(&ctx->config);
}

void free_names_array(repeatnet_ctx_t *ctx) {
  int i;
  if (ctx->names != NULL) {
    for (i = 0; i < ctx->nseq; i++)
      free(ctx->names[i]);
    free(ctx->names);
    ctx->names = NULL;
  }
}

void free_seq_arrays(repeatnet_ctx_t *ctx) {
  int i;
  if (ctx->forwards != NULL) {
    for (i = 0; i < ctx->nseq; i++)
      free(ctx->forwards[i]);
    free(ctx->forwards);
    ctx->forwards = NULL;
  }
  if (ctx->reverses != NULL) {
    for (i = 0; i < ctx->nseq; i++)
      free(ctx->reverses[i]);
    free(ctx->reverses);
    ctx->reverses = NULL;
  }
}

void free_win_arrays(repeatnet_ctx_t *ctx) {
  kmer_table_free(&ctx->kmers);
}

void repeatnet_ctx_destroy(repeatnet_ctx_t *ctx) {
  free_seq_arrays(ctx);
  free_names_array(ctx);
  free_win_arrays(ctx);
  free(ctx->interactions);
  ctx->interactions = NULL;
  ctx->nseq = 0;
  repeatnet_config_free(&ctx->config);
}

char *fmt_path(const char *fmt, ...) {
  va_list ap, ap2;
  int n;
  char *buf;

  if (fmt == NULL)
    return NULL;
  va_start(ap, fmt);
  va_copy(ap2, ap);
  n = vsnprintf(NULL, 0, fmt, ap);
  va_end(ap);
  buf = (char *) malloc((size_t)n + 1);
  vsnprintf(buf, (size_t)n + 1, fmt, ap2);
  va_end(ap2);
  return buf;
}

long elapsed_usec(const struct timeval *start, const struct timeval *end) {
  return (long)(end->tv_sec - start->tv_sec) * 1000000L +
         (long)(end->tv_usec - start->tv_usec);
}

FILE *myfopen(const char *fname, const char *mode) {
  FILE *ret = fopen(fname, mode);
  if (ret == NULL) {
    fprintf(stderr, "File %s not found.\n", fname);
    exit(1);
  }
  return ret;
}

int parse_seq_mode(const char *s) {
  if (s == NULL || s[0] == 0)
    return -1;
  if (strcasecmp(s, "sanger") == 0)
    return MODE_SANGER;
  if (strcasecmp(s, "illumina") == 0)
    return MODE_ILLUMINA;
  if (strcasecmp(s, "hifi") == 0)
    return MODE_HIFI;
  if (strcasecmp(s, "ont") == 0)
    return MODE_ONT;
  if (strcasecmp(s, "pacbio-clr") == 0 || strcasecmp(s, "pacbio_clr") == 0)
    return MODE_PACBIO_CLR;
  return -1;
}

const char *seq_mode_name(int mode) {
  switch (mode) {
  case MODE_SANGER:     return "sanger";
  case MODE_ILLUMINA:   return "illumina";
  case MODE_HIFI:       return "hifi";
  case MODE_ONT:        return "ont";
  case MODE_PACBIO_CLR: return "pacbio-clr";
  default:              return "auto";
  }
}

int seq_mode_is_long_read(int mode) {
  return (mode == MODE_HIFI || mode == MODE_ONT || mode == MODE_PACBIO_CLR);
}

static void u64_set_rehash(u64_set_t *s, size_t new_cap) {
  uint64_t *old_keys = s->keys;
  size_t old_cap = s->cap;
  size_t i;

  s->keys = (uint64_t *) malloc(new_cap * sizeof(uint64_t));
  for (i = 0; i < new_cap; i++)
    s->keys[i] = KMER_EMPTY;
  s->cap = new_cap;

  for (i = 0; i < old_cap; i++) {
    uint64_t k = old_keys[i];
    if (k != KMER_EMPTY) {
      size_t mask = new_cap - 1;
      size_t pos = (size_t)splitmix64(k) & mask;
      while (s->keys[pos] != KMER_EMPTY)
        pos = (pos + 1) & mask;
      s->keys[pos] = k;
    }
  }
  free(old_keys);
}

void u64_set_init(u64_set_t *s, size_t initial_cap) {
  size_t cap = 64;
  size_t i;
  while (cap < initial_cap)
    cap <<= 1;
  s->keys = (uint64_t *) malloc(cap * sizeof(uint64_t));
  for (i = 0; i < cap; i++)
    s->keys[i] = KMER_EMPTY;
  s->nkeys = 0;
  s->cap = cap;
}

void u64_set_free(u64_set_t *s) {
  free(s->keys);
  s->keys = NULL;
  s->nkeys = 0;
  s->cap = 0;
}

int u64_set_insert(u64_set_t *s, uint64_t key) {
  size_t mask, pos;
  if (s->cap == 0)
    u64_set_init(s, 64);
  if ((s->nkeys + 1) * 2 > s->cap)
    u64_set_rehash(s, s->cap * 2);

  mask = s->cap - 1;
  pos = (size_t)splitmix64(key) & mask;
  while (s->keys[pos] != KMER_EMPTY) {
    if (s->keys[pos] == key)
      return 0;
    pos = (pos + 1) & mask;
  }
  s->keys[pos] = key;
  s->nkeys++;
  return 1;
}

int u64_set_contains(const u64_set_t *s, uint64_t key) {
  size_t mask, pos;
  if (s == NULL || s->cap == 0 || s->nkeys == 0)
    return 0;
  mask = s->cap - 1;
  pos = (size_t)splitmix64(key) & mask;
  while (s->keys[pos] != KMER_EMPTY) {
    if (s->keys[pos] == key)
      return 1;
    pos = (pos + 1) & mask;
  }
  return 0;
}
