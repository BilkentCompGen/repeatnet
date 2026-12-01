#ifndef REPEATNET_COMMON_H
#define REPEATNET_COMMON_H

#include "config.h"

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/time.h>

#define FASTA_FMT 0
#define FASTQ_FMT 1

#define FORWARD 0
#define REVERSE 1

#define KMER_MIN 1
#define KMER_MAX 31
#define KMER_DEFAULT 12
#define KMER_EMPTY UINT64_MAX

#define PROGRESS_STEP 10000

typedef enum seq_mode {
  MODE_AUTO = 0,
  MODE_SANGER = 1,
  MODE_ILLUMINA = 2,
  MODE_HIFI = 3,
  MODE_ONT = 4,
  MODE_PACBIO_CLR = 5
} seq_mode_t;

typedef struct imatrix {
  uint64_t i;
  uint64_t j;
  uint32_t eweight;
} _imatrix;

typedef struct kmer_entry {
  uint64_t  code;
  uint32_t *ids;
  uint32_t  cnt;
  uint32_t  cap;
} kmer_entry_t;

typedef struct kmer_table {
  kmer_entry_t *entries;
  size_t        nentries;
  size_t        ecap;
  size_t       *buckets;  /* stores (entry_index + 1); 0 = empty */
  size_t        nbuckets; /* power of 2 */
} kmer_table_t;

typedef struct u64_set {
  uint64_t *keys; /* KMER_EMPTY = empty slot */
  size_t    nkeys;
  size_t    cap;  /* power of 2 */
} u64_set_t;

/* Explicit execution context holding all pipeline state (zero file-scope globals) */
typedef struct repeatnet_ctx {
  char          **names;
  char          **forwards;
  char          **reverses;
  int             nseq;
  int             ws;
  kmer_table_t    kmers;
  int             collisions;
  struct imatrix    *interactions;
  int                edgehist;
  repeatnet_config_t config;
} repeatnet_ctx_t;

void repeatnet_ctx_init(repeatnet_ctx_t *ctx);
void repeatnet_ctx_destroy(repeatnet_ctx_t *ctx);
void free_names_array(repeatnet_ctx_t *ctx);
void free_seq_arrays(repeatnet_ctx_t *ctx);
void free_win_arrays(repeatnet_ctx_t *ctx);

#ifdef __GNUC__
__attribute__((format(printf, 1, 2)))
#endif
char *fmt_path(const char *fmt, ...);

long elapsed_usec(const struct timeval *start, const struct timeval *end);
FILE *myfopen(const char *fname, const char *mode);

int parse_seq_mode(const char *s);
const char *seq_mode_name(int mode);
int seq_mode_is_long_read(int mode);

static inline uint64_t splitmix64(uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

void u64_set_init(u64_set_t *s, size_t initial_cap);
void u64_set_free(u64_set_t *s);
int  u64_set_insert(u64_set_t *s, uint64_t key);
int  u64_set_contains(const u64_set_t *s, uint64_t key);

#endif /* REPEATNET_COMMON_H */
