#ifndef REPEATNET_KMER_H
#define REPEATNET_KMER_H

#include "common.h"
#include <sys/types.h>

typedef struct local_kmer_slot {
  uint64_t code;
  uint32_t gen;
  int32_t  state;
} local_kmer_slot_t;

typedef struct kmer_scratch {
  local_kmer_slot_t *slots;
  size_t             cap; /* power of 2 */
  uint32_t           gen;
} kmer_scratch_t;

int      base2bit(unsigned char ch);
uint64_t encode_kmer(const char *seq, int len);
uint64_t encode_window(const char *window);
void     decode_window(uint64_t code, int ws, char *window);
uint64_t revcomp_encoded(uint64_t code, int ws);
void     decode_wins(FILE *in, int ws, const char *fname);
int      parse_kmer_or_id_token(const char *tok, int ws_len, uint64_t *out_id);

void    kmer_table_init(kmer_table_t *t, size_t initial_entries);
void    kmer_table_free(kmer_table_t *t);
ssize_t kmer_table_find(const kmer_table_t *t, uint64_t code);
void    kmer_table_add_hit(kmer_table_t *t, uint64_t code, uint32_t read_id);
void    kmer_table_sort_by_code(kmer_table_t *t);
void    kmer_table_rebuild_index(kmer_table_t *t);

void kmer_scratch_init(kmer_scratch_t *scr);
void kmer_scratch_free(kmer_scratch_t *scr);
void index_paired_seqs(kmer_table_t *tab, kmer_scratch_t *scr, int ws,
                       const char *fwd, const char *rev_rc, uint32_t pair_id);
void index_long_seq(kmer_table_t *tab, kmer_scratch_t *scr, int ws,
                    const char *seq, uint32_t read_id);

void write_kindex_and_kmers(const kmer_table_t *t, int ws, const char *kindex_path,
                            const char *kmers_path);
void load_kindex(repeatnet_ctx_t *ctx, FILE *kindex);
void do_loaded(repeatnet_ctx_t *ctx, FILE *in, const char *fname);
void compactwins(repeatnet_ctx_t *ctx);
void trimwins(repeatnet_ctx_t *ctx, const char *fname, int hashtype,
              int has_hash_flag, const char *trimwinfile);

void usage_trim(void);
void usage_encode(void);
void usage_decode(void);
int  cmd_trim(repeatnet_ctx_t *ctx, int argc, char **argv);
int  cmd_encode(repeatnet_ctx_t *ctx, int argc, char **argv);
int  cmd_decode(repeatnet_ctx_t *ctx, int argc, char **argv);

#endif /* REPEATNET_KMER_H */
