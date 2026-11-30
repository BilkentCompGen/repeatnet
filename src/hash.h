#ifndef REPEATNET_HASH_H
#define REPEATNET_HASH_H

#include "common.h"
#include <zlib.h>

int hash(repeatnet_ctx_t *ctx, const char *this_name, int table_size, int type);
unsigned long dek_str_hash(const char *s);
int hashTest(repeatnet_ctx_t *ctx, gzFile fastaFile, int hashtype);

#endif /* REPEATNET_HASH_H */
