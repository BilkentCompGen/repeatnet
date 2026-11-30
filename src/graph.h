#ifndef REPEATNET_GRAPH_H
#define REPEATNET_GRAPH_H

#include "common.h"

uint32_t compare_wloc_vec(const uint32_t *a, uint32_t na,
                          const uint32_t *b, uint32_t nb,
                          uint32_t min_needed);
void   compare(repeatnet_ctx_t *ctx, const char *fname, int hashtype,
               int has_hash_flag, float ecut, int ccut, int acut, int merge);
size_t loadMatrix(repeatnet_ctx_t *ctx, const char *fname, const char *fname2);
void   connComp(const repeatnet_ctx_t *ctx, size_t matrixcnt);
void   connCompPrefix(const repeatnet_ctx_t *ctx, size_t matrixcnt, const char *prefix);

void usage_makegraph(void);
void usage_components(void);
int  makegraph(repeatnet_ctx_t *ctx, int argc, char **argv);
int  components(repeatnet_ctx_t *ctx, int argc, char **argv);

#endif /* REPEATNET_GRAPH_H */
