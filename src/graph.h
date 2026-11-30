#ifndef REPEATNET_GRAPH_H
#define REPEATNET_GRAPH_H

#include "common.h"

uint32_t compare_wloc_vec(const uint32_t *a, uint32_t na,
                          const uint32_t *b, uint32_t nb,
                          uint32_t min_needed);
void   compare(const char *fname, int hashtype, int has_hash_flag,
               float ecut, int ccut, int acut, int merge);
size_t loadMatrix(const char *fname, const char *fname2);
void   connComp(size_t matrixcnt);
void   connCompPrefix(size_t matrixcnt, const char *prefix);

void usage_makegraph(void);
void usage_components(void);
int  makegraph(int argc, char **argv);
int  components(int argc, char **argv);

#endif /* REPEATNET_GRAPH_H */
