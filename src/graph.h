#ifndef REPEATNET_GRAPH_H
#define REPEATNET_GRAPH_H

#include "common.h"

void compare_wloc(struct wpair *wloc1, struct wpair *wloc2, int *eboth);
void compare(char *fname, int hashtype, float ecut, int ccut, int acut, int merge);
int loadMatrix(char *fname, char *fname2);
void connComp(int matrixcnt, int wincnt);
void connCompPrefix(int matrixcnt, int wincnt, const char *prefix);

void usage_makegraph(void);
void usage_components(void);
int makegraph(int argc, char **argv);
int components(int argc, char **argv);

#endif /* REPEATNET_GRAPH_H */
