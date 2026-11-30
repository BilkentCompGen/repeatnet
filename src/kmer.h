#ifndef REPEATNET_KMER_H
#define REPEATNET_KMER_H

#include <stdio.h>
#include "common.h"

unsigned int cindex(char ch);
char reverseindex(int code);
int encode_window(char *window);
int encode_window2(char *window);
void decode_window(int code, char *window);
int revcomp_encoded(unsigned int code);
void decode_wins(FILE *in, char *fname);
int parse_kmer_or_id_token(const char *tok, int ws_len, int max_win, int *out_id);

int getWindow(char *genome, int glen, char *window, int win_start);
void do_end(int index, int orient);
void insert_wloc(struct wpair **winloc, int index, int code, int mode);
void dumpwins(FILE *winlog, int index);
void loadwins(FILE *winlog);
void do_loaded(FILE *in, char *fname);

void compactwins(void);
void merge(int i, int rci);
struct wpair *copyWins(struct wpair *w);
void freewins(struct wpair *w);
void trimwins(char *fname, int hashtype, char *trimwinfile);
void dumpclones(char *fname);

void usage_trim(void);
void usage_encode(void);
void usage_decode(void);
int cmd_trim(int argc, char **argv);
int cmd_encode(int argc, char **argv);
int cmd_decode(int argc, char **argv);

#endif /* REPEATNET_KMER_H */
