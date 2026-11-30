#ifndef REPEATNET_READSEQ_H
#define REPEATNET_READSEQ_H

#include <stdio.h>

int detectFormat(FILE *f);
int readSeqRecord(FILE *f, int format, char **name_out, char **seq_out);
int readSeqRecordEx(FILE *f, int format, char **name_out, char **seq_out, char **qual_out);
int readSingleFasta(FILE *fastaFile, int hashtype);
int readInterleavedFastq(FILE *f, int hashtype);
int readPaired(FILE *fwd, FILE *rev);

void parse_clone_name(char *clone, const char *end, int sanger_digit_fallback);
void end2clone(char *clone, char *end);
int  isReverse(char *name);
void rcomp(char *window, char *rcomp_out);
void loadNames(char *fname);

void usage_loadseq(void);
void usage_fetchseq(void);
int  loadseq(int argc, char **argv);
int  fetchseq(int argc, char **argv);

#endif /* REPEATNET_READSEQ_H */
