#ifndef REPEATNET_READSEQ_H
#define REPEATNET_READSEQ_H

#include "common.h"
#include <stdio.h>
#include <zlib.h>

int    isGzipFile(const char *fname);
gzFile mygzopen(const char *fname);
void   mygzclose(gzFile f);

int detectFormat(gzFile f);
int readSeqRecord(gzFile f, int format, char **name_out, char **seq_out);
int readSeqRecordEx(gzFile f, int format, char **name_out, char **seq_out, char **qual_out);
int readSingleFasta(repeatnet_ctx_t *ctx, gzFile fastaFile, int hashtype);
int readInterleavedFastq(repeatnet_ctx_t *ctx, gzFile f, int hashtype);
int readPaired(repeatnet_ctx_t *ctx, gzFile fwd, gzFile rev);

void parse_clone_name(char *clone, const char *end, int sanger_digit_fallback);
void end2clone(char *clone, char *end);
int  isReverse(const char *name);
void rcomp(const char *window, char *rcomp_out);
void loadNames(repeatnet_ctx_t *ctx, const char *fname);

void usage_loadseq(void);
void usage_fetchseq(void);
int  loadseq(repeatnet_ctx_t *ctx, int argc, char **argv);
int  fetchseq(repeatnet_ctx_t *ctx, int argc, char **argv);

#endif /* REPEATNET_READSEQ_H */
