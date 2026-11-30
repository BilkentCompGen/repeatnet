#ifndef REPEATNET_COMMON_H
#define REPEATNET_COMMON_H

#include <stdio.h>
#include <stdlib.h>
#include <sys/time.h>

#define FASTA_FMT 0
#define FASTQ_FMT 1

#define FORWARD 0
#define REVERSE 1

#define LOAD 0
#define CREATE 1

#define ASCENDING 1
#define DESCENDING 0

typedef struct imatrix {
  int i;
  int j;
  int eweight;
} _imatrix;

typedef struct wpair {
  int id;
  struct wpair *next;
} _wpair;

extern char **names;
extern char **forwards;
extern char **reverses;
extern int nseq;
extern int WS;
extern int *windowflag;
extern int wincnt;
extern struct wpair **winlocs;
extern int collisions;
extern int *windowcnt;
extern struct imatrix *interactions;
extern int EDGEHIST;
extern int WINORDER;

#ifdef __GNUC__
__attribute__((format(printf, 1, 2)))
#endif
char *fmt_path(const char *fmt, ...);

long elapsed_usec(const struct timeval *start, const struct timeval *end);
FILE *myfopen(const char *fname, const char *mode);
void free_names_array(void);
void free_win_arrays(void);

#endif /* REPEATNET_COMMON_H */
