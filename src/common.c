#include "common.h"
#include "kmer.h"

#include <stdarg.h>

char **names = NULL;
char **forwards = NULL;
char **reverses = NULL;
int nseq = 0;
int WS = 12;
int *windowflag = NULL;
int wincnt = 0;
struct wpair **winlocs = NULL;
int collisions = 0;
int *windowcnt = NULL;
struct imatrix *interactions = NULL;
int EDGEHIST = 0;
int WINORDER = DESCENDING;

char *fmt_path(const char *fmt, ...) {
  va_list ap, ap2;
  int n;
  char *buf;

  if (fmt == NULL)
    return NULL;
  va_start(ap, fmt);
  va_copy(ap2, ap);
  n = vsnprintf(NULL, 0, fmt, ap);
  va_end(ap);
  buf = (char *) malloc((size_t)n + 1);
  vsnprintf(buf, (size_t)n + 1, fmt, ap2);
  va_end(ap2);
  return buf;
}

long elapsed_usec(const struct timeval *start, const struct timeval *end) {
  return (long)(end->tv_sec - start->tv_sec) * 1000000L +
         (long)(end->tv_usec - start->tv_usec);
}

FILE *myfopen(const char *fname, const char *mode) {
  FILE *ret = fopen(fname, mode);
  if (ret == NULL) {
    fprintf(stderr, "File %s not found.\n", fname);
    exit(1);
  }
  return ret;
}

void free_names_array(void) {
  int i;
  if (names != NULL) {
    for (i = 0; i < nseq; i++)
      free(names[i]);
    free(names);
    names = NULL;
  }
}

void free_win_arrays(void) {
  int i;
  if (winlocs != NULL) {
    for (i = 0; i < wincnt; i++)
      freewins(winlocs[i]);
    free(winlocs);
    winlocs = NULL;
  }
  free(windowflag);
  windowflag = NULL;
  free(windowcnt);
  windowcnt = NULL;
}
