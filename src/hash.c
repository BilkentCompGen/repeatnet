#include "hash.h"
#include "readseq.h"

#include <math.h>
#include <string.h>

unsigned long dek_str_hash(const char *s) {
  unsigned long sum = 0;
  while (*s) {
    sum = ((sum << 5) ^ (sum >> 27)) ^ (unsigned char)(*s++);
  }
  return sum;
}

int hash(repeatnet_ctx_t *ctx, const char *this_name, int table_size, int type) {
  int i;
  int len = (int)strlen(this_name);
  unsigned long sum = 0;
  int index;
  int probes = 0;
  unsigned int a = 378551;
  unsigned int b = 63689;

  if (table_size <= 0) {
    fprintf(stderr, "Error: invalid hash table size %d.\n", table_size);
    exit(1);
  }

  if (type == 0) {
    for (i = 0; i < len; i++) {
      if (this_name[i] != ' ')
        sum += i * (unsigned char)this_name[i] + i;
    }
  } else if (type == 1) {
    for (i = 0; i < len; i++) {
      if (this_name[i] != ' ')
        sum += (unsigned char)this_name[i];
    }
  } else if (type == 2) {
    for (i = 0; i < len; i++) {
      if (this_name[i] != ' ')
        sum += i * (unsigned char)this_name[i];
    }
  } else if (type == 3) {
    for (i = 0; i < len; i++) {
      if (this_name[i] != ' ')
        sum += (unsigned long)(this_name[i] * pow(7, i));
    }
  } else if (type == 4) {
    for (i = 0; i < len; i++) {
      if (this_name[i] != ' ')
        sum += (unsigned long)(this_name[i] * pow(11, i));
    }
  } else if (type == 5) {
    for (i = 0; i < len; i++) {
      sum += sum * a + (unsigned char)this_name[i];
      a = a * b;
    }
  } else if (type == 6) {
    sum = 1315423911;
    for (i = 0; i < len; i++) {
      sum ^= ((sum << 5) + (unsigned char)this_name[i] + (sum >> 2));
    }
  } else if (type == 7) {
    for (i = 0; i < len; i++) {
      unsigned long g;
      sum = (sum << 4) + (unsigned char)this_name[i];
      if ((g = sum & 0xF0000000UL) != 0)
        sum ^= g >> 24;
      sum &= ~g;
    }
  } else if (type == 8) {
    a = 131;
    for (i = 0; i < len; i++) {
      sum = (sum * a) + (unsigned char)this_name[i];
    }
  } else if (type == 9) {
    for (i = 0; i < len; i++) {
      sum = (unsigned char)this_name[i] + (sum << 6) + (sum << 16) - sum;
    }
  } else if (type == 10) {
    for (i = 0; i < len; i++) {
      sum = ((sum << 5) + sum) + (unsigned char)this_name[i];
    }
  } else if (type == 11) {
    for (i = 0; i < len; i++) {
      sum = ((sum << 5) ^ (sum >> 27)) ^ (unsigned char)this_name[i];
    }
  } else if (type == 12) {
    for (i = 0; i < len; i++) {
      sum = (sum << 7) ^ (unsigned char)this_name[i];
    }
  } else if (type == 13) {
    for (i = 0; i < len; i++) {
      a = 0x811C9DC5;
      sum *= a;
      sum ^= (unsigned char)this_name[i];
    }
  } else if (type == 14) {
    for (i = 0; i < len; i++) {
      sum ^= ((i & 1) == 0) ? ((sum << 7) ^ (unsigned char)this_name[i] ^ (sum >> 3))
                            : (~((sum << 11) ^ (unsigned char)this_name[i] ^ (sum >> 5)));
    }
  }

  index = (int)(sum % (unsigned long)table_size);

  while (ctx->names[index] != NULL && strcmp(ctx->names[index], this_name)) {
    ctx->collisions++;
    if (++probes >= table_size) {
      fprintf(stderr, "Error: clone hash table is full (%d entries).\n", table_size);
      exit(1);
    }
    index++;
    if (index == table_size)
      index = 0;
  }

  return index;
}

int hashTest(repeatnet_ctx_t *ctx, gzFile fastaFile, int hashtype) {
  int cnt = 0;
  int fmt;
  int index;
  int i = 0;
  char *name, *seq;

  gzrewind(fastaFile);
  fmt = detectFormat(fastaFile);

  fprintf(stderr, "Counting sequences.\n");
  while (readSeqRecord(fastaFile, fmt, &name, &seq)) {
    free(name);
    free(seq);
    cnt++;
  }

  if (cnt == 0) {
    ctx->names = NULL;
    ctx->nseq = 0;
    return 0;
  }

  ctx->names = (char **) calloc((size_t)cnt, sizeof(char *));
  ctx->nseq = cnt;
  gzrewind(fastaFile);
  while (readSeqRecord(fastaFile, fmt, &name, &seq)) {
    char *myclone = (char *) malloc(strlen(name) + 1);
    end2clone(myclone, name);
    index = hash(ctx, myclone, cnt, hashtype);
    i++;
    if (i % PROGRESS_STEP == 0 || i == cnt)
      fprintf(stderr, "\r%d\tof\t%d", i, cnt);
    if (ctx->names[index] == NULL) {
      ctx->names[index] = (char *) malloc(strlen(myclone) + 1);
      strcpy(ctx->names[index], myclone);
    }
    free(myclone);
    free(name);
    free(seq);
  }

  fprintf(stderr, "\n");
  return cnt;
}
