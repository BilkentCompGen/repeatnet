#include "hash.h"
#include "common.h"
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

int hash(char *this_name, int nseq, int type) {
  int i;
  int len = (int)strlen(this_name);
  unsigned long sum = 0;
  int index;
  int probes = 0;
  unsigned int a = 378551;
  unsigned int b = 63689;

  if (nseq <= 0) {
    fprintf(stderr, "Error: invalid hash table size %d.\n", nseq);
    exit(1);
  }

  if (type == 0) {
    for (i = 0; i < len; i++) {
      if (this_name[i] != ' ')
        sum += i * this_name[i] + i;
    }
  } else if (type == 1) {
    for (i = 0; i < len; i++) {
      if (this_name[i] != ' ')
        sum += this_name[i];
    }
  } else if (type == 2) {
    for (i = 0; i < len; i++) {
      if (this_name[i] != ' ')
        sum += i * this_name[i];
    }
  } else if (type == 3) {
    for (i = 0; i < len; i++) {
      if (this_name[i] != ' ')
        sum += this_name[i] * pow(7, i); // rabin-karp style
    }
  } else if (type == 4) {
    for (i = 0; i < len; i++) {
      if (this_name[i] != ' ')
        sum += this_name[i] * pow(11, i); // rabin-karp style, part 2
    }
  } else if (type == 5) {
    for (i = 0; i < len; i++) {
      sum += sum * a + this_name[i];
      a = a * b; // RShash
    }
  } else if (type == 6) {
    sum = 1315423911;
    for (i = 0; i < len; i++) {
      sum ^= ((sum << 5) + this_name[i] + (sum >> 2)); // JShash
    }
  } else if (type == 7) {
    for (i = 0; i < len; i++) {
      unsigned long g;
      sum = (sum << 4) + (unsigned char)this_name[i];
      if ((g = sum & 0xF0000000UL) != 0)
        sum ^= g >> 24;
      sum &= ~g; // ELFhash
    }
  } else if (type == 8) {
    a = 131;
    for (i = 0; i < len; i++) {
      sum = (sum * a) + this_name[i]; // bkdrhash
    }
  } else if (type == 9) {
    for (i = 0; i < len; i++) {
      sum = this_name[i] + (sum << 6) + (sum << 16) - sum; // sdbmhash
    }
  } else if (type == 10) {
    for (i = 0; i < len; i++) {
      sum = ((sum << 5) + sum) + this_name[i]; // djb
    }
  } else if (type == 11) {
    for (i = 0; i < len; i++) {
      sum = ((sum << 5) ^ (sum >> 27)) ^ this_name[i]; // DEK
    }
  } else if (type == 12) {
    for (i = 0; i < len; i++) {
      sum = (sum << 7) ^ this_name[i];
    }
  } else if (type == 13) {
    for (i = 0; i < len; i++) {
      a = 0x811C9DC5;
      sum *= a;
      sum ^= this_name[i]; // fnv
    }
  } else if (type == 14) {
    for (i = 0; i < len; i++) {
      sum ^= ((i & 1) == 0) ? ((sum << 7) ^ this_name[i] ^ (sum >> 3))
                            : (~((sum << 11) ^ this_name[i] ^ (sum >> 5))); // ap
    }
  }

  index = (int)(sum % (unsigned long)nseq);

  while (names[index] != NULL && strcmp(names[index], this_name)) {
    collisions++;
    if (++probes >= nseq) {
      fprintf(stderr, "Error: clone hash table is full (%d entries).\n", nseq);
      exit(1);
    }
    index++;
    if (index == nseq)
      index = 0;
  }

  return index;
}

int hashTest(gzFile fastaFile, int hashtype) {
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
    names = NULL;
    return 0;
  }

  names = (char **) calloc((size_t)cnt, sizeof(char *));
  gzrewind(fastaFile);
  while (readSeqRecord(fastaFile, fmt, &name, &seq)) {
    char *myclone = (char *) malloc(strlen(name) + 1);
    end2clone(myclone, name);
    index = hash(myclone, cnt, hashtype);
    i++;
    if (i % PROGRESS_STEP == 0 || i == cnt)
      fprintf(stderr, "\r%d\tof\t%d", i, cnt);
    if (names[index] == NULL) {
      names[index] = (char *) malloc(strlen(myclone) + 1);
      strcpy(names[index], myclone);
    }
    free(myclone);
    free(name);
    free(seq);
  }

  fprintf(stderr, "\n");
  return cnt;
}
