#include "kmer.h"
#include "readseq.h"

#include <assert.h>
#include <ctype.h>
#include <getopt.h>
#include <string.h>
#include <unistd.h>

unsigned int cindex(char ch) {
  unsigned int this_code;
  switch (toupper((unsigned char)ch)) {
  case 'A':
    this_code = 0;
    break;
  case 'C':
    this_code = 1;
    break;
  case 'G':
    this_code = 2;
    break;
  case 'T':
    this_code = 3;
    break;
  default:
    assert(0);
    break;
  }
  return this_code;
}

char reverseindex(int code) {
  char ch;
  switch (code) {
  case 0:
    ch = 'A';
    break;
  case 1:
    ch = 'C';
    break;
  case 2:
    ch = 'G';
    break;
  case 3:
    ch = 'T';
    break;
  default:
    assert(0);
    break;
  }
  return ch;
}

int encode_window(char *window) {
  /* 2-bit encoding: A:0, C:1, G:2, T:3, packed MSB-first. */
  return encode_window2(window);
}

int encode_window2(char *window) {
  int len = (int)strlen(window);
  unsigned int code = 0;
  unsigned int this_code;
  int shiftleft;
  int i;
  unsigned int left;

  for (i = 0; i < len; i++) {
    this_code = cindex(window[i]);
    shiftleft = 2 * (len - i - 1);
    left = this_code << shiftleft;
    code = code | left;
  }
  return (int)code;
}

void decode_window(int code, char *window) {
  int i;
  int shiftleft, shiftright;
  unsigned int left, right;
  int totalbits = (int)(sizeof(int) * 8);

  for (i = 0; i < WS; i++) {
    shiftleft = totalbits - 2 * WS + 2 * i;
    shiftright = totalbits - 2;
    /* shift on an unsigned value: shifting into the sign bit of a signed
       int is undefined behavior. */
    left = (unsigned int)code << shiftleft;
    right = left >> shiftright;
    window[i] = reverseindex((int)right);
  }
  window[WS] = 0;
}

int revcomp_encoded(unsigned int code) {
  /* Decode to text, reverse-complement, then re-encode. */
  char thiswin[20];
  char reverse[20];

  decode_window((int)code, thiswin);
  rcomp(thiswin, reverse);
  return encode_window2(reverse);
}

void decode_wins(FILE *in, char *fname) {
  int i;
  char decoded[20];
  FILE *out;
  char *name;

  name = fmt_path("%s.decoded", fname);
  out = myfopen(name, "w");
  free(name);

  while (fscanf(in, "%d", &i) > 0) {
    if (i < 0 || i >= (1 << (2 * WS)))
      continue;
    decode_window(i, decoded);
    fprintf(out, ">%d\n%s\n", i, decoded);
  }
  fclose(out);
}

int parse_kmer_or_id_token(const char *tok, int ws_len, int max_win, int *out_id) {
  int i;
  if (tok[0] == 0 || tok[0] == '>' || tok[0] == '#')
    return 0;
  if (isdigit((unsigned char)tok[0])) {
    char *endp = NULL;
    long v = strtol(tok, &endp, 10);
    if (endp != tok && *endp == 0 && v >= 0 && v < max_win) {
      *out_id = (int)v;
      return 1;
    }
    return 0;
  }
  if ((int)strlen(tok) == ws_len) {
    for (i = 0; i < ws_len; i++) {
      char c = tok[i];
      if (c != 'A' && c != 'C' && c != 'G' && c != 'T' &&
          c != 'a' && c != 'c' && c != 'g' && c != 't')
        return 0;
    }
    *out_id = encode_window((char *)tok);
    return 1;
  }
  return 0;
}

int getWindow(char *genome, int glen, char *window, int win_start) {
  int i;
  int win_end;

  if (win_start < 0 || win_start >= glen)
    return 0;
  win_end = win_start + WS;
  if (win_end > glen)
    return 0;
  for (i = win_start; i < win_end; i++) {
    char c = genome[i];
    if (c != 'A' && c != 'C' && c != 'G' && c != 'T' &&
        c != 'a' && c != 'c' && c != 'g' && c != 't') {
      return 0;
    }
    window[i - win_start] = c;
  }

  window[i - win_start] = 0;
  return 1;
}

void do_end(int index, int orient) {
  char *window;
  int i = 0;
  int willdo;
  int flen;
  int code;

  if (orient == FORWARD)
    flen = (int)strlen(forwards[index]);
  else
    flen = (int)strlen(reverses[index]);

  /* getWindow writes WS characters plus a terminating '\0' at window[WS],
     so the buffer needs WS+1 bytes. */
  window = (char *) malloc(sizeof(char) * (size_t)(WS + 1));

  if (orient == FORWARD) {
    while (i < flen - WS + 1) {
      willdo = getWindow(forwards[index], flen, window, i);
      if (willdo) {
        code = encode_window(window);
        windowflag[code] = index;
      }
      i++;
    }
  } else {
    while (i < flen - WS + 1) {
      willdo = getWindow(reverses[index], flen, window, i);
      if (willdo) {
        code = encode_window(window);
        if (windowflag[code] == index) {
          insert_wloc(&(winlocs[code]), index, code, CREATE);
        }
      }
      i++;
    }
  }

  free(window);
}

void insert_wloc(struct wpair **winloc, int index, int code, int mode) {
  struct wpair *node;

  if ((*winloc) == NULL) {
    (*winloc) = (struct wpair *) malloc(sizeof(struct wpair));
    (*winloc)->id = index;
    (*winloc)->next = NULL;
    if (mode == CREATE)
      windowcnt[code]++;
    return;
  }

  if ((*winloc)->id == index) // no double insertions
    return;

  node = (struct wpair *) malloc(sizeof(struct wpair));
  node->id = index;
  node->next = (*winloc);
  if (node->id > (*winloc)->id)
    WINORDER = DESCENDING;
  else
    WINORDER = ASCENDING;

  (*winloc) = node;
  if (mode == CREATE)
    windowcnt[code]++;
}

void dumpwins(FILE *winlog, int index) {
  struct wpair *w1 = winlocs[index];

  fwrite(&index, sizeof(int), 1, winlog);
  fwrite(&(windowcnt[index]), sizeof(int), 1, winlog);
  while (w1 != NULL) {
    fwrite(&(w1->id), sizeof(int), 1, winlog);
    w1 = w1->next;
  }
}

void loadwins(FILE *winlog) {
  int cnt;
  int index;
  int myid;
  char ch;
  int i;
  size_t status;

  if (fscanf(winlog, "%d", &WS) != 1 || WS <= 0 || WS >= 16 ||
      fscanf(winlog, "%c", &ch) != 1) {
    fprintf(stderr, "Error: malformed .winlog header.\n");
    exit(1);
  }

  wincnt = 1 << (2 * WS);
  printf("read WS %d\twincnt %d\n", WS, wincnt);
  winlocs = (struct wpair **) malloc(sizeof(struct wpair *) * (size_t)wincnt);
  windowflag = (int *) malloc(sizeof(int) * (size_t)wincnt);
  windowcnt = (int *) malloc(sizeof(int) * (size_t)wincnt);

  for (i = 0; i < wincnt; i++) {
    winlocs[i] = NULL;
    windowflag[i] = -1;
    windowcnt[i] = 0;
  }

  while (!feof(winlog)) {
    status = fread(&index, sizeof(int), 1, winlog);
    if (status == 0)
      break;
    if (fread(&cnt, sizeof(int), 1, winlog) != 1 ||
        index < 0 || index >= wincnt || cnt < 0) {
      fprintf(stderr, "Error: malformed .winlog record.\n");
      exit(1);
    }
    windowcnt[index] = cnt;
    for (i = 0; i < cnt; i++) {
      if (fread(&myid, sizeof(int), 1, winlog) != 1) {
        fprintf(stderr, "Error: truncated .winlog record.\n");
        exit(1);
      }
      insert_wloc(&(winlocs[index]), myid, index, LOAD);
    }
  }
}

void do_loaded(FILE *in, char *fname) {
  FILE *histogram;
  int i;
  char *fname2;

  fprintf(stdout, "Loading windows...");
  fflush(stdout);

  loadwins(in);

  fname2 = fmt_path("%s.histogram", fname);
  histogram = myfopen(fname2, "w");
  free(fname2);

  for (i = 0; i < wincnt; i++) {
    fprintf(histogram, "%d\n", windowcnt[i]);
  }
  fclose(histogram);
  fprintf(stdout, "\nWindows loaded.\n");
}

void compactwins(void) {
  int i;
  int rci;

  fprintf(stdout, "Merging...");

  for (i = 0; i < wincnt; i++) {
    if (windowcnt[i] == 0)
      continue;
    rci = revcomp_encoded((unsigned int)i);
    if (windowcnt[rci] == 0)
      continue;
    if (rci <= i)
      continue;
    merge(i, rci);
  }

  fprintf(stdout, "\nMerged.\n");
}

void merge(int i, int rci) {
  struct wpair *w1, *w2, *node, *w1p;
  int dup = 0;

  w1 = winlocs[i];
  w1p = w1;
  w2 = winlocs[rci];

  if (WINORDER == ASCENDING) {
    while (w2 != NULL) {
      if (w2->id < w1->id) {
        node = (struct wpair *) malloc(sizeof(struct wpair));
        node->id = w2->id;
        node->next = w1;
        if (w1p == winlocs[i] && w1p->id > node->id) {
          winlocs[i] = node;
          w1p = winlocs[i];
          w1 = winlocs[i];
        } else {
          w1p->next = node;
          w1 = node;
        }
        w2 = w2->next;
      } else if (w2->id > w1->id) {
        w1p = w1;
        w1 = w1->next;
      } else {
        dup++;
        w1p = w1;
        w1 = w1->next;
        w2 = w2->next;
      }
      if (w1p->next == NULL && w2 != NULL) {
        w1p->next = copyWins(w2);
        break;
      }
    }
  } else {
    while (w2 != NULL) {
      if (w2->id > w1->id) {
        node = (struct wpair *) malloc(sizeof(struct wpair));
        node->id = w2->id;
        node->next = w1;
        if (w1p == winlocs[i] && w1p->id < node->id) {
          winlocs[i] = node;
          w1p = winlocs[i];
          w1 = winlocs[i];
        } else {
          w1p->next = node;
          w1 = node;
        }
        w2 = w2->next;
      } else if (w2->id < w1->id) {
        w1p = w1;
        w1 = w1->next;
      } else {
        dup++;
        w1p = w1;
        w1 = w1->next;
        w2 = w2->next;
      }
      if (w1p->next == NULL && w2 != NULL) {
        w1p->next = copyWins(w2);
        break;
      }
    }
  }

  freewins(winlocs[rci]);
  winlocs[rci] = NULL;
  windowcnt[i] += windowcnt[rci] - dup;
  windowcnt[rci] = 0;
}

struct wpair *copyWins(struct wpair *w) {
  struct wpair *node;
  struct wpair *ret;
  struct wpair *tail;
  struct wpair *current;

  if (w == NULL)
    return NULL;

  node = (struct wpair *) malloc(sizeof(struct wpair));
  node->id = w->id;
  node->next = NULL;
  ret = node;
  tail = ret;
  current = w->next;

  while (current != NULL) {
    node = (struct wpair *) malloc(sizeof(struct wpair));
    node->id = current->id;
    node->next = NULL;
    tail->next = node;
    tail = tail->next;
    current = current->next;
  }

  return ret;
}

void freewins(struct wpair *w) {
  struct wpair *tmp;
  while (w != NULL) {
    tmp = w->next;
    free(w);
    w = tmp;
  }
}

void trimwins(char *fname, int hashtype, char *trimwinfile) {
  char *prefix;
  char *outname;
  char *dumpname;
  size_t flen, plen;
  FILE *winlog;
  FILE *trimfile;
  FILE *dumphist;
  int i, j;
  int this_id;
  int cnt;
  int *trim;
  int breakthis;

  printf("Trimming...\n");

  if (trimwinfile == NULL || trimwinfile[0] == 0) {
    fprintf(stderr, "Error: --trim requires a vertex ID file.\n");
    free_win_arrays();
    free_names_array();
    exit(1);
  }

  flen = strlen(fname);
  plen = (flen >= 7 && strcmp(fname + flen - 7, ".winlog") == 0)
             ? (flen - 7)
             : (flen > 7 ? flen - 7 : flen);
  prefix = (char *) malloc(plen + 1);
  memcpy(prefix, fname, plen);
  prefix[plen] = 0;

  outname = fmt_path("%s-%s.winlog", prefix, trimwinfile);
  dumpname = fmt_path("%s-%s.h%d.dump", prefix, trimwinfile, hashtype);
  free(prefix);

  trimfile = myfopen(trimwinfile, "r");

  cnt = 0;
  while (fscanf(trimfile, "%d", &this_id) > 0)
    cnt++;
  rewind(trimfile);
  cnt = cnt * 2;
  trim = (int *) malloc(sizeof(int) * (size_t)(cnt ? cnt : 1));

  wincnt = 1 << (2 * WS);

  i = 0;
  while (fscanf(trimfile, "%d", &this_id) > 0) {
    if (this_id < 0 || this_id >= wincnt)
      continue;
    trim[i++] = this_id;
    trim[i++] = revcomp_encoded((unsigned int)this_id);
  }
  cnt = i;
  fclose(trimfile);

  winlog = myfopen(outname, "w");
  free(outname);

  fprintf(winlog, "%d\n", WS);

  dumphist = myfopen(dumpname, "w");
  free(dumpname);

  for (i = 0; i < wincnt; i++) {
    if (winlocs[i] == NULL)
      continue;
    breakthis = 0;

    for (j = 0; j < cnt; j++) {
      if (i == trim[j]) {
        printf("Trim %d\n", i);
        breakthis = 1;
        break;
      }
    }

    if (breakthis)
      continue;

    dumpwins(winlog, i);
    fprintf(dumphist, "%d\t%d\n", i, windowcnt[i]);
  }

  fclose(winlog);
  fclose(dumphist);
  free(trim);
}

void dumpclones(char *fname) {
  FILE *in;
  FILE *out;
  int i, rci;
  char *name;
  struct wpair *w1, *w2;
  unsigned char *dumped_win;

  if (names == NULL) {
    fprintf(stderr, "Error: --loadnames is required when using --clones.\n");
    free_win_arrays();
    exit(1);
  }

  name = (char *) malloc(strlen(fname) + sizeof(".clones"));
  sprintf(name, "%s.clones", fname);

  in = myfopen(fname, "r");
  out = myfopen(name, "w");
  free(name);

  dumped_win = (unsigned char *) calloc((size_t)wincnt, sizeof(unsigned char));

  while (fscanf(in, "%d", &i) > 0) {
    if (i < 0 || i >= wincnt) {
      fprintf(stderr, "Warning: ignoring out-of-range vertex id %d\n", i);
      continue;
    }
    if (dumped_win[i])
      continue;

    rci = revcomp_encoded((unsigned int)i);
    printf("Clones for: %d (revcomp: %d)\n", i, rci);

    w1 = (windowcnt[i] != 0) ? winlocs[i] : NULL;
    w2 = (rci != i && !dumped_win[rci] && windowcnt[rci] != 0) ? winlocs[rci] : NULL;
    dumped_win[i] = 1;
    dumped_win[rci] = 1;

    while (w1 != NULL || w2 != NULL) {
      int id;
      if (w1 != NULL && w2 != NULL && w1->id == w2->id) {
        id = w1->id;
        w1 = w1->next;
        w2 = w2->next;
      } else if (w2 == NULL ||
                 (w1 != NULL &&
                  (WINORDER == ASCENDING ? (w1->id < w2->id) : (w1->id > w2->id)))) {
        id = w1->id;
        w1 = w1->next;
      } else {
        id = w2->id;
        w2 = w2->next;
      }
      if (id >= 0 && id < nseq && names[id] != NULL)
        fprintf(out, "%s\n", names[id]);
    }
  }
  free(dumped_win);
  fclose(in);
  fclose(out);
}

void usage_trim(void) {
  fprintf(stderr,
"Usage:   repeatnet trim -w <file.winlog> -k <ids.txt> [-H 11]\n"
"\n"
"Write a trimmed .winlog and .dump with the vertex IDs (or 12-mers) in <ids.txt>\n"
"and their reverse complements removed.\n"
"\n"
"Options:\n"
"  -w, --winlog FILE      input .winlog file\n"
"  -k, --kmers FILE       file of vertex IDs or 12-mer strings to remove\n"
"  -H, --hash N           hash tag for output .dump filename (default: 11)\n"
"  -h, --help             show this help message\n");
}

void usage_encode(void) {
  fprintf(stderr,
"Usage:   repeatnet encode <12-mer>\n"
"\n"
"Print the 2-bit integer vertex ID for a 12-mer sequence.\n");
}

void usage_decode(void) {
  fprintf(stderr,
"Usage:   repeatnet decode <ids_file>\n"
"\n"
"Decode integer vertex IDs in <ids_file> to FASTA (<ids_file>.decoded).\n");
}

int cmd_trim(int argc, char **argv) {
  char *winfile = NULL;
  char *kmerfile = NULL;
  int hashtype = 11;
  FILE *in, *kf, *tmpfp;
  char *tmppath = NULL;
  char tok[256];

  static struct option long_opts[] = {
    {"winlog",  required_argument, 0, 'w'},
    {"loadwin", required_argument, 0, 'w'},
    {"kmers",   required_argument, 0, 'k'},
    {"trim",    required_argument, 0, 'k'},
    {"hash",    required_argument, 0, 'H'},
    {"help",    no_argument,       0, 'h'},
    {0, 0, 0, 0}
  };

  optind = 1;
  int opt;
  while ((opt = getopt_long(argc, argv, "w:k:H:h", long_opts, NULL)) != -1) {
    switch (opt) {
    case 'w': winfile = optarg; break;
    case 'k': kmerfile = optarg; break;
    case 'H': hashtype = atoi(optarg); break;
    case 'h': usage_trim(); return 0;
    default:  usage_trim(); return 1;
    }
  }
  if (winfile == NULL && optind < argc)
    winfile = argv[optind++];
  if (kmerfile == NULL && optind < argc)
    kmerfile = argv[optind++];

  if (winfile == NULL || kmerfile == NULL) {
    usage_trim();
    return 1;
  }

  in = myfopen(winfile, "r");
  do_loaded(in, winfile);
  fclose(in);

  /* Allow kmerfile to contain either 12-mer strings (e.g. component-1.txt) or integer IDs */
  kf = myfopen(kmerfile, "r");
  if (fscanf(kf, "%255s", tok) == 1 && !isdigit((unsigned char)tok[0])) {
    int vid;
    char *prefix, *outname, *dumpname;
    size_t flen, plen;
    unsigned char *drop;
    FILE *winout, *dumpout;
    int i;

    rewind(kf);
    tmppath = fmt_path("%s.tmp_ids.%d", kmerfile, (int)getpid());
    tmpfp = myfopen(tmppath, "w");
    while (fscanf(kf, "%255s", tok) == 1) {
      if (parse_kmer_or_id_token(tok, WS, wincnt, &vid))
        fprintf(tmpfp, "%d\n", vid);
    }
    fclose(tmpfp);
    fclose(kf);

    flen = strlen(winfile);
    plen = (flen >= 7 && strcmp(winfile + flen - 7, ".winlog") == 0)
               ? (flen - 7)
               : (flen > 7 ? flen - 7 : flen);
    drop = (unsigned char *) calloc((size_t)wincnt, 1);

    tmpfp = myfopen(tmppath, "r");
    while (fscanf(tmpfp, "%d", &vid) == 1) {
      if (vid >= 0 && vid < wincnt) {
        drop[vid] = 1;
        drop[revcomp_encoded((unsigned int)vid)] = 1;
      }
    }
    fclose(tmpfp);
    remove(tmppath);
    free(tmppath);

    prefix = (char *) malloc(plen + 1);
    memcpy(prefix, winfile, plen);
    prefix[plen] = 0;
    outname = fmt_path("%s-%s.winlog", prefix, kmerfile);
    dumpname = fmt_path("%s-%s.h%d.dump", prefix, kmerfile, hashtype);
    free(prefix);

    winout = myfopen(outname, "w");
    dumpout = myfopen(dumpname, "w");
    free(outname);
    free(dumpname);

    fprintf(winout, "%d\n", WS);
    for (i = 0; i < wincnt; i++) {
      if (winlocs[i] == NULL || drop[i])
        continue;
      dumpwins(winout, i);
      fprintf(dumpout, "%d\t%d\n", i, windowcnt[i]);
    }
    fclose(winout);
    fclose(dumpout);
    free(drop);
  } else {
    fclose(kf);
    trimwins(winfile, hashtype, kmerfile);
  }

  free_win_arrays();
  return 0;
}

int cmd_encode(int argc, char **argv) {
  int i;
  const char *kmer;
  if (argc < 2 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) {
    usage_encode();
    return (argc >= 2) ? 0 : 1;
  }
  kmer = argv[1];
  if ((int)strlen(kmer) != WS) {
    fprintf(stderr, "Invalid length %zu for '%s' (expected %d bp).\n",
            strlen(kmer), kmer, WS);
    return 1;
  }
  for (i = 0; kmer[i] != 0; i++) {
    char c = kmer[i];
    if (c != 'A' && c != 'C' && c != 'G' && c != 'T' &&
        c != 'a' && c != 'c' && c != 'g' && c != 't') {
      fprintf(stderr, "Invalid base '%c' in '%s' (expected A/C/G/T).\n", c, kmer);
      return 1;
    }
  }
  printf("%d\n", encode_window((char *)kmer));
  return 0;
}

int cmd_decode(int argc, char **argv) {
  FILE *in;
  if (argc < 2 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) {
    usage_decode();
    return (argc >= 2) ? 0 : 1;
  }
  in = myfopen(argv[1], "r");
  decode_wins(in, argv[1]);
  fclose(in);
  return 0;
}
