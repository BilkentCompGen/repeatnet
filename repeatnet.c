/*
	RepeatNet: an ab initio centromeric sequence detection algorithm
  
*/




/*

TODO : 

 */

#include <stdio.h>
#include <stdarg.h>
#include <ctype.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include <time.h>
#include <sys/time.h>
#include <unistd.h>
#include <assert.h>
#include <getopt.h>

#define FASTA_FMT 0
#define FASTQ_FMT 1

#define FORWARD 0
#define REVERSE 1

#define LOAD 0
#define CREATE 1

#define ASCENDING 1
#define DESCENDING 0

typedef struct imatrix{
  int i;
  int j;
  int eweight;
}_imatrix;

typedef struct wpair{
  int id;
  struct wpair *next;
}_wpair;

int readSingleFasta(FILE *, int);
int detectFormat(FILE *);
int readSeqRecord(FILE *, int, char **, char **);
int readInterleavedFastq(FILE *, int);
int readPaired(FILE *, FILE *);
void usage(char *);
int hash(char *, int, int);
void end2clone(char *, char *);
void rcomp(char *, char *);
int isReverse(char *);
int encode_window(char *);
void decode_window(int, char *);
int getWindow(char *, int, char *, int);
void do_end(int, int);
void insert_wloc(struct wpair **, int, int, int);
void compare_wloc(struct wpair *, struct wpair *, int *);
int hashTest(FILE *, int);
void dumpwins(FILE *, int);
void do_loaded(FILE *, char *);
void loadwins(FILE *);
char reverseindex(int);
void compare(char *, int, float, int, int, int);
unsigned int cindex(char);
int encode_window2(char *);
int revcomp_encoded(unsigned int);
void freewins(struct wpair *);
struct wpair *copyWins(struct wpair *);
void compactwins(void);
void merge(int, int);
FILE *myfopen(char *, char *);
int loadMatrix(char *, char *);
void decode_wins(FILE *, char *);
void loadNames(char *);
void dumpclones(char *);
void trimwins(char *, int, char *);
void connComp(int, int);


char **names;
char **forwards;
char **reverses;
int nseq;
int WS;
int *windowflag;
int wincnt;
struct wpair **winlocs;
int collisions;
int *windowcnt;

struct imatrix *interactions;

int EDGEHIST;
int WINORDER;


#ifdef __GNUC__
__attribute__((format(printf, 1, 2)))
#endif
static char *fmt_path(const char *fmt, ...){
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

static long elapsed_usec(const struct timeval *start, const struct timeval *end){
  return (long)(end->tv_sec - start->tv_sec) * 1000000L +
         (long)(end->tv_usec - start->tv_usec);
}

static void free_names_array(void){
  int i;
  if (names != NULL){
    for (i = 0; i < nseq; i++)
      free(names[i]);
    free(names);
    names = NULL;
  }
}

static void free_win_arrays(void){
  int i;
  if (winlocs != NULL){
    for (i = 0; i < wincnt; i++)
      freewins(winlocs[i]);
    free(winlocs);
    winlocs = NULL;
  }
  free(windowflag); windowflag = NULL;
  free(windowcnt);  windowcnt  = NULL;
}

int main(int argc, char **argv){
  
  FILE *in = NULL;
  int i,k;
  FILE *winlog;
  FILE *namelog;
  int npairs;
  struct timeval start, end;
  char *fname = NULL;
  char *fname2 = NULL;
  char *namefile = NULL;
  char *forwardfile = NULL;
  char *reversefile = NULL;
  char *outpath = NULL;
  FILE *fwdfp = NULL;
  FILE *revfp = NULL;
  int PAIRED = 0;
  char *encodearg = NULL;
  int hashtype;
  int hashtest=0;
  long mintime;
  int minhash=0;
  float ecut;
  int acut;

  long inserttime;
  long compacttime;
  long readtime;
  long inittime;
  int mincollide = INT_MAX;
  int mincolhash=0;
  int ccut; // compare cut; do not compare any kmer with cnt<ccut
  int LOADWIN = 0;
  int COMPARE = 0;
  int MERGE = 1;
  int LOADMATRIX = 0;
  int DECODE = 0;
  int DUMPCLONES = 0;
  int LOADNAMES = 0;
  int COMPONENTS = 0;
  int TRIMWIN = 0;
  char *trimwinfile = NULL;

  int matrixcnt;

  EDGEHIST = 0;

  collisions=0;
  
  WS = 12;
  ccut = 1;
  acut = 0;

  if (argc < 2){
    usage(argv[0]);
    return 1;
  }

  hashtype=11;
  mintime=LONG_MAX;

  inserttime=0;
  compacttime=0;
  readtime=0;
  inittime=0;
  ecut = 0.0;

  /* long-only option identifiers (values outside the printable-char range) */
  enum {
    OPT_LOADWIN = 256, OPT_LOADNAMES, OPT_LOADMATRIX, OPT_GETN,
    OPT_DECODE, OPT_ENCODE, OPT_COMPONENTS, OPT_COMPARE,
    OPT_EDGEHIST, OPT_CLONES, OPT_TRIM, OPT_NOMERGE, OPT_HELP
  };

  static struct option long_opts[] = {
    {"input",      required_argument, 0, 'i'},
    {"forward",    required_argument, 0, 'f'},
    {"reverse",    required_argument, 0, 'r'},
    {"hash",       required_argument, 0, 'H'},
    {"hashtest",   required_argument, 0, 't'},
    {"ecut",       required_argument, 0, 'e'},
    {"acut",       required_argument, 0, 'a'},
    {"ccut",       required_argument, 0, 'c'},
    {"merge",      no_argument,       0, 'm'},
    {"no-merge",   no_argument,       0, OPT_NOMERGE},
    {"loadwin",    required_argument, 0, OPT_LOADWIN},
    {"loadnames",  required_argument, 0, OPT_LOADNAMES},
    {"loadmatrix", required_argument, 0, OPT_LOADMATRIX},
    {"getn",       required_argument, 0, OPT_GETN},
    {"decode",     required_argument, 0, OPT_DECODE},
    {"encode",     required_argument, 0, OPT_ENCODE},
    {"components", no_argument,       0, OPT_COMPONENTS},
    {"compare",    no_argument,       0, OPT_COMPARE},
    {"edgehist",   no_argument,       0, OPT_EDGEHIST},
    {"clones",     required_argument, 0, OPT_CLONES},
    {"trim",       required_argument, 0, OPT_TRIM},
    {"help",       no_argument,       0, OPT_HELP},
    {0, 0, 0, 0}
  };

  int opt;
  while ((opt = getopt_long(argc, argv, "i:f:r:H:t:e:a:c:mM",
			    long_opts, NULL)) != -1){
    switch (opt){
    case 'i': fname = optarg; break;
    case 'f': forwardfile = optarg; break;
    case 'r': reversefile = optarg; break;
    case 'H': hashtype = atoi(optarg); break;
    case 't': hashtest = atoi(optarg); break;
    case 'e': ecut = atof(optarg); break;
    case 'a': acut = atoi(optarg); break;
    case 'c': ccut = atoi(optarg); break;
    case 'm': MERGE = 1; break;
    case 'M':
    case OPT_NOMERGE:    MERGE = 0; break;
    case OPT_LOADWIN:    fname = optarg; LOADWIN = 1; break;
    case OPT_LOADNAMES:  namefile = optarg; LOADNAMES = 1; break;
    case OPT_LOADMATRIX: fname = optarg; LOADMATRIX = 1; break;
    case OPT_GETN:       fname2 = optarg; break;
    case OPT_DECODE:     fname = optarg; DECODE = 1; break;
    case OPT_ENCODE:     encodearg = optarg; break;
    case OPT_COMPONENTS: COMPONENTS = 1; break;
    case OPT_COMPARE:    COMPARE = 1; break;
    case OPT_EDGEHIST:   EDGEHIST = 1; break;
    case OPT_CLONES:     DUMPCLONES = 1; fname2 = optarg; break;
    case OPT_TRIM:       TRIMWIN = 1; trimwinfile = optarg; break;
    case OPT_HELP:       usage(argv[0]); return 0;
    case '?':            usage(argv[0]); return 1;
    }
  }

  /* --encode just converts a k-mer string to its integer code and exits. */
  if (encodearg != NULL){
    if ((int)strlen(encodearg) != WS){
      fprintf(stderr, "Invalid length %zu for --encode argument '%s' (expected %d bp).\n",
	      strlen(encodearg), encodearg, WS);
      return 1;
    }
    for (i = 0; encodearg[i] != 0; i++){
      char c = encodearg[i];
      if (c != 'A' && c != 'C' && c != 'G' && c != 'T' &&
	  c != 'a' && c != 'c' && c != 'g' && c != 't'){
	fprintf(stderr, "Invalid base '%c' in --encode argument '%s' (expected A/C/G/T).\n", c, encodearg);
	return 1;
      }
    }
    printf("%d\n", encode_window(encodearg));
    return 0;
  }

  /* Two-file (separate forward/reverse) input requires both files. */
  if (forwardfile != NULL || reversefile != NULL){
    if (forwardfile == NULL || reversefile == NULL){
      fprintf(stderr, "Both --forward and --reverse are required for two-file input.\n");
      return 1;
    }
    PAIRED = 1;
  }

  if (PAIRED){
    fwdfp = myfopen(forwardfile, "r");
    revfp = myfopen(reversefile, "r");
    /* base the output file names on the forward reads file */
    fname = forwardfile;
  }
  else{
    if (fname == NULL || fname[0] == 0){
      fprintf(stderr, "input file?\n");
      return 1;
    }
    if (!LOADMATRIX)
      in = myfopen(fname, "r");
  }


  if (LOADNAMES){
    loadNames(namefile);
  }

  if (DECODE){
    decode_wins(in, fname);
    fclose(in);
    free_names_array();
    return 0;
  }
  
  if (LOADMATRIX){
    matrixcnt = loadMatrix(fname, fname2);
    if (COMPONENTS)
      connComp(matrixcnt, wincnt);
    free(interactions);
    free_names_array();
    return 0;
  }

  if (LOADWIN){
    do_loaded(in, fname);
    fclose(in);
    if (COMPARE)
      compare(fname, hashtype, ecut, ccut, acut, MERGE);
    if (DUMPCLONES)
      dumpclones(fname2);
    if (TRIMWIN)
      trimwins(fname, hashtype, trimwinfile);
    free_win_arrays();
    free_names_array();
    return 0;
  }

  if (hashtest){
    if (hashtest < 4 || hashtest > 15){
      fprintf(stderr, "Error: --hashtest N requires N between 4 and 15 (got %d).\n", hashtest);
      if (in != NULL) fclose(in);
      return 1;
    }
    for (i=3;i<hashtest;i++){
      long dt;
      rewind(in);
      free_names_array();
      gettimeofday(&start, NULL);
      collisions = 0;
      nseq = hashTest(in, i);
      gettimeofday(&end, NULL);
      dt = elapsed_usec(&start, &end);
      fprintf(stdout, "hash type %d read time %ld microseconds.\tCollisions:%d\n", i, dt, collisions);
      if (dt < mintime){
	mintime = dt;
	minhash = i;
      }
      if (collisions<mincollide){
	mincollide=collisions;
	mincolhash=i;
      }
    }
    free_names_array();
    fclose(in);
    fprintf(stdout, "\n\nmintime: %ld microseconds\nbesthash:%d\n",mintime, minhash);
    fprintf(stdout, "\n\nmincollide: %d times\nbesthash:%d\n",mincollide, mincolhash);
    return 0;
  }

  gettimeofday(&start, NULL);
  if (PAIRED){
    nseq = readPaired(fwdfp, revfp);
    fclose(fwdfp);
    fclose(revfp);
  }
  else if (detectFormat(in) == FASTQ_FMT){
    nseq = readInterleavedFastq(in, hashtype);
    fclose(in);
  }
  else{
    nseq = readSingleFasta(in, hashtype);
    fclose(in);
  }
  gettimeofday(&end, NULL);
  readtime = elapsed_usec(&start, &end);
	
  npairs = 0;
  /* compact seqs */

  gettimeofday(&start, NULL);
  outpath = fmt_path("%s.h%d.names", fname, hashtype);
  namelog = myfopen(outpath, "w");
  free(outpath);
  fprintf(namelog, "%d\n",nseq);
  for (i=0;i<nseq;i++){
    fprintf(stderr, "\rCompacting %d\tof\t%d",(i+1),nseq);
    if (names[i]!=NULL){
      if (forwards[i]==NULL){
	free(reverses[i]);
	reverses[i] = NULL;
	free(names[i]);
	names[i] = NULL;
      }
      else if (reverses[i]==NULL){
	free(forwards[i]);
	forwards[i] = NULL;
	free(names[i]);
	names[i] = NULL;
      }
      else{
	npairs++;
	fprintf(namelog, "%d\t%s\n", i, names[i]);
      }
    }
  }
  fclose(namelog);
  fprintf(stderr, "\n");
  gettimeofday(&end, NULL);
  compacttime = elapsed_usec(&start, &end);
  
  
  fprintf(stderr, "Remaining pairs: %d\n", npairs);
  wincnt = 1 << (2 * WS);
  
  fprintf(stdout, "Number of windows:%d\n", wincnt);

  winlocs = (struct wpair **)malloc(sizeof(struct wpair *)*wincnt);
  windowflag = (int *) malloc(sizeof(int)*wincnt);
  windowcnt = (int *) malloc(sizeof(int)*wincnt);
  
  gettimeofday(&start, NULL);  
  fprintf(stdout, "Initializing arrays...");
  for (i=0;i<wincnt;i++){
    winlocs[i]=NULL;
    windowflag[i] = -1;
    windowcnt[i] = 0;
  }
  fprintf(stdout, "\n");
  fprintf(stderr, "\n");
  gettimeofday(&end, NULL);
  inittime = elapsed_usec(&start, &end);

  k=0;
  for (i=0; i<nseq; i++){
    if (names[i] == NULL)
      continue;
    
    // else, both ends are here.
    k++;
    fprintf(stderr, "\rInserting %d\tof\t%d",k,npairs);
    
    gettimeofday(&start, NULL);  
    do_end(i, FORWARD);
    do_end(i, REVERSE);
    gettimeofday(&end, NULL);
    inserttime += elapsed_usec(&start, &end);
    

    // remove index i, I don't need them anymore.
    // but keep the names for now. 
    free(forwards[i]);
    free(reverses[i]);
    forwards[i]=NULL;
    reverses[i]=NULL;

  }
  free(forwards); forwards = NULL;
  free(reverses); reverses = NULL;
  fprintf(stderr, "\n\n");
  
  outpath = fmt_path("%s.h%d.winlog", fname, hashtype);
  winlog = myfopen(outpath, "w");
  free(outpath);
  

  fprintf(stderr, "Comparing...");
  fflush(stderr);

  fprintf(winlog,"%d\n",WS);

  outpath = fmt_path("%s.h%d.dump", fname, hashtype);
  FILE *dumphist = myfopen(outpath, "w");
  free(outpath);


  for(i=0;i<wincnt;i++){
    if (winlocs[i]==NULL)
      continue;
    dumpwins(winlog, i);
    fprintf(dumphist, "%d\t%d\n", i, windowcnt[i]);
  }
  fclose(winlog);
  fclose(dumphist);
  free_win_arrays();
  free_names_array();
  fprintf(stderr, "\n");

  fprintf(stdout,"\n-------------------------------------\n");
  fprintf(stdout,"\tread time:\t%ld usec\n", readtime);
  fprintf(stdout,"\tcompact time:\t%ld usec\n", compacttime);
  fprintf(stdout,"\tinit time:\t%ld usec\n", inittime);
  fprintf(stdout,"\tinsert time:\t%ld usec\n", inserttime);
  fprintf(stdout,"-------------------------------------\n");

  return 0;

}


int hashTest(FILE *fastaFile, int hashtype){
  int cnt = 0;
  int fmt;
  int index;
  int i = 0;
  char *name, *seq;

  rewind(fastaFile);
  fmt = detectFormat(fastaFile);

  fprintf(stderr, "Counting sequences.\n");
  while (readSeqRecord(fastaFile, fmt, &name, &seq)){
    free(name);
    free(seq);
    cnt++;
  }

  if (cnt == 0){
    names = NULL;
    return 0;
  }

  names = (char **) calloc(cnt, sizeof(char *));
  rewind(fastaFile);
  while (readSeqRecord(fastaFile, fmt, &name, &seq)){
    char *myclone = (char *) malloc(strlen(name) + 1);
    end2clone(myclone, name);
    index = hash(myclone, cnt, hashtype);
    i++;
    fprintf(stderr, "\r%d\tof\t%d", i, cnt);
    if (names[index] == NULL){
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

static int readInterleaved(FILE *f, int fmt, int hashtype){
  int clonecnt = 0;
  int done = 0;
  char *name, *seq;

  /* first pass: count records so the hash table can be sized */
  fprintf(stderr, "Counting sequences.\n");
  rewind(f);
  while (readSeqRecord(f, fmt, &name, &seq)){
    free(name); free(seq);
    clonecnt++;
  }

  if (clonecnt == 0){
    forwards = NULL;
    reverses = NULL;
    names    = NULL;
    fprintf(stderr, "Warning: input file contains 0 sequence records.\n");
    return 0;
  }

  fprintf(stderr, "Allocating memory for %d sequences.\n", clonecnt);
  forwards = (char **) calloc(clonecnt, sizeof(char *));
  reverses = (char **) calloc(clonecnt, sizeof(char *));
  names    = (char **) calloc(clonecnt, sizeof(char *));

  /* second pass: store forward/reverse ends keyed by the clone's hash */
  fprintf(stderr, "Reading sequences.\n");
  rewind(f);
  while (readSeqRecord(f, fmt, &name, &seq)){
    char *clone = (char *) malloc(strlen(name) + 1);
    int index;

    end2clone(clone, name);
    index = hash(clone, clonecnt, hashtype);

    fprintf(stderr, "\r%d\tof\t%d", (done + 1), clonecnt);

    if (names[index] == NULL){
      names[index] = (char *) malloc(strlen(clone) + 1);
      strcpy(names[index], clone);
    }

    if (isReverse(name)){
      free(reverses[index]);
      reverses[index] = (char *) malloc(strlen(seq) + 1);
      rcomp(seq, reverses[index]);
    }
    else{
      free(forwards[index]);
      forwards[index] = (char *) malloc(strlen(seq) + 1);
      strcpy(forwards[index], seq);
    }

    free(clone); free(name); free(seq);
    done++;
  }

  fprintf(stderr, "\n[OK] %d sequences read from %s file.\n",
	  clonecnt, (fmt == FASTQ_FMT) ? "fastq" : "fasta");
  return clonecnt;
}

int readSingleFasta(FILE *fastaFile, int hashtype){
  return readInterleaved(fastaFile, FASTA_FMT, hashtype);
}

/* Read the next FASTA record from f.
   On success returns 1 and stores freshly malloc'd strings in *name_out
   (header line, without the leading '>') and *seq_out (sequence with all
   whitespace stripped). Returns 0 at end of file. The caller frees both. */
/* Peek at the first non-whitespace character to decide the file format:
   '>' means FASTA, '@' means FASTQ. The character is pushed back so the
   record readers see an intact stream. */
int detectFormat(FILE *f){
  int c;
  while ((c = fgetc(f)) != EOF && isspace(c))
    ;
  if (c != EOF)
    ungetc(c, f);
  if (c == '>')
    return FASTA_FMT;
  if (c == '@')
    return FASTQ_FMT;
  fprintf(stderr, "Unrecognized input format: expected FASTA ('>') or FASTQ ('@').\n");
  exit(1);
}

/* Read the next sequence record (FASTA or FASTQ) from f.
   On success returns 1 and stores freshly malloc'd strings in *name_out
   (header line, without the leading '>'/'@') and *seq_out (sequence with all
   whitespace stripped). Returns 0 at end of file. The caller frees both.
   For FASTQ, the '+' separator and the quality line are consumed and
   discarded; exactly as many quality characters as sequence characters are
   read, so quality symbols such as '@' or '+' can never be mistaken for the
   start of the next record. */
int readSeqRecord(FILE *f, int format, char **name_out, char **seq_out){
  int c;
  int ncap = 0, nlen = 0;
  int scap = 0, slen = 0;
  char *name = NULL;
  char *seq = NULL;
  char header = (format == FASTQ_FMT) ? '@' : '>';

  /* find the start of the next record */
  while ((c = fgetc(f)) != EOF && c != header)
    ;
  if (c == EOF)
    return 0;

  /* header line (up to end of line) */
  while ((c = fgetc(f)) != EOF && c != '\n' && c != '\r'){
    if (nlen + 1 >= ncap){
      ncap = ncap ? ncap * 2 : 128;
      name = (char *) realloc(name, ncap);
    }
    name[nlen++] = c;
  }
  if (name == NULL)
    name = (char *) malloc(1);
  name[nlen] = 0;

  if (format == FASTQ_FMT){
    /* sequence: lines until one that starts with the '+' separator */
    int atlinestart = 1;
    while ((c = fgetc(f)) != EOF){
      if (atlinestart && c == '+'){
	while ((c = fgetc(f)) != EOF && c != '\n')  /* consume separator line */
	  ;
	break;
      }
      if (c == '\n' || c == '\r'){
	atlinestart = 1;
	continue;
      }
      atlinestart = 0;
      if (isspace(c))
	continue;
      if (slen + 1 >= scap){
	scap = scap ? scap * 2 : 256;
	seq = (char *) realloc(seq, scap);
      }
      seq[slen++] = c;
    }
    /* discard exactly slen quality characters (whitespace does not count) */
    int q = 0;
    while (q < slen && (c = fgetc(f)) != EOF)
      if (!isspace(c))
	q++;
  }
  else{
    /* FASTA sequence: everything up to the next '>' or EOF, whitespace removed */
    while ((c = fgetc(f)) != EOF){
      if (c == '>'){
	ungetc(c, f);
	break;
      }
      if (isspace(c))
	continue;
      if (slen + 1 >= scap){
	scap = scap ? scap * 2 : 256;
	seq = (char *) realloc(seq, scap);
      }
      seq[slen++] = c;
    }
  }

  if (seq == NULL)
    seq = (char *) malloc(1);
  seq[slen] = 0;

  *name_out = name;
  *seq_out = seq;
  return 1;
}

/* Interleaved FASTQ counterpart of readSingleFasta: the forward and reverse
   mate of each pair are in one file, paired by matching clone name (via the
   hash table), exactly as in the FASTA path. */
int readInterleavedFastq(FILE *f, int hashtype){
  return readInterleaved(f, FASTQ_FMT, hashtype);
}

/* Parse a read header into its root clone name.
   When sanger_digit_fallback is non-zero (interleaved single-file mode),
   headers lacking explicit FORWARD/REVERSE, /1|/2, Casava 1:/2:, or .F/.R
   tags fall back to stripping the first 'F' or 'R' that appears after a digit
   (legacy Sanger trace naming). In positional two-file mode
   (sanger_digit_fallback == 0), arbitrary internal 'F'/'R' characters (e.g. in
   'SRR123456.1' or flowcell names) are preserved intact. */
static void parse_clone_name(char *clone, const char *end, int sanger_digit_fallback){
  const char *ws = strpbrk(end, " \t");
  size_t id_len = ws ? (size_t)(ws - end) : strlen(end);
  const char *rloc = strstr(end, "REVERSE");
  const char *floc = strstr(end, "FORWARD");

  /* 1. Explicit FORWARD / REVERSE tag */
  if ((rloc != NULL && (size_t)(rloc - end) < id_len) ||
      (floc != NULL && (size_t)(floc - end) < id_len)){
    const char *tag = (rloc != NULL && (size_t)(rloc - end) < id_len) ? rloc : floc;
    size_t pre = (size_t)(tag - end);
    const char *suf = tag + 7; /* strlen("FORWARD") == strlen("REVERSE") == 7 */
    size_t suf_len = (size_t)((end + id_len) - suf);

    if (pre > 0 && (end[pre - 1] == '.' || end[pre - 1] == '_'))
      pre--;
    else if (pre == 0 && suf_len > 0 && (*suf == '.' || *suf == '_')){
      suf++;
      suf_len--;
    }
    memcpy(clone, end, pre);
    memcpy(clone + pre, suf, suf_len);
    clone[pre + suf_len] = 0;
    return;
  }

  /* 2. Trailing /1 or /2 mate suffix on the read ID token */
  if (id_len > 2 && end[id_len - 2] == '/' &&
      (end[id_len - 1] == '1' || end[id_len - 1] == '2')){
    memcpy(clone, end, id_len - 2);
    clone[id_len - 2] = 0;
    return;
  }

  /* 3. Illumina Casava 1.8+ space-delimited mate tag ('<id> 1:N:...' / '<id> 2:N:...') */
  if (ws != NULL){
    const char *desc = ws;
    while (*desc == ' ' || *desc == '\t')
      desc++;
    if ((*desc == '1' || *desc == '2') &&
	(desc[1] == ':' || desc[1] == 0 || isspace((unsigned char)desc[1]))){
      memcpy(clone, end, id_len);
      clone[id_len] = 0;
      return;
    }
  }

  /* 4. Explicit .F/.R or _F/_R suffix on the read ID token */
  if (id_len > 2 && (end[id_len - 2] == '.' || end[id_len - 2] == '_') &&
      (end[id_len - 1] == 'F' || end[id_len - 1] == 'R' ||
       end[id_len - 1] == 'f' || end[id_len - 1] == 'r')){
    memcpy(clone, end, id_len - 2);
    clone[id_len - 2] = 0;
    return;
  }

  /* 5. Legacy Sanger fallback (interleaved mode only): strip first 'F'/'R' after a digit */
  if (sanger_digit_fallback){
    size_t i, j = 0;
    int seen_digit = 0, stripped = 0;
    for (i = 0; i < id_len; i++){
      if (isdigit((unsigned char)end[i]))
	seen_digit = 1;
      if (!stripped && seen_digit && (end[i] == 'F' || end[i] == 'R')){
	stripped = 1;
	continue;
      }
      clone[j++] = end[i];
    }
    clone[j] = 0;
    return;
  }

  memcpy(clone, end, id_len);
  clone[id_len] = 0;
}
int readPaired(FILE *fwd, FILE *rev){
  int cap = 0, n = 0;
  int fwdfmt, revfmt;
  char *fwdname, *fwdseq;
  char *revname, *revseq;

  forwards = NULL;
  reverses = NULL;
  names = NULL;

  fwdfmt = detectFormat(fwd);
  revfmt = detectFormat(rev);

  fprintf(stderr, "Reading paired forward/reverse sequences.\n");

  while (readSeqRecord(fwd, fwdfmt, &fwdname, &fwdseq)){
    char *clone;
    char *revcomp;

    if (!readSeqRecord(rev, revfmt, &revname, &revseq)){
      fprintf(stderr,
	      "Warning: forward file has more reads than reverse; extra forward reads ignored.\n");
      free(fwdname); free(fwdseq);
      break;
    }

    if (n >= cap){
      cap = cap ? cap * 2 : 1024;
      forwards = (char **) realloc(forwards, cap * sizeof(char *));
      reverses = (char **) realloc(reverses, cap * sizeof(char *));
      names    = (char **) realloc(names,    cap * sizeof(char *));
    }

    /* forward read stored as-is */
    forwards[n] = fwdseq;

    /* reverse read stored reverse-complemented */
    revcomp = (char *) malloc(strlen(revseq) + 1);
    rcomp(revseq, revcomp);
    reverses[n] = revcomp;
    free(revseq);

    /* clone identifier for the .names file */
    clone = (char *) malloc(strlen(fwdname) + 1);
    parse_clone_name(clone, fwdname, 0);
    names[n] = clone;

    free(fwdname);
    free(revname);
    n++;

    fprintf(stderr, "\r%d pairs", n);
  }

  /* drain any leftover reverse reads just to report the mismatch */
  if (readSeqRecord(rev, revfmt, &revname, &revseq)){
    fprintf(stderr,
	    "\nWarning: reverse file has more reads than forward; extra reverse reads ignored.\n");
    free(revname); free(revseq);
  }

  fprintf(stderr, "\n[OK] %d forward/reverse pairs read.\n", n);
  return n;
}

void usage(char *prog){
  fprintf(stderr,
"RepeatNet: an ab initio centromeric sequence detection algorithm\n"
"\n"
"Usage: %s [options]\n"
"\n"
"Input (choose one). FASTA and FASTQ are both accepted and auto-detected\n"
"from the first character ('>' = FASTA, '@' = FASTQ):\n"
"  -i, --input FILE         interleaved reads (forward/reverse in one file)\n"
"  -f, --forward FILE       forward reads (use together with --reverse)\n"
"  -r, --reverse FILE       reverse reads (paired by position with --forward)\n"
"\n"
"Parameters:\n"
"  -H, --hash N             hash function type (default 11)\n"
"  -e, --ecut F             edge-weight cutoff (default 0.0)\n"
"  -a, --acut N             absolute co-occurrence cutoff (0 = use --ecut)\n"
"  -c, --ccut N             vertex count cutoff (default 1)\n"
"  -m, --merge              merge reverse-complement k-mers (default)\n"
"  -M, --no-merge           do not merge reverse-complement k-mers\n"
"  -t, --hashtest N         benchmark hash functions 3..N-1 (4 <= N <= 15) and exit\n"
"\n"
"Pipeline stages:\n"
"      --loadwin FILE       load a .winlog produced by an earlier run\n"
"      --loadnames FILE     load a .names file\n"
"      --loadmatrix FILE    load a binary .matrix file\n"
"      --getn FILE          list of vertices whose neighbors to report (with --loadmatrix)\n"
"      --compare            build the co-occurrence graph/matrix\n"
"      --components         split a loaded matrix into connected components\n"
"      --clones FILE        dump clone names for the vertices listed in FILE\n"
"      --trim FILE          drop the windows listed in FILE from a loaded .winlog\n"
"      --edgehist           also write an edge-weight histogram\n"
"      --decode FILE        decode integer window codes back to k-mer strings\n"
"      --encode KMER        print the integer code for a k-mer and exit\n"
"      --help               show this message\n",
	  prog);
}

int hash(char *this_name, int nseq, int type){
  int i;
  int len = strlen(this_name);
  unsigned long sum;
  int index;
  int probes = 0;
  unsigned int a,b;

  if (nseq <= 0){
    fprintf(stderr, "Error: invalid hash table size %d.\n", nseq);
    exit(1);
  }

  sum = 0;
  a=378551;
  b=63689;

  if (type == 0){
    for (i=0;i<len;i++){
      if (this_name[i]!=' ')
	sum += i*this_name[i]+i;
    }
  }
  else if (type == 1){
    for (i=0;i<len;i++){
      if (this_name[i]!=' ')
	sum += this_name[i];
    }  
  }
  else if (type == 2){
    for (i=0;i<len;i++){
      if (this_name[i]!=' ')
	sum += i*this_name[i];
    }
  }
  else if (type == 3){
    for (i=0;i<len;i++){
      if (this_name[i]!=' ')
	sum += this_name[i] * pow(7,i); // rabin-karp style
    }
  }
  else if (type == 4){
    for (i=0;i<len;i++){
      if (this_name[i]!=' ')
	sum += this_name[i] * pow(11,i); // rabin-karp style, part 2
    }
  }
  else if (type == 5){
   for (i=0;i<len;i++){
     sum += sum*a + this_name[i];
     a = a*b; //RShash
   }
  }
  else if (type == 6){
    sum=1315423911;
   for (i=0;i<len;i++){
     sum ^= ((sum<<5) + this_name[i] + (sum>>2)); // JShash
   }
  }
  else if (type == 7){
   for (i=0;i<len;i++){
     unsigned long g;
     sum = (sum << 4) + (unsigned char)this_name[i];
     if ((g = sum & 0xF0000000UL) != 0)
       sum ^= g >> 24;
     sum &= ~g; // ELFhash
   }  
  }
  else if (type == 8){
    a=131;
    for (i=0;i<len;i++){
      sum=(sum*a)+this_name[i]; //bkdrhash
    }
  }
  else if (type == 9){
    for (i=0;i<len;i++){
      sum = this_name[i] + (sum<<6) + (sum<<16) - sum; //sdbmhash
    }
  }
  else if (type == 10){
    for (i=0;i<len;i++){
      sum = ((sum<<5) + sum) + this_name[i]; // djb
    }
    
  }
  else if (type == 11){
    for (i=0;i<len;i++){
      sum=((sum<<5)^(sum>>27))^this_name[i]; //DEK
    }
  }
  else if (type == 12){
    for (i=0;i<len;i++){
      sum = sum<<7 ^ this_name[i];
    }
  }
  else if (type == 13){
    for (i=0;i<len;i++){
      a=0x811C9DC5;
      sum*=a;
      sum^=this_name[i]; // fnv
    }
  }
  else if (type == 14){
    for (i=0;i<len;i++){
      sum ^= ((i&1) == 0)?((sum<<7)^this_name[i]^(sum>>3)):
	(~((sum<<11)^this_name[i]^(sum>>5))); //ap
    }
  }    

  
  index = sum % nseq;

  
  while (names[index] != NULL && strcmp(names[index], this_name)){
    collisions++;
    if (++probes >= nseq){
      fprintf(stderr, "Error: clone hash table is full (%d entries).\n", nseq);
      exit(1);
    }
    index++;
    if (index == nseq)
      index = 0;
  }

  return index;

}

void end2clone(char *clone, char *end){
  parse_clone_name(clone, end, 1);
}


void rcomp(char *window, char *rcomp){
  /* reverse complement */
  int i;
  int len = strlen(window);
  for (i=0;i<len;i++)
    switch (toupper(window[i])){
    case 'A':
      rcomp[len-i-1] = 'T';
      break;
    case 'C':
      rcomp[len-i-1] = 'G';
      break;
    case 'G':
      rcomp[len-i-1] = 'C';
      break;
    case 'T':
      rcomp[len-i-1] = 'A';
      break;
    default: // may be N
      rcomp[len-i-1] = window[i];
      break;
    }    
  rcomp[len] = 0;
}


int isReverse(char *name){
  const char *ws = strpbrk(name, " \t");
  size_t id_len = ws ? (size_t)(ws - name) : strlen(name);
  size_t i;
  int isNum = 0;

  if (strstr(name, "REVERSE"))
    return 1;
  if (strstr(name, "FORWARD"))
    return 0;

  /* /1 or /2 suffix on the read ID token */
  if (id_len > 2 && name[id_len - 2] == '/'){
    if (name[id_len - 1] == '2')
      return 1;
    if (name[id_len - 1] == '1')
      return 0;
  }

  /* Illumina Casava 1.8+ '<id> 1:N:...' / '<id> 2:N:...' */
  if (ws != NULL){
    const char *desc = ws;
    while (*desc == ' ' || *desc == '\t')
      desc++;
    if ((*desc == '1' || *desc == '2') &&
	(desc[1] == ':' || desc[1] == 0 || isspace((unsigned char)desc[1])))
      return (*desc == '2') ? 1 : 0;
  }

  /* Explicit .F/.R or _F/_R suffix */
  if (id_len > 2 && (name[id_len - 2] == '.' || name[id_len - 2] == '_')){
    if (name[id_len - 1] == 'R' || name[id_len - 1] == 'r')
      return 1;
    if (name[id_len - 1] == 'F' || name[id_len - 1] == 'f')
      return 0;
  }

  /* Legacy Sanger trace fallback: 'F' or 'R' after a digit in the ID token */
  for (i = 0; i < id_len; i++){
    if (isdigit((unsigned char)name[i]))
      isNum = 1;
    if (isNum && name[i] == 'R')
      return 1;
    if (isNum && name[i] == 'F')
      return 0;
  }
  
  return 0;
}

int encode_window(char *window){
  /* 2-bit encoding: A:0, C:1, G:2, T:3, packed MSB-first. */
  return encode_window2(window);
}

int encode_window2(char *window){
  int len = strlen(window);
  unsigned int code;
  //int totalbits = sizeof(int) * 8;
  unsigned int this;
  int shiftleft;
  //int shiftright;
  int i;
  unsigned int left; //, right;

  code = 0;
  
  for (i=0;i<len;i++){
    this = cindex(window[i]);
    shiftleft = 2*(len-i-1);


    left = this << shiftleft;
    code = code | left;
  }
  return code;
}

int revcomp_encoded(unsigned int code){
  /* Decode to text, reverse-complement, then re-encode. */
  char thiswin[20];
  char reverse[20];

  decode_window(code, thiswin);
  rcomp(thiswin, reverse);
  return encode_window2(reverse);
}


unsigned int cindex(char ch){
  unsigned int this;
  switch(toupper(ch)){
  case 'A':
    this = 0;
    break;
  case 'C':
    this = 1;
    break;
  case 'G':
    this = 2;
    break;
  case 'T':
    this = 3;
    break;
  default:
    assert(0);
    break;
  }
  return this;
}

char reverseindex(int code){
  char ch;
  switch(code){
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

int getWindow(char *genome, int glen, char *window, int win_start){
  int i;
  int win_end;
  
  if (win_start < 0 || win_start >= glen)
    return 0;
  win_end = win_start+WS;
  if (win_end > glen)
    return 0;
  for (i=win_start;i<win_end;i++){
    char c = genome[i];
    if (c != 'A' && c != 'C' && c != 'G' && c != 'T' &&
	c != 'a' && c != 'c' && c != 'g' && c != 't'){
      return 0;
    }
    window[i-win_start] = c;
    
  }

  window[i-win_start] = 0;


  return 1;
}

void do_end(int index, int orient){
  char *window;
  int i;
  int willdo;
  int flen;
  int code;
  if (orient == FORWARD)
    flen = strlen(forwards[index]);
  else
    flen = strlen(reverses[index]);

  /* getWindow writes WS characters plus a terminating '\0' at window[WS],
     so the buffer needs WS+1 bytes. */
  window = (char *) malloc(sizeof(char)*(WS+1));

  i=0;
  if (orient == FORWARD){
    while (i<flen-WS+1){
      willdo = getWindow(forwards[index], flen, window, i);  
      
      if (willdo){
	code = encode_window(window);
	windowflag[code] = index;
      }
      i++;
    }
  }

  else{
    while (i<flen-WS+1){
      willdo = getWindow(reverses[index], flen, window, i);  
      if (willdo){
	code = encode_window(window);
	if (windowflag[code] == index){
	  // index is the sequence number 0...nseqs-1
	  // code is the window code AAA..AA=0, etc.
	  //printf("DOUBLE SIDED %s\n", window);
	  insert_wloc(&(winlocs[code]), index, code, CREATE);
	}
      }
      i++;
    }
  }

  free(window);
}

void insert_wloc(struct wpair **winloc, int index, int code, int mode){
  //printf("Code: %d\t index: %d\n", code, index);
  struct wpair *new;
  
  if ((*winloc) == NULL){
    (*winloc) = (struct wpair *) malloc(sizeof(struct wpair));
    (*winloc)->id = index;
    (*winloc)->next = NULL;
    if (mode == CREATE)
      windowcnt[code]++;
    //printf("insert %d\tcnt %d\t code %d\n", index, windowcnt[code], code);
    return;
  }
  
  if ((*winloc)->id == index) // no double insertions
    return;
  
  new = (struct wpair *) malloc(sizeof(struct wpair));
  new->id = index;
  new->next = (*winloc);
  if (new->id > (*winloc)->id)
    WINORDER = DESCENDING;
  else
    WINORDER = ASCENDING;


  (*winloc) = new;
  if (mode == CREATE)
    windowcnt[code]++;
  //printf("insert %d\tcnt %d\t code %d\n", index, windowcnt[code], code);

}


void compare_wloc(struct wpair *wloc1, struct wpair *wloc2, int *eboth){
  struct wpair *w1, *w2;
  int eb;

  eb = 0;

  w1 = wloc1;
  w2 = wloc2;

  // they are both sorted in DESCENDING ORDER if mode == 0
  
  //printf("Mode : %s\n", WINORDER==ASCENDING ? "ascending" : "descending");

  if (WINORDER == ASCENDING){

    while (w1!=NULL && w2!=NULL){
      //printf("Check %d with %d\n", w1->id, w2->id);
      //getchar();
      if (w1->id == w2->id){
	eb++;
	w1=w1->next;
	w2=w2->next;
      }
      
      else if (w1->id < w2->id){
	// we wont find w1.id in the rest of w2 anyway
	w1=w1->next;
      }
      else{
	// we wont find w2.id in the rest of w1 anyway
	w2=w2->next;
      }
      
    }
  }

  else{ // if descending
    while (w1!=NULL && w2!=NULL){
      //printf("Check %d with %d\n", w1->id, w2->id);
      //getchar();
      if (w1->id == w2->id){
	eb++;
	w1=w1->next;
	w2=w2->next;
      }
      
      else if (w1->id < w2->id){
	// we wont find w2.id in the rest of w1 anyway
	w2=w2->next;
      }
      else{
	// we wont find w1.id in the rest of w2 anyway
	w1=w1->next;
      }
      
    }
  }


  (*eboth) = eb;
}

void dumpwins(FILE *winlog, int index){
  struct wpair *w1;
  w1 = winlocs[index];

  fwrite(&index, sizeof(int), 1, winlog);
  fwrite(&(windowcnt[index]), sizeof(int), 1, winlog);
  while (w1!=NULL){
    fwrite(&(w1->id), sizeof(int), 1, winlog);
    w1=w1->next;
  }
  //fwrite(&separator, sizeof(int), 1, winlog);
}

void loadwins(FILE *winlog){
  int cnt;
  int index;
  int myid;
  char ch;
  int i;
  int status;

  if (fscanf(winlog, "%d", &WS) != 1 || WS <= 0 || WS >= 16 ||
      fscanf(winlog, "%c", &ch) != 1){
    fprintf(stderr, "Error: malformed .winlog header.\n");
    exit(1);
  }

  wincnt = pow(4, WS);
  printf("read WS %d\twincnt %d\n", WS, wincnt);
  winlocs = (struct wpair **)malloc(sizeof(struct wpair *)*wincnt);
  windowflag = (int *) malloc(sizeof(int)*wincnt);
  windowcnt = (int *) malloc(sizeof(int)*wincnt);


  for (i=0;i<wincnt;i++){
    winlocs[i]=NULL;
    windowflag[i] = -1;
    windowcnt[i] = 0;
  }
  
  

  while (!feof(winlog)){
    status = fread(&index, sizeof(int), 1, winlog);
    if (status == 0)
      break;
    if (fread(&cnt, sizeof(int), 1, winlog) != 1 ||
	index < 0 || index >= wincnt || cnt < 0){
      fprintf(stderr, "Error: malformed .winlog record.\n");
      exit(1);
    }
    windowcnt[index] = cnt;
    for (i=0;i<cnt;i++){
      if (fread(&myid, sizeof(int), 1, winlog) != 1){
	fprintf(stderr, "Error: truncated .winlog record.\n");
	exit(1);
      }
      insert_wloc(&(winlocs[index]), myid, index, LOAD);      
    }   
  }

}


void do_loaded(FILE *in, char *fname){
  FILE *histogram;
  int i;
  char *fname2;
  
  fprintf(stdout, "Loading windows...");
  fflush(stdout);

  loadwins(in);
  
  fname2 = fmt_path("%s.histogram", fname);
  histogram = myfopen(fname2, "w");
  free(fname2);
  
  for (i=0;i<wincnt;i++){
    fprintf(histogram, "%d\n", windowcnt[i]);
  }
  fclose(histogram);
  fprintf(stdout, "\nWindows loaded.\n");
  
}

void decode_window(int code, char *window){
  int i;
  int shiftleft, shiftright;
  unsigned int left, right;
  int totalbits = sizeof(int)*8;
  for (i=0;i<WS;i++){
    shiftleft = totalbits - 2*WS + 2*i;
    shiftright = totalbits - 2;
    /* shift on an unsigned value: shifting into the sign bit of a signed
       int is undefined behavior. */
    left = (unsigned int)code << shiftleft;
    right = left >> shiftright;
    window[i] = reverseindex(right);
  }
  window[WS]=0;
}



void compare(char *fname, int hashtype, float ecut, int ccut, int acut, int merge){
  int i,j ;
  char *fname2;
  char *cuttag;
  FILE *graph, *matlog, *edgelog = NULL;
  int e1, e2, eboth;
  float eweight;
  float thiscut=ecut;
  int dumped=-12345;
  const char *msuffix = merge ? ".merged" : "";

  if (merge)
    compactwins();
  
  if (acut!=0) thiscut=acut;
  
  fprintf(stdout, "acut: %d\nthiscut: %d\n", acut, (int)thiscut);

  cuttag = (acut != 0) ? fmt_path("a%d", acut) : fmt_path("e%d", (int)(ecut * 100));

  fname2 = fmt_path("%s.h%d.cut%d.%s%s.viz", fname, hashtype, ccut, cuttag, msuffix);
  graph = myfopen(fname2, "w");
  free(fname2);

  fname2 = fmt_path("%s.h%d.cut%d.%s%s.matrix", fname, hashtype, ccut, cuttag, msuffix);
  matlog = myfopen(fname2, "w");
  free(fname2);


  if (EDGEHIST){
    fname2 = fmt_path("%s.h%d.cut%d.%s%s.edges", fname, hashtype, ccut, cuttag, msuffix);
    edgelog = myfopen(fname2, "w");
    free(fname2);
  }
  free(cuttag);


  fprintf(graph, "graph G{\n");
  //fprintf(graph, "\tnode[style=filled,label=\"\"];\n");

  // NOTE: THE FILE HEADER CHANGED BY 4 BYTES 
  // ALSO WS IS NOW WRITTEN BINARY

  fwrite(&dumped, sizeof(int), 1 , matlog);
  dumped = 0;

  fwrite(&WS, sizeof(int), 1 , matlog);
  //fprintf(matlog,"%d\n",WS);

  printf("Mode : %s\n", WINORDER==ASCENDING ? "ascending" : "descending");


  fprintf(stdout, "Comparing...");
  fflush(stdout);

  /* Only windows with an occupied location list and count >= ccut can
     produce an edge, and there are far fewer of those than the 4^WS slots.
     Collect them once (in ascending index order, so i<j is preserved) and
     compare only those pairs instead of scanning the whole space. */
  int *active = (int *) malloc(sizeof(int) * wincnt);
  int nactive = 0;
  for (i=0;i<wincnt;i++)
    if (windowcnt[i] >= ccut && winlocs[i] != NULL)
      active[nactive++] = i;

  int ai, aj;
  for (ai=0; ai<nactive; ai++){
    i = active[ai];
    for (aj=ai+1; aj<nactive; aj++){
      j = active[aj];

      compare_wloc(winlocs[i], winlocs[j], &eboth);

      e1 = windowcnt[i];
      e2 = windowcnt[j];

      eweight = 2*(float)eboth/(float)(e1+e2);

      int pass_edge;
      if (acut > 0)
	pass_edge = (eboth >= acut);
      else if (ecut > 0.0f)
	pass_edge = (eboth > 0 && eweight >= ecut);
      else
	pass_edge = (eboth > 0);

      if (pass_edge){
	fprintf(graph, "\t%d -- %d;\n", i, j);
	fwrite(&i,sizeof(int),1,matlog);
	fwrite(&j,sizeof(int),1,matlog);
	fwrite(&eboth,sizeof(int),1,matlog);
	dumped++;
	if(EDGEHIST)
	  fprintf(edgelog, "%d\n", eboth);
      }
    }
  }

  free(active);

  fprintf(graph, "}\n");
  fclose(graph);

  // replace dump count
  rewind(matlog);
  fwrite(&dumped, sizeof(int), 1 , matlog);

  fclose(matlog);
  if (EDGEHIST)
    fclose(edgelog);
  printf("matsize: %d\nWS: %d\n", dumped, WS);

  fprintf(stdout, "\nCompared...\n");

}

void compactwins(void){
  // concatenate linked lists of kmers that are revcomp'ed
  // use concatlocations from pfast
  // do this for loaded wins for now.
  // the numbers are in ASCENDING ORDER

  int i;
  int rci;

  fprintf(stdout, "Merging...");

  for (i=0;i<wincnt;i++){
    if (windowcnt[i]==0)
      continue;
    rci = revcomp_encoded(i);
    if (windowcnt[rci]==0)
      continue;
    if (rci<=i)
      continue;
    merge(i, rci);
  }
  
  fprintf(stdout, "\nMerged.\n");
}

void merge(int i, int rci){
  struct wpair *w1, *w2, *new, *w1p;
  int dup = 0;
  // winloc_f = winloc_f+winloc_r
  w1 = winlocs[i];
  w1p = w1;
  w2 = winlocs[rci];
  

  if (WINORDER == ASCENDING){
    while (w2 != NULL){
      if (w2->id < w1->id){
	new = (struct wpair *) malloc(sizeof(struct wpair));
	new->id = w2->id;
	new->next = w1;
	if (w1p == winlocs[i] && w1p->id > new->id){
	  winlocs[i] = new;
	  w1p = winlocs[i];
	  w1 = winlocs[i];
	}
	else{
	  w1p->next = new;
	  w1 = new;
	}
	w2 = w2->next;
      } 
      else if (w2->id > w1->id){
	// no copy here, w2 stays the same, w1 moves
	w1p = w1;
	w1 = w1->next;
      }
      else{
	// they are equal; move along
	dup++;
	w1p = w1;
	w1 = w1->next;
	w2 = w2->next;
      }
      if (w1p->next==NULL && w2!=NULL){
	w1p->next = copyWins(w2);
	break;
      }
    }
  }
  
  else{
    while (w2 != NULL){
      if (w2->id > w1->id){
	new = (struct wpair *) malloc(sizeof(struct wpair));
	new->id = w2->id;
	new->next = w1;
	if (w1p == winlocs[i]  && w1p->id < new->id){
	  winlocs[i] = new;
	  w1p = winlocs[i];
	  w1 = winlocs[i];
	}
	else{
	  w1p->next = new;
	  w1 = new;
	}
	w2 = w2->next;
      } 
      else if (w2->id < w1->id){
	// no copy here, w2 stays the same, w1 moves
	w1p = w1;
	w1 = w1->next;
      }
      else{
	// they are equal; move along
	dup++;
	w1p = w1;
	w1 = w1->next;
	w2 = w2->next;
      }
      if (w1p->next==NULL && w2!=NULL){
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

struct wpair *copyWins(struct wpair *w){
  struct wpair *new;
  struct wpair *ret;
  struct wpair *this;
  struct wpair *current;

  if (w==NULL)
    return NULL;
 
  new = (struct wpair *) malloc(sizeof(struct wpair));
  new->id = w->id;

  new->next = NULL;
  ret = new;
  this = ret;
  current = w->next;

  while(current != NULL){
    new = (struct wpair *) malloc(sizeof(struct wpair));
    new->id = current->id;
    new->next = NULL;
    this->next = new;
    this = this->next;
    current = current->next;
  }

  return ret;
}

void freewins(struct wpair *w){
  struct wpair *tmp;
  while (w!=NULL){
    tmp = w->next;
    free(w);
    w = tmp;
  }
}

int loadMatrix(char *fname, char *fname2){
  FILE *matlog;
  FILE *neighbor;
  FILE *nfile = NULL;
  char *name;
  int i, j, eboth;
  int *nsearch = NULL;
  int ncap = 0, cnt = 0;
  int val;
  int k;
  unsigned char *is_query = NULL;
  unsigned char *in_neighbors = NULL;
  FILE *degrees;
  int *matdegrees;
  int status;
  int dumped;
  int loadcnt;

  fprintf(stdout, "Loading matrix...");
  fflush(stdout);

  matlog = myfopen(fname, "r");

  if (fname2 != NULL && fname2[0] != 0){
    neighbor = myfopen(fname2, "r");
    while (fscanf(neighbor, "%d", &val) > 0){
      if (cnt >= ncap){
	ncap = ncap ? ncap * 2 : 256;
	nsearch = (int *) realloc(nsearch, (size_t)ncap * sizeof(int));
      }
      nsearch[cnt++] = val;
      printf("Look for: %d\n", val);
    }
    fclose(neighbor);
    name = fmt_path("%s.neighbors", fname2);
    nfile = myfopen(name, "w");
    free(name);
  }


  if (fread(&dumped, sizeof(int), 1, matlog) != 1 ||
      fread(&WS, sizeof(int), 1, matlog) != 1 ||
      dumped < 0 || WS <= 0 || WS >= 16){
    fprintf(stderr, "Error: malformed matrix header in %s\n", fname);
    exit(1);
  }

  printf("matsize: %d\nWS: %d\n", dumped, WS);

  interactions = (struct imatrix *) malloc(sizeof(struct imatrix) * (size_t)(dumped ? dumped : 1));
  loadcnt = 0;

  wincnt = 1 << (2 * WS);
  
  matdegrees = (int *) calloc(wincnt, sizeof(int));

  if (nfile != NULL){
    is_query = (unsigned char *) calloc(wincnt, sizeof(unsigned char));
    in_neighbors = (unsigned char *) calloc(wincnt, sizeof(unsigned char));
    for (k = 0; k < cnt; k++){
      if (nsearch[k] >= 0 && nsearch[k] < wincnt){
	is_query[nsearch[k]] = 1;
	in_neighbors[nsearch[k]] = 1;
      }
    }
  }

  while (!feof(matlog)){
    status = fread(&i, sizeof(int), 1, matlog);
    if (status == 0) break;
    if (fread(&j, sizeof(int), 1, matlog) != 1 ||
	fread(&eboth, sizeof(int), 1, matlog) != 1)
      break;
    if (i < 0 || i >= wincnt || j < 0 || j >= wincnt || loadcnt >= dumped)
      continue;
    matdegrees[i]++; matdegrees[j]++;

    interactions[loadcnt].i = i;
    interactions[loadcnt].j = j;
    interactions[loadcnt++].eweight = eboth;

    if (is_query != NULL){
      if (is_query[i])
	in_neighbors[j] = 1;
      if (is_query[j])
	in_neighbors[i] = 1;
    }
  }
  fclose(matlog);
  if (nfile != NULL){
    for (i = 0; i < wincnt; i++)
      if (in_neighbors[i])
	fprintf(nfile, "%d\n", i);
    fclose(nfile);
  }
  free(is_query);
  free(in_neighbors);
  free(nsearch);
  fprintf(stdout, "\nMatrix loaded.\n");

  name = fmt_path("%s.degrees", fname);
  degrees = myfopen(name, "w");
  free(name);
  for (i=0;i<wincnt;i++) 
    if (matdegrees[i]!=0)
      fprintf(degrees, "%d\t%d\n", i, matdegrees[i]);
  fclose(degrees);

  free(matdegrees);

  return loadcnt;

}

FILE *myfopen(char *fname, char *mode){
  FILE *ret;
  ret = fopen(fname, mode);
  if (ret == 0){
    fprintf(stderr, "File %s not found.\n", fname);
    exit(1);
  }
  return ret;
}

void decode_wins(FILE *in, char *fname){
  int i;
  char decoded[20];
  FILE *out;
  char *name;
  name = fmt_path("%s.decoded", fname);
  out = myfopen(name, "w");
  free(name);

  while (fscanf(in, "%d", &i)>0){
    if (i < 0 || i >= (1 << (2 * WS)))
      continue;
    decode_window(i, decoded);
    fprintf(out, ">%d\n%s\n", i, decoded);
  }
  fclose(out);
}

void dumpclones(char *fname){
  FILE *in;
  FILE *out;
  int i, rci;
  char *name;
  struct wpair *w1, *w2;
  unsigned char *dumped_win;

  if (names == NULL){
    fprintf(stderr, "Error: --loadnames is required when using --clones.\n");
    free_win_arrays();
    exit(1);
  }

  name = (char *) malloc(strlen(fname) + sizeof(".clones"));
  sprintf(name, "%s.clones", fname);
  
  in = myfopen(fname, "r");
  out = myfopen(name, "w");
  free(name);

  dumped_win = (unsigned char *) calloc(wincnt, sizeof(unsigned char));
  
  while(fscanf(in, "%d", &i) > 0) {
    if (i < 0 || i >= wincnt){
      fprintf(stderr, "Warning: ignoring out-of-range vertex id %d\n", i);
      continue;
    }
    if (dumped_win[i])
      continue;

    rci = revcomp_encoded(i);
    printf("Clones for: %d (revcomp: %d)\n", i, rci);

    w1 = (windowcnt[i] != 0) ? winlocs[i] : NULL;
    w2 = (rci != i && !dumped_win[rci] && windowcnt[rci] != 0) ? winlocs[rci] : NULL;
    dumped_win[i] = 1;
    dumped_win[rci] = 1;

    while (w1 != NULL || w2 != NULL){
      int id;
      if (w1 != NULL && w2 != NULL && w1->id == w2->id){
	id = w1->id;
	w1 = w1->next;
	w2 = w2->next;
      }
      else if (w2 == NULL || (w1 != NULL &&
	       (WINORDER == ASCENDING ? (w1->id < w2->id) : (w1->id > w2->id)))){
	id = w1->id;
	w1 = w1->next;
      }
      else{
	id = w2->id;
	w2 = w2->next;
      }
      if (id >= 0 && id < nseq && names[id] != NULL)
	fprintf(out, "%s\n", names[id]);
    }
  }
  free(dumped_win);
  fclose(in); fclose(out);
}


void loadNames(char *fname){
  FILE *in; 
  int i;
  in = myfopen(fname, "r");

  if (fscanf(in, "%d", &nseq) != 1 || nseq < 0){
    fprintf(stderr, "Error: malformed .names header in %s\n", fname);
    fclose(in);
    exit(1);
  }
  names = (char **) calloc((size_t)(nseq ? nseq : 1), sizeof(char *));
  fprintf(stdout, "Loading %d names...", nseq);
  fflush(stdout);

  while (fscanf(in, "%d", &i) == 1){
    int c, cap = 0, len = 0;
    char *buf = NULL;
    while ((c = fgetc(in)) != EOF && (c == ' ' || c == '\t'))
      ;
    while (c != EOF && !isspace((unsigned char)c)){
      if (len + 1 >= cap){
	cap = cap ? cap * 2 : 128;
	buf = (char *) realloc(buf, (size_t)cap);
      }
      buf[len++] = (char)c;
      c = fgetc(in);
    }
    if (buf == NULL)
      break;
    buf[len] = 0;
    if (i >= 0 && i < nseq){
      free(names[i]);
      names[i] = buf;
    }
    else{
      free(buf);
    }
  }
  
  fclose(in);

  fprintf(stdout, "\nNames loaded.\n");
}


//gozde modifications

#define UNCLUSTERED 0 //sequence is not in a connected component
#define SEQ_EXISTS 1    //sequence exists in the graph
#define NULL_SEQ_ID -1

//sequence Node
typedef struct listNode{
  int seqId;
  struct listNode* next;
}_listNode;

//interaction Node
typedef struct interNode{
  int v1;
  int v2;
  int w;
  struct interNode* next;
}_interNode;

static int cmp_int(const void *a, const void *b){
  int va = *(const int *)a;
  int vb = *(const int *)b;
  return (va > vb) - (va < vb);
}

void connComp(int matrixcnt, int wincnt){

  struct timeval start, end;
  gettimeofday(&start, NULL);  

  printf("Computing connected components...\n");

  //first find the number of nodes in the graph
  int* seqs = (int*) calloc(wincnt, sizeof(int));
  int numNodes = 0;
  int v1, v2, w;
  int tmp;

  for (tmp = 0; tmp < matrixcnt; tmp++) {
    v1 = interactions[tmp].i;
    v2 = interactions[tmp].j;
    w = interactions[tmp].eweight;
    seqs[v1] = SEQ_EXISTS;
    seqs[v2] = SEQ_EXISTS;
  } 

  for (tmp = 0; tmp < wincnt; tmp++) {
    if (seqs[tmp] == SEQ_EXISTS)
      numNodes++;
  }

  free(seqs);

  printf("total number of nodes in the graph:%d\ntotal number of interactions:%d\n", numNodes, matrixcnt);

  //keep an array to keep the component of each node
  int* seqComp = (int*) calloc(wincnt, sizeof(int));
  
  //keep the components in a two dimensional listNode array
  struct listNode** components = (struct listNode**) calloc((size_t)(numNodes+1), sizeof(struct listNode*));

  //keep the last elements of components in a one dimensional listNode array
  struct listNode** lastNodes = (struct listNode**) calloc((size_t)(numNodes+1), sizeof(struct listNode*));

  //keep the interaction data in a two dimensional interNode array
  struct interNode** interNodes = (struct interNode**) calloc((size_t)(numNodes+1), sizeof(struct interNode*));
  //keep the last elements of interactions in a one dimensional interNode array
  struct interNode** lastInterNodes = (struct interNode**) calloc((size_t)(numNodes+1), sizeof(struct interNode*));
  
  int numComponents = 0; //current number of components

  struct listNode *compItr, *newNode, *newNode2;
  int seq1Comp, seq2Comp;
  struct interNode *interNodesItr, *newInterNode;

  int k;
  for (k = 0; k < matrixcnt; k++) {
    
    v1 = interactions[k].i;
    v2 = interactions[k].j;
    w  = interactions[k].eweight;
    
    //create the new interaction node
    newInterNode = (struct interNode*) malloc(sizeof(struct interNode));
    newInterNode -> v1 = v1;
    newInterNode -> v2 = v2;
    newInterNode -> w = w;
    newInterNode -> next = NULL;

    //if both sequences are not clustered, put them in a new cluster
    if (seqComp[v1] == UNCLUSTERED && seqComp[v2] == UNCLUSTERED) {
      numComponents++;
      newNode = (struct listNode*) malloc(sizeof(struct listNode));
      newNode -> seqId = v1;
      components[numComponents] = newNode;
      newNode2 = (struct listNode*) malloc(sizeof(struct listNode));
      newNode2 -> seqId = v2;
      newNode2 -> next = NULL;
      components[numComponents] -> next = newNode2;
      lastNodes[numComponents] = newNode2;
      seqComp[v1] = numComponents;
      seqComp[v2] = numComponents;  
      //arrange interaction nodes
      interNodes[numComponents] = newInterNode;
      lastInterNodes[numComponents] = interNodes[numComponents];
    }

    //if one of the sequences is clustered, put the other one in that cluster
    //go to the end of the linked list where v1 resides and put v2
    else if (seqComp[v1] != UNCLUSTERED && seqComp[v2] == UNCLUSTERED) {
      seq1Comp = seqComp[v1];
      newNode = (struct listNode*) malloc(sizeof(struct listNode));
      newNode -> seqId = v2;
      newNode -> next = NULL;
      lastNodes[seq1Comp] -> next = newNode;
      lastNodes[seq1Comp] = newNode;
      seqComp[v2] = seq1Comp;
      //arrange interaction nodes
      lastInterNodes[seq1Comp] -> next = newInterNode;
      lastInterNodes[seq1Comp] = newInterNode;      
    }

    //go to the end of the linked list where v2 resides and put v1
    else if (seqComp[v1] == UNCLUSTERED && seqComp[v2] != UNCLUSTERED) {
      seq2Comp = seqComp[v2];
      newNode = (struct listNode*) malloc(sizeof(struct listNode));
      newNode -> seqId = v1;
      newNode -> next = NULL;
      lastNodes[seq2Comp] -> next = newNode;
      lastNodes[seq2Comp] = newNode;
      seqComp[v1] = seq2Comp;
      //arrange interaction nodes
      lastInterNodes[seq2Comp] -> next = newInterNode;
      lastInterNodes[seq2Comp] = newInterNode;      
    }

    //if both sequences are already in connected components,
    //combine their components
    //add the component of v2 to the end of the component of v1
    //if only they aren't in the same component already
    else if ((seqComp[v1] != UNCLUSTERED && seqComp[v2] != UNCLUSTERED) && 
        (seqComp[v1] != seqComp[v2])) {
      seq1Comp = seqComp[v1];
      seq2Comp = seqComp[v2];
      //update the components of each seq in the about-to-be-deleted component
      compItr = components[seq2Comp];
      while (compItr != NULL) {
        seqComp[compItr->seqId] = seq1Comp;
        compItr = compItr -> next;
      }
      //combine the components and update the lastNodes array
      lastNodes[seq1Comp] -> next = components[seq2Comp];
      lastNodes[seq1Comp] = lastNodes[seq2Comp];      
      components[seq2Comp] = NULL;
      lastNodes[seq2Comp] = NULL;
      //arrange interaction nodes
      lastInterNodes[seq1Comp] -> next = interNodes[seq2Comp];
      lastInterNodes[seq2Comp] -> next = newInterNode;
      lastInterNodes[seq1Comp] = newInterNode;
      interNodes[seq2Comp] = NULL;
      lastInterNodes[seq2Comp] = NULL;
    }

    //if both sequences are already in the same connected component,
    //record their interaction info only
    else if ((seqComp[v1] != UNCLUSTERED && seqComp[v2] != UNCLUSTERED) &&
      (seqComp[v1] == seqComp[v2])) {
      seq1Comp = seqComp[v1];
      lastInterNodes[seq1Comp] -> next = newInterNode;
      lastInterNodes[seq1Comp] = newInterNode;
    }
  }  


  //print the components info into files
  FILE *matlog;
  FILE *matviz;
  FILE *mattxt;
  char fname[300];
  int dumped;
  int ncomponents = 1; //the actual number of components, after merges
  char window1[20];
  char window2[20];
  int *compIds = (int *) malloc((size_t)(numNodes ? numNodes : 1) * sizeof(int));

  for (tmp = 1; tmp <= numComponents; tmp++) {
    interNodesItr = interNodes[tmp];
    if (interNodesItr != NULL) {
      int nids = 0;
      int m;

      snprintf(fname, sizeof(fname), "component-%d.matrix", ncomponents);
      matlog = myfopen(fname, "w");
      snprintf(fname, sizeof(fname), "component-%d.viz", ncomponents);
      matviz = myfopen(fname, "w");
      snprintf(fname, sizeof(fname), "component-%d.txt", ncomponents);
      mattxt = myfopen(fname, "w");

      fprintf(matviz, "subgraph cluster%d{\n", ncomponents);
      fprintf(matviz, "\tlabel = \"Cluster #%d\";\n", ncomponents);
      dumped = 0;
      fwrite(&dumped, sizeof(int), 1 , matlog);
      fwrite(&WS, sizeof(int), 1, matlog);
      
      while(interNodesItr != NULL){
	struct interNode *nextInter = interNodesItr->next;
        dumped++;
        fwrite(&(interNodesItr->v1), sizeof(int), 1, matlog);
        fwrite(&(interNodesItr->v2), sizeof(int), 1, matlog);
        fwrite(&(interNodesItr->w), sizeof(int), 1, matlog);  
   
        decode_window(interNodesItr->v1, window1);
        decode_window(interNodesItr->v2, window2);
        fprintf(matviz, "\t%s\t--\t%s;\n", window1, window2);

	free(interNodesItr);
        interNodesItr = nextInter;
      }

      /* Write unique, lexicographically sorted k-mers directly from components[tmp].
         Because 2-bit codes pack A=0 < C=1 < G=2 < T=3 MSB-first, ascending integer
         order is identical to ASCII lexicographical order. */
      compItr = components[tmp];
      while (compItr != NULL){
	struct listNode *nextComp = compItr->next;
	compIds[nids++] = compItr->seqId;
	free(compItr);
	compItr = nextComp;
      }
      qsort(compIds, (size_t)nids, sizeof(int), cmp_int);
      for (m = 0; m < nids; m++){
	if (m == 0 || compIds[m] != compIds[m - 1]){
	  decode_window(compIds[m], window1);
	  fprintf(mattxt, "%s\n", window1);
	}
      }

      fprintf(stdout, "Component %d\tdumped:%d\n", ncomponents, dumped);
      fprintf(matviz, "}\n");
      rewind(matlog);
      fwrite(&dumped, sizeof(int), 1 , matlog);
      fclose(matlog);
      fclose(matviz);
      fclose(mattxt);
      ncomponents++;
    }
  }

  /* Remove contiguous stale component-N.* files left by any previous run in CWD */
  for (tmp = ncomponents; ; tmp++){
    int removed_any = 0;
    snprintf(fname, sizeof(fname), "component-%d.matrix", tmp);
    if (access(fname, F_OK) == 0 && remove(fname) == 0) removed_any = 1;
    snprintf(fname, sizeof(fname), "component-%d.viz", tmp);
    if (access(fname, F_OK) == 0 && remove(fname) == 0) removed_any = 1;
    snprintf(fname, sizeof(fname), "component-%d.txt", tmp);
    if (access(fname, F_OK) == 0 && remove(fname) == 0) removed_any = 1;
    if (!removed_any)
      break;
  }

  free(compIds);
  free(seqComp);
  free(components);
  free(lastNodes);
  free(interNodes);
  free(lastInterNodes);

  gettimeofday(&end, NULL);
  printf("\n***************\nComponents computation: %ld microseconds.\n",
	 elapsed_usec(&start, &end));
  
}
//gozde modifications end



void trimwins(char *fname, int hashtype, char *trimwinfile){
  char *prefix;
  char *outname;
  char *dumpname;
  size_t flen, plen;
  FILE *winlog;
  FILE *trimfile;
  FILE *dumphist;
  int i,j;
  int this;
  int cnt;
  int *trim;
  int breakthis;

  printf("Trimming...\n");

  if (trimwinfile == NULL || trimwinfile[0] == 0){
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

  outname  = fmt_path("%s-%s.winlog", prefix, trimwinfile);
  dumpname = fmt_path("%s-%s.h%d.dump", prefix, trimwinfile, hashtype);
  free(prefix);

  trimfile = myfopen(trimwinfile, "r");
  
  cnt = 0;
  while (fscanf(trimfile, "%d", &this)  > 0) cnt++;
  rewind(trimfile);
  cnt = cnt*2;
  trim = (int *) malloc(sizeof(int)*(size_t)(cnt ? cnt : 1));

  wincnt = 1 << (2 * WS);

  i = 0;
  while (fscanf(trimfile, "%d", &this)  > 0){ 
    if (this < 0 || this >= wincnt)
      continue;
    trim[i++] = this;
    trim[i++] = revcomp_encoded(this);
  }
  cnt = i;
  fclose(trimfile);

  winlog = myfopen(outname, "w");
  free(outname);

  fprintf(winlog,"%d\n",WS);

  dumphist = myfopen(dumpname, "w");
  free(dumpname);


  for(i=0;i<wincnt;i++){

    if (winlocs[i]==NULL)
      continue;
    breakthis = 0;

    for (j=0;j<cnt;j++)
      if (i == trim[j]){
	printf ("Trim %d\n", i);
	breakthis = 1;
	break;
      }
    
    if (breakthis) continue;

    dumpwins(winlog, i);
    fprintf(dumphist, "%d\t%d\n", i, windowcnt[i]);
  }

  fclose(winlog); fclose(dumphist);
		  
  free(trim);

}
