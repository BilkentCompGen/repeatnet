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

int loadseq(int, char **);
int makegraph(int, char **);
int components(int, char **);
int fetchseq(int, char **);
int cmd_trim(int, char **);
int cmd_encode(int, char **);
int cmd_decode(int, char **);

int readSingleFasta(FILE *, int);
int detectFormat(FILE *);
int readSeqRecord(FILE *, int, char **, char **);
int readSeqRecordEx(FILE *, int, char **, char **, char **);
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
void connCompPrefix(int, int, const char *);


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

static void usage_loadseq(void){
  fprintf(stderr,
"Usage:   repeatnet loadseq [options]\n"
"\n"
"Index paired-end FASTA/FASTQ reads (format auto-detected) and generate\n"
"<prefix>.h<H>.winlog, <prefix>.h<H>.names, and <prefix>.h<H>.dump.\n"
"\n"
"Options:\n"
"  -i, --input FILE       interleaved forward/reverse reads in one file\n"
"  -f, --forward FILE     forward reads file (use together with --reverse)\n"
"  -r, --reverse FILE     reverse reads file (paired by position with --forward)\n"
"  -o, --output PREFIX    output filename prefix (default: input or forward path)\n"
"  -H, --hash N           clone-name hash function 0..14 (default: 11)\n"
"  -t, --hashtest N       benchmark hash functions 3..N-1 (4 <= N <= 15) and exit\n"
"  -h, --help             show this help message\n");
}

static void usage_makegraph(void){
  fprintf(stderr,
"Usage:   repeatnet makegraph [options] -w <file.winlog>\n"
"\n"
"Filter and merge reverse-complement k-mers from a .winlog file and build\n"
"the co-occurrence repeat graph (.matrix, .viz, .histogram, optional .edges).\n"
"\n"
"Options:\n"
"  -w, --winlog FILE      input .winlog file produced by 'repeatnet loadseq'\n"
"  -c, --ccut N           minimum clone count per vertex (default: 1)\n"
"  -a, --acut N           minimum shared clones per edge (0 = use --ecut; default: 0)\n"
"  -e, --ecut F           normalized Sorensen-Dice edge weight cutoff (default: 0.0)\n"
"  -m, --merge            merge reverse-complement k-mers (default)\n"
"  -M, --no-merge         do not merge reverse-complement k-mers\n"
"  -H, --hash N           hash tag used in output filenames (default: 11)\n"
"      --edgehist         also write an ASCII .edges weight list\n"
"      --trim FILE        also write a trimmed .winlog/.dump dropping IDs in FILE\n"
"  -h, --help             show this help message\n");
}

static void usage_components(void){
  fprintf(stderr,
"Usage:   repeatnet components [options] -g <file.matrix>\n"
"\n"
"Partition a binary .matrix repeat graph into connected components\n"
"(<prefix>-<N>.{matrix,viz,txt}) and write vertex degrees (<matrix>.degrees).\n"
"\n"
"Options:\n"
"  -g, --matrix FILE      input binary .matrix file from 'repeatnet makegraph'\n"
"  -p, --prefix STR       output prefix for component files (default: component)\n"
"      --getn FILE        also write <FILE>.neighbors for hub vertex IDs in FILE\n"
"  -h, --help             show this help message\n");
}

static void usage_fetchseq(void){
  fprintf(stderr,
"Usage:   repeatnet fetchseq [options] -C <component.txt> (-i <reads> | -f <r1> -r <r2>)\n"
"\n"
"Retrieve all read pairs (or clone names) supporting the k-mers in a connected\n"
"component. Accepts either k-mer text files (e.g. component-1.txt) or integer\n"
"vertex-ID files (e.g. *.neighbors).\n"
"\n"
"Options:\n"
"  -C, --component FILE   connected component k-mer or vertex-ID file [required]\n"
"  -i, --input FILE       interleaved reads file (FASTA or FASTQ)\n"
"  -f, --forward FILE     forward reads file (use together with --reverse)\n"
"  -r, --reverse FILE     reverse reads file (use together with --forward)\n"
"  -w, --winlog FILE      .winlog file (default: <input_or_forward>.h<H>.winlog)\n"
"  -n, --names FILE       .names file  (default: derived from --winlog or input)\n"
"  -H, --hash N           hash tag used when deriving default .winlog/.names (default: 11)\n"
"  -o, --output FILE      output sequence/clone file (default: stdout)\n"
"  -1, --out1 FILE        write forward mates to FILE (use together with --out2)\n"
"  -2, --out2 FILE        write reverse mates to FILE (use together with --out1)\n"
"  -F, --fasta            force FASTA output even when input reads are FASTQ\n"
"      --clones-only      output unique supporting clone names instead of sequences\n"
"  -h, --help             show this help message\n");
}

static void usage_trim(void){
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

static void usage_encode(void){
  fprintf(stderr,
"Usage:   repeatnet encode <12-mer>\n"
"\n"
"Print the 2-bit integer vertex ID for a 12-mer sequence.\n");
}

static void usage_decode(void){
  fprintf(stderr,
"Usage:   repeatnet decode <ids_file>\n"
"\n"
"Decode integer vertex IDs in <ids_file> to FASTA (<ids_file>.decoded).\n");
}

void usage(char *prog){
  fprintf(stderr,
"Program: repeatnet (ab initio centromeric satellite detection)\n"
"Usage:   %s <command> [options]\n"
"\n"
"Commands:\n"
"  -- Pipeline\n"
"     loadseq      index paired-end reads and build double-sided k-mer .winlog\n"
"     makegraph    filter/merge .winlog and build co-occurrence graph (.matrix/.viz)\n"
"     components   partition a .matrix graph into connected components\n"
"     fetchseq     extract read pairs (or clone names) in a connected component\n"
"\n"
"  -- Utilities\n"
"     trim         remove k-mers in a component/file from a .winlog\n"
"     encode       encode a 12-mer string into its integer vertex ID\n"
"     decode       decode integer vertex IDs back to k-mer sequences\n"
"     help         display help for a command ('%s <command> --help')\n",
	  prog, prog);
}

int loadseq(int argc, char **argv){
  FILE *in = NULL;
  FILE *fwdfp = NULL;
  FILE *revfp = NULL;
  FILE *winlog;
  FILE *namelog;
  FILE *dumphist;
  int i, k;
  int npairs;
  struct timeval start, end;
  char *fname = NULL;
  char *forwardfile = NULL;
  char *reversefile = NULL;
  char *outprefix = NULL;
  char *outpath = NULL;
  int PAIRED = 0;
  int hashtype = 11;
  int hashtest = 0;
  long mintime = LONG_MAX;
  int minhash = 0;
  int mincollide = INT_MAX;
  int mincolhash = 0;
  long inserttime = 0, compacttime = 0, readtime = 0, inittime = 0;

  static struct option long_opts[] = {
    {"input",    required_argument, 0, 'i'},
    {"forward",  required_argument, 0, 'f'},
    {"reverse",  required_argument, 0, 'r'},
    {"output",   required_argument, 0, 'o'},
    {"hash",     required_argument, 0, 'H'},
    {"hashtest", required_argument, 0, 't'},
    {"help",     no_argument,       0, 'h'},
    {0, 0, 0, 0}
  };

  optind = 1;
  int opt;
  while ((opt = getopt_long(argc, argv, "i:f:r:o:H:t:h", long_opts, NULL)) != -1){
    switch (opt){
    case 'i': fname = optarg; break;
    case 'f': forwardfile = optarg; break;
    case 'r': reversefile = optarg; break;
    case 'o': outprefix = optarg; break;
    case 'H': hashtype = atoi(optarg); break;
    case 't': hashtest = atoi(optarg); break;
    case 'h': usage_loadseq(); return 0;
    default:  usage_loadseq(); return 1;
    }
  }

  if (fname == NULL && forwardfile == NULL && reversefile == NULL && optind < argc)
    fname = argv[optind++];

  if (forwardfile != NULL || reversefile != NULL){
    if (forwardfile == NULL || reversefile == NULL){
      fprintf(stderr, "Error: both --forward (-f) and --reverse (-r) are required for two-file input.\n");
      return 1;
    }
    PAIRED = 1;
  }

  if (PAIRED){
    fwdfp = myfopen(forwardfile, "r");
    revfp = myfopen(reversefile, "r");
    fname = forwardfile;
  }
  else{
    if (fname == NULL || fname[0] == 0){
      usage_loadseq();
      return 1;
    }
    in = myfopen(fname, "r");
  }

  if (outprefix == NULL)
    outprefix = fname;

  if (hashtest){
    FILE *testfp = PAIRED ? fwdfp : in;
    if (hashtest < 4 || hashtest > 15){
      fprintf(stderr, "Error: --hashtest N requires N between 4 and 15 (got %d).\n", hashtest);
      if (fwdfp) fclose(fwdfp);
      if (revfp) fclose(revfp);
      if (in)    fclose(in);
      return 1;
    }
    for (i = 3; i < hashtest; i++){
      long dt;
      rewind(testfp);
      free_names_array();
      gettimeofday(&start, NULL);
      collisions = 0;
      nseq = hashTest(testfp, i);
      gettimeofday(&end, NULL);
      dt = elapsed_usec(&start, &end);
      fprintf(stdout, "hash type %d read time %ld microseconds.\tCollisions:%d\n", i, dt, collisions);
      if (dt < mintime){
	mintime = dt;
	minhash = i;
      }
      if (collisions < mincollide){
	mincollide = collisions;
	mincolhash = i;
      }
    }
    free_names_array();
    if (fwdfp) fclose(fwdfp);
    if (revfp) fclose(revfp);
    if (in)    fclose(in);
    fprintf(stdout, "\n\nmintime: %ld microseconds\nbesthash:%d\n", mintime, minhash);
    fprintf(stdout, "\n\nmincollide: %d times\nbesthash:%d\n", mincollide, mincolhash);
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
  gettimeofday(&start, NULL);
  outpath = fmt_path("%s.h%d.names", outprefix, hashtype);
  namelog = myfopen(outpath, "w");
  free(outpath);
  fprintf(namelog, "%d\n", nseq);
  for (i = 0; i < nseq; i++){
    fprintf(stderr, "\rCompacting %d\tof\t%d", (i + 1), nseq);
    if (names[i] != NULL){
      if (forwards[i] == NULL){
	free(reverses[i]);
	reverses[i] = NULL;
	free(names[i]);
	names[i] = NULL;
      }
      else if (reverses[i] == NULL){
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

  winlocs = (struct wpair **) malloc(sizeof(struct wpair *) * wincnt);
  windowflag = (int *) malloc(sizeof(int) * wincnt);
  windowcnt = (int *) malloc(sizeof(int) * wincnt);

  gettimeofday(&start, NULL);
  fprintf(stdout, "Initializing arrays...");
  for (i = 0; i < wincnt; i++){
    winlocs[i] = NULL;
    windowflag[i] = -1;
    windowcnt[i] = 0;
  }
  fprintf(stdout, "\n");
  fprintf(stderr, "\n");
  gettimeofday(&end, NULL);
  inittime = elapsed_usec(&start, &end);

  k = 0;
  for (i = 0; i < nseq; i++){
    if (names[i] == NULL)
      continue;
    k++;
    fprintf(stderr, "\rInserting %d\tof\t%d", k, npairs);
    gettimeofday(&start, NULL);
    do_end(i, FORWARD);
    do_end(i, REVERSE);
    gettimeofday(&end, NULL);
    inserttime += elapsed_usec(&start, &end);

    free(forwards[i]);
    free(reverses[i]);
    forwards[i] = NULL;
    reverses[i] = NULL;
  }
  free(forwards); forwards = NULL;
  free(reverses); reverses = NULL;
  fprintf(stderr, "\n\n");

  outpath = fmt_path("%s.h%d.winlog", outprefix, hashtype);
  winlog = myfopen(outpath, "w");
  free(outpath);

  fprintf(stderr, "Writing winlog...");
  fflush(stderr);

  fprintf(winlog, "%d\n", WS);

  outpath = fmt_path("%s.h%d.dump", outprefix, hashtype);
  dumphist = myfopen(outpath, "w");
  free(outpath);

  for (i = 0; i < wincnt; i++){
    if (winlocs[i] == NULL)
      continue;
    dumpwins(winlog, i);
    fprintf(dumphist, "%d\t%d\n", i, windowcnt[i]);
  }
  fclose(winlog);
  fclose(dumphist);
  free_win_arrays();
  free_names_array();
  fprintf(stderr, "\n");

  fprintf(stdout, "\n-------------------------------------\n");
  fprintf(stdout, "\tread time:\t%ld usec\n", readtime);
  fprintf(stdout, "\tcompact time:\t%ld usec\n", compacttime);
  fprintf(stdout, "\tinit time:\t%ld usec\n", inittime);
  fprintf(stdout, "\tinsert time:\t%ld usec\n", inserttime);
  fprintf(stdout, "-------------------------------------\n");

  return 0;
}

int makegraph(int argc, char **argv){
  FILE *in;
  char *fname = NULL;
  char *trimwinfile = NULL;
  int hashtype = 11;
  float ecut = 0.0f;
  int acut = 0;
  int ccut = 1;
  int MERGE = 1;

  enum { OPT_MG_EDGEHIST = 256, OPT_MG_TRIM, OPT_MG_NOMERGE };
  static struct option long_opts[] = {
    {"winlog",   required_argument, 0, 'w'},
    {"loadwin",  required_argument, 0, 'w'},
    {"hash",     required_argument, 0, 'H'},
    {"ecut",     required_argument, 0, 'e'},
    {"acut",     required_argument, 0, 'a'},
    {"ccut",     required_argument, 0, 'c'},
    {"merge",    no_argument,       0, 'm'},
    {"no-merge", no_argument,       0, OPT_MG_NOMERGE},
    {"edgehist", no_argument,       0, OPT_MG_EDGEHIST},
    {"trim",     required_argument, 0, OPT_MG_TRIM},
    {"help",     no_argument,       0, 'h'},
    {0, 0, 0, 0}
  };

  EDGEHIST = 0;
  optind = 1;
  int opt;
  while ((opt = getopt_long(argc, argv, "w:H:e:a:c:mMh", long_opts, NULL)) != -1){
    switch (opt){
    case 'w': fname = optarg; break;
    case 'H': hashtype = atoi(optarg); break;
    case 'e': ecut = atof(optarg); break;
    case 'a': acut = atoi(optarg); break;
    case 'c': ccut = atoi(optarg); break;
    case 'm': MERGE = 1; break;
    case 'M':
    case OPT_MG_NOMERGE:  MERGE = 0; break;
    case OPT_MG_EDGEHIST: EDGEHIST = 1; break;
    case OPT_MG_TRIM:     trimwinfile = optarg; break;
    case 'h': usage_makegraph(); return 0;
    default:  usage_makegraph(); return 1;
    }
  }

  if (fname == NULL && optind < argc)
    fname = argv[optind++];

  if (fname == NULL || fname[0] == 0){
    usage_makegraph();
    return 1;
  }

  in = myfopen(fname, "r");
  do_loaded(in, fname);
  fclose(in);

  if (trimwinfile != NULL)
    trimwins(fname, hashtype, trimwinfile);

  compare(fname, hashtype, ecut, ccut, acut, MERGE);

  free_win_arrays();
  return 0;
}

int components(int argc, char **argv){
  char *fname = NULL;
  char *getnfile = NULL;
  const char *prefix = "component";
  int matrixcnt;

  enum { OPT_COMP_GETN = 256 };
  static struct option long_opts[] = {
    {"matrix",     required_argument, 0, 'g'},
    {"loadmatrix", required_argument, 0, 'g'},
    {"prefix",     required_argument, 0, 'p'},
    {"getn",       required_argument, 0, OPT_COMP_GETN},
    {"help",       no_argument,       0, 'h'},
    {0, 0, 0, 0}
  };

  optind = 1;
  int opt;
  while ((opt = getopt_long(argc, argv, "g:p:h", long_opts, NULL)) != -1){
    switch (opt){
    case 'g': fname = optarg; break;
    case 'p': prefix = optarg; break;
    case OPT_COMP_GETN: getnfile = optarg; break;
    case 'h': usage_components(); return 0;
    default:  usage_components(); return 1;
    }
  }

  if (fname == NULL && optind < argc)
    fname = argv[optind++];

  if (fname == NULL || fname[0] == 0){
    usage_components();
    return 1;
  }

  matrixcnt = loadMatrix(fname, getnfile);
  connCompPrefix(matrixcnt, wincnt, prefix);
  free(interactions);
  interactions = NULL;
  return 0;
}

static int parse_kmer_or_id_token(const char *tok, int ws_len, int max_win, int *out_id){
  int i;
  if (tok[0] == 0 || tok[0] == '>' || tok[0] == '#')
    return 0;
  if (isdigit((unsigned char)tok[0])){
    char *endp = NULL;
    long v = strtol(tok, &endp, 10);
    if (endp != tok && *endp == 0 && v >= 0 && v < max_win){
      *out_id = (int)v;
      return 1;
    }
    return 0;
  }
  if ((int)strlen(tok) == ws_len){
    for (i = 0; i < ws_len; i++){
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

static unsigned long dek_str_hash(const char *s){
  unsigned long sum = 0;
  while (*s){
    sum = ((sum << 5) ^ (sum >> 27)) ^ (unsigned char)(*s++);
  }
  return sum;
}

static void write_seq_record(FILE *out, int fmt, int force_fasta,
			     const char *name, const char *seq, const char *qual,
			     int mate_tag){
  if (force_fasta || fmt == FASTA_FMT || qual == NULL){
    if (mate_tag != 0){
      const char *ws = strpbrk(name, " \t");
      if (ws != NULL)
	fprintf(out, ">%.*s/%d%s\n%s\n", (int)(ws - name), name, mate_tag, ws, seq);
      else
	fprintf(out, ">%s/%d\n%s\n", name, mate_tag, seq);
    }
    else{
      fprintf(out, ">%s\n%s\n", name, seq);
    }
  }
  else{
    if (mate_tag != 0){
      const char *ws = strpbrk(name, " \t");
      if (ws != NULL)
	fprintf(out, "@%.*s/%d%s\n%s\n+\n%s\n", (int)(ws - name), name, mate_tag, ws, seq, qual);
      else
	fprintf(out, "@%s/%d\n%s\n+\n%s\n", name, mate_tag, seq, qual);
    }
    else{
      fprintf(out, "@%s\n%s\n+\n%s\n", name, seq, qual);
    }
  }
}

int fetchseq(int argc, char **argv){
  char *compfile = NULL;
  char *inputfile = NULL;
  char *forwardfile = NULL;
  char *reversefile = NULL;
  char *winlogpath = NULL;
  char *namespath = NULL;
  char *alloc_winlog = NULL;
  char *alloc_names = NULL;
  char *outfile = NULL;
  char *out1file = NULL;
  char *out2file = NULL;
  int hashtype = 11;
  int force_fasta = 0;
  int clones_only = 0;
  int paired = 0;
  FILE *winfp, *cfp;
  FILE *outfp = stdout, *out1fp = NULL, *out2fp = NULL;
  char ch;
  unsigned char *want_win = NULL;
  unsigned char *want_clone = NULL;
  int clone_cap = 0;
  int nkmer = 0;
  char tok[256];

  enum { OPT_FS_CLONES_ONLY = 256 };
  static struct option long_opts[] = {
    {"component",   required_argument, 0, 'C'},
    {"input",       required_argument, 0, 'i'},
    {"forward",     required_argument, 0, 'f'},
    {"reverse",     required_argument, 0, 'r'},
    {"winlog",      required_argument, 0, 'w'},
    {"names",       required_argument, 0, 'n'},
    {"hash",        required_argument, 0, 'H'},
    {"output",      required_argument, 0, 'o'},
    {"out1",        required_argument, 0, '1'},
    {"out2",        required_argument, 0, '2'},
    {"fasta",       no_argument,       0, 'F'},
    {"clones-only", no_argument,       0, OPT_FS_CLONES_ONLY},
    {"help",        no_argument,       0, 'h'},
    {0, 0, 0, 0}
  };

  optind = 1;
  int opt;
  while ((opt = getopt_long(argc, argv, "C:i:f:r:w:n:H:o:1:2:Fh", long_opts, NULL)) != -1){
    switch (opt){
    case 'C': compfile = optarg; break;
    case 'i': inputfile = optarg; break;
    case 'f': forwardfile = optarg; break;
    case 'r': reversefile = optarg; break;
    case 'w': winlogpath = optarg; break;
    case 'n': namespath = optarg; break;
    case 'H': hashtype = atoi(optarg); break;
    case 'o': outfile = optarg; break;
    case '1': out1file = optarg; break;
    case '2': out2file = optarg; break;
    case 'F': force_fasta = 1; break;
    case OPT_FS_CLONES_ONLY: clones_only = 1; break;
    case 'h': usage_fetchseq(); return 0;
    default:  usage_fetchseq(); return 1;
    }
  }

  if (compfile == NULL && optind < argc)
    compfile = argv[optind++];

  if (compfile == NULL || compfile[0] == 0){
    fprintf(stderr, "Error: --component (-C) <component.txt> is required.\n\n");
    usage_fetchseq();
    return 1;
  }

  if (forwardfile != NULL || reversefile != NULL){
    if (forwardfile == NULL || reversefile == NULL){
      fprintf(stderr, "Error: both --forward (-f) and --reverse (-r) are required.\n");
      return 1;
    }
    paired = 1;
  }

  if (out1file != NULL || out2file != NULL){
    if (out1file == NULL || out2file == NULL){
      fprintf(stderr, "Error: both --out1 (-1) and --out2 (-2) must be given together.\n");
      return 1;
    }
  }

  if (!clones_only && !paired && inputfile == NULL){
    fprintf(stderr, "Error: provide input reads (-i FILE or -f R1 -r R2), or pass --clones-only.\n\n");
    usage_fetchseq();
    return 1;
  }

  if (winlogpath == NULL){
    const char *base = paired ? forwardfile : inputfile;
    if (base == NULL){
      fprintf(stderr, "Error: --winlog (-w) is required when using --clones-only without -i/-f.\n");
      return 1;
    }
    alloc_winlog = fmt_path("%s.h%d.winlog", base, hashtype);
    winlogpath = alloc_winlog;
  }

  if (namespath == NULL && (clones_only || !paired)){
    size_t wlen = strlen(winlogpath);
    if (wlen >= 7 && strcmp(winlogpath + wlen - 7, ".winlog") == 0){
      alloc_names = fmt_path("%.*s.names", (int)(wlen - 7), winlogpath);
      namespath = alloc_names;
    }
    else{
      const char *base = paired ? forwardfile : inputfile;
      if (base == NULL){
	fprintf(stderr, "Error: --names (-n) is required with --clones-only.\n");
	free(alloc_winlog);
	return 1;
      }
      alloc_names = fmt_path("%s.h%d.names", base, hashtype);
      namespath = alloc_names;
    }
  }

  /* 1. Read WS from .winlog header */
  winfp = myfopen(winlogpath, "r");
  if (fscanf(winfp, "%d", &WS) != 1 || WS <= 0 || WS >= 16 ||
      fscanf(winfp, "%c", &ch) != 1){
    fprintf(stderr, "Error: malformed .winlog header in %s\n", winlogpath);
    fclose(winfp);
    free(alloc_winlog);
    free(alloc_names);
    return 1;
  }
  wincnt = 1 << (2 * WS);
  want_win = (unsigned char *) calloc((size_t)wincnt, sizeof(unsigned char));

  /* 2. Parse component file (accepts 12-mer strings or integer vertex IDs) */
  cfp = myfopen(compfile, "r");
  while (fscanf(cfp, "%255s", tok) == 1){
    int vid;
    if (tok[0] == '>'){
      int c;
      while ((c = fgetc(cfp)) != EOF && c != '\n')
	;
      continue;
    }
    if (parse_kmer_or_id_token(tok, WS, wincnt, &vid)){
      int rcvid = revcomp_encoded((unsigned int)vid);
      if (!want_win[vid]){
	want_win[vid] = 1;
	nkmer++;
      }
      if (!want_win[rcvid])
	want_win[rcvid] = 1;
    }
  }
  fclose(cfp);

  /* 3. Stream .winlog to mark all supporting clone IDs */
  while (!feof(winfp)){
    int idx, cnt, m, myid;
    if (fread(&idx, sizeof(int), 1, winfp) != 1)
      break;
    if (fread(&cnt, sizeof(int), 1, winfp) != 1 || idx < 0 || idx >= wincnt || cnt < 0){
      fprintf(stderr, "Error: malformed .winlog record in %s\n", winlogpath);
      fclose(winfp);
      free(want_win);
      free(want_clone);
      free(alloc_winlog);
      free(alloc_names);
      return 1;
    }
    if (want_win[idx]){
      for (m = 0; m < cnt; m++){
	if (fread(&myid, sizeof(int), 1, winfp) != 1){
	  fprintf(stderr, "Error: truncated .winlog in %s\n", winlogpath);
	  fclose(winfp);
	  free(want_win);
	  free(want_clone);
	  free(alloc_winlog);
	  free(alloc_names);
	  return 1;
	}
	if (myid >= 0){
	  if (myid >= clone_cap){
	    int new_cap = clone_cap ? clone_cap * 2 : 1024;
	    while (new_cap <= myid)
	      new_cap *= 2;
	    want_clone = (unsigned char *) realloc(want_clone, (size_t)new_cap);
	    memset(want_clone + clone_cap, 0, (size_t)(new_cap - clone_cap));
	    clone_cap = new_cap;
	  }
	  want_clone[myid] = 1;
	}
      }
    }
    else{
      if (fseek(winfp, (long)cnt * (long)sizeof(int), SEEK_CUR) != 0){
	for (m = 0; m < cnt; m++)
	  if (fread(&myid, sizeof(int), 1, winfp) != 1)
	    break;
      }
    }
  }
  fclose(winfp);
  free(want_win);

  if (out1file != NULL){
    out1fp = myfopen(out1file, "w");
    out2fp = myfopen(out2file, "w");
  }
  else if (outfile != NULL){
    outfp = myfopen(outfile, "w");
  }

  /* 4a. --clones-only: output deduplicated clone names */
  if (clones_only){
    int id, nout = 0;
    loadNames(namespath);
    for (id = 0; id < nseq; id++){
      if (id < clone_cap && want_clone[id] && names[id] != NULL){
	fprintf(outfp, "%s\n", names[id]);
	nout++;
      }
    }
    fprintf(stderr, "[fetchseq] %d unique supporting clones written.\n", nout);
    if (outfile != NULL) fclose(outfp);
    free_names_array();
    free(want_clone);
    free(alloc_winlog);
    free(alloc_names);
    return 0;
  }

  /* 4b. Positional two-file mode (-f / -r) */
  if (paired){
    FILE *fwdfp = myfopen(forwardfile, "r");
    FILE *revfp = myfopen(reversefile, "r");
    int fwdfmt = detectFormat(fwdfp);
    int revfmt = detectFormat(revfp);
    char *fn, *fs, *fq, *rn, *rs, *rq;
    int idx = 0, npairs_out = 0;

    while (readSeqRecordEx(fwdfp, fwdfmt, &fn, &fs, &fq)){
      if (!readSeqRecordEx(revfp, revfmt, &rn, &rs, &rq)){
	free(fn); free(fs); free(fq);
	break;
      }
      if (idx < clone_cap && want_clone[idx]){
	if (out1fp != NULL){
	  write_seq_record(out1fp, fwdfmt, force_fasta, fn, fs, fq, 0);
	  write_seq_record(out2fp, revfmt, force_fasta, rn, rs, rq, 0);
	}
	else{
	  int same_hdr = (strcmp(fn, rn) == 0);
	  write_seq_record(outfp, fwdfmt, force_fasta, fn, fs, fq, same_hdr ? 1 : 0);
	  write_seq_record(outfp, revfmt, force_fasta, rn, rs, rq, same_hdr ? 2 : 0);
	}
	npairs_out++;
      }
      free(fn); free(fs); free(fq);
      free(rn); free(rs); free(rq);
      idx++;
    }
    fclose(fwdfp);
    fclose(revfp);
    fprintf(stderr, "[fetchseq] %d read pairs (%d sequences) written for %d component k-mers.\n",
	    npairs_out, npairs_out * 2, nkmer);
  }
  /* 4c. Interleaved single-file mode (-i) */
  else{
    int id, nsel = 0, tsize, nseqs_out = 0;
    char **sel_table;
    FILE *infp;
    int infmt;
    char *rn, *rs, *rq;
    loadNames(namespath);

    for (id = 0; id < nseq; id++)
      if (id < clone_cap && want_clone[id] && names[id] != NULL)
	nsel++;

    tsize = nsel * 2 + 17;
    sel_table = (char **) calloc((size_t)tsize, sizeof(char *));
    for (id = 0; id < nseq; id++){
      if (id < clone_cap && want_clone[id] && names[id] != NULL){
	unsigned long h = dek_str_hash(names[id]) % (unsigned long)tsize;
	while (sel_table[h] != NULL && strcmp(sel_table[h], names[id]) != 0)
	  h = (h + 1 == (unsigned long)tsize) ? 0 : h + 1;
	sel_table[h] = names[id];
      }
    }

    infp = myfopen(inputfile, "r");
    infmt = detectFormat(infp);
    while (readSeqRecordEx(infp, infmt, &rn, &rs, &rq)){
      if (nsel > 0){
	char *clone = (char *) malloc(strlen(rn) + 1);
	unsigned long h;
	int hit = 0;
	end2clone(clone, rn);
	h = dek_str_hash(clone) % (unsigned long)tsize;
	while (sel_table[h] != NULL){
	  if (strcmp(sel_table[h], clone) == 0){
	    hit = 1;
	    break;
	  }
	  h = (h + 1 == (unsigned long)tsize) ? 0 : h + 1;
	}
	free(clone);
	if (hit){
	  if (out1fp != NULL)
	    write_seq_record(isReverse(rn) ? out2fp : out1fp, infmt, force_fasta, rn, rs, rq, 0);
	  else
	    write_seq_record(outfp, infmt, force_fasta, rn, rs, rq, 0);
	  nseqs_out++;
	}
      }
      free(rn); free(rs); free(rq);
    }
    fclose(infp);
    free(sel_table);
    free_names_array();
    fprintf(stderr, "[fetchseq] %d sequences (%d clones) written for %d component k-mers.\n",
	    nseqs_out, nsel, nkmer);
  }

  if (out1fp != NULL){
    fclose(out1fp);
    fclose(out2fp);
  }
  else if (outfile != NULL){
    fclose(outfp);
  }
  free(want_clone);
  free(alloc_winlog);
  free(alloc_names);
  return 0;
}

int cmd_trim(int argc, char **argv){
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
  while ((opt = getopt_long(argc, argv, "w:k:H:h", long_opts, NULL)) != -1){
    switch (opt){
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

  if (winfile == NULL || kmerfile == NULL){
    usage_trim();
    return 1;
  }

  in = myfopen(winfile, "r");
  do_loaded(in, winfile);
  fclose(in);

  /* Allow kmerfile to contain either 12-mer strings (e.g. component-1.txt) or integer IDs */
  kf = myfopen(kmerfile, "r");
  if (fscanf(kf, "%255s", tok) == 1 && !isdigit((unsigned char)tok[0])){
    int vid;
    rewind(kf);
    tmppath = fmt_path("%s.tmp_ids.%d", kmerfile, (int)getpid());
    tmpfp = myfopen(tmppath, "w");
    while (fscanf(kf, "%255s", tok) == 1){
      if (parse_kmer_or_id_token(tok, WS, wincnt, &vid))
	fprintf(tmpfp, "%d\n", vid);
    }
    fclose(tmpfp);
    fclose(kf);
    /* Still name output after kmerfile by rewriting in-memory winlocs directly */
    {
      char *prefix;
      char *outname, *dumpname;
      size_t flen = strlen(winfile);
      size_t plen = (flen >= 7 && strcmp(winfile + flen - 7, ".winlog") == 0)
                      ? (flen - 7) : (flen > 7 ? flen - 7 : flen);
      unsigned char *drop = (unsigned char *) calloc((size_t)wincnt, 1);
      FILE *winout, *dumpout;
      int i;

      tmpfp = myfopen(tmppath, "r");
      while (fscanf(tmpfp, "%d", &vid) == 1){
	if (vid >= 0 && vid < wincnt){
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
      outname  = fmt_path("%s-%s.winlog", prefix, kmerfile);
      dumpname = fmt_path("%s-%s.h%d.dump", prefix, kmerfile, hashtype);
      free(prefix);

      winout  = myfopen(outname, "w");
      dumpout = myfopen(dumpname, "w");
      free(outname);
      free(dumpname);

      fprintf(winout, "%d\n", WS);
      for (i = 0; i < wincnt; i++){
	if (winlocs[i] == NULL || drop[i])
	  continue;
	dumpwins(winout, i);
	fprintf(dumpout, "%d\t%d\n", i, windowcnt[i]);
      }
      fclose(winout);
      fclose(dumpout);
      free(drop);
    }
  }
  else{
    fclose(kf);
    trimwins(winfile, hashtype, kmerfile);
  }

  free_win_arrays();
  return 0;
}

int cmd_encode(int argc, char **argv){
  int i;
  const char *kmer;
  if (argc < 2 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0){
    usage_encode();
    return (argc >= 2) ? 0 : 1;
  }
  kmer = argv[1];
  if ((int)strlen(kmer) != WS){
    fprintf(stderr, "Invalid length %zu for '%s' (expected %d bp).\n",
	    strlen(kmer), kmer, WS);
    return 1;
  }
  for (i = 0; kmer[i] != 0; i++){
    char c = kmer[i];
    if (c != 'A' && c != 'C' && c != 'G' && c != 'T' &&
	c != 'a' && c != 'c' && c != 'g' && c != 't'){
      fprintf(stderr, "Invalid base '%c' in '%s' (expected A/C/G/T).\n", c, kmer);
      return 1;
    }
  }
  printf("%d\n", encode_window((char *)kmer));
  return 0;
}

int cmd_decode(int argc, char **argv){
  FILE *in;
  if (argc < 2 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0){
    usage_decode();
    return (argc >= 2) ? 0 : 1;
  }
  in = myfopen(argv[1], "r");
  decode_wins(in, argv[1]);
  fclose(in);
  return 0;
}

int main(int argc, char **argv){
  const char *cmd;

  EDGEHIST = 0;
  collisions = 0;
  WS = 12;

  if (argc < 2){
    usage(argv[0]);
    return 1;
  }

  cmd = argv[1];
  if (strcmp(cmd, "-h") == 0 || strcmp(cmd, "--help") == 0 || strcmp(cmd, "help") == 0){
    if (argc >= 3){
      if (strcmp(argv[2], "loadseq") == 0)    { usage_loadseq();    return 0; }
      if (strcmp(argv[2], "makegraph") == 0)  { usage_makegraph();  return 0; }
      if (strcmp(argv[2], "components") == 0) { usage_components(); return 0; }
      if (strcmp(argv[2], "fetchseq") == 0)   { usage_fetchseq();   return 0; }
      if (strcmp(argv[2], "trim") == 0)       { usage_trim();       return 0; }
      if (strcmp(argv[2], "encode") == 0)     { usage_encode();     return 0; }
      if (strcmp(argv[2], "decode") == 0)     { usage_decode();     return 0; }
    }
    usage(argv[0]);
    return 0;
  }

  if (strcmp(cmd, "loadseq") == 0)    return loadseq(argc - 1, argv + 1);
  if (strcmp(cmd, "makegraph") == 0)  return makegraph(argc - 1, argv + 1);
  if (strcmp(cmd, "components") == 0) return components(argc - 1, argv + 1);
  if (strcmp(cmd, "fetchseq") == 0)   return fetchseq(argc - 1, argv + 1);
  if (strcmp(cmd, "trim") == 0)       return cmd_trim(argc - 1, argv + 1);
  if (strcmp(cmd, "encode") == 0)     return cmd_encode(argc - 1, argv + 1);
  if (strcmp(cmd, "decode") == 0)     return cmd_decode(argc - 1, argv + 1);

  fprintf(stderr, "[repeatnet] unrecognized command '%s'\n\n", cmd);
  usage(argv[0]);
  return 1;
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
int readSeqRecordEx(FILE *f, int format, char **name_out, char **seq_out, char **qual_out){
  int c;
  int ncap = 0, nlen = 0;
  int scap = 0, slen = 0;
  char *name = NULL;
  char *seq = NULL;
  char *qual = NULL;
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
    /* read or discard exactly slen quality characters (whitespace does not count) */
    if (qual_out != NULL)
      qual = (char *) malloc((size_t)slen + 1);
    int q = 0;
    while (q < slen && (c = fgetc(f)) != EOF){
      if (!isspace(c)){
	if (qual != NULL)
	  qual[q] = (char)c;
	q++;
      }
    }
    if (qual != NULL)
      qual[q] = 0;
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
  if (qual_out != NULL)
    *qual_out = qual;
  return 1;
}

int readSeqRecord(FILE *f, int format, char **name_out, char **seq_out){
  return readSeqRecordEx(f, format, name_out, seq_out, NULL);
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
  fprintf(stderr, "Loading %d names...", nseq);
  fflush(stderr);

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

  fprintf(stderr, "\nNames loaded.\n");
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
  connCompPrefix(matrixcnt, wincnt, "component");
}

void connCompPrefix(int matrixcnt, int wincnt, const char *prefix){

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
  struct listNode** compLists = (struct listNode**) calloc((size_t)(numNodes+1), sizeof(struct listNode*));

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
      compLists[numComponents] = newNode;
      newNode2 = (struct listNode*) malloc(sizeof(struct listNode));
      newNode2 -> seqId = v2;
      newNode2 -> next = NULL;
      compLists[numComponents] -> next = newNode2;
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
      compItr = compLists[seq2Comp];
      while (compItr != NULL) {
        seqComp[compItr->seqId] = seq1Comp;
        compItr = compItr -> next;
      }
      //combine the components and update the lastNodes array
      lastNodes[seq1Comp] -> next = compLists[seq2Comp];
      lastNodes[seq1Comp] = lastNodes[seq2Comp];      
      compLists[seq2Comp] = NULL;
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
  char *fname;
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

      fname = fmt_path("%s-%d.matrix", prefix, ncomponents);
      matlog = myfopen(fname, "w");
      free(fname);
      fname = fmt_path("%s-%d.viz", prefix, ncomponents);
      matviz = myfopen(fname, "w");
      free(fname);
      fname = fmt_path("%s-%d.txt", prefix, ncomponents);
      mattxt = myfopen(fname, "w");
      free(fname);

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

      /* Write unique, lexicographically sorted k-mers directly from compLists[tmp].
         Because 2-bit codes pack A=0 < C=1 < G=2 < T=3 MSB-first, ascending integer
         order is identical to ASCII lexicographical order. */
      compItr = compLists[tmp];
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

  /* Remove contiguous stale <prefix>-N.* files left by any previous run in CWD */
  for (tmp = ncomponents; ; tmp++){
    int removed_any = 0;
    fname = fmt_path("%s-%d.matrix", prefix, tmp);
    if (access(fname, F_OK) == 0 && remove(fname) == 0) removed_any = 1;
    free(fname);
    fname = fmt_path("%s-%d.viz", prefix, tmp);
    if (access(fname, F_OK) == 0 && remove(fname) == 0) removed_any = 1;
    free(fname);
    fname = fmt_path("%s-%d.txt", prefix, tmp);
    if (access(fname, F_OK) == 0 && remove(fname) == 0) removed_any = 1;
    free(fname);
    if (!removed_any)
      break;
  }

  free(compIds);
  free(seqComp);
  free(compLists);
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
