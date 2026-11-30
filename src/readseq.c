#include "readseq.h"
#include "common.h"
#include "hash.h"
#include "kmer.h"

#include <ctype.h>
#include <getopt.h>
#include <limits.h>
#include <string.h>

void usage_loadseq(void){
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

void usage_fetchseq(void){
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

/* Peek at the first non-whitespace character to decide the file format:
   '>' means FASTA, '@' means FASTQ. The character is pushed back so the
   record readers see an intact stream. */
int detectFormat(FILE *f){
  int c;
  while ((c = fgetc(f)) != EOF && isspace((unsigned char)c))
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
   (header line, without the leading '>'/'@'), *seq_out (sequence with all
   whitespace stripped), and optionally *qual_out (FASTQ quality string).
   Returns 0 at end of file. */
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
      name = (char *) realloc(name, (size_t)ncap);
    }
    name[nlen++] = (char)c;
  }
  if (name == NULL)
    name = (char *) malloc(1);
  name[nlen] = 0;

  if (format == FASTQ_FMT){
    /* sequence: lines until one that starts with the '+' separator */
    int atlinestart = 1;
    while ((c = fgetc(f)) != EOF){
      if (atlinestart && c == '+'){
	while ((c = fgetc(f)) != EOF && c != '\n')
	  ;
	break;
      }
      if (c == '\n' || c == '\r'){
	atlinestart = 1;
	continue;
      }
      atlinestart = 0;
      if (isspace((unsigned char)c))
	continue;
      if (slen + 1 >= scap){
	scap = scap ? scap * 2 : 256;
	seq = (char *) realloc(seq, (size_t)scap);
      }
      seq[slen++] = (char)c;
    }
    /* read or discard exactly slen quality characters (whitespace does not count) */
    if (qual_out != NULL)
      qual = (char *) malloc((size_t)slen + 1);
    int q = 0;
    while (q < slen && (c = fgetc(f)) != EOF){
      if (!isspace((unsigned char)c)){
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
      if (isspace((unsigned char)c))
	continue;
      if (slen + 1 >= scap){
	scap = scap ? scap * 2 : 256;
	seq = (char *) realloc(seq, (size_t)scap);
      }
      seq[slen++] = (char)c;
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
  forwards = (char **) calloc((size_t)clonecnt, sizeof(char *));
  reverses = (char **) calloc((size_t)clonecnt, sizeof(char *));
  names    = (char **) calloc((size_t)clonecnt, sizeof(char *));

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
void parse_clone_name(char *clone, const char *end, int sanger_digit_fallback){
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

void end2clone(char *clone, char *end){
  parse_clone_name(clone, end, 1);
}

void rcomp(char *window, char *rcomp_out){
  int i;
  int len = (int)strlen(window);
  for (i = 0; i < len; i++){
    switch (toupper((unsigned char)window[i])){
    case 'A': rcomp_out[len - i - 1] = 'T'; break;
    case 'C': rcomp_out[len - i - 1] = 'G'; break;
    case 'G': rcomp_out[len - i - 1] = 'C'; break;
    case 'T': rcomp_out[len - i - 1] = 'A'; break;
    default:  rcomp_out[len - i - 1] = window[i]; break;
    }
  }
  rcomp_out[len] = 0;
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
      forwards = (char **) realloc(forwards, (size_t)cap * sizeof(char *));
      reverses = (char **) realloc(reverses, (size_t)cap * sizeof(char *));
      names    = (char **) realloc(names,    (size_t)cap * sizeof(char *));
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

  winlocs = (struct wpair **) malloc(sizeof(struct wpair *) * (size_t)wincnt);
  windowflag = (int *) malloc(sizeof(int) * (size_t)wincnt);
  windowcnt = (int *) malloc(sizeof(int) * (size_t)wincnt);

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
