#include "readseq.h"
#include "common.h"
#include "hash.h"
#include "kmer.h"

#include <ctype.h>
#include <getopt.h>
#include <limits.h>
#include <string.h>
#include <unistd.h>

#if defined(_POSIX_C_SOURCE) || defined(__unix__) || defined(__APPLE__)
#define FAST_GETC(f) getc_unlocked(f)
#else
#define FAST_GETC(f) fgetc(f)
#endif

typedef struct seq_buf {
  char  *name;
  size_t ncap;
  size_t nlen;
  char  *seq;
  size_t scap;
  size_t slen;
  char  *qual;
  size_t qcap;
  size_t qlen;
} seq_buf_t;

static void seq_buf_init(seq_buf_t *b) {
  memset(b, 0, sizeof(*b));
}

static void seq_buf_free(seq_buf_t *b) {
  free(b->name);
  free(b->seq);
  free(b->qual);
  memset(b, 0, sizeof(*b));
}

void usage_loadseq(void) {
  fprintf(stderr,
"Usage:   repeatnet loadseq [options]\n"
"\n"
"Index sequencing reads (plain-text or gzip, FASTA/FASTQ auto-detected) and\n"
"build the sparse 64-bit k-mer .kindex, .names, and .kmers files.\n"
"\n"
"Modes (-m, --mode):\n"
"  sanger       paired-end Sanger reads (-i uses hash pairing & writes .h<H>.*,\n"
"               or -f/-r streams ordered pairs without hashing)\n"
"  illumina     ordered paired-end short reads in two files (-f R1 -r R2;\n"
"               streamed in O(1) sequence memory without hash pairing)\n"
"  hifi         unpaired PacBio HiFi long reads (-i; requires >= 2 non-overlapping\n"
"               copies of a k-mer per read, streamed without hash pairing)\n"
"  ont          unpaired Oxford Nanopore long reads (-i; same as hifi)\n"
"  pacbio-clr   unpaired PacBio CLR long reads (-i; same as hifi)\n"
"\n"
"Options:\n"
"  -m, --mode STR         sequencing mode: sanger, illumina, hifi, ont, pacbio-clr\n"
"                         (default: illumina when -f/-r given, sanger when -i given)\n"
"  -k, --kmer INT         k-mer length 1..31 (default: 12)\n"
"  -i, --input FILE       single input file (sanger interleaved, or hifi/ont/pacbio-clr)\n"
"  -f, --forward FILE     forward reads file (for illumina or two-file sanger)\n"
"  -r, --reverse FILE     reverse reads file (paired by order with --forward)\n"
"  -o, --output PREFIX    output filename prefix (default: input or forward path)\n"
"  -H, --hash N           clone-name hash function 0..14 for sanger -i (default: 11)\n"
"  -t, --hashtest N       benchmark hash functions 3..N-1 (4 <= N <= 15; sanger -i)\n"
"  -h, --help             show this help message\n");
}

void usage_fetchseq(void) {
  fprintf(stderr,
"Usage:   repeatnet fetchseq [options] -C <component.txt> (-i <reads> | -f <r1> -r <r2>)\n"
"\n"
"Retrieve all reads or read pairs (or read/clone names) supporting the k-mers\n"
"in a connected component. Input reads may be plain text or gzip-compressed.\n"
"Accepts k-mer text files (e.g. component-1.txt) or 64-bit vertex-ID files.\n"
"\n"
"Options:\n"
"  -C, --component FILE   connected component k-mer or vertex-ID file [required]\n"
"  -m, --mode STR         sequencing mode: sanger, illumina, hifi, ont, pacbio-clr\n"
"  -i, --input FILE       single-file reads (sanger interleaved, or hifi/ont/pacbio-clr)\n"
"  -f, --forward FILE     forward reads file (use together with --reverse)\n"
"  -r, --reverse FILE     reverse reads file (use together with --forward)\n"
"  -x, --kindex FILE      .kindex file (auto-detected from input/forward if omitted)\n"
"  -n, --names FILE       .names file  (derived from --kindex when needed)\n"
"  -H, --hash N           hash tag when deriving sanger .h<H>.kindex (default: 11)\n"
"  -o, --output FILE      output sequence/name file (default: stdout)\n"
"  -1, --out1 FILE        write forward mates to FILE (paired modes; with --out2)\n"
"  -2, --out2 FILE        write reverse mates to FILE (paired modes; with --out1)\n"
"  -F, --fasta            force FASTA output even when input reads are FASTQ\n"
"      --clones-only      output unique supporting read/clone names only\n"
"  -h, --help             show this help message\n");
}

/* Inspect the first two bytes for RFC 1952 gzip magic (0x1f 0x8b).
   Returns 1 for gzip, 0 for plain text, or -1 if the file cannot be opened. */
int isGzipFile(const char *fname) {
  FILE *fp;
  int b0, b1;

  if (fname == NULL || strcmp(fname, "-") == 0)
    return 0;
  fp = fopen(fname, "rb");
  if (fp == NULL)
    return -1;
  b0 = fgetc(fp);
  b1 = fgetc(fp);
  fclose(fp);
  return (b0 == 0x1f && b1 == 0x8b) ? 1 : 0;
}

static void check_gz_stream(gzFile f) {
  int errnum = Z_OK;
  const char *msg = gzerror(f, &errnum);
  if (errnum != Z_OK && errnum != Z_STREAM_END) {
    fprintf(stderr, "Error: decompression failure while reading input (%s).\n",
            msg ? msg : "zlib error");
    exit(1);
  }
}

/* Open plain-text or gzip-compressed sequence file transparently via zlib. */
gzFile mygzopen(const char *fname) {
  gzFile fp;

  if (fname != NULL && strcmp(fname, "-") == 0) {
    fp = gzdopen(fileno(stdin), "rb");
  } else {
    if (isGzipFile(fname) < 0) {
      fprintf(stderr, "File %s not found.\n", fname ? fname : "(null)");
      exit(1);
    }
    fp = gzopen(fname, "rb");
  }
  if (fp == NULL) {
    fprintf(stderr, "File %s not found.\n", fname ? fname : "(null)");
    exit(1);
  }
  gzbuffer(fp, 131072);
  return fp;
}

void mygzclose(gzFile f) {
  if (f != NULL) {
    int rc = gzclose(f);
    if (rc != Z_OK) {
      fprintf(stderr, "Error: zlib error while closing input stream (code %d).\n", rc);
      exit(1);
    }
  }
}

int detectFormat(gzFile f) {
  int c;
  while ((c = gzgetc(f)) != -1 && isspace((unsigned char)c))
    ;
  if (c == -1)
    check_gz_stream(f);
  else
    gzungetc(c, f);
  if (c == '>')
    return FASTA_FMT;
  if (c == '@')
    return FASTQ_FMT;
  fprintf(stderr, "Unrecognized input format: expected FASTA ('>') or FASTQ ('@').\n");
  exit(1);
}

/* Stream the next FASTA/FASTQ record into reusable buffers (zero per-read malloc). */
static int readSeqRecordBuf(gzFile f, int format, seq_buf_t *b, int keep_qual) {
  int c;
  char header = (format == FASTQ_FMT) ? '@' : '>';

  while ((c = gzgetc(f)) != -1 && c != header)
    ;
  if (c == -1) {
    check_gz_stream(f);
    return 0;
  }

  b->nlen = 0;
  while ((c = gzgetc(f)) != -1 && c != '\n' && c != '\r') {
    if (b->nlen + 1 >= b->ncap) {
      b->ncap = b->ncap ? b->ncap * 2 : 256;
      b->name = (char *) realloc(b->name, b->ncap);
    }
    b->name[b->nlen++] = (char)c;
  }
  if (c == -1)
    check_gz_stream(f);
  if (b->name == NULL) {
    b->ncap = 16;
    b->name = (char *) malloc(b->ncap);
  }
  b->name[b->nlen] = 0;

  b->slen = 0;
  b->qlen = 0;
  if (format == FASTQ_FMT) {
    int atlinestart = 1;
    while ((c = gzgetc(f)) != -1) {
      if (atlinestart && c == '+') {
        while ((c = gzgetc(f)) != -1 && c != '\n')
          ;
        break;
      }
      if (c == '\n' || c == '\r') {
        atlinestart = 1;
        continue;
      }
      atlinestart = 0;
      if (isspace((unsigned char)c))
        continue;
      if (b->slen + 1 >= b->scap) {
        b->scap = b->scap ? b->scap * 2 : 1024;
        b->seq = (char *) realloc(b->seq, b->scap);
      }
      b->seq[b->slen++] = (char)c;
    }

    if (keep_qual && b->slen + 1 > b->qcap) {
      b->qcap = b->slen + 1;
      b->qual = (char *) realloc(b->qual, b->qcap);
    }
    size_t q = 0;
    while (q < b->slen && (c = gzgetc(f)) != -1) {
      if (!isspace((unsigned char)c)) {
        if (keep_qual)
          b->qual[q] = (char)c;
        q++;
      }
    }
    if (c == -1)
      check_gz_stream(f);
    if (keep_qual) {
      if (b->qual == NULL) {
        b->qcap = 16;
        b->qual = (char *) malloc(b->qcap);
      }
      b->qual[q] = 0;
      b->qlen = q;
    }
  } else {
    while ((c = gzgetc(f)) != -1) {
      if (c == '>') {
        gzungetc(c, f);
        break;
      }
      if (isspace((unsigned char)c))
        continue;
      if (b->slen + 1 >= b->scap) {
        b->scap = b->scap ? b->scap * 2 : 1024;
        b->seq = (char *) realloc(b->seq, b->scap);
      }
      b->seq[b->slen++] = (char)c;
    }
    if (c == -1)
      check_gz_stream(f);
  }

  if (b->seq == NULL) {
    b->scap = 16;
    b->seq = (char *) malloc(b->scap);
  }
  b->seq[b->slen] = 0;
  return 1;
}

int readSeqRecordEx(gzFile f, int format, char **name_out, char **seq_out, char **qual_out) {
  seq_buf_t b;
  seq_buf_init(&b);
  if (!readSeqRecordBuf(f, format, &b, qual_out != NULL)) {
    seq_buf_free(&b);
    return 0;
  }
  *name_out = b.name;
  *seq_out = b.seq;
  if (qual_out != NULL)
    *qual_out = b.qual;
  else
    free(b.qual);
  return 1;
}

int readSeqRecord(gzFile f, int format, char **name_out, char **seq_out) {
  return readSeqRecordEx(f, format, name_out, seq_out, NULL);
}

static int readInterleaved(repeatnet_ctx_t *ctx, gzFile f, int fmt, int hashtype) {
  int clonecnt = 0;
  int done = 0;
  seq_buf_t sb;
  char *clone = NULL;
  size_t clone_cap = 0;

  seq_buf_init(&sb);

  fprintf(stderr, "Counting sequences.\n");
  gzrewind(f);
  while (readSeqRecordBuf(f, fmt, &sb, 0))
    clonecnt++;

  if (clonecnt == 0) {
    seq_buf_free(&sb);
    ctx->forwards = NULL;
    ctx->reverses = NULL;
    ctx->names = NULL;
    ctx->nseq = 0;
    fprintf(stderr, "Warning: input file contains 0 sequence records.\n");
    return 0;
  }

  fprintf(stderr, "Allocating memory for %d sequences.\n", clonecnt);
  ctx->forwards = (char **) calloc((size_t)clonecnt, sizeof(char *));
  ctx->reverses = (char **) calloc((size_t)clonecnt, sizeof(char *));
  ctx->names    = (char **) calloc((size_t)clonecnt, sizeof(char *));
  ctx->nseq     = clonecnt;

  fprintf(stderr, "Reading sequences.\n");
  gzrewind(f);
  while (readSeqRecordBuf(f, fmt, &sb, 0)) {
    int index;
    if (sb.nlen + 1 > clone_cap) {
      clone_cap = sb.nlen + 1;
      clone = (char *) realloc(clone, clone_cap);
    }

    end2clone(clone, sb.name);
    index = hash(ctx, clone, clonecnt, hashtype);

    done++;
    if (done % PROGRESS_STEP == 0 || done == clonecnt)
      fprintf(stderr, "\r%d\tof\t%d", done, clonecnt);

    if (ctx->names[index] == NULL) {
      ctx->names[index] = (char *) malloc(strlen(clone) + 1);
      strcpy(ctx->names[index], clone);
    }

    if (isReverse(sb.name)) {
      free(ctx->reverses[index]);
      ctx->reverses[index] = (char *) malloc(sb.slen + 1);
      rcomp(sb.seq, ctx->reverses[index]);
    } else {
      free(ctx->forwards[index]);
      ctx->forwards[index] = (char *) malloc(sb.slen + 1);
      memcpy(ctx->forwards[index], sb.seq, sb.slen + 1);
    }
  }

  free(clone);
  seq_buf_free(&sb);
  fprintf(stderr, "\n[OK] %d sequences read from %s file.\n",
          clonecnt, (fmt == FASTQ_FMT) ? "fastq" : "fasta");
  return clonecnt;
}

int readSingleFasta(repeatnet_ctx_t *ctx, gzFile fastaFile, int hashtype) {
  return readInterleaved(ctx, fastaFile, FASTA_FMT, hashtype);
}

int readInterleavedFastq(repeatnet_ctx_t *ctx, gzFile f, int hashtype) {
  return readInterleaved(ctx, f, FASTQ_FMT, hashtype);
}

void parse_clone_name(char *clone, const char *end, int sanger_digit_fallback) {
  const char *ws = strpbrk(end, " \t");
  size_t id_len = ws ? (size_t)(ws - end) : strlen(end);
  const char *rloc = strstr(end, "REVERSE");
  const char *floc = strstr(end, "FORWARD");

  /* 1. Explicit FORWARD / REVERSE tag */
  if ((rloc != NULL && (size_t)(rloc - end) < id_len) ||
      (floc != NULL && (size_t)(floc - end) < id_len)) {
    const char *tag = (rloc != NULL && (size_t)(rloc - end) < id_len) ? rloc : floc;
    size_t pre = (size_t)(tag - end);
    const char *suf = tag + 7;
    size_t suf_len = (size_t)((end + id_len) - suf);

    if (pre > 0 && (end[pre - 1] == '.' || end[pre - 1] == '_'))
      pre--;
    else if (pre == 0 && suf_len > 0 && (*suf == '.' || *suf == '_')) {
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
      (end[id_len - 1] == '1' || end[id_len - 1] == '2')) {
    memcpy(clone, end, id_len - 2);
    clone[id_len - 2] = 0;
    return;
  }

  /* 3. Illumina Casava 1.8+ space-delimited mate tag ('<id> 1:N:...' / '<id> 2:N:...') */
  if (ws != NULL) {
    const char *desc = ws;
    while (*desc == ' ' || *desc == '\t')
      desc++;
    if ((*desc == '1' || *desc == '2') &&
        (desc[1] == ':' || desc[1] == 0 || isspace((unsigned char)desc[1]))) {
      memcpy(clone, end, id_len);
      clone[id_len] = 0;
      return;
    }
  }

  /* 4. Explicit .F/.R or _F/_R suffix on the read ID token */
  if (id_len > 2 && (end[id_len - 2] == '.' || end[id_len - 2] == '_') &&
      (end[id_len - 1] == 'F' || end[id_len - 1] == 'R' ||
       end[id_len - 1] == 'f' || end[id_len - 1] == 'r')) {
    memcpy(clone, end, id_len - 2);
    clone[id_len - 2] = 0;
    return;
  }

  /* 5. Legacy Sanger fallback (interleaved mode only): strip first 'F'/'R' after a digit */
  if (sanger_digit_fallback) {
    size_t i, j = 0;
    int seen_digit = 0, stripped = 0;
    for (i = 0; i < id_len; i++) {
      if (isdigit((unsigned char)end[i]))
        seen_digit = 1;
      if (!stripped && seen_digit && (end[i] == 'F' || end[i] == 'R')) {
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

void end2clone(char *clone, char *end) {
  parse_clone_name(clone, end, 1);
}

void rcomp(const char *window, char *rcomp_out) {
  size_t i;
  size_t len = strlen(window);
  for (i = 0; i < len; i++) {
    switch (toupper((unsigned char)window[i])) {
    case 'A': rcomp_out[len - i - 1] = 'T'; break;
    case 'C': rcomp_out[len - i - 1] = 'G'; break;
    case 'G': rcomp_out[len - i - 1] = 'C'; break;
    case 'T': rcomp_out[len - i - 1] = 'A'; break;
    default:  rcomp_out[len - i - 1] = window[i]; break;
    }
  }
  rcomp_out[len] = 0;
}

int isReverse(const char *name) {
  const char *ws = strpbrk(name, " \t");
  size_t id_len = ws ? (size_t)(ws - name) : strlen(name);
  size_t i;
  int isNum = 0;

  if (strstr(name, "REVERSE"))
    return 1;
  if (strstr(name, "FORWARD"))
    return 0;

  if (id_len > 2 && name[id_len - 2] == '/') {
    if (name[id_len - 1] == '2')
      return 1;
    if (name[id_len - 1] == '1')
      return 0;
  }

  if (ws != NULL) {
    const char *desc = ws;
    while (*desc == ' ' || *desc == '\t')
      desc++;
    if ((*desc == '1' || *desc == '2') &&
        (desc[1] == ':' || desc[1] == 0 || isspace((unsigned char)desc[1])))
      return (*desc == '2') ? 1 : 0;
  }

  if (id_len > 2 && (name[id_len - 2] == '.' || name[id_len - 2] == '_')) {
    if (name[id_len - 1] == 'R' || name[id_len - 1] == 'r')
      return 1;
    if (name[id_len - 1] == 'F' || name[id_len - 1] == 'f')
      return 0;
  }

  for (i = 0; i < id_len; i++) {
    if (isdigit((unsigned char)name[i]))
      isNum = 1;
    if (isNum && name[i] == 'R')
      return 1;
    if (isNum && name[i] == 'F')
      return 0;
  }

  return 0;
}

int readPaired(repeatnet_ctx_t *ctx, gzFile fwd, gzFile rev) {
  int cap = 0, n = 0;
  int fwdfmt = detectFormat(fwd);
  int revfmt = detectFormat(rev);
  char *fwdname, *fwdseq, *revname, *revseq;

  ctx->forwards = NULL;
  ctx->reverses = NULL;
  ctx->names = NULL;

  fprintf(stderr, "Reading paired forward/reverse sequences.\n");
  while (readSeqRecord(fwd, fwdfmt, &fwdname, &fwdseq)) {
    char *clone, *revcomp;
    if (!readSeqRecord(rev, revfmt, &revname, &revseq)) {
      fprintf(stderr,
              "Warning: forward file has more reads than reverse; extra forward reads ignored.\n");
      free(fwdname);
      free(fwdseq);
      break;
    }

    if (n >= cap) {
      cap = cap ? cap * 2 : 1024;
      ctx->forwards = (char **) realloc(ctx->forwards, (size_t)cap * sizeof(char *));
      ctx->reverses = (char **) realloc(ctx->reverses, (size_t)cap * sizeof(char *));
      ctx->names    = (char **) realloc(ctx->names,    (size_t)cap * sizeof(char *));
    }

    ctx->forwards[n] = fwdseq;
    revcomp = (char *) malloc(strlen(revseq) + 1);
    rcomp(revseq, revcomp);
    ctx->reverses[n] = revcomp;
    free(revseq);

    clone = (char *) malloc(strlen(fwdname) + 1);
    parse_clone_name(clone, fwdname, 0);
    ctx->names[n] = clone;

    free(fwdname);
    free(revname);
    n++;

    if (n % PROGRESS_STEP == 0)
      fprintf(stderr, "\r%d pairs", n);
  }

  if (readSeqRecord(rev, revfmt, &revname, &revseq)) {
    fprintf(stderr,
            "\nWarning: reverse file has more reads than forward; extra reverse reads ignored.\n");
    free(revname);
    free(revseq);
  }

  ctx->nseq = n;
  fprintf(stderr, "\r%d pairs\n[OK] %d forward/reverse pairs read.\n", n, n);
  return n;
}

void loadNames(repeatnet_ctx_t *ctx, const char *fname) {
  FILE *in = myfopen(fname, "r");
  int i;

  free_names_array(ctx);
  if (fscanf(in, "%d", &ctx->nseq) != 1 || ctx->nseq < 0) {
    fprintf(stderr, "Error: malformed .names header in %s\n", fname);
    fclose(in);
    exit(1);
  }
  ctx->names = (char **) calloc((size_t)(ctx->nseq ? ctx->nseq : 1), sizeof(char *));
  fprintf(stderr, "Loading %d names...", ctx->nseq);
  fflush(stderr);

  while (fscanf(in, "%d", &i) == 1) {
    int c, cap = 0, len = 0;
    char *buf = NULL;
    while ((c = FAST_GETC(in)) != EOF && (c == ' ' || c == '\t'))
      ;
    while (c != EOF && !isspace((unsigned char)c)) {
      if (len + 1 >= cap) {
        cap = cap ? cap * 2 : 128;
        buf = (char *) realloc(buf, (size_t)cap);
      }
      buf[len++] = (char)c;
      c = FAST_GETC(in);
    }
    if (buf == NULL)
      break;
    buf[len] = 0;
    if (i >= 0 && i < ctx->nseq) {
      free(ctx->names[i]);
      ctx->names[i] = buf;
    } else {
      free(buf);
    }
  }

  fclose(in);
  fprintf(stderr, "\nNames loaded.\n");
}

/* Stream ordered paired-end reads (Illumina or two-file Sanger) in O(1) sequence RAM */
static uint32_t stream_paired_reads(repeatnet_ctx_t *ctx, gzFile fwdfp, gzFile revfp,
                                    FILE *namelog, long *inserttime_out) {
  int fwdfmt = detectFormat(fwdfp);
  int revfmt = detectFormat(revfp);
  seq_buf_t fb, rb;
  kmer_scratch_t scr;
  char *rc_buf = NULL;
  size_t rc_cap = 0;
  char *clone_buf = NULL;
  size_t clone_cap = 0;
  uint32_t npairs = 0;
  struct timeval t0, t1;
  long ins_usec = 0;

  seq_buf_init(&fb);
  seq_buf_init(&rb);
  kmer_scratch_init(&scr);
  kmer_table_init(&ctx->kmers, 4096);

  /* Reserve 20-char fixed-width count header on line 1 of .names */
  fprintf(namelog, "%-20u\n", 0U);

  fprintf(stderr, "Streaming paired forward/reverse sequences (k=%d)...\n", ctx->ws);
  while (readSeqRecordBuf(fwdfp, fwdfmt, &fb, 0)) {
    if (!readSeqRecordBuf(revfp, revfmt, &rb, 0)) {
      fprintf(stderr,
              "\nWarning: forward file has more reads than reverse; extra forward reads ignored.\n");
      break;
    }

    if (rb.slen + 1 > rc_cap) {
      rc_cap = rb.slen + 1;
      rc_buf = (char *) realloc(rc_buf, rc_cap);
    }
    rcomp(rb.seq, rc_buf);

    if (fb.nlen + 1 > clone_cap) {
      clone_cap = fb.nlen + 1;
      clone_buf = (char *) realloc(clone_buf, clone_cap);
    }
    parse_clone_name(clone_buf, fb.name, 0);
    fprintf(namelog, "%" PRIu32 "\t%s\n", npairs, clone_buf);

    gettimeofday(&t0, NULL);
    index_paired_seqs(&ctx->kmers, &scr, ctx->ws, fb.seq, rc_buf, npairs);
    gettimeofday(&t1, NULL);
    ins_usec += elapsed_usec(&t0, &t1);

    npairs++;
    if (npairs % PROGRESS_STEP == 0)
      fprintf(stderr, "\rStreamed %" PRIu32 " pairs", npairs);
  }

  if (readSeqRecordBuf(revfp, revfmt, &rb, 0)) {
    fprintf(stderr,
            "\nWarning: reverse file has more reads than forward; extra reverse reads ignored.\n");
  }

  fflush(namelog);
  rewind(namelog);
  fprintf(namelog, "%-20" PRIu32 "\n", npairs);

  fprintf(stderr, "\rStreamed %" PRIu32 " pairs\n[OK] %" PRIu32 " paired-end records indexed.\n",
          npairs, npairs);

  free(rc_buf);
  free(clone_buf);
  kmer_scratch_free(&scr);
  seq_buf_free(&fb);
  seq_buf_free(&rb);
  *inserttime_out = ins_usec;
  return npairs;
}

/* Stream unpaired long reads (HiFi, ONT, PacBio CLR) in O(1) sequence RAM */
static uint32_t stream_long_reads(repeatnet_ctx_t *ctx, gzFile infp, FILE *namelog,
                                  int mode, long *inserttime_out) {
  int fmt = detectFormat(infp);
  seq_buf_t sb;
  kmer_scratch_t scr;
  uint32_t nreads = 0;
  struct timeval t0, t1;
  long ins_usec = 0;

  seq_buf_init(&sb);
  kmer_scratch_init(&scr);
  kmer_table_init(&ctx->kmers, 4096);

  fprintf(namelog, "%-20u\n", 0U);

  fprintf(stderr, "Streaming %s long reads (k=%d, >=2 non-overlapping copies/read)...\n",
          seq_mode_name(mode), ctx->ws);
  while (readSeqRecordBuf(infp, fmt, &sb, 0)) {
    size_t id_len = strcspn(sb.name, " \t");
    fprintf(namelog, "%" PRIu32 "\t%.*s\n", nreads, (int)id_len, sb.name);

    gettimeofday(&t0, NULL);
    index_long_seq(&ctx->kmers, &scr, ctx->ws, sb.seq, nreads);
    gettimeofday(&t1, NULL);
    ins_usec += elapsed_usec(&t0, &t1);

    nreads++;
    if (nreads % PROGRESS_STEP == 0)
      fprintf(stderr, "\rStreamed %" PRIu32 " reads", nreads);
  }

  fflush(namelog);
  rewind(namelog);
  fprintf(namelog, "%-20" PRIu32 "\n", nreads);

  fprintf(stderr, "\rStreamed %" PRIu32 " reads\n[OK] %" PRIu32 " %s reads indexed.\n",
          nreads, nreads, seq_mode_name(mode));

  kmer_scratch_free(&scr);
  seq_buf_free(&sb);
  *inserttime_out = ins_usec;
  return nreads;
}

int loadseq(repeatnet_ctx_t *ctx, int argc, char **argv) {
  gzFile in = NULL;
  gzFile fwdfp = NULL;
  gzFile revfp = NULL;
  FILE *namelog;
  int i, k;
  int mode = MODE_AUTO;
  int PAIRED = 0;
  int use_hash = 0;
  int hashtype = 11;
  int hashtest = 0;
  long mintime = LONG_MAX;
  int minhash = 0;
  int mincollide = INT_MAX;
  int mincolhash = 0;
  long inserttime = 0, compacttime = 0, readtime = 0;
  struct timeval start, end;
  char *fname = NULL;
  char *forwardfile = NULL;
  char *reversefile = NULL;
  char *outprefix = NULL;
  char *names_path = NULL;
  char *kindex_path = NULL;
  char *kmers_path = NULL;

  static const struct option long_opts[] = {
    {"mode",     required_argument, 0, 'm'},
    {"kmer",     required_argument, 0, 'k'},
    {"input",    required_argument, 0, 'i'},
    {"forward",  required_argument, 0, 'f'},
    {"reverse",  required_argument, 0, 'r'},
    {"output",   required_argument, 0, 'o'},
    {"hash",     required_argument, 0, 'H'},
    {"hashtest", required_argument, 0, 't'},
    {"help",     no_argument,       0, 'h'},
    {0, 0, 0, 0}
  };

  ctx->ws = KMER_DEFAULT;
  optind = 1;
  int opt;
  while ((opt = getopt_long(argc, argv, "m:k:i:f:r:o:H:t:h", long_opts, NULL)) != -1) {
    switch (opt) {
    case 'm':
      mode = parse_seq_mode(optarg);
      if (mode < 0) {
        fprintf(stderr,
                "Error: unknown --mode '%s' (expected sanger, illumina, hifi, ont, or pacbio-clr).\n",
                optarg);
        return 1;
      }
      break;
    case 'k':
      ctx->ws = atoi(optarg);
      if (ctx->ws < KMER_MIN || ctx->ws > KMER_MAX) {
        fprintf(stderr, "Error: -k/--kmer must be between %d and %d (got %d).\n",
                KMER_MIN, KMER_MAX, ctx->ws);
        return 1;
      }
      break;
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

  if (forwardfile != NULL || reversefile != NULL) {
    if (forwardfile == NULL || reversefile == NULL) {
      fprintf(stderr, "Error: both --forward (-f) and --reverse (-r) are required for two-file input.\n");
      return 1;
    }
    if (fname != NULL) {
      fprintf(stderr, "Error: specify either -i/--input or -f/-r, not both.\n");
      return 1;
    }
    PAIRED = 1;
  }

  if (mode == MODE_AUTO)
    mode = PAIRED ? MODE_ILLUMINA : MODE_SANGER;

  if (mode == MODE_ILLUMINA && !PAIRED) {
    fprintf(stderr, "Error: --mode illumina requires two ordered paired files (-f <R1> -r <R2>).\n");
    return 1;
  }
  if (seq_mode_is_long_read(mode) && PAIRED) {
    fprintf(stderr, "Error: --mode %s expects unpaired long reads via -i/--input (not -f/-r).\n",
            seq_mode_name(mode));
    return 1;
  }

  if (PAIRED) {
    int gz1 = isGzipFile(forwardfile);
    int gz2 = isGzipFile(reversefile);
    fwdfp = mygzopen(forwardfile);
    revfp = mygzopen(reversefile);
    fprintf(stderr, "Input compression: forward=%s, reverse=%s\n",
            gz1 ? "gzip" : "plain", gz2 ? "gzip" : "plain");
    fname = forwardfile;
  } else {
    int gz;
    if (fname == NULL || fname[0] == 0) {
      usage_loadseq();
      return 1;
    }
    gz = isGzipFile(fname);
    in = mygzopen(fname);
    fprintf(stderr, "Input compression: %s\n", gz ? "gzip" : "plain");
  }

  if (outprefix == NULL)
    outprefix = fname;

  use_hash = (mode == MODE_SANGER && !PAIRED);

  if (hashtest) {
    if (!use_hash) {
      fprintf(stderr,
              "Error: --hashtest only applies to --mode sanger with single-file (-i) input.\n");
      mygzclose(fwdfp);
      mygzclose(revfp);
      mygzclose(in);
      return 1;
    }
    if (hashtest < 4 || hashtest > 15) {
      fprintf(stderr, "Error: --hashtest N requires N between 4 and 15 (got %d).\n", hashtest);
      mygzclose(in);
      return 1;
    }
    for (i = 3; i < hashtest; i++) {
      long dt;
      gzrewind(in);
      free_names_array(ctx);
      gettimeofday(&start, NULL);
      ctx->collisions = 0;
      ctx->nseq = hashTest(ctx, in, i);
      gettimeofday(&end, NULL);
      dt = elapsed_usec(&start, &end);
      fprintf(stdout, "hash type %d read time %ld microseconds.\tCollisions:%d\n",
              i, dt, ctx->collisions);
      if (dt < mintime) {
        mintime = dt;
        minhash = i;
      }
      if (ctx->collisions < mincollide) {
        mincollide = ctx->collisions;
        mincolhash = i;
      }
    }
    free_names_array(ctx);
    mygzclose(in);
    fprintf(stdout, "\n\nmintime: %ld microseconds\nbesthash:%d\n", mintime, minhash);
    fprintf(stdout, "\n\nmincollide: %d times\nbesthash:%d\n", mincollide, mincolhash);
    return 0;
  }

  /* Output filenames: include .h<H> ONLY when hash pairing is used */
  if (use_hash) {
    names_path  = fmt_path("%s.h%d.names",  outprefix, hashtype);
    kindex_path = fmt_path("%s.h%d.kindex", outprefix, hashtype);
    kmers_path  = fmt_path("%s.h%d.kmers",  outprefix, hashtype);
  } else {
    names_path  = fmt_path("%s.names",  outprefix);
    kindex_path = fmt_path("%s.kindex", outprefix);
    kmers_path  = fmt_path("%s.kmers",  outprefix);
  }

  if (use_hash) {
    int npairs = 0;
    kmer_scratch_t scr;

    gettimeofday(&start, NULL);
    if (detectFormat(in) == FASTQ_FMT)
      ctx->nseq = readInterleavedFastq(ctx, in, hashtype);
    else
      ctx->nseq = readSingleFasta(ctx, in, hashtype);
    mygzclose(in);
    gettimeofday(&end, NULL);
    readtime = elapsed_usec(&start, &end);

    gettimeofday(&start, NULL);
    namelog = myfopen(names_path, "w");
    fprintf(namelog, "%d\n", ctx->nseq);
    for (i = 0; i < ctx->nseq; i++) {
      if ((i + 1) % PROGRESS_STEP == 0 || (i + 1) == ctx->nseq)
        fprintf(stderr, "\rCompacting %d\tof\t%d", (i + 1), ctx->nseq);
      if (ctx->names[i] != NULL) {
        if (ctx->forwards[i] == NULL) {
          free(ctx->reverses[i]); ctx->reverses[i] = NULL;
          free(ctx->names[i]);    ctx->names[i] = NULL;
        } else if (ctx->reverses[i] == NULL) {
          free(ctx->forwards[i]); ctx->forwards[i] = NULL;
          free(ctx->names[i]);    ctx->names[i] = NULL;
        } else {
          npairs++;
          fprintf(namelog, "%d\t%s\n", i, ctx->names[i]);
        }
      }
    }
    fclose(namelog);
    fprintf(stderr, "\nRemaining pairs: %d\n", npairs);
    gettimeofday(&end, NULL);
    compacttime = elapsed_usec(&start, &end);

    kmer_table_init(&ctx->kmers, 4096);
    kmer_scratch_init(&scr);

    k = 0;
    for (i = 0; i < ctx->nseq; i++) {
      if (ctx->names[i] == NULL)
        continue;
      k++;
      if (k % PROGRESS_STEP == 0 || k == npairs)
        fprintf(stderr, "\rInserting %d\tof\t%d", k, npairs);
      gettimeofday(&start, NULL);
      index_paired_seqs(&ctx->kmers, &scr, ctx->ws,
                        ctx->forwards[i], ctx->reverses[i], (uint32_t)i);
      gettimeofday(&end, NULL);
      inserttime += elapsed_usec(&start, &end);

      free(ctx->forwards[i]); ctx->forwards[i] = NULL;
      free(ctx->reverses[i]); ctx->reverses[i] = NULL;
    }
    kmer_scratch_free(&scr);
    free(ctx->forwards); ctx->forwards = NULL;
    free(ctx->reverses); ctx->reverses = NULL;
    free_names_array(ctx);
    fprintf(stderr, "\n");
  } else if (PAIRED) {
    struct timeval t_all0, t_all1;
    namelog = myfopen(names_path, "w");
    gettimeofday(&t_all0, NULL);
    ctx->nseq = (int)stream_paired_reads(ctx, fwdfp, revfp, namelog, &inserttime);
    gettimeofday(&t_all1, NULL);
    readtime = elapsed_usec(&t_all0, &t_all1) - inserttime;
    mygzclose(fwdfp);
    mygzclose(revfp);
    fclose(namelog);
  } else {
    struct timeval t_all0, t_all1;
    namelog = myfopen(names_path, "w");
    gettimeofday(&t_all0, NULL);
    ctx->nseq = (int)stream_long_reads(ctx, in, namelog, mode, &inserttime);
    gettimeofday(&t_all1, NULL);
    readtime = elapsed_usec(&t_all0, &t_all1) - inserttime;
    mygzclose(in);
    fclose(namelog);
  }

  fprintf(stderr, "Sorting %zu active %d-mers and writing kindex...",
          ctx->kmers.nentries, ctx->ws);
  fflush(stderr);
  kmer_table_sort_by_code(&ctx->kmers);
  write_kindex_and_kmers(&ctx->kmers, ctx->ws, kindex_path, kmers_path);
  fprintf(stderr, " done.\n");

  free(names_path);
  free(kindex_path);
  free(kmers_path);
  free_win_arrays(ctx);

  fprintf(stdout, "\n-------------------------------------\n");
  fprintf(stdout, "\tmode:\t\t%s (k=%d)\n", seq_mode_name(mode), ctx->ws);
  fprintf(stdout, "\tread/stream:\t%ld usec\n", readtime);
  if (use_hash)
    fprintf(stdout, "\tcompact time:\t%ld usec\n", compacttime);
  fprintf(stdout, "\tindex time:\t%ld usec\n", inserttime);
  fprintf(stdout, "-------------------------------------\n");

  return 0;
}

/* ---------------- fetchseq ---------------- */

static void write_seq_record(FILE *out, int fmt, int force_fasta,
                             const char *name, const char *seq, const char *qual,
                             int mate_tag) {
  if (force_fasta || fmt == FASTA_FMT || qual == NULL) {
    if (mate_tag != 0) {
      const char *ws = strpbrk(name, " \t");
      if (ws != NULL)
        fprintf(out, ">%.*s/%d%s\n%s\n", (int)(ws - name), name, mate_tag, ws, seq);
      else
        fprintf(out, ">%s/%d\n%s\n", name, mate_tag, seq);
    } else {
      fprintf(out, ">%s\n%s\n", name, seq);
    }
  } else {
    if (mate_tag != 0) {
      const char *ws = strpbrk(name, " \t");
      if (ws != NULL)
        fprintf(out, "@%.*s/%d%s\n%s\n+\n%s\n", (int)(ws - name), name, mate_tag, ws, seq, qual);
      else
        fprintf(out, "@%s/%d\n%s\n+\n%s\n", name, mate_tag, seq, qual);
    } else {
      fprintf(out, "@%s\n%s\n+\n%s\n", name, seq, qual);
    }
  }
}

static inline void bitset_set(uint64_t **bits, size_t *word_cap, uint32_t id) {
  size_t w = (size_t)(id >> 6);
  if (w >= *word_cap) {
    size_t new_cap = *word_cap ? (*word_cap * 2) : 64;
    while (new_cap <= w)
      new_cap *= 2;
    *bits = (uint64_t *) realloc(*bits, new_cap * sizeof(uint64_t));
    memset(*bits + *word_cap, 0, (new_cap - *word_cap) * sizeof(uint64_t));
    *word_cap = new_cap;
  }
  (*bits)[w] |= (1ULL << (id & 63U));
}

static inline int bitset_test(const uint64_t *bits, size_t word_cap, uint32_t id) {
  size_t w = (size_t)(id >> 6);
  return (w < word_cap) && (((bits[w] >> (id & 63U)) & 1ULL) != 0);
}

int fetchseq(repeatnet_ctx_t *ctx, int argc, char **argv) {
  char *compfile = NULL;
  char *inputfile = NULL;
  char *forwardfile = NULL;
  char *reversefile = NULL;
  char *kindexpath = NULL;
  char *namespath = NULL;
  char *alloc_kindex = NULL;
  char *alloc_names = NULL;
  char *outfile = NULL;
  char *out1file = NULL;
  char *out2file = NULL;
  int mode = MODE_AUTO;
  int hashtype = 11;
  int force_fasta = 0;
  int clones_only = 0;
  int paired = 0;
  int use_hash = 0;
  FILE *winfp, *cfp;
  FILE *outfp = stdout, *out1fp = NULL, *out2fp = NULL;
  char ch;
  uint64_t max_code;
  u64_set_t want_win;
  uint64_t *want_bits = NULL;
  size_t word_cap = 0;
  size_t nkmer = 0;
  char tok[256];

  enum { OPT_FS_CLONES_ONLY = 256 };
  static const struct option long_opts[] = {
    {"component",   required_argument, 0, 'C'},
    {"mode",        required_argument, 0, 'm'},
    {"input",       required_argument, 0, 'i'},
    {"forward",     required_argument, 0, 'f'},
    {"reverse",     required_argument, 0, 'r'},
    {"kindex",      required_argument, 0, 'x'},
    {"winlog",      required_argument, 0, 'x'},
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
  while ((opt = getopt_long(argc, argv, "C:m:i:f:r:x:w:n:H:o:1:2:Fh", long_opts, NULL)) != -1) {
    switch (opt) {
    case 'C': compfile = optarg; break;
    case 'm':
      mode = parse_seq_mode(optarg);
      if (mode < 0) {
        fprintf(stderr,
                "Error: unknown --mode '%s' (expected sanger, illumina, hifi, ont, or pacbio-clr).\n",
                optarg);
        return 1;
      }
      break;
    case 'i': inputfile = optarg; break;
    case 'f': forwardfile = optarg; break;
    case 'r': reversefile = optarg; break;
    case 'x':
    case 'w': kindexpath = optarg; break;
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

  if (compfile == NULL || compfile[0] == 0) {
    fprintf(stderr, "Error: --component (-C) <component.txt> is required.\n\n");
    usage_fetchseq();
    return 1;
  }

  if (forwardfile != NULL || reversefile != NULL) {
    if (forwardfile == NULL || reversefile == NULL) {
      fprintf(stderr, "Error: both --forward (-f) and --reverse (-r) are required.\n");
      return 1;
    }
    paired = 1;
  }

  if (mode == MODE_AUTO)
    mode = paired ? MODE_ILLUMINA : MODE_SANGER;

  if (mode == MODE_ILLUMINA && !clones_only && !paired) {
    fprintf(stderr, "Error: --mode illumina requires -f <R1> -r <R2> (or --clones-only).\n");
    return 1;
  }
  if (seq_mode_is_long_read(mode) && (paired || out1file != NULL || out2file != NULL)) {
    fprintf(stderr,
            "Error: --mode %s uses unpaired reads (-i and -o, not -f/-r or -1/-2).\n",
            seq_mode_name(mode));
    return 1;
  }

  if (out1file != NULL || out2file != NULL) {
    if (out1file == NULL || out2file == NULL) {
      fprintf(stderr, "Error: both --out1 (-1) and --out2 (-2) must be given together.\n");
      return 1;
    }
  }

  if (!clones_only && !paired && inputfile == NULL) {
    fprintf(stderr, "Error: provide input reads (-i FILE or -f R1 -r R2), or pass --clones-only.\n\n");
    usage_fetchseq();
    return 1;
  }

  use_hash = (mode == MODE_SANGER && !paired);

  if (kindexpath == NULL) {
    const char *base = paired ? forwardfile : inputfile;
    if (base == NULL) {
      fprintf(stderr, "Error: --kindex (-x) is required when using --clones-only without -i/-f.\n");
      return 1;
    }
    if (use_hash) {
      alloc_kindex = fmt_path("%s.h%d.kindex", base, hashtype);
      if (access(alloc_kindex, R_OK) != 0) {
        char *alt = fmt_path("%s.kindex", base);
        if (access(alt, R_OK) == 0) {
          free(alloc_kindex);
          alloc_kindex = alt;
        } else {
          free(alt);
        }
      }
    } else {
      alloc_kindex = fmt_path("%s.kindex", base);
      if (access(alloc_kindex, R_OK) != 0) {
        char *alt = fmt_path("%s.h%d.kindex", base, hashtype);
        if (access(alt, R_OK) == 0) {
          free(alloc_kindex);
          alloc_kindex = alt;
        } else {
          free(alt);
        }
      }
    }
    kindexpath = alloc_kindex;
  }

  if (namespath == NULL && (clones_only || use_hash)) {
    size_t wlen = strlen(kindexpath);
    if (wlen >= 7 && strcmp(kindexpath + wlen - 7, ".kindex") == 0) {
      alloc_names = fmt_path("%.*s.names", (int)(wlen - 7), kindexpath);
      namespath = alloc_names;
    } else {
      const char *base = paired ? forwardfile : inputfile;
      if (base == NULL) {
        fprintf(stderr, "Error: --names (-n) is required with --clones-only.\n");
        free(alloc_kindex);
        return 1;
      }
      alloc_names = use_hash ? fmt_path("%s.h%d.names", base, hashtype)
                             : fmt_path("%s.names", base);
      namespath = alloc_names;
    }
  }

  /* 1. Read ws from .kindex header */
  winfp = myfopen(kindexpath, "r");
  if (fscanf(winfp, "%d", &ctx->ws) != 1 ||
      ctx->ws < KMER_MIN || ctx->ws > KMER_MAX ||
      fscanf(winfp, "%c", &ch) != 1) {
    fprintf(stderr, "Error: malformed .kindex header in %s\n", kindexpath);
    fclose(winfp);
    free(alloc_kindex);
    free(alloc_names);
    return 1;
  }
  max_code = 1ULL << (2 * ctx->ws);
  u64_set_init(&want_win, 256);

  /* 2. Parse component file (accepts ws-mer strings or 64-bit vertex IDs) */
  cfp = myfopen(compfile, "r");
  while (fscanf(cfp, "%255s", tok) == 1) {
    uint64_t vid;
    if (tok[0] == '>') {
      int c;
      while ((c = fgetc(cfp)) != EOF && c != '\n')
        ;
      continue;
    }
    if (parse_kmer_or_id_token(tok, ctx->ws, &vid)) {
      if (u64_set_insert(&want_win, vid))
        nkmer++;
      u64_set_insert(&want_win, revcomp_encoded(vid, ctx->ws));
    }
  }
  fclose(cfp);

  /* 3. Stream .kindex to mark all supporting read/clone IDs in compact bitset */
  while (!feof(winfp)) {
    uint64_t code;
    uint32_t cnt, m, myid;
    if (fread(&code, sizeof(uint64_t), 1, winfp) != 1)
      break;
    if (fread(&cnt, sizeof(uint32_t), 1, winfp) != 1 || code >= max_code) {
      fprintf(stderr, "Error: malformed .kindex record in %s\n", kindexpath);
      fclose(winfp);
      u64_set_free(&want_win);
      free(want_bits);
      free(alloc_kindex);
      free(alloc_names);
      return 1;
    }
    if (u64_set_contains(&want_win, code)) {
      for (m = 0; m < cnt; m++) {
        if (fread(&myid, sizeof(uint32_t), 1, winfp) != 1) {
          fprintf(stderr, "Error: truncated .kindex in %s\n", kindexpath);
          fclose(winfp);
          u64_set_free(&want_win);
          free(want_bits);
          free(alloc_kindex);
          free(alloc_names);
          return 1;
        }
        bitset_set(&want_bits, &word_cap, myid);
      }
    } else {
      if (fseek(winfp, (long)cnt * (long)sizeof(uint32_t), SEEK_CUR) != 0) {
        for (m = 0; m < cnt; m++)
          if (fread(&myid, sizeof(uint32_t), 1, winfp) != 1)
            break;
      }
    }
  }
  fclose(winfp);
  u64_set_free(&want_win);

  if (out1file != NULL) {
    out1fp = myfopen(out1file, "w");
    out2fp = myfopen(out2file, "w");
  } else if (outfile != NULL) {
    outfp = myfopen(outfile, "w");
  }

  /* 4a. --clones-only: stream .names directly without loading all names into RAM */
  if (clones_only) {
    FILE *nfp = myfopen(namespath, "r");
    uint32_t total_slots = 0, id;
    size_t nout = 0;
    char *nbuf = NULL;
    size_t ncap = 0;

    if (fscanf(nfp, "%" SCNu32, &total_slots) != 1) {
      fprintf(stderr, "Error: malformed .names header in %s\n", namespath);
      fclose(nfp);
      if (outfile != NULL) fclose(outfp);
      free(want_bits);
      free(alloc_kindex);
      free(alloc_names);
      return 1;
    }

    while (fscanf(nfp, "%" SCNu32, &id) == 1) {
      int c;
      size_t len = 0;
      while ((c = FAST_GETC(nfp)) != EOF && (c == ' ' || c == '\t'))
        ;
      while (c != EOF && !isspace((unsigned char)c)) {
        if (len + 1 >= ncap) {
          ncap = ncap ? ncap * 2 : 128;
          nbuf = (char *) realloc(nbuf, ncap);
        }
        nbuf[len++] = (char)c;
        c = FAST_GETC(nfp);
      }
      if (nbuf == NULL)
        break;
      nbuf[len] = 0;
      if (bitset_test(want_bits, word_cap, id)) {
        fprintf(outfp, "%s\n", nbuf);
        nout++;
      }
    }
    free(nbuf);
    fclose(nfp);
    fprintf(stderr, "[fetchseq] %zu unique supporting reads/clones written.\n", nout);
    if (outfile != NULL) fclose(outfp);
    free(want_bits);
    free(alloc_kindex);
    free(alloc_names);
    return 0;
  }

  /* 4b. Ordered two-file paired mode (illumina or two-file sanger) */
  if (paired) {
    gzFile fwdfp = mygzopen(forwardfile);
    gzFile revfp = mygzopen(reversefile);
    int fwdfmt = detectFormat(fwdfp);
    int revfmt = detectFormat(revfp);
    int keep_q = !force_fasta;
    seq_buf_t fb, rb;
    uint32_t idx = 0, npairs_out = 0;

    seq_buf_init(&fb);
    seq_buf_init(&rb);

    while (readSeqRecordBuf(fwdfp, fwdfmt, &fb, keep_q)) {
      if (!readSeqRecordBuf(revfp, revfmt, &rb, keep_q))
        break;
      if (bitset_test(want_bits, word_cap, idx)) {
        if (out1fp != NULL) {
          write_seq_record(out1fp, fwdfmt, force_fasta, fb.name, fb.seq, fb.qual, 0);
          write_seq_record(out2fp, revfmt, force_fasta, rb.name, rb.seq, rb.qual, 0);
        } else {
          int same_hdr = (strcmp(fb.name, rb.name) == 0);
          write_seq_record(outfp, fwdfmt, force_fasta, fb.name, fb.seq, fb.qual, same_hdr ? 1 : 0);
          write_seq_record(outfp, revfmt, force_fasta, rb.name, rb.seq, rb.qual, same_hdr ? 2 : 0);
        }
        npairs_out++;
      }
      idx++;
    }
    seq_buf_free(&fb);
    seq_buf_free(&rb);
    mygzclose(fwdfp);
    mygzclose(revfp);
    fprintf(stderr, "[fetchseq] %" PRIu32 " read pairs (%" PRIu32 " sequences) written for %zu component k-mers.\n",
            npairs_out, npairs_out * 2, nkmer);
  }
  /* 4c. Unpaired long-read mode (hifi, ont, pacbio-clr): stream sequentially */
  else if (seq_mode_is_long_read(mode)) {
    gzFile infp = mygzopen(inputfile);
    int infmt = detectFormat(infp);
    int keep_q = !force_fasta;
    seq_buf_t sb;
    uint32_t idx = 0, nreads_out = 0;

    seq_buf_init(&sb);
    while (readSeqRecordBuf(infp, infmt, &sb, keep_q)) {
      if (bitset_test(want_bits, word_cap, idx)) {
        write_seq_record(outfp, infmt, force_fasta, sb.name, sb.seq, sb.qual, 0);
        nreads_out++;
      }
      idx++;
    }
    seq_buf_free(&sb);
    mygzclose(infp);
    fprintf(stderr, "[fetchseq] %" PRIu32 " %s long reads written for %zu component k-mers.\n",
            nreads_out, seq_mode_name(mode), nkmer);
  }
  /* 4d. Single-file hashed Sanger mode: load ONLY selected clone names from .names */
  else {
    FILE *nfp = myfopen(namespath, "r");
    uint32_t total_slots = 0, id;
    char **sel_names = NULL;
    size_t sel_cnt = 0, sel_cap = 0, tsize, s;
    char **sel_table = NULL;
    char *nbuf = NULL;
    size_t ncap = 0;
    gzFile infp;
    int infmt, keep_q = !force_fasta;
    seq_buf_t sb;
    char *clone = NULL;
    size_t clone_cap = 0;
    size_t nseqs_out = 0;

    if (fscanf(nfp, "%" SCNu32, &total_slots) != 1) {
      fprintf(stderr, "Error: malformed .names header in %s\n", namespath);
      fclose(nfp);
      if (out1fp != NULL) { fclose(out1fp); fclose(out2fp); }
      else if (outfile != NULL) fclose(outfp);
      free(want_bits);
      free(alloc_kindex);
      free(alloc_names);
      return 1;
    }

    while (fscanf(nfp, "%" SCNu32, &id) == 1) {
      int c;
      size_t len = 0;
      while ((c = FAST_GETC(nfp)) != EOF && (c == ' ' || c == '\t'))
        ;
      while (c != EOF && !isspace((unsigned char)c)) {
        if (len + 1 >= ncap) {
          ncap = ncap ? ncap * 2 : 128;
          nbuf = (char *) realloc(nbuf, ncap);
        }
        nbuf[len++] = (char)c;
        c = FAST_GETC(nfp);
      }
      if (nbuf == NULL)
        break;
      nbuf[len] = 0;
      if (bitset_test(want_bits, word_cap, id)) {
        if (sel_cnt >= sel_cap) {
          sel_cap = sel_cap ? sel_cap * 2 : 256;
          sel_names = (char **) realloc(sel_names, sel_cap * sizeof(char *));
        }
        sel_names[sel_cnt] = (char *) malloc(len + 1);
        memcpy(sel_names[sel_cnt], nbuf, len + 1);
        sel_cnt++;
      }
    }
    free(nbuf);
    fclose(nfp);

    tsize = sel_cnt * 2 + 17;
    sel_table = (char **) calloc(tsize, sizeof(char *));
    for (s = 0; s < sel_cnt; s++) {
      unsigned long h = dek_str_hash(sel_names[s]) % (unsigned long)tsize;
      while (sel_table[h] != NULL && strcmp(sel_table[h], sel_names[s]) != 0)
        h = (h + 1 == (unsigned long)tsize) ? 0 : h + 1;
      sel_table[h] = sel_names[s];
    }

    infp = mygzopen(inputfile);
    infmt = detectFormat(infp);
    seq_buf_init(&sb);
    while (readSeqRecordBuf(infp, infmt, &sb, keep_q)) {
      if (sel_cnt > 0) {
        unsigned long h;
        int hit = 0;
        if (sb.nlen + 1 > clone_cap) {
          clone_cap = sb.nlen + 1;
          clone = (char *) realloc(clone, clone_cap);
        }
        end2clone(clone, sb.name);
        h = dek_str_hash(clone) % (unsigned long)tsize;
        while (sel_table[h] != NULL) {
          if (strcmp(sel_table[h], clone) == 0) {
            hit = 1;
            break;
          }
          h = (h + 1 == (unsigned long)tsize) ? 0 : h + 1;
        }
        if (hit) {
          if (out1fp != NULL)
            write_seq_record(isReverse(sb.name) ? out2fp : out1fp, infmt, force_fasta,
                             sb.name, sb.seq, sb.qual, 0);
          else
            write_seq_record(outfp, infmt, force_fasta, sb.name, sb.seq, sb.qual, 0);
          nseqs_out++;
        }
      }
    }
    seq_buf_free(&sb);
    free(clone);
    mygzclose(infp);
    free(sel_table);
    for (s = 0; s < sel_cnt; s++)
      free(sel_names[s]);
    free(sel_names);
    fprintf(stderr, "[fetchseq] %zu sequences (%zu clones) written for %zu component k-mers.\n",
            nseqs_out, sel_cnt, nkmer);
  }

  if (out1fp != NULL) {
    fclose(out1fp);
    fclose(out2fp);
  } else if (outfile != NULL) {
    fclose(outfp);
  }
  free(want_bits);
  free(alloc_kindex);
  free(alloc_names);
  return 0;
}
