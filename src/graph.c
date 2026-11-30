#include "graph.h"
#include "common.h"
#include "kmer.h"

#include <getopt.h>
#include <string.h>
#include <unistd.h>

void usage_makegraph(void){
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

void usage_components(void){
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

void compare_wloc(struct wpair *wloc1, struct wpair *wloc2, int *eboth){
  struct wpair *w1 = wloc1;
  struct wpair *w2 = wloc2;
  int eb = 0;

  if (WINORDER == ASCENDING){
    while (w1 != NULL && w2 != NULL){
      if (w1->id == w2->id){
	eb++;
	w1 = w1->next;
	w2 = w2->next;
      }
      else if (w1->id < w2->id){
	w1 = w1->next;
      }
      else{
	w2 = w2->next;
      }
    }
  }
  else{
    while (w1 != NULL && w2 != NULL){
      if (w1->id == w2->id){
	eb++;
	w1 = w1->next;
	w2 = w2->next;
      }
      else if (w1->id < w2->id){
	w2 = w2->next;
      }
      else{
	w1 = w1->next;
      }
    }
  }

  *eboth = eb;
}

void compare(char *fname, int hashtype, float ecut, int ccut, int acut, int merge){
  int i, j;
  char *fname2;
  char *cuttag;
  FILE *graph, *matlog, *edgelog = NULL;
  int e1, e2, eboth;
  float eweight;
  float thiscut = ecut;
  int dumped = -12345;
  const char *msuffix = merge ? ".merged" : "";

  if (merge)
    compactwins();

  if (acut != 0)
    thiscut = (float)acut;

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

  fwrite(&dumped, sizeof(int), 1, matlog);
  dumped = 0;
  fwrite(&WS, sizeof(int), 1, matlog);

  printf("Mode : %s\n", WINORDER == ASCENDING ? "ascending" : "descending");

  fprintf(stdout, "Comparing...");
  fflush(stdout);

  /* Only windows with an occupied location list and count >= ccut can
     produce an edge, and there are far fewer of those than the 4^WS slots. */
  int *active = (int *) malloc(sizeof(int) * (size_t)wincnt);
  int nactive = 0;
  for (i = 0; i < wincnt; i++)
    if (windowcnt[i] >= ccut && winlocs[i] != NULL)
      active[nactive++] = i;

  int ai, aj;
  for (ai = 0; ai < nactive; ai++){
    i = active[ai];
    for (aj = ai + 1; aj < nactive; aj++){
      j = active[aj];

      compare_wloc(winlocs[i], winlocs[j], &eboth);

      e1 = windowcnt[i];
      e2 = windowcnt[j];
      eweight = 2.0f * (float)eboth / (float)(e1 + e2);

      int pass_edge;
      if (acut > 0)
	pass_edge = (eboth >= acut);
      else if (ecut > 0.0f)
	pass_edge = (eboth > 0 && eweight >= ecut);
      else
	pass_edge = (eboth > 0);

      if (pass_edge){
	fprintf(graph, "\t%d -- %d;\n", i, j);
	fwrite(&i, sizeof(int), 1, matlog);
	fwrite(&j, sizeof(int), 1, matlog);
	fwrite(&eboth, sizeof(int), 1, matlog);
	dumped++;
	if (EDGEHIST)
	  fprintf(edgelog, "%d\n", eboth);
      }
    }
  }

  free(active);

  fprintf(graph, "}\n");
  fclose(graph);

  rewind(matlog);
  fwrite(&dumped, sizeof(int), 1, matlog);

  fclose(matlog);
  if (EDGEHIST)
    fclose(edgelog);
  printf("matsize: %d\nWS: %d\n", dumped, WS);
  fprintf(stdout, "\nCompared...\n");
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

  matdegrees = (int *) calloc((size_t)wincnt, sizeof(int));

  if (nfile != NULL){
    is_query = (unsigned char *) calloc((size_t)wincnt, sizeof(unsigned char));
    in_neighbors = (unsigned char *) calloc((size_t)wincnt, sizeof(unsigned char));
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
    matdegrees[i]++;
    matdegrees[j]++;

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
  for (i = 0; i < wincnt; i++)
    if (matdegrees[i] != 0)
      fprintf(degrees, "%d\t%d\n", i, matdegrees[i]);
  fclose(degrees);

  free(matdegrees);

  return loadcnt;
}

#define UNCLUSTERED 0
#define SEQ_EXISTS 1

typedef struct listNode {
  int seqId;
  struct listNode *next;
} _listNode;

typedef struct interNode {
  int v1;
  int v2;
  int w;
  struct interNode *next;
} _interNode;

static int cmp_int(const void *a, const void *b){
  int va = *(const int *)a;
  int vb = *(const int *)b;
  return (va > vb) - (va < vb);
}

void connComp(int matrixcnt, int max_win){
  connCompPrefix(matrixcnt, max_win, "component");
}

void connCompPrefix(int matrixcnt, int max_win, const char *prefix){
  struct timeval start, end;
  gettimeofday(&start, NULL);

  printf("Computing connected components...\n");

  int *seqs = (int *) calloc((size_t)max_win, sizeof(int));
  int numNodes = 0;
  int v1, v2, w;
  int tmp;

  for (tmp = 0; tmp < matrixcnt; tmp++){
    v1 = interactions[tmp].i;
    v2 = interactions[tmp].j;
    seqs[v1] = SEQ_EXISTS;
    seqs[v2] = SEQ_EXISTS;
  }

  for (tmp = 0; tmp < max_win; tmp++){
    if (seqs[tmp] == SEQ_EXISTS)
      numNodes++;
  }
  free(seqs);

  printf("total number of nodes in the graph:%d\ntotal number of interactions:%d\n", numNodes, matrixcnt);

  int *seqComp = (int *) calloc((size_t)max_win, sizeof(int));
  struct listNode **compLists = (struct listNode **) calloc((size_t)(numNodes + 1), sizeof(struct listNode *));
  struct listNode **lastNodes = (struct listNode **) calloc((size_t)(numNodes + 1), sizeof(struct listNode *));
  struct interNode **interNodes = (struct interNode **) calloc((size_t)(numNodes + 1), sizeof(struct interNode *));
  struct interNode **lastInterNodes = (struct interNode **) calloc((size_t)(numNodes + 1), sizeof(struct interNode *));

  int numComponents = 0;
  struct listNode *compItr, *newNode, *newNode2;
  int seq1Comp, seq2Comp;
  struct interNode *interNodesItr, *newInterNode;

  int k;
  for (k = 0; k < matrixcnt; k++){
    v1 = interactions[k].i;
    v2 = interactions[k].j;
    w  = interactions[k].eweight;

    newInterNode = (struct interNode *) malloc(sizeof(struct interNode));
    newInterNode->v1 = v1;
    newInterNode->v2 = v2;
    newInterNode->w  = w;
    newInterNode->next = NULL;

    if (seqComp[v1] == UNCLUSTERED && seqComp[v2] == UNCLUSTERED){
      numComponents++;
      newNode = (struct listNode *) malloc(sizeof(struct listNode));
      newNode->seqId = v1;
      compLists[numComponents] = newNode;
      newNode2 = (struct listNode *) malloc(sizeof(struct listNode));
      newNode2->seqId = v2;
      newNode2->next = NULL;
      compLists[numComponents]->next = newNode2;
      lastNodes[numComponents] = newNode2;
      seqComp[v1] = numComponents;
      seqComp[v2] = numComponents;
      interNodes[numComponents] = newInterNode;
      lastInterNodes[numComponents] = interNodes[numComponents];
    }
    else if (seqComp[v1] != UNCLUSTERED && seqComp[v2] == UNCLUSTERED){
      seq1Comp = seqComp[v1];
      newNode = (struct listNode *) malloc(sizeof(struct listNode));
      newNode->seqId = v2;
      newNode->next = NULL;
      lastNodes[seq1Comp]->next = newNode;
      lastNodes[seq1Comp] = newNode;
      seqComp[v2] = seq1Comp;
      lastInterNodes[seq1Comp]->next = newInterNode;
      lastInterNodes[seq1Comp] = newInterNode;
    }
    else if (seqComp[v1] == UNCLUSTERED && seqComp[v2] != UNCLUSTERED){
      seq2Comp = seqComp[v2];
      newNode = (struct listNode *) malloc(sizeof(struct listNode));
      newNode->seqId = v1;
      newNode->next = NULL;
      lastNodes[seq2Comp]->next = newNode;
      lastNodes[seq2Comp] = newNode;
      seqComp[v1] = seq2Comp;
      lastInterNodes[seq2Comp]->next = newInterNode;
      lastInterNodes[seq2Comp] = newInterNode;
    }
    else if ((seqComp[v1] != UNCLUSTERED && seqComp[v2] != UNCLUSTERED) &&
	     (seqComp[v1] != seqComp[v2])){
      seq1Comp = seqComp[v1];
      seq2Comp = seqComp[v2];
      compItr = compLists[seq2Comp];
      while (compItr != NULL){
	seqComp[compItr->seqId] = seq1Comp;
	compItr = compItr->next;
      }
      lastNodes[seq1Comp]->next = compLists[seq2Comp];
      lastNodes[seq1Comp] = lastNodes[seq2Comp];
      compLists[seq2Comp] = NULL;
      lastNodes[seq2Comp] = NULL;

      lastInterNodes[seq1Comp]->next = interNodes[seq2Comp];
      lastInterNodes[seq2Comp]->next = newInterNode;
      lastInterNodes[seq1Comp] = newInterNode;
      interNodes[seq2Comp] = NULL;
      lastInterNodes[seq2Comp] = NULL;
    }
    else if ((seqComp[v1] != UNCLUSTERED && seqComp[v2] != UNCLUSTERED) &&
	     (seqComp[v1] == seqComp[v2])){
      seq1Comp = seqComp[v1];
      lastInterNodes[seq1Comp]->next = newInterNode;
      lastInterNodes[seq1Comp] = newInterNode;
    }
  }

  FILE *matlog;
  FILE *matviz;
  FILE *mattxt;
  char *fname;
  int dumped;
  int ncomponents = 1;
  char window1[20];
  char window2[20];
  int *compIds = (int *) malloc((size_t)(numNodes ? numNodes : 1) * sizeof(int));

  for (tmp = 1; tmp <= numComponents; tmp++){
    interNodesItr = interNodes[tmp];
    if (interNodesItr != NULL){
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
      fwrite(&dumped, sizeof(int), 1, matlog);
      fwrite(&WS, sizeof(int), 1, matlog);

      while (interNodesItr != NULL){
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
      fwrite(&dumped, sizeof(int), 1, matlog);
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
    case 'e': ecut = (float)atof(optarg); break;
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
