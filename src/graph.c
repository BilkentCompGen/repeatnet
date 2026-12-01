#include "graph.h"
#include "common.h"
#include "kmer.h"

#include <getopt.h>
#include <string.h>
#include <unistd.h>

void usage_makegraph(void) {
  fprintf(stderr,
"Usage:   repeatnet makegraph [options] -x <file.kindex>\n"
"\n"
"Filter and merge reverse-complement k-mers from a .kindex file and build\n"
"the 64-bit co-occurrence repeat graph (.matrix, .viz, .histogram, optional .edges).\n"
"\n"
"Options:\n"
"  -x, --kindex FILE      input .kindex file produced by 'repeatnet loadseq'\n"
"  -c, --ccut N           minimum read/clone count per vertex (default: 1)\n"
"  -a, --acut N           minimum shared reads/clones per edge (0 = use --ecut; default: 0)\n"
"  -e, --ecut F           normalized Sorensen-Dice edge weight cutoff (default: 0.0)\n"
"  -m, --merge            merge reverse-complement k-mers (default)\n"
"  -M, --no-merge         do not merge reverse-complement k-mers\n"
"  -H, --hash N           append explicit .h<N> tag to output filenames\n"
"      --edgehist         also write an ASCII .edges weight list\n"
"      --trim FILE        also write a trimmed .kindex/.kmers dropping IDs in FILE\n"
"  -h, --help             show this help message\n");
}

void usage_components(void) {
  fprintf(stderr,
"Usage:   repeatnet components [options] -g <file.matrix>\n"
"\n"
"Partition a binary 64-bit .matrix repeat graph into connected components\n"
"(<prefix>-<N>.{matrix,viz,txt}) and write vertex degrees (<matrix>.degrees).\n"
"\n"
"Options:\n"
"  -g, --matrix FILE      input binary .matrix file from 'repeatnet makegraph'\n"
"  -p, --prefix STR       output prefix for component files (default: component)\n"
"      --getn FILE        also write <FILE>.neighbors for hub vertex IDs in FILE\n"
"  -h, --help             show this help message\n");
}

uint32_t compare_wloc_vec(const uint32_t *a, uint32_t na,
                          const uint32_t *b, uint32_t nb,
                          uint32_t min_needed) {
  uint32_t max_possible;
  uint32_t ia = 0, ib = 0, eb = 0;

  if (na == 0 || nb == 0)
    return 0;
  if (a[na - 1] < b[0] || b[nb - 1] < a[0])
    return 0;

  max_possible = (na < nb) ? na : nb;
  if (max_possible < min_needed)
    return 0;

  while (ia < na && ib < nb) {
    uint32_t va = a[ia];
    uint32_t vb = b[ib];
    if (va == vb) {
      eb++;
      ia++;
      ib++;
    } else if (va < vb) {
      ia++;
    } else {
      ib++;
    }
  }
  return eb;
}

void compare(repeatnet_ctx_t *ctx, const char *fname, int hashtype,
             int has_hash_flag, float ecut, int ccut, int acut, int merge) {
  size_t ai, aj, idx;
  char *fname2, *cuttag, *htag;
  FILE *graph, *matlog, *edgelog = NULL;
  float thiscut = ecut;
  uint64_t dumped = 0;
  const char *msuffix = merge ? ".merged" : "";
  uint32_t min_vertex_cnt;
  uint32_t min_shared;
  size_t *active;
  size_t nactive = 0;

  if (merge)
    compactwins(ctx);

  if (acut != 0)
    thiscut = (float)acut;

  fprintf(stdout, "acut: %d\nthiscut: %d\n", acut, (int)thiscut);

  cuttag = (acut != 0) ? fmt_path("a%d", acut) : fmt_path("e%d", (int)(ecut * 100));
  htag = has_hash_flag ? fmt_path(".h%d", hashtype) : fmt_path("%s", "");

  fname2 = fmt_path("%s%s.cut%d.%s%s.viz", fname, htag, ccut, cuttag, msuffix);
  graph = myfopen(fname2, "w");
  free(fname2);

  fname2 = fmt_path("%s%s.cut%d.%s%s.matrix", fname, htag, ccut, cuttag, msuffix);
  matlog = myfopen(fname2, "w");
  free(fname2);

  if (ctx->edgehist) {
    fname2 = fmt_path("%s%s.cut%d.%s%s.edges", fname, htag, ccut, cuttag, msuffix);
    edgelog = myfopen(fname2, "w");
    free(fname2);
  }
  free(cuttag);
  free(htag);

  fprintf(graph, "graph G{\n");

  fwrite(&dumped, sizeof(uint64_t), 1, matlog);
  fwrite(&ctx->ws, sizeof(int), 1, matlog);

  fprintf(stdout, "Comparing...");
  fflush(stdout);

  min_vertex_cnt = (ccut > 0) ? (uint32_t)ccut : 1U;
  if (acut > 0 && (uint32_t)acut > min_vertex_cnt)
    min_vertex_cnt = (uint32_t)acut;
  min_shared = (acut > 0) ? (uint32_t)acut : 1U;

  active = (size_t *) malloc((ctx->kmers.nentries ? ctx->kmers.nentries : 1) * sizeof(size_t));
  for (idx = 0; idx < ctx->kmers.nentries; idx++) {
    const kmer_entry_t *e = &ctx->kmers.entries[idx];
    if (e->cnt >= min_vertex_cnt && e->ids != NULL)
      active[nactive++] = idx;
  }

  for (ai = 0; ai < nactive; ai++) {
    const kmer_entry_t *ei = &ctx->kmers.entries[active[ai]];
    for (aj = ai + 1; aj < nactive; aj++) {
      const kmer_entry_t *ej = &ctx->kmers.entries[active[aj]];
      uint32_t eboth = compare_wloc_vec(ei->ids, ei->cnt, ej->ids, ej->cnt, min_shared);
      int pass_edge;

      if (acut > 0) {
        pass_edge = (eboth >= (uint32_t)acut);
      } else if (ecut > 0.0f) {
        float eweight = 2.0f * (float)eboth / (float)(ei->cnt + ej->cnt);
        pass_edge = (eboth > 0 && eweight >= ecut);
      } else {
        pass_edge = (eboth > 0);
      }

      if (pass_edge) {
        fprintf(graph, "\t%" PRIu64 " -- %" PRIu64 ";\n", ei->code, ej->code);
        fwrite(&ei->code, sizeof(uint64_t), 1, matlog);
        fwrite(&ej->code, sizeof(uint64_t), 1, matlog);
        fwrite(&eboth, sizeof(uint32_t), 1, matlog);
        dumped++;
        if (ctx->edgehist)
          fprintf(edgelog, "%" PRIu32 "\n", eboth);
      }
    }
  }

  free(active);

  fprintf(graph, "}\n");
  fclose(graph);

  rewind(matlog);
  fwrite(&dumped, sizeof(uint64_t), 1, matlog);
  fclose(matlog);

  if (ctx->edgehist)
    fclose(edgelog);
  printf("matsize: %" PRIu64 "\nWS: %d\n", dumped, ctx->ws);
  fprintf(stdout, "\nCompared...\n");
}

static int cmp_u64(const void *a, const void *b) {
  uint64_t va = *(const uint64_t *)a;
  uint64_t vb = *(const uint64_t *)b;
  return (va > vb) - (va < vb);
}

static size_t unique_sorted_u64(uint64_t *arr, size_t n) {
  size_t i, out = 0;
  if (n == 0)
    return 0;
  qsort(arr, n, sizeof(uint64_t), cmp_u64);
  for (i = 0; i < n; i++) {
    if (i == 0 || arr[i] != arr[i - 1])
      arr[out++] = arr[i];
  }
  return out;
}

static size_t lower_bound_u64(const uint64_t *arr, size_t n, uint64_t val) {
  size_t lo = 0, hi = n;
  while (lo < hi) {
    size_t mid = lo + (hi - lo) / 2;
    if (arr[mid] < val)
      lo = mid + 1;
    else
      hi = mid;
  }
  return lo;
}

size_t loadMatrix(repeatnet_ctx_t *ctx, const char *fname, const char *fname2) {
  FILE *matlog;
  FILE *degrees;
  char *name;
  uint64_t dumped = 0;
  uint64_t max_code;
  size_t loadcnt = 0, k;
  u64_set_t query_set = {NULL, 0, 0};
  u64_set_t neigh_set = {NULL, 0, 0};
  int do_getn = (fname2 != NULL && fname2[0] != 0);
  uint64_t *verts;
  size_t nverts;
  uint32_t *matdegrees;

  fprintf(stdout, "Loading matrix...");
  fflush(stdout);

  matlog = myfopen(fname, "r");
  if (fread(&dumped, sizeof(uint64_t), 1, matlog) != 1 ||
      fread(&ctx->ws, sizeof(int), 1, matlog) != 1 ||
      ctx->ws < KMER_MIN || ctx->ws > KMER_MAX) {
    fprintf(stderr, "Error: malformed matrix header in %s\n", fname);
    fclose(matlog);
    exit(1);
  }

  max_code = 1ULL << (2 * ctx->ws);
  printf("matsize: %" PRIu64 "\nWS: %d\n", dumped, ctx->ws);

  if (do_getn) {
    FILE *neighbor = myfopen(fname2, "r");
    char tok[256];
    u64_set_init(&query_set, 64);
    u64_set_init(&neigh_set, 256);
    while (fscanf(neighbor, "%255s", tok) == 1) {
      uint64_t val;
      if (parse_kmer_or_id_token(tok, ctx->ws, &val)) {
        u64_set_insert(&query_set, val);
        u64_set_insert(&neigh_set, val);
        printf("Look for: %" PRIu64 "\n", val);
      }
    }
    fclose(neighbor);
  }

  free(ctx->interactions);
  ctx->interactions = (struct imatrix *) malloc(
      sizeof(struct imatrix) * (size_t)(dumped ? dumped : 1));

  while (loadcnt < (size_t)dumped && !feof(matlog)) {
    uint64_t vi, vj;
    uint32_t eboth;
    if (fread(&vi, sizeof(uint64_t), 1, matlog) != 1)
      break;
    if (fread(&vj, sizeof(uint64_t), 1, matlog) != 1 ||
        fread(&eboth, sizeof(uint32_t), 1, matlog) != 1)
      break;
    if (vi >= max_code || vj >= max_code)
      continue;

    ctx->interactions[loadcnt].i = vi;
    ctx->interactions[loadcnt].j = vj;
    ctx->interactions[loadcnt].eweight = eboth;
    loadcnt++;

    if (do_getn) {
      if (u64_set_contains(&query_set, vi))
        u64_set_insert(&neigh_set, vj);
      if (u64_set_contains(&query_set, vj))
        u64_set_insert(&neigh_set, vi);
    }
  }
  fclose(matlog);

  if (do_getn) {
    FILE *nfile;
    uint64_t *out_ids = (uint64_t *) malloc((neigh_set.nkeys ? neigh_set.nkeys : 1) * sizeof(uint64_t));
    size_t n_out = 0, s;
    for (s = 0; s < neigh_set.cap; s++) {
      if (neigh_set.keys[s] != KMER_EMPTY)
        out_ids[n_out++] = neigh_set.keys[s];
    }
    qsort(out_ids, n_out, sizeof(uint64_t), cmp_u64);

    name = fmt_path("%s.neighbors", fname2);
    nfile = myfopen(name, "w");
    free(name);
    for (s = 0; s < n_out; s++)
      fprintf(nfile, "%" PRIu64 "\n", out_ids[s]);
    fclose(nfile);
    free(out_ids);
    u64_set_free(&query_set);
    u64_set_free(&neigh_set);
  }

  fprintf(stdout, "\nMatrix loaded.\n");

  /* Compute sparse vertex degrees via coordinate compression */
  verts = (uint64_t *) malloc((loadcnt * 2 + 1) * sizeof(uint64_t));
  for (k = 0; k < loadcnt; k++) {
    verts[2 * k]     = ctx->interactions[k].i;
    verts[2 * k + 1] = ctx->interactions[k].j;
  }
  nverts = unique_sorted_u64(verts, loadcnt * 2);
  matdegrees = (uint32_t *) calloc(nverts ? nverts : 1, sizeof(uint32_t));
  for (k = 0; k < loadcnt; k++) {
    size_t u = lower_bound_u64(verts, nverts, ctx->interactions[k].i);
    size_t v = lower_bound_u64(verts, nverts, ctx->interactions[k].j);
    matdegrees[u]++;
    matdegrees[v]++;
  }

  name = fmt_path("%s.degrees", fname);
  degrees = myfopen(name, "w");
  free(name);
  for (k = 0; k < nverts; k++)
    fprintf(degrees, "%" PRIu64 "\t%" PRIu32 "\n", verts[k], matdegrees[k]);
  fclose(degrees);

  free(matdegrees);
  free(verts);
  return loadcnt;
}

/* ---------------- Sparse 64-bit Connected Components (DSU + CSR) ---------------- */

static size_t dsu_find(size_t *parent, size_t x) {
  while (parent[x] != x) {
    parent[x] = parent[parent[x]];
    x = parent[x];
  }
  return x;
}

static void dsu_union(size_t *parent, uint32_t *rank, size_t a, size_t b) {
  size_t ra = dsu_find(parent, a);
  size_t rb = dsu_find(parent, b);
  if (ra == rb)
    return;
  if (rank[ra] < rank[rb]) {
    parent[ra] = rb;
  } else if (rank[ra] > rank[rb]) {
    parent[rb] = ra;
  } else {
    parent[rb] = ra;
    rank[ra]++;
  }
}

static void cleanup_stale_components(const char *prefix, size_t start_idx) {
  size_t tmp;
  for (tmp = start_idx; ; tmp++) {
    int removed_any = 0;
    char *fname = fmt_path("%s-%zu.matrix", prefix, tmp);
    if (access(fname, F_OK) == 0 && remove(fname) == 0) removed_any = 1;
    free(fname);
    fname = fmt_path("%s-%zu.viz", prefix, tmp);
    if (access(fname, F_OK) == 0 && remove(fname) == 0) removed_any = 1;
    free(fname);
    fname = fmt_path("%s-%zu.txt", prefix, tmp);
    if (access(fname, F_OK) == 0 && remove(fname) == 0) removed_any = 1;
    free(fname);
    if (!removed_any)
      break;
  }
}

void connComp(const repeatnet_ctx_t *ctx, size_t matrixcnt) {
  connCompPrefix(ctx, matrixcnt, "component");
}

void connCompPrefix(const repeatnet_ctx_t *ctx, size_t matrixcnt, const char *prefix) {
  struct timeval start, end;
  uint64_t *verts;
  size_t numNodes, k, u, c;
  size_t *parent, *edge_u, *comp_of_root;
  uint32_t *rank;
  size_t ncomponents = 0;
  size_t *edge_counts, *edge_offsets, *edge_cursor, *csr_edges;
  size_t *vert_counts, *vert_offsets, *vert_cursor, *csr_verts;
  char window1[KMER_MAX + 4];
  char window2[KMER_MAX + 4];

  gettimeofday(&start, NULL);
  printf("Computing connected components...\n");

  if (matrixcnt == 0) {
    printf("total number of nodes in the graph:0\ntotal number of interactions:0\n");
    cleanup_stale_components(prefix, 1);
    gettimeofday(&end, NULL);
    printf("\n***************\nComponents computation: %ld microseconds.\n",
           elapsed_usec(&start, &end));
    return;
  }

  /* 1. Coordinate-compress unique 64-bit vertex IDs into sorted verts[0 .. numNodes-1] */
  verts = (uint64_t *) malloc(matrixcnt * 2 * sizeof(uint64_t));
  for (k = 0; k < matrixcnt; k++) {
    verts[2 * k]     = ctx->interactions[k].i;
    verts[2 * k + 1] = ctx->interactions[k].j;
  }
  numNodes = unique_sorted_u64(verts, matrixcnt * 2);
  printf("total number of nodes in the graph:%zu\ntotal number of interactions:%zu\n",
         numNodes, matrixcnt);

  /* 2. Union-Find over dense vertex indices 0 .. numNodes-1 */
  parent = (size_t *) malloc(numNodes * sizeof(size_t));
  rank   = (uint32_t *) calloc(numNodes, sizeof(uint32_t));
  edge_u = (size_t *) malloc(matrixcnt * sizeof(size_t));
  for (u = 0; u < numNodes; u++)
    parent[u] = u;

  for (k = 0; k < matrixcnt; k++) {
    size_t ui = lower_bound_u64(verts, numNodes, ctx->interactions[k].i);
    size_t uj = lower_bound_u64(verts, numNodes, ctx->interactions[k].j);
    edge_u[k] = ui;
    dsu_union(parent, rank, ui, uj);
  }
  free(rank);

  /* 3. Assign deterministic 1..K component IDs in order of edge appearance */
  comp_of_root = (size_t *) calloc(numNodes, sizeof(size_t));
  for (k = 0; k < matrixcnt; k++) {
    size_t r = dsu_find(parent, edge_u[k]);
    if (comp_of_root[r] == 0)
      comp_of_root[r] = ++ncomponents;
  }

  /* 4. Group edges and already-sorted vertices into CSR buckets by component */
  edge_counts  = (size_t *) calloc(ncomponents + 1, sizeof(size_t));
  vert_counts  = (size_t *) calloc(ncomponents + 1, sizeof(size_t));
  for (k = 0; k < matrixcnt; k++)
    edge_counts[comp_of_root[dsu_find(parent, edge_u[k])]]++;
  for (u = 0; u < numNodes; u++)
    vert_counts[comp_of_root[dsu_find(parent, u)]]++;

  edge_offsets = (size_t *) malloc((ncomponents + 2) * sizeof(size_t));
  vert_offsets = (size_t *) malloc((ncomponents + 2) * sizeof(size_t));
  edge_cursor  = (size_t *) malloc((ncomponents + 1) * sizeof(size_t));
  vert_cursor  = (size_t *) malloc((ncomponents + 1) * sizeof(size_t));

  edge_offsets[1] = 0;
  vert_offsets[1] = 0;
  for (c = 1; c <= ncomponents; c++) {
    edge_cursor[c] = edge_offsets[c];
    vert_cursor[c] = vert_offsets[c];
    edge_offsets[c + 1] = edge_offsets[c] + edge_counts[c];
    vert_offsets[c + 1] = vert_offsets[c] + vert_counts[c];
  }

  csr_edges = (size_t *) malloc(matrixcnt * sizeof(size_t));
  csr_verts = (size_t *) malloc(numNodes * sizeof(size_t));
  for (k = 0; k < matrixcnt; k++) {
    size_t cid = comp_of_root[dsu_find(parent, edge_u[k])];
    csr_edges[edge_cursor[cid]++] = k;
  }
  for (u = 0; u < numNodes; u++) {
    size_t cid = comp_of_root[dsu_find(parent, u)];
    csr_verts[vert_cursor[cid]++] = u;
  }

  free(edge_u);
  free(parent);
  free(comp_of_root);
  free(edge_counts);
  free(vert_counts);
  free(edge_cursor);
  free(vert_cursor);

  /* 5. Write component-<c>.{matrix,viz,txt} */
  for (c = 1; c <= ncomponents; c++) {
    char *fname;
    FILE *matlog, *matviz, *mattxt;
    uint64_t dumped = (uint64_t)(edge_offsets[c + 1] - edge_offsets[c]);
    size_t ei, vi;

    fname = fmt_path("%s-%zu.matrix", prefix, c);
    matlog = myfopen(fname, "w");
    free(fname);

    fname = fmt_path("%s-%zu.viz", prefix, c);
    matviz = myfopen(fname, "w");
    free(fname);

    fname = fmt_path("%s-%zu.txt", prefix, c);
    mattxt = myfopen(fname, "w");
    free(fname);

    fprintf(matviz, "subgraph cluster%zu{\n", c);
    fprintf(matviz, "\tlabel = \"Cluster #%zu\";\n", c);
    fwrite(&dumped, sizeof(uint64_t), 1, matlog);
    fwrite(&ctx->ws, sizeof(int), 1, matlog);

    for (ei = edge_offsets[c]; ei < edge_offsets[c + 1]; ei++) {
      const struct imatrix *ed = &ctx->interactions[csr_edges[ei]];
      fwrite(&ed->i, sizeof(uint64_t), 1, matlog);
      fwrite(&ed->j, sizeof(uint64_t), 1, matlog);
      fwrite(&ed->eweight, sizeof(uint32_t), 1, matlog);

      decode_window(ed->i, ctx->ws, window1);
      decode_window(ed->j, ctx->ws, window2);
      fprintf(matviz, "\t%s\t--\t%s;\n", window1, window2);
    }

    /* csr_verts[vert_offsets[c] .. vert_offsets[c+1]-1] is already unique & sorted! */
    for (vi = vert_offsets[c]; vi < vert_offsets[c + 1]; vi++) {
      decode_window(verts[csr_verts[vi]], ctx->ws, window1);
      fprintf(mattxt, "%s\n", window1);
    }

    fprintf(stdout, "Component %zu\tdumped:%" PRIu64 "\n", c, dumped);
    fprintf(matviz, "}\n");
    fclose(matlog);
    fclose(matviz);
    fclose(mattxt);
  }

  cleanup_stale_components(prefix, ncomponents + 1);

  free(csr_edges);
  free(csr_verts);
  free(edge_offsets);
  free(vert_offsets);
  free(verts);

  gettimeofday(&end, NULL);
  printf("\n***************\nComponents computation: %ld microseconds.\n",
         elapsed_usec(&start, &end));
}

int makegraph(repeatnet_ctx_t *ctx, int argc, char **argv) {
  FILE *in;
  char *fname = NULL;
  char *trimwinfile = NULL;
  int hashtype = 11;
  int has_hash_flag = 0;
  float ecut = 0.0f;
  int acut = 0;
  int ccut = 1;
  int MERGE = 1;

  enum { OPT_MG_EDGEHIST = 256, OPT_MG_TRIM, OPT_MG_NOMERGE };
  static const struct option long_opts[] = {
    {"kindex",   required_argument, 0, 'x'},
    {"input",    required_argument, 0, 'x'},
    {"winlog",   required_argument, 0, 'x'},
    {"loadwin",  required_argument, 0, 'x'},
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

  ctx->edgehist = 0;
  optind = 1;
  int opt;
  while ((opt = getopt_long(argc, argv, "x:i:w:H:e:a:c:mMh", long_opts, NULL)) != -1) {
    switch (opt) {
    case 'x':
    case 'i':
    case 'w': fname = optarg; break;
    case 'H': hashtype = atoi(optarg); has_hash_flag = 1; break;
    case 'e': ecut = (float)atof(optarg); break;
    case 'a': acut = atoi(optarg); break;
    case 'c': ccut = atoi(optarg); break;
    case 'm': MERGE = 1; break;
    case 'M':
    case OPT_MG_NOMERGE:  MERGE = 0; break;
    case OPT_MG_EDGEHIST: ctx->edgehist = 1; break;
    case OPT_MG_TRIM:     trimwinfile = optarg; break;
    case 'h': usage_makegraph(); return 0;
    default:  usage_makegraph(); return 1;
    }
  }

  if (fname == NULL && optind < argc)
    fname = argv[optind++];

  if (fname == NULL || fname[0] == 0) {
    usage_makegraph();
    return 1;
  }

  in = myfopen(fname, "r");
  do_loaded(ctx, in, fname);
  fclose(in);

  if (trimwinfile != NULL)
    trimwins(ctx, fname, hashtype, has_hash_flag, trimwinfile);

  compare(ctx, fname, hashtype, has_hash_flag, ecut, ccut, acut, MERGE);

  free_win_arrays(ctx);
  return 0;
}

int components(repeatnet_ctx_t *ctx, int argc, char **argv) {
  char *fname = NULL;
  char *getnfile = NULL;
  const char *prefix = "component";
  size_t matrixcnt;

  enum { OPT_COMP_GETN = 256 };
  static const struct option long_opts[] = {
    {"matrix",     required_argument, 0, 'g'},
    {"loadmatrix", required_argument, 0, 'g'},
    {"prefix",     required_argument, 0, 'p'},
    {"getn",       required_argument, 0, OPT_COMP_GETN},
    {"help",       no_argument,       0, 'h'},
    {0, 0, 0, 0}
  };

  optind = 1;
  int opt;
  while ((opt = getopt_long(argc, argv, "g:p:h", long_opts, NULL)) != -1) {
    switch (opt) {
    case 'g': fname = optarg; break;
    case 'p': prefix = optarg; break;
    case OPT_COMP_GETN: getnfile = optarg; break;
    case 'h': usage_components(); return 0;
    default:  usage_components(); return 1;
    }
  }

  if (fname == NULL && optind < argc)
    fname = argv[optind++];

  if (fname == NULL || fname[0] == 0) {
    usage_components();
    return 1;
  }

  matrixcnt = loadMatrix(ctx, fname, getnfile);
  connCompPrefix(ctx, matrixcnt, prefix);
  free(ctx->interactions);
  ctx->interactions = NULL;
  return 0;
}
