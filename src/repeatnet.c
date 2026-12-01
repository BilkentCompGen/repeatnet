#include "common.h"
#include "readseq.h"
#include "kmer.h"
#include "graph.h"
#include "assemble.h"

#include <string.h>

static void usage(const char *prog) {
  fprintf(stderr,
"Program: repeatnet (ab initio centromeric satellite detection)\n"
"Usage:   %s <command> [options]\n"
"\n"
"Commands:\n"
"  -- Pipeline\n"
"     loadseq      index sanger/illumina/hifi/ont/pacbio-clr reads into .kindex\n"
"     makegraph    filter/merge .kindex and build co-occurrence graph (.matrix/.viz)\n"
"     components   partition a .matrix graph into connected components\n"
"     fetchseq     extract reads or read pairs supporting a connected component\n"
"     assemble     assemble component reads + run TRF via YAML config [future work]\n"
"\n"
"  -- Utilities\n"
"     trim         remove k-mers in a component/file from a .kindex\n"
"     encode       encode a k-mer string (1..31 bp) into its 64-bit vertex ID\n"
"     decode       decode 64-bit vertex IDs back to k-mer sequences\n"
"     help         display help for a command ('%s <command> --help')\n",
          prog, prog);
}

int main(int argc, char **argv) {
  repeatnet_ctx_t ctx;
  const char *cmd;
  int rc = 1;

  if (argc < 2) {
    usage(argv[0]);
    return 1;
  }

  cmd = argv[1];
  if (strcmp(cmd, "-h") == 0 || strcmp(cmd, "--help") == 0 || strcmp(cmd, "help") == 0) {
    if (argc >= 3) {
      if (strcmp(argv[2], "loadseq") == 0)    { usage_loadseq();    return 0; }
      if (strcmp(argv[2], "makegraph") == 0)  { usage_makegraph();  return 0; }
      if (strcmp(argv[2], "components") == 0) { usage_components(); return 0; }
      if (strcmp(argv[2], "fetchseq") == 0)   { usage_fetchseq();   return 0; }
      if (strcmp(argv[2], "assemble") == 0)   { usage_assemble();   return 0; }
      if (strcmp(argv[2], "trim") == 0)       { usage_trim();       return 0; }
      if (strcmp(argv[2], "encode") == 0)     { usage_encode();     return 0; }
      if (strcmp(argv[2], "decode") == 0)     { usage_decode();     return 0; }
    }
    usage(argv[0]);
    return 0;
  }

  repeatnet_ctx_init(&ctx);

  if      (strcmp(cmd, "loadseq") == 0)    rc = loadseq(&ctx, argc - 1, argv + 1);
  else if (strcmp(cmd, "makegraph") == 0)  rc = makegraph(&ctx, argc - 1, argv + 1);
  else if (strcmp(cmd, "components") == 0) rc = components(&ctx, argc - 1, argv + 1);
  else if (strcmp(cmd, "fetchseq") == 0)   rc = fetchseq(&ctx, argc - 1, argv + 1);
  else if (strcmp(cmd, "assemble") == 0)   rc = assemble(&ctx, argc - 1, argv + 1);
  else if (strcmp(cmd, "trim") == 0)       rc = cmd_trim(&ctx, argc - 1, argv + 1);
  else if (strcmp(cmd, "encode") == 0)     rc = cmd_encode(&ctx, argc - 1, argv + 1);
  else if (strcmp(cmd, "decode") == 0)     rc = cmd_decode(&ctx, argc - 1, argv + 1);
  else {
    fprintf(stderr, "[repeatnet] unrecognized command '%s'\n\n", cmd);
    usage(argv[0]);
    rc = 1;
  }

  repeatnet_ctx_destroy(&ctx);
  return rc;
}
