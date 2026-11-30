#include "common.h"
#include "readseq.h"
#include "kmer.h"
#include "graph.h"

#include <string.h>

static void usage(const char *prog) {
  fprintf(stderr,
"Program: repeatnet (ab initio centromeric satellite detection)\n"
"Usage:   %s <command> [options]\n"
"\n"
"Commands:\n"
"  -- Pipeline\n"
"     loadseq      index sanger/illumina/hifi/ont/pacbio-clr reads into .winlog\n"
"     makegraph    filter/merge .winlog and build co-occurrence graph (.matrix/.viz)\n"
"     components   partition a .matrix graph into connected components\n"
"     fetchseq     extract reads or read pairs supporting a connected component\n"
"\n"
"  -- Utilities\n"
"     trim         remove k-mers in a component/file from a .winlog\n"
"     encode       encode a k-mer string (1..31 bp) into its 64-bit vertex ID\n"
"     decode       decode 64-bit vertex IDs back to k-mer sequences\n"
"     help         display help for a command ('%s <command> --help')\n",
          prog, prog);
}

int main(int argc, char **argv) {
  const char *cmd;

  EDGEHIST = 0;
  collisions = 0;
  WS = KMER_DEFAULT;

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
