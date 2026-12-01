#include "assemble.h"
#include "config.h"

#include <getopt.h>
#include <string.h>
#include <unistd.h>

void usage_assemble(void) {
  fprintf(stderr,
"Usage:   repeatnet assemble [options] (-i <reads.fa|fq> | -1 <r1.fq> -2 <r2.fq>)\n"
"\n"
"Assemble extracted component reads and run Tandem Repeats Finder (TRF) using\n"
"settings from a YAML configuration file (currently stubbed as future work).\n"
"\n"
"Options:\n"
"  -y, --config FILE      YAML config file (default: ./config.yaml if present)\n"
"  -m, --mode STR         sequencing mode: sanger, illumina, hifi, ont, pacbio-clr\n"
"  -A, --assembler NAME   override assembler profile (phrap, spades, hifiasm, flye, ...)\n"
"  -i, --input FILE       single/interleaved or long-read sequence file from fetchseq\n"
"  -1, --in1 FILE         forward mate file from fetchseq (use with --in2)\n"
"  -2, --in2 FILE         reverse mate file from fetchseq (use with --in1)\n"
"  -o, --outdir DIR       working/output directory (overrides YAML work_dir)\n"
"  -t, --threads INT      number of threads (overrides YAML threads)\n"
"      --show-config      print resolved YAML configuration and exit\n"
"      --init-config FILE write a default config.yaml template to FILE and exit\n"
"  -h, --help             show this help message\n");
}

int assemble(repeatnet_ctx_t *ctx, int argc, char **argv) {
  const char *config_path = NULL;
  const char *init_path = NULL;
  const char *asm_override = NULL;
  const char *infile = NULL;
  const char *in1file = NULL;
  const char *in2file = NULL;
  const char *outdir_override = NULL;
  int threads_override = 0;
  int show_config = 0;
  int mode = MODE_AUTO;
  int paired = 0;
  const char *loaded_from = "built-in defaults";
  const assembler_spec_t *asm_spec = NULL;

  enum { OPT_ASM_SHOW_CFG = 256, OPT_ASM_INIT_CFG };
  static const struct option long_opts[] = {
    {"config",      required_argument, 0, 'y'},
    {"mode",        required_argument, 0, 'm'},
    {"assembler",   required_argument, 0, 'A'},
    {"input",       required_argument, 0, 'i'},
    {"in1",         required_argument, 0, '1'},
    {"in2",         required_argument, 0, '2'},
    {"outdir",      required_argument, 0, 'o'},
    {"threads",     required_argument, 0, 't'},
    {"show-config", no_argument,       0, OPT_ASM_SHOW_CFG},
    {"init-config", required_argument, 0, OPT_ASM_INIT_CFG},
    {"help",        no_argument,       0, 'h'},
    {0, 0, 0, 0}
  };

  optind = 1;
  int opt;
  while ((opt = getopt_long(argc, argv, "y:m:A:i:1:2:o:t:h", long_opts, NULL)) != -1) {
    switch (opt) {
    case 'y': config_path = optarg; break;
    case 'm':
      mode = parse_seq_mode(optarg);
      if (mode < 0) {
        fprintf(stderr,
                "Error: unknown --mode '%s' (expected sanger, illumina, hifi, ont, or pacbio-clr).\n",
                optarg);
        return 1;
      }
      break;
    case 'A': asm_override = optarg; break;
    case 'i': infile = optarg; break;
    case '1': in1file = optarg; break;
    case '2': in2file = optarg; break;
    case 'o': outdir_override = optarg; break;
    case 't':
      threads_override = atoi(optarg);
      if (threads_override < 1) {
        fprintf(stderr, "Error: --threads (-t) must be >= 1.\n");
        return 1;
      }
      break;
    case OPT_ASM_SHOW_CFG: show_config = 1; break;
    case OPT_ASM_INIT_CFG: init_path = optarg; break;
    case 'h': usage_assemble(); return 0;
    default:  usage_assemble(); return 1;
    }
  }

  if (init_path != NULL) {
    if (repeatnet_config_write_template(init_path) != 0)
      return 1;
    fprintf(stderr, "[assemble] Wrote default YAML configuration template to '%s'.\n",
            init_path);
    return 0;
  }

  if (infile == NULL && in1file == NULL && in2file == NULL && optind < argc)
    infile = argv[optind++];

  if (in1file != NULL || in2file != NULL) {
    if (in1file == NULL || in2file == NULL) {
      fprintf(stderr, "Error: both --in1 (-1) and --in2 (-2) must be provided together.\n");
      return 1;
    }
    if (infile != NULL) {
      fprintf(stderr, "Error: specify either -i/--input or -1/-2, not both.\n");
      return 1;
    }
    paired = 1;
  }

  /* Load YAML config: explicit -y must succeed; otherwise load ./config.yaml if present */
  if (config_path != NULL) {
    if (repeatnet_config_load_yaml(&ctx->config, config_path) != 0)
      return 1;
    loaded_from = config_path;
  } else if (access("config.yaml", R_OK) == 0) {
    if (repeatnet_config_load_yaml(&ctx->config, "config.yaml") != 0)
      return 1;
    loaded_from = "config.yaml";
  }

  if (threads_override > 0)
    ctx->config.threads = threads_override;
  if (outdir_override != NULL && outdir_override[0] != 0) {
    size_t len = strlen(outdir_override);
    char *copy = (char *) malloc(len + 1);
    memcpy(copy, outdir_override, len + 1);
    free(ctx->config.work_dir);
    ctx->config.work_dir = copy;
  }

  if (show_config) {
    fprintf(stdout, "# Configuration source: %s\n", loaded_from);
    repeatnet_config_print(&ctx->config, stdout);
    return 0;
  }

  if (mode == MODE_AUTO)
    mode = paired ? MODE_ILLUMINA : MODE_SANGER;

  if (asm_override != NULL) {
    asm_spec = repeatnet_config_find_assembler(&ctx->config, asm_override);
    if (asm_spec == NULL) {
      fprintf(stderr,
              "Error: assembler profile '%s' is not defined in %s.\n",
              asm_override, loaded_from);
      return 1;
    }
  } else {
    asm_spec = repeatnet_config_assembler_for_mode(&ctx->config, mode);
    if (asm_spec == NULL) {
      fprintf(stderr,
              "Error: mode '%s' maps to undefined assembler '%s' in %s.\n",
              seq_mode_name(mode),
              ctx->config.mode_assembler[mode] ? ctx->config.mode_assembler[mode] : "(null)",
              loaded_from);
      return 1;
    }
  }

  fprintf(stdout, "[assemble] Configuration source : %s\n", loaded_from);
  fprintf(stdout, "[assemble] Sequencing mode      : %s\n", seq_mode_name(mode));
  fprintf(stdout, "[assemble] Selected assembler   : %s (%s %s)\n",
          asm_spec->name, asm_spec->bin, asm_spec->args);
  if (ctx->config.trf.enabled) {
    fprintf(stdout, "[assemble] TRF consensus step   : %s <contigs.fa> %d %d %d %d %d %d %d %s\n",
            ctx->config.trf.bin,
            ctx->config.trf.match, ctx->config.trf.mismatch, ctx->config.trf.delta,
            ctx->config.trf.pm, ctx->config.trf.pi,
            ctx->config.trf.minscore, ctx->config.trf.maxperiod,
            ctx->config.trf.args);
  } else {
    fprintf(stdout, "[assemble] TRF consensus step   : disabled\n");
  }
  fprintf(stdout, "[assemble] Working directory    : %s (threads: %d)\n",
          ctx->config.work_dir, ctx->config.threads);
  if (paired)
    fprintf(stdout, "[assemble] Input mate files     : %s, %s\n", in1file, in2file);
  else if (infile != NULL)
    fprintf(stdout, "[assemble] Input sequence file  : %s\n", infile);

  fprintf(stderr,
          "[assemble] Note: downstream '%s' assembly and TRF execution is stubbed as future work.\n",
          asm_spec->name);
  return 0;
}
