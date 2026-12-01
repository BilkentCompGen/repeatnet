#include "config.h"
#include "common.h"

#include <ctype.h>
#include <errno.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

static char *dup_str(const char *s) {
  size_t n;
  char *p;
  if (s == NULL)
    return NULL;
  n = strlen(s);
  p = (char *) malloc(n + 1);
  memcpy(p, s, n + 1);
  return p;
}

static void replace_str(char **dst, const char *val) {
  char *copy = dup_str(val);
  free(*dst);
  *dst = copy;
}

static assembler_spec_t *upsert_assembler(repeatnet_config_t *cfg, const char *name) {
  size_t i;
  assembler_spec_t *sp;

  for (i = 0; i < cfg->nassemblers; i++) {
    if (strcasecmp(cfg->assemblers[i].name, name) == 0)
      return &cfg->assemblers[i];
  }
  if (cfg->nassemblers >= cfg->asm_cap) {
    cfg->asm_cap = cfg->asm_cap ? cfg->asm_cap * 2 : 8;
    cfg->assemblers = (assembler_spec_t *) realloc(
        cfg->assemblers, cfg->asm_cap * sizeof(assembler_spec_t));
  }
  sp = &cfg->assemblers[cfg->nassemblers++];
  sp->name = dup_str(name);
  sp->bin  = dup_str(name);
  sp->args = dup_str("");
  return sp;
}

void repeatnet_config_init(repeatnet_config_t *cfg) {
  assembler_spec_t *sp;

  memset(cfg, 0, sizeof(*cfg));
  cfg->threads = 4;
  cfg->work_dir = dup_str("assembly_out");

  cfg->mode_assembler[MODE_SANGER]     = dup_str("phrap");
  cfg->mode_assembler[MODE_ILLUMINA]   = dup_str("spades");
  cfg->mode_assembler[MODE_HIFI]       = dup_str("hifiasm");
  cfg->mode_assembler[MODE_ONT]        = dup_str("flye");
  cfg->mode_assembler[MODE_PACBIO_CLR] = dup_str("flye");

  sp = upsert_assembler(cfg, "phrap");
  replace_str(&sp->bin,  "phrap");
  replace_str(&sp->args, "-vector_bound 0 -forcelevel 5 -minscore 30");

  sp = upsert_assembler(cfg, "spades");
  replace_str(&sp->bin,  "spades.py");
  replace_str(&sp->args, "--careful --only-assembler");

  sp = upsert_assembler(cfg, "hifiasm");
  replace_str(&sp->bin,  "hifiasm");
  replace_str(&sp->args, "-l0");

  sp = upsert_assembler(cfg, "flye");
  replace_str(&sp->bin,  "flye");
  replace_str(&sp->args, "--iterations 2");

  cfg->trf.enabled   = 1;
  cfg->trf.bin       = dup_str("trf");
  cfg->trf.match     = 2;
  cfg->trf.mismatch  = 7;
  cfg->trf.delta     = 7;
  cfg->trf.pm        = 80;
  cfg->trf.pi        = 10;
  cfg->trf.minscore  = 50;
  cfg->trf.maxperiod = 2000;
  cfg->trf.args      = dup_str("-d -h");
}

void repeatnet_config_free(repeatnet_config_t *cfg) {
  size_t i;
  int m;

  free(cfg->work_dir);
  for (m = 0; m < 6; m++)
    free(cfg->mode_assembler[m]);

  for (i = 0; i < cfg->nassemblers; i++) {
    free(cfg->assemblers[i].name);
    free(cfg->assemblers[i].bin);
    free(cfg->assemblers[i].args);
  }
  free(cfg->assemblers);
  free(cfg->trf.bin);
  free(cfg->trf.args);
  memset(cfg, 0, sizeof(*cfg));
}

const assembler_spec_t *repeatnet_config_find_assembler(
    const repeatnet_config_t *cfg, const char *name) {
  size_t i;
  if (cfg == NULL || name == NULL)
    return NULL;
  for (i = 0; i < cfg->nassemblers; i++) {
    if (strcasecmp(cfg->assemblers[i].name, name) == 0)
      return &cfg->assemblers[i];
  }
  return NULL;
}

const assembler_spec_t *repeatnet_config_assembler_for_mode(
    const repeatnet_config_t *cfg, int mode) {
  if (cfg == NULL || mode < MODE_SANGER || mode > MODE_PACBIO_CLR)
    return NULL;
  return repeatnet_config_find_assembler(cfg, cfg->mode_assembler[mode]);
}

/* ---------------- Lightweight Indentation-Aware YAML Parser ---------------- */

static void strip_inline_comment_and_trim(char *s) {
  int in_single = 0, in_double = 0;
  size_t i, len;

  for (i = 0; s[i] != 0; i++) {
    if (s[i] == '\'' && !in_double) {
      in_single = !in_single;
    } else if (s[i] == '"' && !in_single && (i == 0 || s[i - 1] != '\\')) {
      in_double = !in_double;
    } else if (s[i] == '#' && !in_single && !in_double &&
               (i == 0 || isspace((unsigned char)s[i - 1]))) {
      s[i] = 0;
      break;
    }
  }

  len = strlen(s);
  while (len > 0 && isspace((unsigned char)s[len - 1]))
    s[--len] = 0;
}

static char *unquote_scalar(char *val) {
  size_t len;
  while (*val && isspace((unsigned char)*val))
    val++;
  len = strlen(val);
  while (len > 0 && isspace((unsigned char)val[len - 1]))
    val[--len] = 0;

  if (len >= 2 &&
      ((val[0] == '"' && val[len - 1] == '"') ||
       (val[0] == '\'' && val[len - 1] == '\''))) {
    val[len - 1] = 0;
    val++;
  }
  return val;
}

static int parse_positive_int(const char *s, int *out) {
  char *endp = NULL;
  long v;
  if (s == NULL || s[0] == 0)
    return -1;
  errno = 0;
  v = strtol(s, &endp, 10);
  if (errno != 0 || endp == s || *endp != 0 || v < 1 || v > 100000000L)
    return -1;
  *out = (int)v;
  return 0;
}

static int parse_bool_val(const char *s, int *out) {
  if (strcasecmp(s, "true") == 0 || strcasecmp(s, "yes") == 0 || strcmp(s, "1") == 0) {
    *out = 1;
    return 0;
  }
  if (strcasecmp(s, "false") == 0 || strcasecmp(s, "no") == 0 || strcmp(s, "0") == 0) {
    *out = 0;
    return 0;
  }
  return -1;
}

int repeatnet_config_load_yaml(repeatnet_config_t *cfg, const char *yaml_path) {
  FILE *fp;
  char *line = NULL;
  size_t lcap = 0;
  ssize_t llen;
  int lineno = 0;

  enum { SEC_NONE = 0, SEC_MODE_ASM, SEC_ASSEMBLERS, SEC_TRF } sec = SEC_NONE;
  int sec_indent = 0;
  int sub_indent = -1;
  char *cur_asm = NULL;

  fp = fopen(yaml_path, "r");
  if (fp == NULL) {
    fprintf(stderr, "Error: cannot open config file '%s'.\n", yaml_path);
    return -1;
  }

  while ((llen = getline(&line, &lcap, fp)) != -1) {
    int indent = 0;
    char *p, *colon, *key, *val;

    lineno++;
    while (llen > 0 && (line[llen - 1] == '\n' || line[llen - 1] == '\r'))
      line[--llen] = 0;

    p = line;
    while (*p == ' ' || *p == '\t') {
      if (*p == '\t') {
        fprintf(stderr, "Error: %s:%d: tabs are not allowed in YAML indentation.\n",
                yaml_path, lineno);
        free(cur_asm);
        free(line);
        fclose(fp);
        return -1;
      }
      indent++;
      p++;
    }

    strip_inline_comment_and_trim(p);
    if (*p == 0 || strcmp(p, "---") == 0 || strcmp(p, "...") == 0)
      continue;

    colon = strchr(p, ':');
    if (colon == NULL) {
      fprintf(stderr, "Error: %s:%d: expected 'key: value' mapping.\n", yaml_path, lineno);
      free(cur_asm);
      free(line);
      fclose(fp);
      return -1;
    }

    *colon = 0;
    key = unquote_scalar(p);
    val = unquote_scalar(colon + 1);

    /* Top-level keys */
    if (indent == 0) {
      sec = SEC_NONE;
      sub_indent = -1;
      free(cur_asm);
      cur_asm = NULL;

      if (strcmp(key, "threads") == 0) {
        if (parse_positive_int(val, &cfg->threads) != 0) {
          fprintf(stderr, "Error: %s:%d: invalid positive integer for 'threads': '%s'\n",
                  yaml_path, lineno, val);
          free(line);
          fclose(fp);
          return -1;
        }
      } else if (strcmp(key, "work_dir") == 0) {
        if (val[0] == 0) {
          fprintf(stderr, "Error: %s:%d: 'work_dir' cannot be empty.\n", yaml_path, lineno);
          free(line);
          fclose(fp);
          return -1;
        }
        replace_str(&cfg->work_dir, val);
      } else if (strcmp(key, "mode_assemblers") == 0) {
        sec = SEC_MODE_ASM;
        sec_indent = 0;
      } else if (strcmp(key, "assemblers") == 0) {
        sec = SEC_ASSEMBLERS;
        sec_indent = 0;
      } else if (strcmp(key, "trf") == 0) {
        sec = SEC_TRF;
        sec_indent = 0;
      } else {
        fprintf(stderr, "Error: %s:%d: unknown top-level config key '%s'.\n",
                yaml_path, lineno, key);
        free(line);
        fclose(fp);
        return -1;
      }
      continue;
    }

    /* Nested sections */
    if (sec == SEC_MODE_ASM && indent > sec_indent) {
      int m = parse_seq_mode(key);
      if (m < MODE_SANGER || m > MODE_PACBIO_CLR || val[0] == 0) {
        fprintf(stderr, "Error: %s:%d: invalid mode mapping '%s: %s'.\n",
                yaml_path, lineno, key, val);
        free(cur_asm);
        free(line);
        fclose(fp);
        return -1;
      }
      replace_str(&cfg->mode_assembler[m], val);
    } else if (sec == SEC_ASSEMBLERS && indent > sec_indent) {
      if (val[0] == 0 && (sub_indent < 0 || indent <= sub_indent)) {
        sub_indent = indent;
        replace_str(&cur_asm, key);
        (void)upsert_assembler(cfg, cur_asm);
      } else if (cur_asm != NULL && indent > sub_indent) {
        assembler_spec_t *sp = upsert_assembler(cfg, cur_asm);
        if (strcmp(key, "bin") == 0 || strcmp(key, "path") == 0) {
          replace_str(&sp->bin, val);
        } else if (strcmp(key, "args") == 0 || strcmp(key, "flags") == 0) {
          replace_str(&sp->args, val);
        } else {
          fprintf(stderr, "Error: %s:%d: unknown assembler key '%s' under '%s'.\n",
                  yaml_path, lineno, key, cur_asm);
          free(cur_asm);
          free(line);
          fclose(fp);
          return -1;
        }
      } else {
        fprintf(stderr, "Error: %s:%d: unexpected indentation under 'assemblers'.\n",
                yaml_path, lineno);
        free(cur_asm);
        free(line);
        fclose(fp);
        return -1;
      }
    } else if (sec == SEC_TRF && indent > sec_indent) {
      int rc_num = 0;
      if (strcmp(key, "enabled") == 0) {
        rc_num = parse_bool_val(val, &cfg->trf.enabled);
      } else if (strcmp(key, "bin") == 0 || strcmp(key, "path") == 0) {
        replace_str(&cfg->trf.bin, val);
      } else if (strcmp(key, "args") == 0 || strcmp(key, "flags") == 0) {
        replace_str(&cfg->trf.args, val);
      } else if (strcmp(key, "match") == 0) {
        rc_num = parse_positive_int(val, &cfg->trf.match);
      } else if (strcmp(key, "mismatch") == 0) {
        rc_num = parse_positive_int(val, &cfg->trf.mismatch);
      } else if (strcmp(key, "delta") == 0) {
        rc_num = parse_positive_int(val, &cfg->trf.delta);
      } else if (strcmp(key, "pm") == 0) {
        rc_num = parse_positive_int(val, &cfg->trf.pm);
      } else if (strcmp(key, "pi") == 0) {
        rc_num = parse_positive_int(val, &cfg->trf.pi);
      } else if (strcmp(key, "minscore") == 0) {
        rc_num = parse_positive_int(val, &cfg->trf.minscore);
      } else if (strcmp(key, "maxperiod") == 0) {
        rc_num = parse_positive_int(val, &cfg->trf.maxperiod);
      } else {
        fprintf(stderr, "Error: %s:%d: unknown key '%s' under 'trf'.\n",
                yaml_path, lineno, key);
        free(cur_asm);
        free(line);
        fclose(fp);
        return -1;
      }
      if (rc_num != 0) {
        fprintf(stderr, "Error: %s:%d: invalid value '%s' for 'trf.%s'.\n",
                yaml_path, lineno, val, key);
        free(cur_asm);
        free(line);
        fclose(fp);
        return -1;
      }
    } else {
      fprintf(stderr, "Error: %s:%d: unexpected indented key '%s'.\n",
              yaml_path, lineno, key);
      free(cur_asm);
      free(line);
      fclose(fp);
      return -1;
    }
  }

  free(cur_asm);
  free(line);
  fclose(fp);
  return 0;
}

int repeatnet_config_write_template(const char *yaml_path) {
  FILE *fp = fopen(yaml_path, "w");
  if (fp == NULL) {
    fprintf(stderr, "Error: cannot write config template to '%s'.\n", yaml_path);
    return -1;
  }

  fprintf(fp,
"# RepeatNet downstream assembly & Tandem Repeats Finder (TRF) configuration\n"
"threads: 4\n"
"work_dir: assembly_out\n"
"\n"
"# Default assembler profile per sequencing mode (--mode)\n"
"mode_assemblers:\n"
"  sanger: phrap\n"
"  illumina: spades\n"
"  hifi: hifiasm\n"
"  ont: flye\n"
"  pacbio-clr: flye\n"
"\n"
"# Assembler binary paths (full path or executable on PATH) and CLI flags\n"
"assemblers:\n"
"  phrap:\n"
"    bin: phrap\n"
"    args: \"-vector_bound 0 -forcelevel 5 -minscore 30\"\n"
"  spades:\n"
"    bin: spades.py\n"
"    args: \"--careful --only-assembler\"\n"
"  hifiasm:\n"
"    bin: hifiasm\n"
"    args: \"-l0\"\n"
"  flye:\n"
"    bin: flye\n"
"    args: \"--iterations 2\"\n"
"\n"
"# Tandem Repeats Finder (TRF) parameters: Match Mismatch Delta PM PI Minscore MaxPeriod\n"
"trf:\n"
"  enabled: true\n"
"  bin: trf\n"
"  match: 2\n"
"  mismatch: 7\n"
"  delta: 7\n"
"  pm: 80\n"
"  pi: 10\n"
"  minscore: 50\n"
"  maxperiod: 2000\n"
"  args: \"-d -h\"\n");

  fclose(fp);
  return 0;
}

void repeatnet_config_print(const repeatnet_config_t *cfg, FILE *out) {
  size_t i;
  int m;

  fprintf(out, "threads: %d\n", cfg->threads);
  fprintf(out, "work_dir: %s\n", cfg->work_dir ? cfg->work_dir : "");
  fprintf(out, "mode_assemblers:\n");
  for (m = MODE_SANGER; m <= MODE_PACBIO_CLR; m++) {
    fprintf(out, "  %s: %s\n", seq_mode_name(m),
            cfg->mode_assembler[m] ? cfg->mode_assembler[m] : "(none)");
  }
  fprintf(out, "assemblers:\n");
  for (i = 0; i < cfg->nassemblers; i++) {
    fprintf(out, "  %s:\n    bin: %s\n    args: \"%s\"\n",
            cfg->assemblers[i].name,
            cfg->assemblers[i].bin,
            cfg->assemblers[i].args);
  }
  fprintf(out, "trf:\n");
  fprintf(out, "  enabled: %s\n", cfg->trf.enabled ? "true" : "false");
  fprintf(out, "  bin: %s\n", cfg->trf.bin);
  fprintf(out, "  params: %d %d %d %d %d %d %d %s\n",
          cfg->trf.match, cfg->trf.mismatch, cfg->trf.delta,
          cfg->trf.pm, cfg->trf.pi, cfg->trf.minscore, cfg->trf.maxperiod,
          cfg->trf.args);
}
