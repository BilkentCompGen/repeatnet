#ifndef REPEATNET_CONFIG_H
#define REPEATNET_CONFIG_H

#include <stddef.h>
#include <stdio.h>

typedef struct assembler_spec {
  char *name; /* e.g. "phrap", "spades", "hifiasm", "flye", or custom */
  char *bin;  /* binary name or full path */
  char *args; /* extra CLI flags */
} assembler_spec_t;

typedef struct trf_spec {
  int   enabled;
  char *bin;
  int   match;
  int   mismatch;
  int   delta;
  int   pm;
  int   pi;
  int   minscore;
  int   maxperiod;
  char *args;
} trf_spec_t;

typedef struct repeatnet_config {
  int               threads;
  char             *work_dir;
  char             *mode_assembler[6]; /* indexed by seq_mode_t (1..5) */
  assembler_spec_t *assemblers;
  size_t            nassemblers;
  size_t            asm_cap;
  trf_spec_t        trf;
} repeatnet_config_t;

void repeatnet_config_init(repeatnet_config_t *cfg);
void repeatnet_config_free(repeatnet_config_t *cfg);

/* Load and merge settings from a YAML file. Returns 0 on success, -1 on error. */
int  repeatnet_config_load_yaml(repeatnet_config_t *cfg, const char *yaml_path);

/* Write a documented default config.yaml template. Returns 0 on success, -1 on error. */
int  repeatnet_config_write_template(const char *yaml_path);

/* Look up an assembler profile by name (case-insensitive), or NULL if undefined. */
const assembler_spec_t *repeatnet_config_find_assembler(
    const repeatnet_config_t *cfg, const char *name);

/* Resolve the configured assembler profile for a sequencing mode (MODE_SANGER..MODE_PACBIO_CLR). */
const assembler_spec_t *repeatnet_config_assembler_for_mode(
    const repeatnet_config_t *cfg, int mode);

void repeatnet_config_print(const repeatnet_config_t *cfg, FILE *out);

#endif /* REPEATNET_CONFIG_H */
