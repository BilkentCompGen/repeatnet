#ifndef REPEATNET_HASH_H
#define REPEATNET_HASH_H

#include <stdio.h>

int hash(char *this_name, int nseq, int type);
unsigned long dek_str_hash(const char *s);
int hashTest(FILE *fastaFile, int hashtype);

#endif /* REPEATNET_HASH_H */
