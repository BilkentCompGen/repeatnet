# TODO

* Hash table and the hashtest function seem to be for finding the read pairs if the input is not correctly interleaved. We can use this only if the input is not correctly interleaved. No need to use it if there are two input files. When two files are given as input and if the input is not correctly interleaved, just print an error message and exit gracefully. If there is a single file input, check while loading, if the sequence names do not look like correctly interleaved, start building the hash table. For FASTQ input the read names are supposed to end with /1 and /2 with the same prefix. For Sanger sequencing data, we may still look at the substrings of the names as FORWARD and REVERSE. 

* [DONE] Overhaul the global variables, minimize them or remove entirely, by moving them to parameter passes to functions (`repeatnet_ctx_t` in `src/common.h`, zero mutable file-scope globals).

* [CONFIG + CLI STUB DONE; EXECUTION FUTURE WORK] The assembler is now configured via `config.yaml` (`src/config.{h,c}`): `phrap` for Sanger fosmid/plasmid/BAC reads, `spades` for Illumina short reads, `hifiasm` for HiFi, and `flye` for ONT/PacBio CLR (with full binary paths, custom profiles, and `TRF` parameters). `repeatnet assemble` (`src/assemble.{h,c}`) loads/validates `config.yaml`; running the assembler + `TRF` subprocesses is left as future work.

* More automation. The component selection, extraction, and the read fetching from the input file could be built into repeatnet with necessary parameters.

