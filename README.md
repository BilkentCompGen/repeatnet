repeatnet
=========

RepeatNet: an ab initio centromeric sequence detection algorithm

Additional tools that should be installed

* PHRAP for the assembly step
* TRF for calculating the consensus
* Graphviz for visualization   [ OPTIONAL ]


Compilation:
===========
    make
    (or: gcc repeatnet.c -o repeatnet -O3 -lm)

Run `repeatnet --help` for the full list of options.

Input: FASTA or FASTQ. The format is auto-detected from the first
character of the file ('>' = FASTA, '@' = FASTQ), so no flag is needed and
the two can even be mixed in the two-file mode below. Two input layouts
are supported.

1) Interleaved (single file), with -i / --input
------------------------------------------------
The forward/reverse read of each pair are in the same file and named using
Sanger (`FORWARD`/`REVERSE`, `.F`/`.R`) or Illumina (`/1` & `/2`, or Casava
`1:N:...` & `2:N:...`) conventions, e.g.:

>pair1.FORWARD.1
>pair1.REVERSE.1

>pair2.FORWARD.1
>pair2.REVERSE.1

The clone prefix ("pair1/pair2") of the two mates must match, since pairing
in single-file mode is done by hashing the stripped clone name.

2) Two files (separate forward and reverse), with -f / --forward and -r / --reverse
-----------------------------------------------------------------------------------
The forward reads are in one file and the reverse reads in another, in
corresponding order: the i-th record of the forward file is the mate of
the i-th record of the reverse file. Pairing is positional, so the read
names do not need to match (or follow any convention). Output files are
named after the forward reads file.

    repeatnet -f reads.fwd.fa -r reads.rev.fa

then run (interleaved example):
repeatnet -i test

this will generate a bunch of files:
test.h11.dump, test.h11.names, test.h11.winlog

then

repeatnet --loadwin test.h11.winlog -m -a 100 -c 100 --compare

-a 100 and -c 100  removes the vertices with less than 100 occurances in
the graph, the edges with <100 weight value (co-occurance frequency
between pairs of vertics).  Lower values will give more connected and
noisy graphs, higher values will "clean up" the graph more.

this will generate a *matrix and *viz file.  To visualize the graph, use
the graphviz package:

neato -Tps -o test.h11.winlog.h11.cut100.a100.merged.eps test.h11.winlog.h11.cut100.a100.merged.viz


then to divide into connected components:

repeatnet --loadmatrix test.h11.winlog.h11.cut100.a100.merged.matrix --components


pick the largest component first (by file size; or any other interesting-looking one
from the graph). in my test, it is component-30. then "encode" the kmers
back into numbers:

for i in `cut -f 1 component-30.txt`; do repeatnet --encode $i; done >
component-30.ids


this will calculate the 2-bit encoded vertex IDs for the kmers.

then:

repeatnet --loadwin test.h11.winlog --loadnames test.h11.names --clones component-30.ids


will generate a file component-30.ids.clones  that will have names of
the sequences (pairs) that are likely to contain satellite. This file
might be redundant, so run a "sort -u " on it.  Fetch the sequences back
from your original fasta file, and run phrap first;  then run TRF on the
contigs.





