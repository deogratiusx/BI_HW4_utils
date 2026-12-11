# BI_HW4_utils

A few file utilities from my Python homework at the Bioinformatics Institute. They filter FASTQ reads, put FASTA sequences on one line each, and pull the top hits from a BLAST report.

## Setup

Clone the repo and run Python from that folder. You'll need Python 3.9 or later. Everything uses the standard library.

## Examples

Replace the example input filenames with paths to your own files.

```python
from bi_hw4_utils import (
    convert_multiline_fasta_to_oneline,
    filter_fastq,
    parse_blast_output,
)

filter_fastq(
    "reads.fastq",
    "selected.fastq",
    gc_bounds=(20, 80),
    length_bounds=150,
    quality_threshold=25,
)

convert_multiline_fasta_to_oneline("sequences.fasta")

parse_blast_output("blast_results.txt", "best_hits.txt")
```

- **FASTQ.** The example keeps reads with 20–80% GC, up to 150 bases, and a mean Phred+33 quality score of at least 25. The bounds are inclusive, and a single number sets the upper limit. Reads are processed one at a time and the ones that pass go into `filtered/selected.fastq` under the current directory.
- **FASTA.** The function joins the sequence lines and keeps the headers. The input filename must end in `.fasta`. If you skip the output path, it writes `sequences_oneline.fasta` next to the input file.
- **BLAST.** Give it a text report with a fixed-width `Description` column, like the homework example. The function takes the first description for each query with hits and writes them in alphabetical order, one per line.
