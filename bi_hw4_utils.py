from pathlib import Path
from helpers import bio_files, fastq


def filter_fastq(
    input_fastq: str,
    output_fastq: str,
    gc_bounds=(0, 100),
    length_bounds=(0, 2**32),
    quality_threshold: float = 0) -> None:
    """
    Filter FASTQ reads one at a time.

    Arguments:
    input_fastq - path to the input FASTQ file.
    output_fastq - filename for the result inside filtered/.
    gc_bounds - inclusive range of GC percentages.
    length_bounds - inclusive range of read lengths in bases.
    quality_threshold - minimum mean Phred+33 score for a read.

    For either range, a single number sets the upper bound with a lower bound of 0.

    Result:
    Writes the reads that pass all three checks and returns None.
    """
    gc_range = fastq.normalize_bounds(gc_bounds)
    length_range = fastq.normalize_bounds(length_bounds)
    output_path = Path("filtered") / Path(output_fastq).name

    output_path.parent.mkdir(exist_ok=True)
    input_path = Path(input_fastq)
    with input_path.open(encoding="utf-8") as source, output_path.open(
        "w", encoding="utf-8"
    ) as output:
        while True:
            has_record = fastq.process_next_record(
                source, output, gc_range, length_range, quality_threshold
            )
            if not has_record:
                break


def convert_multiline_fasta_to_oneline(
    input_fasta: str,
    output_fasta=None) -> None:
    """
    Put each FASTA sequence on one line.

    Arguments:
    input_fasta - path to a file ending in .fasta.
    output_fasta - where to save the result. If omitted, add _oneline
    before the extension and save next to the input.

    Result:
    Writes the sequences with their original headers and returns None.

    Raise ValueError if input_fasta does not end in .fasta.
    """
    input_path = Path(input_fasta)
    suffix = input_path.suffix
    if suffix != ".fasta":
        raise ValueError(f"Expected an input file ending in .fasta, got {input_path}")

    if output_fasta is None:
        output_path = input_path.with_name(f"{input_path.stem}_oneline{suffix}")
    else:
        output_path = Path(output_fasta)

    bio_files.write_oneline_fasta(input_path, output_path)


def parse_blast_output(input_file: str, output_file: str) -> None:
    """
    Save the first hit description for each query in a BLAST report.

    Arguments:
    input_file - path to the text report with a fixed-width Description column.
    output_file - path for the list of descriptions.

    Result:
    Skips queries with no hits, writes the descriptions in alphabetical
    order, one per line, and returns None.
    """
    descriptions = bio_files.read_blast_descriptions(Path(input_file))
    descriptions.sort()
    bio_files.write_lines(Path(output_file), descriptions)
