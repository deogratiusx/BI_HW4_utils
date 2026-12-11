"""
Read, check, and write four-line FASTQ records.
"""

from io import TextIOWrapper


def read_record(source: TextIOWrapper) -> tuple:
    """
    Read one FASTQ record.

    Arguments:
    source - open FASTQ input file.

    Result:
    Returns four strings without line endings, or an empty tuple at EOF.

    Raise ValueError for missing markers, incomplete records, or unequal lengths.
    """
    header = source.readline()
    if not header:
        return ()

    sequence = source.readline().rstrip("\n")
    separator = source.readline().rstrip("\n")
    quality_line = source.readline()
    quality = quality_line.rstrip("\n")
    if not quality_line or len(sequence) != len(quality):
        raise ValueError(f"Incomplete or mismatched FASTQ record in {source.name}")
    if not header.startswith("@") or not separator.startswith("+"):
        raise ValueError(f"Expected '@' header and '+' separator in {source.name}")

    return header.rstrip("\n"), sequence, separator, quality


def process_next_record(
    source: TextIOWrapper,
    output: TextIOWrapper,
    gc_bounds: tuple[float, float],
    length_bounds: tuple[float, float],
    quality_threshold: float) -> bool:
    """
    Read one record and write it if it passes the filters.

    Arguments:
    source - open FASTQ input file.
    output - open FASTQ output file.
    gc_bounds - inclusive range of GC percentages.
    length_bounds - inclusive range of read lengths in bases.
    quality_threshold - minimum mean Phred+33 score for a read.

    Result:
    Returns True if a record was read and False at the end of the file.
    """
    read = read_record(source)
    if not read:
        return False

    _, sequence, _, quality = read
    if (
        length_in_bounds(sequence, length_bounds)
        and gc_in_bounds(sequence, gc_bounds)
        and quality_at_least(quality, quality_threshold)
    ):
        write_record(output, read)

    return True


def write_record(output: TextIOWrapper, read: tuple) -> None:
    """
    Write one FASTQ record.

    Arguments:
    output - open FASTQ output file.
    read - the four lines of the record without line endings.

    Result:
    Writes the four lines and returns None.
    """
    output.write("\n".join(read) + "\n")


def normalize_bounds(bounds) -> tuple[float, float]:
    """
    Turn the bounds into a pair.

    Arguments:
    bounds - a pair of limits or a single upper bound.

    Result:
    Returns (lower, upper), using zero as the lower bound for a single number.
    """
    if isinstance(bounds, tuple):
        return bounds
    return 0, bounds


def length_in_bounds(sequence: str, bounds: tuple[float, float]) -> bool:
    """
    Check the length of a read.

    Arguments:
    sequence - the read sequence.
    bounds - inclusive lower and upper length limits in bases.

    Result:
    Returns True if the length falls within bounds.
    """
    lower, upper = bounds
    return lower <= len(sequence) <= upper


def gc_in_bounds(sequence: str, bounds: tuple[float, float]) -> bool:
    """
    Check the GC content of a read.

    Arguments:
    sequence - the read sequence.
    bounds - inclusive lower and upper GC percentages.

    Result:
    Returns True if the GC percentage falls within bounds.
    """
    gc_count = 0
    for base in sequence:
        if base in "GCgc":
            gc_count += 1

    gc_percent = 0
    if sequence:
        gc_percent = 100 * gc_count / len(sequence)
    lower, upper = bounds
    return lower <= gc_percent <= upper


def quality_at_least(quality: str, threshold: float) -> bool:
    """
    Check the mean quality of a read.

    Arguments:
    quality - the Phred+33 quality string for the read.
    threshold - minimum mean score.

    Result:
    Returns True if the mean score is at least threshold.
    """
    # in Phred+33, '!' has ASCII code 33 and stands for a score of zero
    total_score = 0
    for char in quality:
        total_score += ord(char) - 33

    mean_score = 0
    if quality:
        mean_score = total_score / len(quality)
    return mean_score >= threshold
