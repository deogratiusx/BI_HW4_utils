"""
Read FASTA files and BLAST text reports.
"""

from pathlib import Path

BLAST_SUMMARY = "Sequences producing significant alignments:"


def write_oneline_fasta(input_path: Path, output_path: Path) -> None:
    """
    Read and join the lines of each FASTA sequence.

    Arguments:
    input_path - path to the input FASTA file.
    output_path - path to save the converted FASTA file.

    Result:
    Writes each header followed by one line of sequence and returns None.

    Raise ValueError if sequence lines appear before the first header.
    """
    with input_path.open(encoding="utf-8") as source, output_path.open(
        "w", encoding="utf-8"
    ) as output:
        has_header = False
        for line in source:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if has_header:
                    output.write("\n")
                output.write(line + "\n")
                has_header = True
            elif line:
                if not has_header:
                    raise ValueError(
                        f"Sequence before the first FASTA header in {input_path}"
                    )
                output.write(line)

        # finish the last sequence line at the end of the file
        if has_header:
            output.write("\n")


def read_blast_descriptions(path: Path) -> list[str]:
    """
    Read the top hit from each BLAST summary.

    Arguments:
    path - path to the text report with fixed-width tables.

    Result:
    Returns a list with the first description from each table.
    """
    descriptions: list[str] = []
    in_summary = False
    with path.open(encoding="utf-8") as source:
        for line in source:
            if line.startswith(BLAST_SUMMARY):
                in_summary = True
                continue
            if not in_summary:
                continue

            if not line.startswith("Description "):
                continue

            column_end = len("Description")
            while column_end < len(line) and line[column_end] == " ":
                column_end += 1

            first_hit = source.readline()
            if not first_hit:
                raise ValueError(f"No hit after the BLAST table header in {path}")
            descriptions.append(first_hit[:column_end].strip())
            in_summary = False

    return descriptions


def write_lines(path: Path, lines: list[str]) -> None:
    """
    Save text lines to a file.

    Arguments:
    path - output path.
    lines - strings to write.

    Result:
    Writes each string followed by a newline and returns None.
    """
    with path.open("w", encoding="utf-8") as output:
        for line in lines:
            output.write(line + "\n")
