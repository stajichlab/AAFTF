"""Assess quality statistics of a genome assembly.

Reports contig count, total length, min/max/median/mean, N50/L50, N90/L90, GC%, N gaps, soft
masking and telomere counts. The telomere searches themselves are in ``aaftf.telomere``: the
``legacy`` count runs in every ``--telomere_mode`` and its three lines are always printed, and
the ``motif`` (default), ``denovo`` and ``auto`` modes add their call after them. With
``-r/--report``, those modes also write the per-end tract table beside the report as
``<report without its extension>.telomeres.tsv``.
"""

import logging
import re
from pathlib import Path
from typing import Any, TextIO

from Bio import SeqIO

from aaftf.telomere import (
    LEGACY_MIN_COPIES,
    LEGACY_MONOMER,
    LEGACY_WINDOW,
    MODES,
    LegacyScan,
    TelomereScan,
    find_telomere,
    make_regex_revcomp,
    report_lines,
    write_tracts_tsv,
)
from aaftf.utility import calc_nx, open_maybe_gz

__all__ = ["run", "genome_asm_stats", "find_telomere", "make_regex_revcomp"]

# find_telomere and make_regex_revcomp live in aaftf.telomere; they stay importable from here.


logger = logging.getLogger(__name__)


def run(
    input: str,
    report: str | None = None,
    telomere_monomer: str = LEGACY_MONOMER,
    telomere_n_repeat: int = LEGACY_MIN_COPIES,
    telomere_window: int = LEGACY_WINDOW,
    telomere_mode: str = "motif",
    **kwargs: Any,
) -> None:
    """Print assembly statistics, including telomere counts, and optionally save them.

    Args:
        input: Assembly FASTA (optionally gzipped).
        report: File to also write the report to.
        telomere_monomer: Telomere monomer regex. In the ``motif`` and ``auto`` modes a value
            other than the default replaces the built-in motif list.
        telomere_n_repeat: Minimum monomer matches at a contig end to call a telomere.
        telomere_window: Number of bp scanned at each contig end (``legacy`` mode; the other
            modes scan at least ``telomere.MOTIF_WINDOW`` / ``telomere.DENOVO_WINDOW`` bp).
        telomere_mode: ``motif`` (default), ``legacy`` (monomer count in the end window only),
            ``denovo`` or ``auto`` (see ``aaftf.telomere``). The legacy counts are printed in
            every mode; the other three add lines to the report after them.
        **kwargs: Other parsed CLI attributes (``command``, ``func``, ``quiet``, ...); ignored.

    With ``report`` and a mode that records tracts (anything but ``legacy``), one row per contig
    end with a tract is also written to ``<report without its extension>.telomeres.tsv``, next
    to the report.

    Raises:
        FileNotFoundError: If ``input`` does not exist.
        ValueError: For an unknown ``telomere_mode`` or a bad telomere setting.
    """
    if not Path(input).is_file():
        raise FileNotFoundError(f"assembly file not found: {input}")
    if telomere_mode not in MODES:
        raise ValueError(f"telomere_mode must be one of {', '.join(MODES)}: {telomere_mode}")
    scan = None
    if telomere_mode != "legacy":
        scan = TelomereScan(
            mode=telomere_mode,
            patterns=None if telomere_monomer == LEGACY_MONOMER else [telomere_monomer],
            min_repeats=telomere_n_repeat,
            window=telomere_window,
        )
    if report:
        with open(report, "w") as output_handle:
            genome_asm_stats(input, output_handle, telomere_monomer, telomere_n_repeat, telomere_window, scan)
    else:
        genome_asm_stats(input, None, telomere_monomer, telomere_n_repeat, telomere_window, scan)
    if scan and report:
        tsv = _telomere_tsv_path(report)
        write_tracts_tsv(scan.result().tracts, tsv)
        logger.info("Telomere tracts written to %s", tsv)


def genome_asm_stats(fasta_file: str, output_handle: TextIO | None, telomere_repeat: str, n_minimum: int, telomere_window: int = 200, telomere_scan: TelomereScan | None = None) -> None:
    """Calculate genome assembly statistics, print them and optionally write them to a handle.

    Reports contig count, total length, min/max/median/mean, L50/N50, L90/N90, GC%, N gaps, soft
    masking and telomere counts. The ``TELOMERE FWD``, ``TELOMERE REV`` and ``T2T SCAFFOLDS`` lines
    always come from a ``telomere.LegacyScan``; with ``telomere_scan`` its call follows them.

    Args:
        fasta_file: Assembly FASTA (optionally gzipped).
        output_handle: Open handle the report is also written to, or None.
        telomere_repeat: Telomere monomer regex.
        n_minimum: Minimum monomer matches at a contig end to call a telomere.
        telomere_window: Number of bp scanned at each contig end.
        telomere_scan: Scan that also gets every contig (``motif``, ``denovo`` or ``auto`` mode), or None.

    Raises:
        ValueError: If the assembly has no sequences, or only empty ones.
    """
    lengths = []
    gc_bases = 0
    total_ns = 0
    n_gap_count = 0
    total_masked = 0
    legacy_scan = LegacyScan(telomere_repeat, n_minimum, telomere_window)
    with open_maybe_gz(fasta_file) as fh:
        for record in SeqIO.parse(fh, "fasta"):
            lengths.append(len(record))
            legacy_scan.add(record.seq)
            seq_str = str(record.seq)
            if telomere_scan:
                telomere_scan.add(record.id, seq_str)
            total_masked += sum(1 for c in seq_str if c.islower())
            seq_upper = seq_str.upper()
            gc_bases += sum(seq_upper.count(x) for x in ["G", "C", "S"])
            total_ns += seq_upper.count("N")
            n_gap_count += len(re.findall(r"N+", seq_upper))

    lengths.sort()
    total_len = sum(lengths)
    if total_len == 0:
        raise ValueError(f"{fasta_file} contains no sequence")
    gc = 100.0 * (gc_bases / total_len)
    n50, l50 = calc_nx(lengths, 0.5)
    n90, l90 = calc_nx(lengths, 0.9)
    report = f"Assembly statistics for: {fasta_file}\n"
    report += f"{'CONTIG COUNT':>15}  =  {len(lengths)}\n"
    report += f"{'TOTAL LENGTH':>15}  =  {total_len}\n"
    report += f"{'MIN':>15}  =  {lengths[0]}\n"
    report += f"{'MAX':>15}  =  {lengths[-1]}\n"
    report += f"{'MEDIAN':>15}  =  {lengths[int(len(lengths) / 2)]}\n"
    report += f"{'MEAN':>15}  =  {total_len / len(lengths):.2f}\n"
    report += f"{'L50':>15}  =  {l50}\n"
    report += f"{'N50':>15}  =  {n50}\n"
    report += f"{'L90':>15}  =  {l90}\n"
    report += f"{'N90':>15}  =  {n90}\n"
    report += f"{'GC%':>15}  =  {gc:.2f}\n"
    report += f"{'N GAP COUNT':>15}  =  {n_gap_count}\n"
    report += f"{'TOTAL N BASES':>15}  =  {total_ns}\n"
    if total_masked > 0:
        report += f"{'BASES MASKED':>15}  =  {total_masked}\n"
        report += f"{'PERCENT MASKED':>15}  =  {100.0 * total_masked / total_len:.2f}\n"
    for label, value in legacy_scan.report_lines():
        report += f"{label:>15}  =  {value}\n"
    if telomere_scan:
        for label, value in report_lines(telomere_scan.result()):
            report += f"{label:>15}  =  {value}\n"

    print(report)
    if output_handle:
        output_handle.write(report)


def _telomere_tsv_path(report: str) -> str:
    """Return ``<report without its extension>.telomeres.tsv``, next to the report."""
    path = Path(report)
    return str(path.with_name((path.stem if path.suffix else path.name) + ".telomeres.tsv"))
