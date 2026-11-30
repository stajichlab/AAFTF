"""Find telomere repeats at contig ends.

Three searches are available, all used by ``AAFTF assess --telomere_mode``:

* **legacy**: ``find_telomere()`` / ``LegacyScan``, the original count. A single monomer, counted
  anywhere in a short window at each end. Its three report lines are printed in every mode.
* **motif**: listed repeat motifs (``DEFAULT_MOTIFS`` or a user pattern). A tract must reach the
  contig end within a tolerance. Copies separated by a few bp are merged into one tract.
* **de novo**: no motif list. For each contig end the longest tandem repeat with a period of
  4-40 bp that starts at the edge is found, and a unit is called when it occurs at several ends
  and is rare at internal positions.

Every contig end is read from the edge inward (the 3' end is reverse-complemented), so both ends
are treated the same way and a real telomere shows one orientation at all ends.

The search and call rules are a port of ``find_telomeres.py``, ``denovo_telomere_repeats.py`` and
``summarize_telomeres.py`` of the Fungi_BFD project (same author); the constants below must stay
equal to the ones used there. ``find_telomeres.py`` is based on the script of Markus Hiltunen
(https://github.com/markhilt/genome_analysis_tools).
"""

import csv
import random
import re
from collections import Counter, defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field

from Bio.Seq import Seq

from aaftf.utility import COMPLEMENT, open_maybe_gz

__all__ = [
    "MODES",
    "LEGACY_MONOMER",
    "LEGACY_WINDOW",
    "LEGACY_MIN_COPIES",
    "DEFAULT_MOTIFS",
    "TERMINAL_TOLERANCE",
    "MERGE_GAP",
    "MIN_TRACT_LENGTH",
    "MOTIF_WINDOW",
    "SHORT_UNIT_MAX",
    "POLARITY_MIN",
    "POLARITY_MIN_ENDS",
    "DENOVO_WINDOW",
    "DENOVO_TOLERANCE",
    "DENOVO_MIN_PERIOD",
    "DENOVO_MAX_PERIOD",
    "DENOVO_PURITY",
    "DENOVO_MIN_LENGTH",
    "DENOVO_MIN_SCAFFOLD",
    "DENOVO_BACKGROUND",
    "DENOVO_MIN_ENDS",
    "DENOVO_MIN_ENRICHMENT",
    "DENOVO_SEED",
    "STRAND_BIAS_SPAN",
    "STRAND_BIAS_MIN",
    "CALL_MOTIF",
    "CALL_DENOVO",
    "CALL_DENOVO_FEW_ENDS",
    "CALL_DENOVO_NONPOLAR",
    "CALL_STRAND_BIASED",
    "CALL_SHORT_FEW_ENDS",
    "CALL_SHORT_NONPOLAR",
    "CALL_SHORT_POLAR",
    "CALL_NONE",
    "TSV_COLUMNS",
    "Motif",
    "EndTract",
    "TelomereResult",
    "TelomereScan",
    "LegacyScan",
    "make_regex_revcomp",
    "reverse_complement",
    "compile_motifs",
    "find_motif_tracts",
    "detect_tandem",
    "primitive_unit",
    "canonical_unit",
    "polarity",
    "find_telomere",
    "report_lines",
    "is_supported_unit",
    "select_top_unit",
    "classify_call",
    "write_tracts_tsv",
]

MODES = ("legacy", "motif", "denovo", "auto")
# default of ``AAFTF assess -t``; another value replaces DEFAULT_MOTIFS in the motif search
LEGACY_MONOMER = "TAAC{3,5}"
LEGACY_WINDOW = 200
LEGACY_MIN_COPIES = 2
# Motifs that gave calls in the BFD genomes, as the G-rich strand. The reverse complement is
# searched too. On a tie the first one in this list is reported.
DEFAULT_MOTIFS = ("TTAGGG", "TTAGG", "TTAGGGTCAACA", "TTAGGGG", "TTGGGG", "TCAGGG", "TTA[G]+GGG")

# motif search (BFD production values)
TERMINAL_TOLERANCE = 30
MERGE_GAP = 8
MIN_TRACT_LENGTH = 36
MOTIF_WINDOW = 5000

# Gate of the de novo call. A real telomere read inward from the edge has one orientation at all
# ends, so a unit is a ``denovo`` call only at POLARITY_MIN_ENDS or more ends with a polarity of
# POLARITY_MIN or more. Units of SHORT_UNIT_MAX bp or less are common low-complexity sequence:
# they are never a ``denovo`` call. (In 23,578 BFD genomes, 1,184 of 4,169 de novo calls made
# without the polarity test had the unit at 2 ends in opposite orientations.)
SHORT_UNIT_MAX = 3
POLARITY_MIN = 0.80
POLARITY_MIN_ENDS = 5

# de novo search (BFD production values)
DENOVO_WINDOW = 2000
DENOVO_TOLERANCE = 50
DENOVO_MIN_PERIOD = 4
DENOVO_MAX_PERIOD = 40
DENOVO_PURITY = 0.85
DENOVO_MIN_LENGTH = 60
DENOVO_MIN_SCAFFOLD = 5000
DENOVO_BACKGROUND = 300
DENOVO_MIN_ENDS = 2
DENOVO_MIN_ENRICHMENT = 5.0
DENOVO_SEED = 1
# an end is strand-biased when the first STRAND_BIAS_SPAN bp are >= STRAND_BIAS_MIN C+A or G+T
STRAND_BIAS_SPAN = 100
STRAND_BIAS_MIN = 0.9

CALL_MOTIF = "motif"
CALL_DENOVO = "denovo"
CALL_DENOVO_FEW_ENDS = "denovo_few_ends"
CALL_DENOVO_NONPOLAR = "denovo_nonpolar"
CALL_STRAND_BIASED = "strand_biased"
CALL_SHORT_FEW_ENDS = "short_unit_few_ends"
CALL_SHORT_NONPOLAR = "short_unit_nonpolar"
CALL_SHORT_POLAR = "short_unit_polar"
CALL_NONE = "none"

TSV_COLUMNS = ("scaffold", "end", "strand", "monomer", "repeat_count", "tract_length", "start", "end_coord", "terminal", "distance_to_end", "method")

_KMER_SPAN = 300
_KMER_MIN_COVER = 0.3
_KMER_MIN_COPIES = 3
_KMER_MIN_UNIT = 4
_KMER_MAX_PERIOD = 12
_ACGT = frozenset("ACGT")


@dataclass(frozen=True)
class Motif:
    """One compiled telomere motif.

    Attributes:
        label: The pattern as its G-rich strand; a pattern and its reverse complement share it.
        searches: ``(tract regex, monomer regex, is_label)`` for the label and, when it differs,
            its reverse complement.
    """

    label: str
    searches: tuple[tuple[re.Pattern[str], re.Pattern[str], bool], ...]


@dataclass(frozen=True)
class EndTract:
    """A repeat tract at one contig end.

    Attributes:
        scaffold: Contig name.
        end: ``5prime`` (contig start) or ``3prime`` (contig end).
        strand: ``+`` when ``monomer`` reads 5'->3' on the contig's forward strand, ``-`` when
            its reverse complement does, ``.`` when both do. A telomere has the G-rich strand
            pointing to the end: ``-`` at the 5' end and ``+`` at the 3' end.
        monomer: Motif label, or the de novo unit in canonical form.
        repeat_count: Number of monomer copies in the tract.
        tract_length: Tract length in bp.
        start: 0-based start on the contig.
        end_coord: 0-based exclusive end on the contig.
        terminal: Whether the tract is within the tolerance of the contig end (always True).
        distance_to_end: bp between the tract and the contig end.
        method: ``motif``, ``denovo_periodic`` or ``denovo_kmer_runs``.
    """

    scaffold: str
    end: str
    strand: str
    monomer: str
    repeat_count: int
    tract_length: int
    start: int
    end_coord: int
    terminal: bool
    distance_to_end: int
    method: str


@dataclass(frozen=True)
class TelomereResult:
    """Telomere call for one assembly.

    ``unit``, ``n_ends``, ``polarity`` and ``t2t`` describe a ``motif`` or ``denovo`` call only.
    They stay empty for the ``short_unit_*`` classes, whose unit is in the ``denovo_*`` fields.

    Attributes:
        mode: ``motif``, ``denovo`` or ``auto``.
        call: One of the ``CALL_*`` classes.
        unit: Called repeat unit, or "": the motif label found at the most ends, or the
            canonical de novo unit.
        n_ends: Contig ends with a terminal tract (of any listed motif, or of the de novo unit).
        polarity: Share of those ends in the majority orientation, or None.
        t2t: Contigs with a terminal tract at both ends.
        ends_examined: Contig ends searched for ``n_ends``: every end, or for a ``denovo`` call
            and in ``denovo`` mode the ends of contigs >= ``DENOVO_MIN_SCAFFOLD``.
        denovo_ran: Whether the de novo search ran.
        denovo_unit: Top de novo candidate unit, or "".
        denovo_n_ends: Contig ends with that unit.
        denovo_polarity: Share of those ends in the majority orientation, or None.
        denovo_ends_examined: Contig ends searched de novo (contigs >= ``DENOVO_MIN_SCAFFOLD``).
        strand_biased_ends: Ends whose first 100 bp are >= 90% C+A or G+T.
        tracts: One entry per contig end with a tract (motif and de novo).
    """

    mode: str
    call: str
    unit: str = ""
    n_ends: int = 0
    polarity: float | None = None
    t2t: int = 0
    ends_examined: int = 0
    denovo_ran: bool = False
    denovo_unit: str = ""
    denovo_n_ends: int = 0
    denovo_polarity: float | None = None
    denovo_ends_examined: int = 0
    strand_biased_ends: int = 0
    tracts: list[EndTract] = field(default_factory=list)


class LegacyScan:
    """Count contig ends matching one monomer, the ``legacy`` search.

    Call ``add()`` for every contig and ``report_lines()`` at the end. The three lines it
    produces are printed in every ``--telomere_mode``, so this scan always runs.
    """

    def __init__(self, monomer: str = LEGACY_MONOMER, min_copies: int = LEGACY_MIN_COPIES, window: int = LEGACY_WINDOW) -> None:
        """Set up a legacy count.

        Args:
            monomer: Telomere monomer regex.
            min_copies: Minimum monomer matches at a contig end to count it.
            window: Number of bp scanned at each contig end.
        """
        self.monomer = monomer
        self.min_copies = min_copies
        self.window = window
        self.forward = 0
        self.reverse = 0
        self.t2t = 0

    def add(self, seq: Seq | str) -> tuple[bool, bool]:
        """Count the ends of one contig.

        Args:
            seq: Contig sequence.

        Returns:
            ``(start_has_telomere, end_has_telomere)``.
        """
        forward, reverse = find_telomere(seq, self.monomer, self.min_copies, self.window)
        self.forward += forward
        self.reverse += reverse
        self.t2t += forward and reverse
        return forward, reverse

    def report_lines(self) -> list[tuple[str, str]]:
        """Give the counts as report lines.

        Returns:
            ``(label, value)`` pairs in report order.
        """
        return [
            ("T2T SCAFFOLDS", str(self.t2t)),
            ("TELOMERE FWD", str(self.forward)),
            ("TELOMERE REV", str(self.reverse)),
        ]


class TelomereScan:
    """Collect telomere tracts contig by contig, then make one call for the assembly.

    Call ``add()`` for every contig and ``result()`` at the end. The de novo modes keep contigs
    of at least four windows in memory for the background estimate.
    """

    def __init__(
        self,
        mode: str = "auto",
        patterns: Sequence[str] | None = None,
        min_repeats: int = 2,
        min_length: int = MIN_TRACT_LENGTH,
        terminal_tolerance: int = TERMINAL_TOLERANCE,
        merge_gap: int = MERGE_GAP,
        window: int = 0,
    ) -> None:
        """Set up a scan.

        Args:
            mode: ``motif``, ``denovo`` or ``auto`` (motif search first, de novo unit otherwise).
            patterns: Motif patterns; None uses ``DEFAULT_MOTIFS``.
            min_repeats: Minimum monomer copies in a motif tract.
            min_length: Minimum motif tract length in bp.
            terminal_tolerance: Maximum bp between a motif tract and the contig end.
            merge_gap: Motif copies separated by up to this many bp form one tract.
            window: bp searched at each end; values below ``MOTIF_WINDOW`` / ``DENOVO_WINDOW``
                are raised to them.

        Raises:
            ValueError: For an unknown mode, a negative setting or a pattern that is not a
                valid regular expression.
        """
        if mode not in MODES or mode == "legacy":
            raise ValueError(f"telomere scan mode must be one of {', '.join(m for m in MODES if m != 'legacy')}: {mode}")
        for name, value in (("min_repeats", min_repeats), ("min_length", min_length), ("terminal_tolerance", terminal_tolerance), ("merge_gap", merge_gap), ("window", window)):
            if value < 0:
                raise ValueError(f"telomere {name} must not be negative: {value}")
        self.mode = mode
        self.min_repeats = min_repeats
        self.min_length = min_length
        self.terminal_tolerance = terminal_tolerance
        self.motif_window = max(window, MOTIF_WINDOW)
        self.denovo_window = max(window, DENOVO_WINDOW)
        self._motifs = compile_motifs(patterns or DEFAULT_MOTIFS, merge_gap) if mode in ("motif", "auto") else []
        self._motif_tracts: list[EndTract] = []
        self._denovo_tracts: list[EndTract] = []
        self._tracts: list[EndTract] = []
        self._observed: dict[str, list[str]] = defaultdict(list)
        self._background: list[str] = []
        self._ends = 0
        self._denovo_ends = 0
        self._biased = 0
        self._result: TelomereResult | None = None

    def add(self, name: str, seq: str) -> None:
        """Search both ends of one contig.

        Args:
            name: Contig name.
            seq: Contig sequence (any case).
        """
        self._result = None
        seq = str(seq).upper()
        if len(seq) >= 2:
            self._ends += 2
        if self._motifs:
            found = find_motif_tracts(name, seq, self._motifs, self.min_repeats, self.min_length, self.terminal_tolerance, self.motif_window)
            self._motif_tracts.extend(found)
            self._tracts.extend(found)
        if self.mode in ("denovo", "auto") and len(seq) >= DENOVO_MIN_SCAFFOLD:
            self._add_denovo(name, seq)

    def result(self) -> TelomereResult:
        """Make the call for the contigs added so far.

        Returns:
            The call, its unit and the tracts found.
        """
        if self._result is not None:
            return self._result
        denovo_ran = self.mode in ("denovo", "auto")
        denovo_unit, denovo_n_ends, denovo_polarity = self._top_denovo_unit() if denovo_ran else ("", 0, None)
        call = classify_call(len(self._motif_tracts), denovo_unit, denovo_n_ends, denovo_polarity, self._biased)

        unit, n_ends, pol, t2t = "", 0, None, 0
        if call == CALL_MOTIF:
            by_label: dict[str, list[EndTract]] = defaultdict(list)
            for tract in self._motif_tracts:
                by_label[tract.monomer].append(tract)
            # most ends; on a tie the most bp (max keeps the first of equal keys)
            unit = max(by_label, key=lambda label: (len(by_label[label]), sum(t.tract_length for t in by_label[label])))
            n_ends = len(self._motif_tracts)
            pol = _tract_polarity(self._motif_tracts)
            t2t = _both_ends(self._motif_tracts)
        elif call == CALL_DENOVO:
            unit, n_ends, pol = denovo_unit, denovo_n_ends, denovo_polarity
            t2t = _both_ends([t for t in self._denovo_tracts if t.monomer == unit])

        self._result = TelomereResult(
            mode=self.mode,
            call=call,
            unit=unit,
            n_ends=n_ends,
            polarity=pol,
            t2t=t2t,
            ends_examined=self._denovo_ends if call == CALL_DENOVO or not self._motifs else self._ends,
            denovo_ran=denovo_ran,
            denovo_unit=denovo_unit,
            denovo_n_ends=denovo_n_ends,
            denovo_polarity=denovo_polarity,
            denovo_ends_examined=self._denovo_ends,
            strand_biased_ends=self._biased,
            tracts=list(self._tracts),
        )
        return self._result

    def _add_denovo(self, name: str, seq: str) -> None:
        """Run the de novo search on both ends of an upper-case contig."""
        n = len(seq)
        window = min(self.denovo_window, n // 2)
        if n >= 4 * self.denovo_window:
            self._background.append(seq)
        for end, inward in (("5prime", seq[:window]), ("3prime", reverse_complement(seq[-window:]))):
            self._denovo_ends += 1
            head = inward[:STRAND_BIAS_SPAN]
            ca = (head.count("C") + head.count("A")) / max(1, len(head))
            gt = (head.count("G") + head.count("T")) / max(1, len(head))
            if len(head) == STRAND_BIAS_SPAN and max(ca, gt) >= STRAND_BIAS_MIN and "N" not in head:
                self._biased += 1
            found = detect_tandem(inward)
            if not found:
                continue
            period, start, stop, observed, _purity, method = found
            unit = canonical_unit(observed)
            self._observed[unit].append(observed)
            fwd = _orientation(observed, unit)
            tract = _end_tract(name, n, end, start, stop, unit, (stop - start) // period, {"fwd": True, "rev": False}.get(fwd), f"denovo_{method}")
            self._denovo_tracts.append(tract)
            self._tracts.append(tract)

    def _top_denovo_unit(self) -> tuple[str, int, float | None]:
        """Pick the top candidate unit (see ``select_top_unit()``).

        A unit is a candidate when it is at ``DENOVO_MIN_ENDS`` or more ends and its rate at the
        ends is at least ``DENOVO_MIN_ENRICHMENT`` times its rate in random internal windows.

        Returns:
            ``(unit, ends with the unit, polarity)``, or ``("", 0, None)`` without a candidate.
        """
        hits: Counter[str] = Counter()
        windows = 0
        if self._background:
            rng = random.Random(DENOVO_SEED)
            width = self.denovo_window
            for _ in range(DENOVO_BACKGROUND):
                seq = rng.choice(self._background)
                pos = rng.randint(width, len(seq) - 2 * width)
                inward = seq[pos : pos + width]
                if rng.random() < 0.5:
                    inward = reverse_complement(inward)
                windows += 1
                found = detect_tandem(inward)
                if found:
                    hits[canonical_unit(found[3])] += 1
        candidates = []
        for unit, observed in sorted(self._observed.items(), key=lambda item: -len(item[1])):
            n_ends = len(observed)
            if n_ends < DENOVO_MIN_ENDS:
                continue
            if windows and hits[unit]:
                enrichment = (n_ends / max(1, self._denovo_ends)) / (hits[unit] / windows)
                if enrichment < DENOVO_MIN_ENRICHMENT:
                    continue
            candidates.append((unit, n_ends, polarity(observed, unit)))
        return select_top_unit(candidates)


def find_telomere(seq: Seq | str, monomer: str = LEGACY_MONOMER, min_copies: int = LEGACY_MIN_COPIES, window_size: int = LEGACY_WINDOW) -> tuple[bool, bool]:
    """Check whether each end of a sequence contains telomere repeats (the ``legacy`` search).

    Counts non-overlapping matches of the monomer or its reverse complement (case-insensitive)
    in the first and last ``min(window_size, len(seq) // 2)`` bp, the same clamp
    ``find_motif_tracts()`` and the de novo search use, so no base is read from both ends. A
    match anywhere in the window counts, so it need not reach the contig end: on a contig no
    longer than two windows the two windows tile the whole sequence and the count does not
    distinguish a terminal repeat from an internal one. Based on find_telomeres.py from Markus
    Hiltunen (https://github.com/markhilt/genome_analysis_tools).

    Args:
        seq: Nucleotide sequence.
        monomer: Telomere monomer regex.
        min_copies: Minimum matches needed at an end.
        window_size: Number of bp scanned at each end, at most half the sequence.

    Returns:
        ``(start_has_telomere, end_has_telomere)``.
    """
    width = min(window_size, len(seq) // 2)
    if width == 0:
        return False, False
    fwd_pattern = monomer.strip()
    rev_pattern = make_regex_revcomp(fwd_pattern)
    combined_regex = re.compile(rf"(?:{fwd_pattern}|{rev_pattern})", re.IGNORECASE)
    return len(combined_regex.findall(str(seq[:width]))) >= min_copies, len(combined_regex.findall(str(seq[-width:]))) >= min_copies


def report_lines(result: TelomereResult) -> list[tuple[str, str]]:
    """Format a telomere call as report lines.

    ``TELOMERE UNIT``, ``TELOMERE ENDS`` and ``TERMINAL T2T`` are set only by a ``motif`` or
    ``denovo`` call. The unit of any other de novo call is shown on the ``DENOVO`` lines only.

    Args:
        result: The call of a ``TelomereScan``.

    Returns:
        ``(label, value)`` pairs in report order.
    """

    def share(value: float | None) -> str:
        return "NA" if value is None else f"{value:.2f}"

    lines = [
        ("TELOMERE MODE", result.mode),
        ("TELOMERE CALL", result.call),
        ("TELOMERE UNIT", result.unit or "none"),
        ("TELOMERE ENDS", f"{result.n_ends} of {result.ends_examined}"),
        ("TELO POLARITY", share(result.polarity)),
        ("TERMINAL T2T", str(result.t2t)),
    ]
    if result.denovo_ran:
        lines += [
            ("DENOVO UNIT", result.denovo_unit or "none"),
            ("DENOVO ENDS", f"{result.denovo_n_ends} of {result.denovo_ends_examined}"),
            ("DENOVO POLARITY", share(result.denovo_polarity)),
            ("STRAND BIASED", str(result.strand_biased_ends)),
        ]
    return lines


def make_regex_revcomp(pattern: str) -> str:
    """Reverse complement a DNA sequence or simple regex.

    Handles single bases and ``[...]`` classes with optional ``{m,n}``/``+``/``*``/``?``
    quantifiers, which stay attached to their base; other symbols pass through. Based on
    find_telomeres.py from Markus Hiltunen (https://github.com/markhilt/genome_analysis_tools).

    Args:
        pattern: Sequence or regex to reverse complement.

    Returns:
        The reverse-complemented pattern.
    """
    token_re = re.compile(r"(\[[^\]]+\]|\w)(?:(\{[0-9,]+\}|\+|\*|\?))?")

    tokens = []
    pos = 0
    while pos < len(pattern):
        m = token_re.match(pattern, pos)
        if not m:
            # Pass through any standalone symbol (e.g. delimiters)
            tokens.append((pattern[pos], ""))
            pos += 1
            continue

        base_unit, quantifier = m.group(1), m.group(2) or ""

        # Complement internal characters if it's a bracketed class
        if base_unit.startswith("[") and base_unit.endswith("]"):
            inner = base_unit[1:-1]
            if inner.startswith("^"):
                comp_inner = "^" + inner[1:].translate(COMPLEMENT)
            else:
                comp_inner = inner.translate(COMPLEMENT)
            comp_base = f"[{comp_inner}]"
        else:
            comp_base = base_unit.translate(COMPLEMENT)

        tokens.append((comp_base, quantifier))
        pos = m.end()

    # Invert token order while keeping quantifier bound to its base
    return "".join(base + quant for base, quant in reversed(tokens))


def reverse_complement(seq: str) -> str:
    """Reverse complement a DNA string.

    Args:
        seq: DNA sequence.

    Returns:
        The reverse complement.
    """
    return seq.translate(COMPLEMENT)[::-1]


def compile_motifs(patterns: Iterable[str], merge_gap: int = MERGE_GAP) -> list[Motif]:
    """Compile motif patterns for ``find_motif_tracts()``.

    A pattern is a DNA string or a simple regex (``TTA[G]+GGG``, ``TAAC{3,5}``): bases, ``[...]``
    classes and quantifiers, as ``make_regex_revcomp()`` handles them. Groups and backslash
    escapes are not supported. A pattern and its reverse complement are one motif, labeled with
    the G-rich strand.

    Args:
        patterns: Motif patterns.
        merge_gap: Copies separated by up to this many bp form one tract (0: adjacent only).

    Returns:
        The motifs in input order, without duplicates.

    Raises:
        ValueError: If a pattern is not a valid regular expression.
    """
    motifs: list[Motif] = []
    seen = set()
    for raw in patterns:
        pattern = raw.strip().upper()
        if not pattern:
            continue
        revcomp = make_regex_revcomp(pattern)
        label = revcomp if _gt_minus_ca(revcomp) > _gt_minus_ca(pattern) else pattern
        if label in seen:
            continue
        seen.add(label)
        other = pattern if label == revcomp else revcomp
        searches = []
        for text, is_label in ((label, True), (other, False)):
            if not is_label and text == label:
                continue
            tract = f"(?:{text})(?:[ACGTN]{{0,{merge_gap}}}?(?:{text}))*" if merge_gap > 0 else f"(?:{text})+"
            try:
                searches.append((re.compile(tract), re.compile(text), is_label))
            except re.error as exc:
                raise ValueError(f"telomere motif '{raw}' is not a valid pattern: {exc}") from exc
        motifs.append(Motif(label, tuple(searches)))
    return motifs


def find_motif_tracts(
    name: str,
    seq: str,
    motifs: Sequence[Motif],
    min_repeats: int = 2,
    min_length: int = MIN_TRACT_LENGTH,
    terminal_tolerance: int = TERMINAL_TOLERANCE,
    window: int = MOTIF_WINDOW,
) -> list[EndTract]:
    """Find the terminal motif tract at each end of a contig.

    Each end is read from the edge inward. A tract must start within ``terminal_tolerance`` bp
    of the edge. When several motifs give a tract at one end, the motif whose copies cover the
    most bp is reported, so ``TTAGGGTCAACA`` is named instead of the ``TTAGGG`` inside it.
    Contigs no longer than two windows are split in half.

    Args:
        name: Contig name.
        seq: Contig sequence (any case).
        motifs: Motifs from ``compile_motifs()``.
        min_repeats: Minimum monomer copies in a tract.
        min_length: Minimum tract length in bp.
        terminal_tolerance: Maximum bp between the tract and the contig end.
        window: bp searched at each end.

    Returns:
        At most one tract per end, 5' end first.
    """
    seq = str(seq).upper()
    n = len(seq)
    width = min(window, n // 2)
    if width == 0:
        return []
    width5 = width
    width3 = n - width if n <= 2 * window else width
    tracts = []
    for end, inward in (("5prime", seq[:width5]), ("3prime", reverse_complement(seq[n - width3 :]))):
        best: tuple[int, int, int, int, Motif, bool] | None = None
        for motif in motifs:
            for tract_re, unit_re, is_label in motif.searches:
                pos = 0
                while pos <= terminal_tolerance:
                    m = tract_re.match(inward, pos)
                    if not m or m.end() == pos:
                        pos += 1
                        continue
                    copies = [c.end() - c.start() for c in unit_re.finditer(inward, pos, m.end())]
                    if m.end() - pos >= min_length and len(copies) >= min_repeats and (best is None or sum(copies) > best[0]):
                        best = (sum(copies), len(copies), pos, m.end(), motif, is_label)
                    pos = m.end()
        if best:
            _covered, count, start, stop, motif, is_label = best
            tracts.append(_end_tract(name, n, end, start, stop, motif.label, count, is_label if len(motif.searches) > 1 else None, "motif"))
    return tracts


def detect_tandem(
    seq: str,
    min_period: int = DENOVO_MIN_PERIOD,
    max_period: int = DENOVO_MAX_PERIOD,
    purity: float = DENOVO_PURITY,
    tolerance: int = DENOVO_TOLERANCE,
    min_length: int = DENOVO_MIN_LENGTH,
    kmer_fallback: bool = True,
) -> tuple[int, int, int, str, float, str] | None:
    """Find a tandem repeat that starts at the edge of a window, without a motif list.

    Args:
        seq: Upper-case window read from the contig edge inward.
        min_period: Shortest period tested.
        max_period: Longest period tested.
        purity: Minimum match of the run to itself shifted by the period.
        tolerance: Maximum start of the run, in bp from the edge.
        min_length: Minimum run length in bp.
        kmer_fallback: Also try exact k-mer runs, for repeats broken by insertions or deletions.

    Returns:
        ``(unit length, start, end, unit, purity, method)`` or None. ``method`` is ``periodic``
        or ``kmer_runs`` (``purity`` is then the covered fraction of the first 300 bp).
    """
    periodic = _detect_periodic(seq, min_period, max_period, purity, tolerance, min_length)
    if periodic:
        return (*periodic, "periodic")
    if kmer_fallback:
        runs = _detect_kmer_runs(seq, min_period, min(max_period, _KMER_MAX_PERIOD), tolerance)
        if runs:
            return (*runs, "kmer_runs")
    return None


def primitive_unit(unit: str) -> str:
    """Reduce a unit to its shortest repeating part (``ATTATT`` gives ``ATT``).

    Args:
        unit: Repeat unit.

    Returns:
        The primitive unit.
    """
    for k in range(1, len(unit)):
        if len(unit) % k == 0 and unit[:k] * (len(unit) // k) == unit:
            return unit[:k]
    return unit


def canonical_unit(unit: str) -> str:
    """Give one label to a unit, its rotations and its reverse complement.

    Args:
        unit: Repeat unit (plain DNA).

    Returns:
        The minimum rotation of the G-rich strand; ``TTAGGG`` and ``CCCTAA`` give ``AGGGTT``.
        A unit with equal G+T and C+A counts (``CT``, ``TTAGGGTCAACA``) has no G-rich strand:
        it gets the minimum rotation of both strands.
    """
    revcomp = reverse_complement(unit)
    diff = _gt_minus_ca(unit) - _gt_minus_ca(revcomp)
    strands = (unit,) if diff > 0 else (revcomp,) if diff < 0 else (unit, revcomp)
    return min((strand[i:] + strand[:i] for strand in strands for i in range(len(strand))), default="")


def polarity(observed_units: Iterable[str], canonical: str) -> float | None:
    """Share of contig ends whose unit has the majority orientation.

    Every end is read from the edge inward, so a telomere gives about 1.0 and sequence that is
    not strand-polar (for example AT-rich low-complexity repeats) about 0.5.

    Args:
        observed_units: The unit as read at each end.
        canonical: Their canonical unit.

    Returns:
        The share, or None when no end has a defined orientation (for example a palindromic unit).
    """
    counts = Counter(_orientation(unit, canonical) for unit in observed_units)
    total = counts["fwd"] + counts["rev"]
    return max(counts["fwd"], counts["rev"]) / total if total else None


def is_supported_unit(unit_len: int, n_ends: int, unit_polarity: float | None) -> bool:
    """Tell whether a de novo unit has the evidence for the ``denovo`` call.

    Args:
        unit_len: Length of the primitive unit in bp.
        n_ends: Contig ends with the unit.
        unit_polarity: Its polarity (see ``polarity()``), or None.

    Returns:
        True for a unit longer than ``SHORT_UNIT_MAX`` bp at ``POLARITY_MIN_ENDS`` or more ends
        with a polarity of ``POLARITY_MIN`` or more.
    """
    return unit_len > SHORT_UNIT_MAX and n_ends >= POLARITY_MIN_ENDS and unit_polarity is not None and unit_polarity >= POLARITY_MIN


def select_top_unit(candidates: Sequence[tuple[str, int, float | None]]) -> tuple[str, int, float | None]:
    """Pick the top de novo unit from the candidate units.

    The top unit is the first candidate that passes ``is_supported_unit()``; without one it is
    the first candidate (most ends). So a unit at more ends (a short unit, or a longer unit
    that is not polar) does not hide a well-supported unit.

    Args:
        candidates: ``(unit, ends with the unit, polarity)`` of each candidate, most ends first.

    Returns:
        The top candidate, or ``("", 0, None)`` without candidates.
    """
    for candidate in candidates:
        if is_supported_unit(len(candidate[0]), candidate[1], candidate[2]):
            return candidate
    return candidates[0] if candidates else ("", 0, None)


def classify_call(n_motif_tracts: int, unit: str, n_ends: int, unit_polarity: float | None, strand_biased_ends: int = 0) -> str:
    """Give the call class of an assembly.

    A motif tract wins. Otherwise the de novo unit is reduced to its primitive form. It is
    ``denovo`` when it passes ``is_supported_unit()``. If not, a unit longer than
    ``SHORT_UNIT_MAX`` bp is ``denovo_few_ends`` (fewer than ``POLARITY_MIN_ENDS`` ends) or
    ``denovo_nonpolar``, and a shorter unit is one of the ``short_unit_*`` classes, by its end
    count and polarity. A unit of one distinct base is no call.

    Args:
        n_motif_tracts: Terminal motif tracts found.
        unit: Top de novo candidate unit, or "".
        n_ends: Contig ends with that unit.
        unit_polarity: Its polarity (see ``polarity()``), or None.
        strand_biased_ends: Ends with a strong strand bias and no fixed-period unit required.

    Returns:
        One of the ``CALL_*`` classes.
    """
    if n_motif_tracts > 0:
        return CALL_MOTIF
    unit = primitive_unit(unit.upper())
    if len(set(unit)) >= 2:
        if is_supported_unit(len(unit), n_ends, unit_polarity):
            return CALL_DENOVO
        if len(unit) > SHORT_UNIT_MAX:
            return CALL_DENOVO_FEW_ENDS if n_ends < POLARITY_MIN_ENDS else CALL_DENOVO_NONPOLAR
        if n_ends < POLARITY_MIN_ENDS or unit_polarity is None:
            return CALL_SHORT_FEW_ENDS
        return CALL_SHORT_NONPOLAR if unit_polarity < POLARITY_MIN else CALL_SHORT_POLAR
    if strand_biased_ends >= DENOVO_MIN_ENDS:
        return CALL_STRAND_BIASED
    return CALL_NONE


def write_tracts_tsv(tracts: Iterable[EndTract], path: str) -> None:
    """Write one row per tract (``TSV_COLUMNS``); gzip when the name ends in ``.gz``.

    Args:
        tracts: Tracts to write.
        path: Output file.
    """
    with open_maybe_gz(path, "wt") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(TSV_COLUMNS)
        for tract in tracts:
            writer.writerow([getattr(tract, column) for column in TSV_COLUMNS])


def _gt_minus_ca(pattern: str) -> int:
    """Count G+T minus C+A in a pattern (a ``[...]`` class counts as its first base)."""
    body = re.sub(r"\[[^\]]*\]", lambda m: m.group(0)[1:-1][:1], pattern.upper())
    return sum(c in "GT" for c in body) - sum(c in "CA" for c in body)


def _end_tract(name: str, length: int, end: str, start: int, stop: int, monomer: str, count: int, reads_as_monomer: bool | None, method: str) -> EndTract:
    """Build an EndTract from coordinates on the inward read of an end.

    ``reads_as_monomer`` says whether the inward read shows the monomer (True), its reverse
    complement (False) or has no defined orientation (None).
    """
    five = end == "5prime"
    strand = "." if reads_as_monomer is None else "+" if reads_as_monomer == five else "-"
    return EndTract(
        scaffold=name,
        end=end,
        strand=strand,
        monomer=monomer,
        repeat_count=count,
        tract_length=stop - start,
        start=start if five else length - stop,
        end_coord=stop if five else length - start,
        terminal=True,
        distance_to_end=start,
        method=method,
    )


def _tract_polarity(tracts: Iterable[EndTract]) -> float | None:
    """Share of tracts in the majority inward orientation, or None when none has one."""
    counts = Counter((t.strand == "+") == (t.end == "5prime") for t in tracts if t.strand != ".")
    total = counts[True] + counts[False]
    return max(counts[True], counts[False]) / total if total else None


def _both_ends(tracts: Iterable[EndTract]) -> int:
    """Count contigs that have a tract at both ends."""
    ends: dict[str, set[str]] = defaultdict(set)
    for tract in tracts:
        ends[tract.scaffold].add(tract.end)
    return sum(1 for found in ends.values() if len(found) == 2)


def _orientation(observed: str, canonical: str) -> str:
    """Compare a unit with its canonical form.

    Returns:
        ``fwd`` when ``observed`` is a rotation of ``canonical``, ``rev`` when its reverse
        complement is, ``amb`` when both are and ``none`` when neither is.
    """
    fwd = canonical in _rotations(observed)
    rev = canonical in _rotations(reverse_complement(observed))
    return "amb" if fwd and rev else "fwd" if fwd else "rev" if rev else "none"


def _rotations(unit: str) -> set[str]:
    """Return every rotation of a unit."""
    return {unit[i:] + unit[:i] for i in range(len(unit))}


def _detect_periodic(seq: str, min_period: int, max_period: int, purity: float, tolerance: int, min_length: int) -> tuple[int, int, int, str, float] | None:
    """Find the longest run that matches itself shifted by a fixed period.

    For each period the match of ``seq[i]`` to ``seq[i + period]`` is averaged over sliding
    windows of ``max(30, 2 * period)`` bp. A run starts at the first window within ``tolerance``
    of the edge that reaches ``purity`` and ends at the first window below it. The longest run
    wins; a longer period must be more than 5% longer to replace a shorter one.

    Returns:
        ``(unit length, start, end, unit, purity)`` or None.
    """
    n = len(seq)
    best: tuple[int, int, int, int] | None = None
    for period in range(min_period, max_period + 1):
        if n < min_length + period:
            break
        width = max(30, 2 * period)
        n_windows = n - period - width + 1
        if n_windows < 1:
            continue
        matches = sum(1 for i in range(width) if seq[i] == seq[i + period] and seq[i] in _ACGT)
        start = 0
        last_start = min(tolerance, n_windows - 1)
        while matches / width < purity and start < last_start:
            matches += (seq[start + width] == seq[start + width + period] and seq[start + width] in _ACGT) - (seq[start] == seq[start + period] and seq[start] in _ACGT)
            start += 1
        if matches / width < purity:
            continue
        last = start
        while last + 1 < n_windows:
            matches += (seq[last + width] == seq[last + width + period] and seq[last + width] in _ACGT) - (seq[last] == seq[last + period] and seq[last] in _ACGT)
            if matches / width < purity:
                break
            last += 1
        stop = min(last + width + period, n)
        length = stop - start
        if length < min_length:
            continue
        if best is None or length > best[0] * 1.05:
            best = (length, period, start, stop)
    if best is None:
        return None
    _length, period, start, stop = best
    tract = seq[start:stop]
    unit = primitive_unit("".join(Counter(tract[k::period]).most_common(1)[0][0] for k in range(period)))
    if len(set(unit)) < 2:
        return None
    best_match = 0.0
    for rotation in range(len(unit)):
        model = (unit[rotation:] + unit[:rotation]) * (len(tract) // len(unit) + 2)
        best_match = max(best_match, sum(x == y for x, y in zip(tract, model)) / len(tract))
    return len(unit), start, stop, unit, round(best_match, 3)


def _detect_kmer_runs(seq: str, min_k: int, max_k: int, tolerance: int) -> tuple[int, int, int, str, float] | None:
    """Find a repeat broken by insertions or deletions from its exact tandem runs.

    Counts the bases of the first 300 bp covered by exact runs (3 or more copies) of one unit,
    in any rotation and strand. The unit with the highest coverage is returned when it covers
    at least 30% and its first run starts within ``tolerance`` of the edge.

    Returns:
        ``(unit length, start, end, unit, coverage)`` or None. The unit is the canonical unit
        when the runs that read as its strand cover at least as many bases as the runs of the
        other strand, else its reverse complement.
    """
    head = seq[: _KMER_SPAN + tolerance]
    best: tuple[int, str, int, int] | None = None
    for k in range(min_k, max_k + 1):
        run_re = re.compile(rf"([ACGT]{{{k}}})\1{{{_KMER_MIN_COPIES - 1},}}")
        cover: dict[str, int] = defaultdict(int)
        first: dict[str, int] = {}
        last: dict[str, int] = {}
        reverse: dict[str, int] = defaultdict(int)
        for m in run_re.finditer(head):
            unit = primitive_unit(m.group(1))
            if len(unit) < _KMER_MIN_UNIT or len(set(unit)) < 2:
                continue
            canonical = canonical_unit(unit)
            low, high = m.start(), min(m.end(), _KMER_SPAN)
            if high > low:
                cover[canonical] += high - low
                if _orientation(unit, canonical) == "rev":
                    reverse[canonical] += high - low
            first.setdefault(canonical, m.start())
            last[canonical] = m.end()
        for canonical, covered in cover.items():
            if first[canonical] <= tolerance and (best is None or covered > best[0]):
                observed = reverse_complement(canonical) if 2 * reverse[canonical] > covered else canonical
                best = (covered, observed, first[canonical], last[canonical])
    if best is None or best[0] / _KMER_SPAN < _KMER_MIN_COVER:
        return None
    covered, observed, start, stop = best
    return len(observed), start, stop, observed, round(covered / _KMER_SPAN, 3)
