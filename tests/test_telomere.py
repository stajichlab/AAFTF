"""Unit tests for aaftf/telomere.py and the telomere modes of ``AAFTF assess``.

All sequences are synthetic. No external tools are required.
"""

import csv
import gzip
import inspect
import random

import pytest
from Bio.Seq import Seq

from aaftf import assess
from aaftf.assess import run
from aaftf.telomere import (
    CALL_DENOVO,
    CALL_DENOVO_FEW_ENDS,
    CALL_DENOVO_NONPOLAR,
    CALL_MOTIF,
    CALL_NONE,
    CALL_SHORT_FEW_ENDS,
    CALL_SHORT_NONPOLAR,
    CALL_SHORT_POLAR,
    CALL_STRAND_BIASED,
    DEFAULT_MOTIFS,
    DENOVO_MIN_SCAFFOLD,
    MERGE_GAP,
    MIN_TRACT_LENGTH,
    POLARITY_MIN,
    POLARITY_MIN_ENDS,
    SHORT_UNIT_MAX,
    TERMINAL_TOLERANCE,
    TSV_COLUMNS,
    TelomereScan,
    canonical_unit,
    classify_call,
    compile_motifs,
    detect_tandem,
    find_motif_tracts,
    find_telomere,
    is_supported_unit,
    make_regex_revcomp,
    polarity,
    primitive_unit,
    reverse_complement,
    select_top_unit,
    write_tracts_tsv,
)
from tests.conftest import (
    TELO_FWD_ONLY,
    TELO_NONE,
    TELO_REV_ONLY,
    TELO_T2T,
)
from tests.test_cli import _parse_with_main

pytestmark = pytest.mark.unit

UNIT20 = "ACGGTTCAGATTGCCATGAC"  # not in DEFAULT_MOTIFS, no shorter period


def filler(n, seed=7):
    """Random DNA without a tandem repeat."""
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def scaffold(left="", right="", length=9000, seed=7):
    """Scaffold of ``length`` bp with ``left`` at the 5' end and ``right`` at the 3' end."""
    return left + filler(length - len(left) - len(right), seed) + right


def inward(unit, copies):
    """Sequence for a 3' end whose repeat reads as ``unit`` from the edge inward."""
    return reverse_complement(unit * copies)


def tracts_of(seq, **kwargs):
    kwargs.setdefault("merge_gap", MERGE_GAP)
    motifs = compile_motifs(kwargs.pop("patterns", DEFAULT_MOTIFS), kwargs.pop("merge_gap"))
    return find_motif_tracts("s1", seq, motifs, **kwargs)


def scan(seqs, mode, **kwargs):
    s = TelomereScan(mode=mode, **kwargs)
    for i, seq in enumerate(seqs):
        s.add(f"s{i}", seq)
    return s.result()


def genome_with_ends(unit, n_fwd, n_rev=0, copies=40):
    """Scaffolds whose ends carry ``unit``: ``n_fwd`` ends read inward as the unit, ``n_rev`` as its reverse complement."""
    ends = [unit] * n_fwd + [reverse_complement(unit)] * n_rev
    if len(ends) % 2:
        ends.append(None)
    seqs = []
    for i in range(0, len(ends), 2):
        left = ends[i] * copies if ends[i] else ""
        right = inward(ends[i + 1], copies) if ends[i + 1] else ""
        seqs.append(scaffold(left, right, seed=100 + i))
    return seqs


class TestConstants:
    """Thresholds shared with the BFD implementation (TELOMERE_PLAN.md step E)."""

    def test_thresholds(self):
        assert (SHORT_UNIT_MAX, POLARITY_MIN, POLARITY_MIN_ENDS) == (3, 0.80, 5)
        assert (TERMINAL_TOLERANCE, MERGE_GAP) == (30, 8)

    def test_default_motifs(self):
        assert set(DEFAULT_MOTIFS) == {"TTAGGG", "TTAGG", "TTAGGGTCAACA", "TTAGGGG", "TTGGGG", "TCAGGG", "TTA[G]+GGG"}


class TestUnitHelpers:
    def test_primitive(self):
        assert primitive_unit("ATTATT") == "ATT"
        assert primitive_unit("ATAT") == "AT"
        assert primitive_unit("TTAGGG") == "TTAGGG"

    def test_canonical_is_strand_and_rotation_independent(self):
        assert canonical_unit("CCCTAA") == canonical_unit("TTAGGG") == canonical_unit("GGGTTA") == "AGGGTT"

    @pytest.mark.parametrize("unit", ["TTAGGGTCAACA", "CT", UNIT20])
    def test_canonical_of_strand_balanced_unit(self, unit):
        # G+T equals C+A, so no strand is G-rich: both strands must still get one label
        assert unit.count("G") + unit.count("T") == unit.count("C") + unit.count("A")
        assert canonical_unit(unit) == canonical_unit(reverse_complement(unit))
        assert canonical_unit(unit) == canonical_unit(unit[3:] + unit[:3])

    def test_canonical_labels(self):
        assert canonical_unit("CT") == canonical_unit("GA") == "AG"
        assert canonical_unit("TTAGGGTCAACA") == canonical_unit("TGTTGACCCTAA") == "AACATTAGGGTC"

    def test_polarity(self):
        canon = canonical_unit("TTAGGG")
        assert polarity(["TTAGGG"] * 4, canon) == 1.0
        assert polarity(["TTAGGG"] * 2 + ["CCCTAA"] * 2, canon) == 0.5
        assert polarity(["AT", "TA"], "AT") is None  # palindromic unit: no orientation
        assert polarity([], canon) is None


class TestMotifTracts:
    def test_ccctaa_at_5prime_and_ttaggg_at_3prime(self):
        hits = tracts_of(scaffold("CCCTAA" * 10, "TTAGGG" * 10))
        assert [(h.end, h.strand, h.monomer, h.repeat_count, h.tract_length, h.terminal, h.distance_to_end) for h in hits] == [
            ("5prime", "-", "TTAGGG", 10, 60, True, 0),
            ("3prime", "+", "TTAGGG", 10, 60, True, 0),
        ]
        assert (hits[0].start, hits[0].end_coord) == (0, 60)
        assert (hits[1].start, hits[1].end_coord) == (8940, 9000)

    def test_both_strands_at_both_ends(self):
        hits = tracts_of(scaffold("TTAGGG" * 10, "CCCTAA" * 10))
        assert [(h.end, h.strand, h.monomer) for h in hits] == [("5prime", "+", "TTAGGG"), ("3prime", "-", "TTAGGG")]

    def test_lower_case_sequence(self):
        assert len(tracts_of(scaffold("CCCTAA" * 10).lower())) == 1

    def test_indel_needs_merge_gap(self):
        seq = scaffold(right="TTAGGG" * 5 + "TTAGG" + "TTAGGG" * 5)
        assert tracts_of(seq, merge_gap=0) == []
        (hit,) = tracts_of(seq, merge_gap=8)
        assert (hit.end, hit.monomer, hit.repeat_count, hit.tract_length) == ("3prime", "TTAGGG", 10, 65)

    def test_tract_25bp_from_edge_needs_tolerance(self):
        seq = scaffold("GATTGCATGCAGTCAGTGCAGATCA" + "CCCTAA" * 10)
        assert tracts_of(seq, terminal_tolerance=10) == []
        (hit,) = tracts_of(seq, terminal_tolerance=30)
        assert (hit.end, hit.distance_to_end, hit.start, hit.terminal) == ("5prime", 25, 25, True)

    def test_3prime_tract_offset_from_edge(self):
        seq = scaffold(right="TTAGGG" * 10 + "GATTGCATGCAGTCAGTGCAGATCA")
        assert tracts_of(seq, terminal_tolerance=10) == []
        (hit,) = tracts_of(seq)
        assert (hit.end, hit.strand, hit.distance_to_end, hit.start, hit.end_coord) == ("3prime", "+", 25, 8915, 8975)
        assert seq[hit.start : hit.end_coord] == "TTAGGG" * 10

    def test_odd_length_contig_with_n(self):
        seq = "CCCTAA" * 10 + "N" * 51 + filler(200) + "TTAGGG" * 10
        hits = tracts_of(seq)
        assert len(seq) % 2 == 1
        assert [(h.end, h.start, h.end_coord) for h in hits] == [("5prime", 0, 60), ("3prime", len(seq) - 60, len(seq))]

    def test_window_larger_than_default(self):
        seq = scaffold("CCCTAA" * 1000, length=20000)
        assert tracts_of(seq)[0].tract_length == 4998  # 833 copies in the 5000 bp window
        assert tracts_of(seq, window=8000)[0].tract_length == 6000

    def test_lower_case_pattern_and_unsupported_escape(self):
        with pytest.raises(ValueError, match="telomere motif"):
            compile_motifs([r"TTAGG\w"], 8)
        (hit,) = tracts_of(scaffold("CCCTAA" * 10), patterns=["ttaggg"])
        assert (hit.monomer, hit.repeat_count) == ("TTAGGG", 10)

    def test_12mer_is_named_not_ttaggg(self):
        (hit,) = tracts_of(scaffold(right="TTAGGGTCAACA" * 10))
        assert (hit.monomer, hit.repeat_count, hit.tract_length) == ("TTAGGGTCAACA", 10, 120)

    def test_ttagggg_is_named_not_ttaggg(self):
        (hit,) = tracts_of(scaffold(right="TTAGGGG" * 10))
        assert hit.monomer == "TTAGGGG"

    def test_internal_repeat_not_called(self):
        seq = filler(3000, 1) + "TTAGGG" * 50 + filler(5700, 2)
        assert tracts_of(seq) == []

    def test_min_repeats_and_min_length(self):
        seq = scaffold("CCCTAA" * 4)  # 24 bp
        assert tracts_of(seq) == []  # shorter than MIN_TRACT_LENGTH
        assert MIN_TRACT_LENGTH == 36
        assert len(tracts_of(seq, min_length=12)) == 1
        assert tracts_of(seq, min_length=12, min_repeats=5) == []

    def test_unlisted_unit_not_found(self):
        assert tracts_of(scaffold(UNIT20 * 10, inward(UNIT20, 10))) == []

    def test_user_regex_pattern(self):
        (hit,) = tracts_of(scaffold("TAACCCC" * 10), patterns=["TAAC{3,5}"])
        assert (hit.end, hit.strand, hit.monomer, hit.repeat_count) == ("5prime", "-", "G{3,5}TTA", 10)

    def test_bad_pattern_raises(self):
        with pytest.raises(ValueError, match="telomere motif"):
            compile_motifs(["TTAGG(G"], 8)

    @pytest.mark.parametrize("seq", ["", "A", "ACGT", "CCCTAA" * 3])
    def test_empty_or_very_short_contig(self, seq):
        assert tracts_of(seq) == []

    def test_short_contig_is_split_in_half(self):
        seq = "CCCTAA" * 10 + filler(200) + "TTAGGG" * 10
        assert [h.end for h in tracts_of(seq)] == ["5prime", "3prime"]


class TestDetectTandem:
    def test_exact_unit(self):
        period, start, end, unit, purity, method = detect_tandem("TTAGGG" * 30 + filler(1800))
        assert (period, start, canonical_unit(unit), method) == (6, 0, "AGGGTT", "periodic")
        assert 170 <= end <= 200 and purity >= 0.95

    def test_20bp_unit(self):
        period, start, _end, unit, _purity, _method = detect_tandem(UNIT20 * 10 + filler(1800))
        assert (period, start, canonical_unit(unit)) == (20, 0, canonical_unit(UNIT20))

    def test_unit_is_reduced_to_primitive(self):
        assert detect_tandem("ATT" * 60 + filler(1800))[3] in {"ATT", "TTA", "TAT"}
        assert detect_tandem("AC" * 80 + filler(1800))[3] in {"AC", "CA"}

    def test_poly_a_rejected(self):
        assert detect_tandem("A" * 300 + filler(1700)) is None

    def test_random_sequence(self):
        assert detect_tandem(filler(2000)) is None

    def test_tract_beyond_tolerance(self):
        assert detect_tandem(filler(300) + "TTAGGG" * 40 + filler(1460)) is None

    def test_kmer_fallback_for_indel_broken_repeat(self):
        # insertions at irregular spacing, so that no fixed period holds
        blocks = ((4, "A"), (5, "CT"), (3, "ACA"), (6, "T"), (4, "CAC"), (5, "A"), (3, "TC"), (6, "ACT"), (4, "C"), (5, "AA"))
        seq = "".join("TTAGGG" * copies + insert for copies, insert in blocks) + filler(1700)
        assert detect_tandem(seq, kmer_fallback=False) is None
        # expected values are the output of the BFD numpy implementation for this sequence
        assert detect_tandem(seq) == (6, 0, 287, "AGGGTT", 0.9, "kmer_runs")

    def test_kmer_fallback_returns_unit_in_the_strand_read(self):
        blocks = ((4, "A"), (5, "CT"), (3, "ACA"), (6, "T"), (4, "CAC"), (5, "A"), (3, "TC"), (6, "ACT"), (4, "C"), (5, "AA"))
        seq = reverse_complement("".join("TTAGGG" * copies + insert for copies, insert in blocks)) + filler(1700)
        period, start, _end, unit, _cover, method = detect_tandem(seq)
        assert (period, start, method) == (6, 2, "kmer_runs")
        assert unit == reverse_complement("AGGGTT")

    @pytest.mark.parametrize("seq", ["", "ACGT", "TTAGGG" * 5])
    def test_short_input(self, seq):
        assert detect_tandem(seq) is None


class TestClassifyCall:
    def test_motif_wins_over_short_unit(self):
        assert classify_call(1, "ATT", 8, 1.0) == CALL_MOTIF

    # the cases of Fungi_BFD nextflow/tests/test_summarize_telomeres.py (same rule in both)
    def test_is_supported_unit_boundaries(self):
        assert not is_supported_unit(3, 50, 1.0)  # <= 3 bp never passes
        assert not is_supported_unit(2, 50, 1.0)
        assert is_supported_unit(4, 5, 0.80)  # 4 bp passes at 5 ends and polarity 0.80
        assert not is_supported_unit(4, 4, 1.0)  # too few ends
        assert not is_supported_unit(5, 8, 0.79)  # polarity below the minimum
        assert not is_supported_unit(5, 8, None)  # polarity undefined
        assert is_supported_unit(6, 5, 0.8)
        assert not is_supported_unit(6, 2, 1.0)  # units of every length need 5 ends
        assert not is_supported_unit(21, 12, 0.5)  # and the polarity

    def test_units_of_4bp_or_more_need_5_ends_and_polarity(self):
        assert classify_call(0, "AGGT", 8, 1.0) == CALL_DENOVO
        assert classify_call(0, "AGGT", 8, 0.5) == CALL_DENOVO_NONPOLAR
        assert classify_call(0, "AGGT", 3, 1.0) == CALL_DENOVO_FEW_ENDS
        assert classify_call(0, "AGGTT", 4, 1.0) == CALL_DENOVO_FEW_ENDS
        assert classify_call(0, "AGGTT", 5, 0.8) == CALL_DENOVO
        assert classify_call(0, "AGGGTT", 2, 0.5) == CALL_DENOVO_FEW_ENDS
        assert classify_call(0, "AGGGTT", 2, 1.0) == CALL_DENOVO_FEW_ENDS
        assert classify_call(0, "AGGGTT", 4, 1.0) == CALL_DENOVO_FEW_ENDS
        assert classify_call(0, "AGGGTT", 5, 0.79) == CALL_DENOVO_NONPOLAR
        assert classify_call(0, "AGGGTT", 5, 0.8) == CALL_DENOVO
        assert classify_call(0, "AATGTTGACCCTAATGTTGAC", 12, 0.5) == CALL_DENOVO_NONPOLAR
        assert classify_call(0, "ACGT", 12, None) == CALL_DENOVO_NONPOLAR  # palindromic: no orientation

    @pytest.mark.parametrize("unit", ["AC", "ATT", "ATTATT", "ACAC"])
    def test_short_unit_gate(self, unit):
        assert classify_call(0, unit, 8, 0.5) == CALL_SHORT_NONPOLAR
        assert classify_call(0, unit, 8, 0.79) == CALL_SHORT_NONPOLAR
        assert classify_call(0, unit, 8, 0.80) == CALL_SHORT_POLAR
        assert classify_call(0, unit, 8, 1.0) == CALL_SHORT_POLAR
        assert classify_call(0, unit, 5, 1.0) == CALL_SHORT_POLAR
        assert classify_call(0, unit, 4, 1.0) == CALL_SHORT_FEW_ENDS
        assert classify_call(0, unit, 8, None) == CALL_SHORT_FEW_ENDS

    def test_top_unit_is_the_first_supported_candidate(self):
        # candidates are (unit, ends, polarity), most ends first
        assert select_top_unit([("ATT", 30, 0.5), ("ACTGATGTTCTTTAGGGAGGT", 5, 1.0)]) == ("ACTGATGTTCTTTAGGGAGGT", 5, 1.0)
        assert select_top_unit([("ATT", 30, 0.52), ("AGGT", 8, 0.5)]) == ("ATT", 30, 0.52)
        assert select_top_unit([("ATT", 30, 0.5), ("AGGGTT", 4, 1.0)]) == ("ATT", 30, 0.5)  # too few ends
        assert select_top_unit([("ATT", 30, 0.5), ("AGGGTT", 6, 0.5)]) == ("ATT", 30, 0.5)  # not polar
        assert select_top_unit([("ATT", 30, 0.5), ("AGGGTT", 6, 0.5), ("AGGT", 5, 0.8)]) == ("AGGT", 5, 0.8)
        assert select_top_unit([("AGGGTT", 6, 0.5), ("ATT", 5, 1.0), ("ACGGTTCA", 2, 1.0)]) == ("AGGGTT", 6, 0.5)
        # a long non-polar unit at more ends does not hide a supported unit
        assert select_top_unit([("AATGTTGACCCTAATGTTGAC", 12, 0.5), ("AGGGTT", 6, 1.0)]) == ("AGGGTT", 6, 1.0)
        assert select_top_unit([]) == ("", 0, None)

    def test_single_base_unit_is_never_a_call(self):
        assert classify_call(0, "AAAA", 8, 1.0) == CALL_NONE

    def test_strand_biased_and_none(self):
        assert classify_call(0, "", 0, None, strand_biased_ends=2) == CALL_STRAND_BIASED
        assert classify_call(0, "", 0, None, strand_biased_ends=1) == CALL_NONE
        assert classify_call(0, "", 0, None) == CALL_NONE


class TestScanModes:
    def test_legacy_mode_is_rejected(self):
        with pytest.raises(ValueError, match="mode"):
            TelomereScan(mode="legacy")

    def test_motif_mode(self):
        seqs = [scaffold("CCCTAA" * 10, "TTAGGG" * 10, seed=1), scaffold("CCCTAA" * 10, seed=2), scaffold(seed=3)]
        r = scan(seqs, "motif")
        assert (r.call, r.unit, r.n_ends, r.t2t, r.polarity, r.ends_examined) == (CALL_MOTIF, "TTAGGG", 3, 1, 1.0, 6)
        assert r.denovo_ran is False and len(r.tracts) == 3

    def test_motif_ends_count_every_listed_motif(self):
        seqs = [scaffold("CCCTAA" * 10, "TTAGGG" * 10, seed=1), scaffold("CCCTAA" * 10, "TTAGG" * 10, seed=2)]
        r = scan(seqs, "motif")
        assert (r.unit, r.n_ends, r.t2t, r.polarity) == ("TTAGGG", 4, 2, 1.0)

    def test_motif_mode_reports_12mer(self):
        seqs = [scaffold(reverse_complement("TTAGGGTCAACA" * 10), "TTAGGGTCAACA" * 10)]
        r = scan(seqs, "motif")
        assert (r.call, r.unit, r.n_ends, r.t2t) == (CALL_MOTIF, "TTAGGGTCAACA", 2, 1)

    def test_unlisted_20bp_unit_only_in_denovo_mode(self):
        seqs = genome_with_ends(UNIT20, 6, copies=10)
        assert scan(seqs, "motif").call == CALL_NONE
        for mode in ("denovo", "auto"):
            r = scan(seqs, mode)
            assert (r.call, r.unit, r.n_ends, r.polarity, r.t2t) == (CALL_DENOVO, canonical_unit(UNIT20), 6, 1.0, 3)

    def test_unit_at_fewer_than_5_ends_is_denovo_few_ends(self):
        r = scan(genome_with_ends(UNIT20, 4, copies=10), "auto")
        assert (r.call, r.unit, r.n_ends, r.polarity, r.t2t) == (CALL_DENOVO_FEW_ENDS, "", 0, None, 0)
        assert (r.denovo_unit, r.denovo_n_ends, r.denovo_polarity) == (canonical_unit(UNIT20), 4, 1.0)

    def test_unit_in_both_orientations_is_denovo_nonpolar(self):
        r = scan(genome_with_ends(UNIT20, 3, 3, copies=10), "auto")
        assert (r.call, r.unit, r.n_ends, r.polarity, r.t2t) == (CALL_DENOVO_NONPOLAR, "", 0, None, 0)
        assert (r.denovo_unit, r.denovo_n_ends, r.denovo_polarity) == (canonical_unit(UNIT20), 6, 0.5)

    def test_internal_repeat_not_called(self):
        seqs = [filler(3000, i) + UNIT20 * 20 + filler(5600, i + 50) for i in range(3)]
        r = scan(seqs, "auto")
        assert (r.call, r.unit, r.n_ends, r.t2t, r.tracts) == (CALL_NONE, "", 0, 0, [])

    def test_unit_common_at_internal_sites_is_not_called(self):
        # the unit is at 4 ends and also at about 60 internal sites of each contig
        unit = "TGGGTTCAGGTTGTCATGTG"

        def contig(seed, internal):
            rng = random.Random(seed)
            body = "".join((unit * 10 if internal else "") + "".join(rng.choice("ACGT") for _ in range(300)) for _ in range(60))
            return unit * 10 + body + inward(unit, 10)

        r = scan([contig(i, True) for i in (1, 2, 3)], "denovo")
        assert (r.call, r.unit, r.denovo_unit, r.n_ends) == (CALL_NONE, "", "", 0)
        assert len(r.tracts) == 6  # the tracts stay in the output
        r = scan([contig(i, False) for i in (1, 2, 3)], "denovo")
        assert (r.call, r.unit, r.n_ends) == (CALL_DENOVO, canonical_unit(unit), 6)

    BROKEN = "".join("TTAGGG" * copies + insert for copies, insert in ((4, "A"), (5, "CT"), (3, "ACA"), (6, "T"), (4, "CAC"), (5, "A"), (3, "TC"), (6, "ACT"), (4, "C"), (5, "AA")))

    def test_kmer_runs_tract_has_strand(self):
        broken = self.BROKEN
        r = scan([scaffold(broken, reverse_complement(broken), seed=i) for i in range(2)], "denovo")
        assert [(t.method, t.strand, t.monomer) for t in r.tracts] == [("denovo_kmer_runs", "+", "AGGGTT"), ("denovo_kmer_runs", "-", "AGGGTT")] * 2
        exact = scan([scaffold("CCCTAA" * 30, "TTAGGG" * 30)], "denovo").tracts
        assert [(t.end, t.method, t.strand) for t in exact] == [("5prime", "denovo_periodic", "-"), ("3prime", "denovo_periodic", "+")]

    def test_polarity_with_periodic_and_kmer_runs_ends(self):
        # every end reads CCCTAA from the edge inward: 2 ends exact, 2 ends broken by insertions
        broken = reverse_complement(self.BROKEN)  # reads CCCTAA with insertions
        seqs = [scaffold("CCCTAA" * 30, "TTAGGG" * 30, seed=1), scaffold(broken, reverse_complement(broken), seed=2)]
        r = scan(seqs, "denovo")
        assert sorted(t.method for t in r.tracts) == ["denovo_kmer_runs"] * 2 + ["denovo_periodic"] * 2
        assert (r.denovo_unit, r.denovo_n_ends, r.denovo_polarity) == ("AGGGTT", 4, 1.0)

    def test_strand_balanced_unit_in_both_orientations_is_one_unit(self):
        r = scan(genome_with_ends(UNIT20, 3, 3, copies=10), "denovo")
        assert (r.denovo_unit, r.denovo_n_ends, r.denovo_polarity) == (canonical_unit(UNIT20), 6, 0.5)
        r = scan(genome_with_ends(UNIT20, 6, 0, copies=10), "denovo")
        assert (r.denovo_unit, r.denovo_n_ends, r.denovo_polarity) == (canonical_unit(UNIT20), 6, 1.0)

    def test_denovo_call_counts_ends_of_contigs_searched_de_novo(self):
        r = scan(genome_with_ends(UNIT20, 6, copies=10) + [filler(3000, 77)], "auto")
        assert (r.call, r.n_ends, r.ends_examined, r.denovo_ends_examined) == (CALL_DENOVO, 6, 6, 6)
        assert scan([scaffold(seed=1), filler(3000, 77)], "auto").ends_examined == 4

    def test_window_larger_than_default(self):
        seqs = [scaffold("ACGGTTCAGATTGCCATGAC" * 200, inward(UNIT20, 200), length=20000, seed=i) for i in range(2)]
        assert {t.tract_length for t in scan(seqs, "denovo").tracts} == {2000}
        assert {t.tract_length for t in scan(seqs, "denovo", window=3000).tracts} == {3000}

    def test_unit_at_one_end_only_is_not_called(self):
        r = scan(genome_with_ends(UNIT20, 1, copies=10) + [scaffold(seed=5)], "denovo")
        assert (r.call, r.unit) == (CALL_NONE, "")

    @pytest.mark.parametrize("unit", ["AC", "ATT", "CT"])
    def test_short_unit_nonpolar(self, unit):
        r = scan(genome_with_ends(unit, 4, 4), "auto")
        assert (r.call, r.denovo_n_ends, r.denovo_polarity) == (CALL_SHORT_NONPOLAR, 8, 0.5)
        assert primitive_unit(r.denovo_unit) == r.denovo_unit and len(r.denovo_unit) == len(unit)
        assert (r.unit, r.n_ends, r.t2t) == ("", 0, 0)

    @pytest.mark.parametrize("unit", ["AC", "ATT"])
    def test_short_unit_polar(self, unit):
        r = scan(genome_with_ends(unit, 8), "auto")
        assert (r.call, r.denovo_n_ends, r.denovo_polarity) == (CALL_SHORT_POLAR, 8, 1.0)
        assert (r.unit, r.n_ends, r.t2t) == ("", 0, 0)

    @pytest.mark.parametrize("unit", ["AC", "ATT"])
    def test_short_unit_few_ends(self, unit):
        r = scan(genome_with_ends(unit, 3) + [scaffold(seed=9)], "auto")
        assert (r.call, r.denovo_n_ends) == (CALL_SHORT_FEW_ENDS, 3)
        assert (r.unit, r.n_ends, r.t2t) == ("", 0, 0)

    def test_palindromic_short_unit_has_no_polarity(self):
        r = scan(genome_with_ends("AT", 8), "denovo")
        assert (r.call, r.denovo_unit, r.denovo_n_ends, r.denovo_polarity) == (CALL_SHORT_FEW_ENDS, "AT", 8, None)

    def test_4bp_unit_is_denovo(self):
        r = scan(genome_with_ends("AGGT", 8), "auto")
        assert (r.call, r.unit, r.n_ends, r.polarity, r.t2t) == (CALL_DENOVO, "AGGT", 8, 1.0, 4)

    def test_poly_a_ends_are_not_a_unit(self):
        r = scan(genome_with_ends("A", 8, copies=300), "auto")
        assert (r.call, r.unit, r.denovo_unit, r.strand_biased_ends) == (CALL_STRAND_BIASED, "", "", 8)

    def test_motif_plus_short_denovo_unit_is_motif(self):
        seqs = genome_with_ends("ATT", 8) + [scaffold("CCCTAA" * 10, "TTAGGG" * 10, seed=4)]
        r = scan(seqs, "auto")
        assert (r.call, r.unit, r.n_ends, r.t2t) == (CALL_MOTIF, "TTAGGG", 2, 1)
        assert (r.denovo_unit, r.denovo_n_ends) == ("ATT", 8)
        assert scan(seqs, "denovo").call == CALL_SHORT_POLAR

    def test_denovo_skips_short_scaffolds(self):
        seqs = [scaffold(UNIT20 * 10, inward(UNIT20, 10), length=DENOVO_MIN_SCAFFOLD - 1, seed=i) for i in range(3)]
        r = scan(seqs, "denovo")
        assert (r.call, r.ends_examined) == (CALL_NONE, 0)

    @pytest.mark.parametrize("mode", ["motif", "denovo", "auto"])
    def test_empty_and_very_short_contigs(self, mode):
        r = scan(["", "A", "ACGT" * 5], mode)
        assert (r.call, r.unit, r.n_ends, r.t2t, r.tracts) == (CALL_NONE, "", 0, 0, [])

    def test_no_contigs(self):
        assert scan([], "auto").call == CALL_NONE

    def test_result_is_repeatable(self):
        seqs = genome_with_ends(UNIT20, 4, copies=10)
        assert scan(seqs, "auto") == scan(seqs, "auto")


class TestTsv:
    def _tracts(self):
        return scan([scaffold("CCCTAA" * 10, "TTAGGG" * 10)], "motif").tracts

    def test_columns_and_rows(self, tmp_path):
        out = tmp_path / "telo.tsv"
        write_tracts_tsv(self._tracts(), str(out))
        rows = list(csv.DictReader(out.open(), delimiter="\t"))
        assert list(rows[0]) == list(TSV_COLUMNS)
        assert {"scaffold", "end", "strand", "monomer", "repeat_count", "tract_length", "terminal", "distance_to_end"} <= set(TSV_COLUMNS)
        assert [(r["scaffold"], r["end"], r["strand"], r["monomer"], r["repeat_count"], r["tract_length"], r["terminal"], r["distance_to_end"]) for r in rows] == [
            ("s0", "5prime", "-", "TTAGGG", "10", "60", "True", "0"),
            ("s0", "3prime", "+", "TTAGGG", "10", "60", "True", "0"),
        ]

    def test_gzip_output(self, tmp_path):
        out = tmp_path / "telo.tsv.gz"
        write_tracts_tsv(self._tracts(), str(out))
        with gzip.open(out, "rt") as fh:
            assert len(fh.read().splitlines()) == 3


def _write_fasta(path, seqs):
    path.write_text("".join(f">s{i}\n{seq}\n" for i, seq in enumerate(seqs)))
    return str(path)


class TestAssessModes:
    """``AAFTF assess --telomere_mode``: the legacy lines stay, new lines follow them."""

    def _report(self, tmp_path, seqs, **kwargs):
        report = tmp_path / "report.txt"
        assess.run(input=_write_fasta(tmp_path / "g.fasta", seqs), report=str(report), **kwargs)
        lines = [line.split("  =  ") for line in report.read_text().splitlines()[1:]]
        return {key.strip(): value for key, value in lines}

    def test_legacy_report_has_no_new_lines(self, tmp_path):
        seqs = [scaffold("CCCTAA" * 10, "TTAGGG" * 10)]
        legacy = self._report(tmp_path, seqs, telomere_mode="legacy")
        assert not [k for k in legacy if k.startswith(("TELOMERE ", "DENOVO", "TERMINAL")) and k not in ("TELOMERE FWD", "TELOMERE REV")]
        assert (legacy["TELOMERE FWD"], legacy["TELOMERE REV"], legacy["T2T SCAFFOLDS"]) == ("1", "1", "1")

    def test_default_mode_is_motif(self, tmp_path):
        """The default adds the motif lines and leaves the three legacy counts untouched."""
        seqs = [scaffold("CCCTAA" * 10, "TTAGGG" * 10)]
        default = self._report(tmp_path, seqs)
        legacy = self._report(tmp_path, seqs, telomere_mode="legacy")
        assert default == self._report(tmp_path, seqs, telomere_mode="motif")
        assert default["TELOMERE MODE"] == "motif"
        for line in ("TELOMERE FWD", "TELOMERE REV", "T2T SCAFFOLDS"):
            assert default[line] == legacy[line]

    def test_legacy_report_text(self, tmp_path):
        """The legacy report, as it was before the telomere modes were added."""
        fasta = _write_fasta(tmp_path / "g.fasta", ["TAACCC" * 4 + "ACGT" * 150 + "GGGTTA" * 4, "ACGT" * 100 + "acgt" * 25])
        report = tmp_path / "report.txt"
        assess.run(input=fasta, report=str(report), telomere_mode="legacy")
        expected = [
            f"Assembly statistics for: {fasta}",
            "   CONTIG COUNT  =  2",
            "   TOTAL LENGTH  =  1148",
            "            MIN  =  500",
            "            MAX  =  648",
            "         MEDIAN  =  648",
            "           MEAN  =  574.00",
            "            L50  =  1",
            "            N50  =  648",
            "            L90  =  2",
            "            N90  =  500",
            "            GC%  =  50.00",
            "    N GAP COUNT  =  0",
            "  TOTAL N BASES  =  0",
            "   BASES MASKED  =  100",
            " PERCENT MASKED  =  8.71",
            "  T2T SCAFFOLDS  =  1",
            "   TELOMERE FWD  =  1",
            "   TELOMERE REV  =  1",
        ]
        assert report.read_text().splitlines() == expected

    def test_motif_mode_lines(self, tmp_path):
        rep = self._report(tmp_path, [scaffold("CCCTAA" * 10, "TTAGGG" * 10), scaffold(seed=3)], telomere_mode="motif")
        assert (rep["TELOMERE FWD"], rep["TELOMERE REV"], rep["T2T SCAFFOLDS"]) == ("1", "1", "1")
        assert rep["TELOMERE MODE"] == "motif"
        assert rep["TELOMERE CALL"] == "motif"
        assert rep["TELOMERE UNIT"] == "TTAGGG"
        assert rep["TELOMERE ENDS"] == "2 of 4"
        assert rep["TELO POLARITY"] == "1.00"
        assert rep["TERMINAL T2T"] == "1"
        assert "DENOVO UNIT" not in rep

    def test_12mer_named_in_report(self, tmp_path):
        rep = self._report(tmp_path, [scaffold(right="TTAGGGTCAACA" * 10)], telomere_mode="motif")
        assert rep["TELOMERE UNIT"] == "TTAGGGTCAACA"

    def test_monomer_option_overrides_motif_list(self, tmp_path):
        seqs = [scaffold(right="TTAGGGTCAACA" * 10)]
        assert self._report(tmp_path, seqs, telomere_mode="motif", telomere_monomer="TTGGGG")["TELOMERE CALL"] == "none"
        assert self._report(tmp_path, seqs, telomere_mode="motif", telomere_monomer="TTAGGG")["TELOMERE UNIT"] == "TTAGGG"

    def test_short_unit_does_not_set_headline_or_t2t(self, tmp_path):
        for n_fwd, n_rev, call in ((8, 0, "short_unit_polar"), (4, 4, "short_unit_nonpolar"), (3, 0, "short_unit_few_ends")):
            rep = self._report(tmp_path, genome_with_ends("ATT", n_fwd, n_rev), telomere_mode="auto")
            assert rep["TELOMERE CALL"] == call
            assert (rep["TELOMERE UNIT"], rep["TELOMERE ENDS"].split()[0], rep["TELO POLARITY"], rep["TERMINAL T2T"]) == ("none", "0", "NA", "0")
            assert rep["DENOVO UNIT"] == "ATT"
            assert rep["DENOVO ENDS"].split()[0] == str(n_fwd + n_rev)

    def test_denovo_lines(self, tmp_path):
        rep = self._report(tmp_path, genome_with_ends(UNIT20, 6, copies=10), telomere_mode="denovo")
        assert (rep["TELOMERE CALL"], rep["TELOMERE UNIT"], rep["TERMINAL T2T"]) == ("denovo", canonical_unit(UNIT20), "3")
        assert (rep["DENOVO UNIT"], rep["DENOVO ENDS"], rep["DENOVO POLARITY"]) == (canonical_unit(UNIT20), "6 of 6", "1.00")

    def test_denovo_few_ends_lines(self, tmp_path):
        rep = self._report(tmp_path, genome_with_ends(UNIT20, 4, copies=10), telomere_mode="denovo")
        assert (rep["TELOMERE CALL"], rep["TELOMERE UNIT"], rep["TERMINAL T2T"]) == ("denovo_few_ends", "none", "0")
        assert (rep["DENOVO UNIT"], rep["DENOVO ENDS"], rep["DENOVO POLARITY"]) == (canonical_unit(UNIT20), "4 of 4", "1.00")

    def test_tsv_written_next_to_the_report(self, tmp_path):
        """The tract table is derived from --report: report.txt -> report.telomeres.tsv."""
        self._report(tmp_path, [scaffold("CCCTAA" * 10, "TTAGGG" * 10)], telomere_mode="motif")
        tsv = tmp_path / "report.telomeres.tsv"
        assert len(tsv.read_text().splitlines()) == 3

    def test_no_tsv_in_legacy_mode(self, tmp_path):
        """The legacy search records no tracts, so there is nothing to write."""
        self._report(tmp_path, [scaffold("CCCTAA" * 10, "TTAGGG" * 10)], telomere_mode="legacy")
        assert not (tmp_path / "report.telomeres.tsv").exists()

    def test_no_tsv_without_a_report(self, tmp_path):
        """Printing to stdout gives no name to derive the table from."""
        assess.run(input=_write_fasta(tmp_path / "g.fasta", [scaffold("CCCTAA" * 10, "TTAGGG" * 10)]), telomere_mode="motif")
        assert list(tmp_path.glob("*.tsv")) == []

    def test_unknown_mode(self, tmp_path):
        with pytest.raises(ValueError, match="telomere_mode"):
            self._report(tmp_path, [scaffold()], telomere_mode="fuzzy")


class TestAssessParserTelomereOptions:
    def test_defaults(self):
        args = _parse_with_main(["AAFTF", "assess", "-i", "g.fa"])
        assert args.telomere_mode == "motif"

    def test_custom(self):
        args = _parse_with_main(["AAFTF", "assess", "-i", "g.fa", "--telomere_mode", "auto"])
        assert args.telomere_mode == "auto"

    def test_tract_shape_options_are_not_cli_options(self):
        """The tract thresholds and the table name stay out of the CLI."""
        for flag in ("--telomere_terminal_tolerance", "--telomere_merge_gap", "--telomere_min_length", "--telomere_tsv"):
            with pytest.raises(SystemExit):
                _parse_with_main(["AAFTF", "assess", "-i", "g.fa", flag, "10"])

    def test_bad_mode_rejected(self):
        with pytest.raises(SystemExit):
            _parse_with_main(["AAFTF", "assess", "-i", "g.fa", "--telomere_mode", "fuzzy"])


# ---------------------------------------------------------------------------
# make_regex_revcomp  (regex-aware)
# ---------------------------------------------------------------------------


class TestRevcomp:
    """make_regex_revcomp handles regex bracket metacharacters in the monomer."""

    def test_simple_dna(self):
        assert make_regex_revcomp("ATCG") == "CGAT"

    def test_all_complement(self):
        assert make_regex_revcomp("AAAA") == "TTTT"
        assert make_regex_revcomp("CCCC") == "GGGG"

    def test_regex_monomer(self):
        # revcomp of "TAA[C]+" should be "[G]+TTA"
        rc = make_regex_revcomp("TAA[C]+")
        assert rc == "[G]+TTA"

    def test_symmetric(self):
        # make_regex_revcomp(make_regex_revcomp(seq)) should equal seq for plain DNA
        seq = "ATCGATCG"
        assert make_regex_revcomp(make_regex_revcomp(seq)) == seq


# ---------------------------------------------------------------------------
# find_telomere
# ---------------------------------------------------------------------------


class TestFindTelomereWindowClamp:
    """The legacy window is clamped to half the sequence, as in the motif and de novo searches."""

    MARKER = "GGGG"  # its reverse complement (CCCC) cannot match the poly-A filler either

    def _seen(self, n, pos, window=200):
        """Place the marker at ``pos`` in an otherwise inert contig and report which ends see it."""
        seq = "A" * pos + self.MARKER + "A" * (n - pos - len(self.MARKER))
        assert len(seq) == n
        return find_telomere(seq, self.MARKER, 1, window)

    @pytest.mark.parametrize("n", [50, 51, 399, 400, 401, 1000])
    def test_windows_match_the_shared_clamp(self, n):
        """Each end reads exactly min(window, n // 2) bp, and no base is read from both ends."""
        width = min(200, n // 2)
        for pos in range(n - len(self.MARKER) + 1):
            five, three = self._seen(n, pos)
            assert five == (pos + len(self.MARKER) <= width), f"n={n} pos={pos}: 5' window"
            assert three == (pos >= n - width), f"n={n} pos={pos}: 3' window"
            assert not (five and three), f"n={n} pos={pos}: counted at both ends"

    def test_odd_contig_under_two_windows_leaves_its_middle_base_unread(self):
        """A 399 bp contig reads 199 bp at each end; index 199 belongs to neither window."""
        assert self._seen(399, 195) == (True, False)  # ends at 199, inside the 5' window
        assert self._seen(399, 196) == (False, False)  # spans the unread middle base
        assert self._seen(399, 200) == (False, True)  # starts after it, inside the 3' window

    def test_sequence_shorter_than_two_bases_is_never_called(self):
        for seq in ("", "G"):
            assert find_telomere(seq, self.MARKER, 1) == (False, False)


class TestFindTelomere:
    MONOMER = "TAA[C]+"
    N = 2

    def _check(self, seq_str):
        return find_telomere(Seq(seq_str), self.MONOMER, self.N)

    def test_t2t_both_ends(self):
        fwd, rev = self._check(TELO_T2T)
        assert fwd is True
        assert rev is True

    def test_forward_only(self):
        fwd, rev = self._check(TELO_FWD_ONLY)
        assert fwd is True
        assert rev is False

    def test_reverse_only(self):
        fwd, rev = self._check(TELO_REV_ONLY)
        assert fwd is False
        assert rev is True

    def test_no_telomere(self):
        fwd, rev = self._check(TELO_NONE)
        assert fwd is False
        assert rev is False


# ---------------------------------------------------------------------------
# find_telomere with the real assess CLI default monomer
# ---------------------------------------------------------------------------


class TestFindTelomereDefaultMonomer:
    """Telomere calls with run()'s default monomer and repeat count."""

    MONOMER = inspect.signature(run).parameters["telomere_monomer"].default
    N = inspect.signature(run).parameters["telomere_n_repeat"].default
    FILLER = "GATTGCATGCAGTCAGTGCA" * 30  # 600 bp, no TAAC

    def test_default_repeat_count(self):
        assert self.N == 2

    def test_forward_telomere(self):
        seq = "TAACCC" * 4 + self.FILLER
        assert find_telomere(Seq(seq), self.MONOMER, self.N) == (True, False)

    def test_reverse_telomere(self):
        seq = str(Seq("TAACCC" * 4 + self.FILLER).reverse_complement())
        assert find_telomere(Seq(seq), self.MONOMER, self.N) == (False, True)

    def test_single_copy_not_called(self):
        seq = "TAACCC" + self.FILLER
        assert find_telomere(Seq(seq), self.MONOMER, self.N) == (False, False)

    def test_taac_with_one_c_not_called(self):
        seq = "TAAC" * 6 + self.FILLER
        rc = str(Seq(seq).reverse_complement())
        assert find_telomere(Seq(seq), self.MONOMER, self.N) == (False, False)
        assert find_telomere(Seq(rc), self.MONOMER, self.N) == (False, False)
