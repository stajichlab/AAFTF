======
assess
======

Computes standard genome assembly completeness/summary statistics -- the final QC report
describing what the pipeline produced. Pure BioPython; no external tools required.

Algorithm
=========

For each contig, tallies GC+S content, N-base count and N-gap count (runs of ``N`` characters,
counted via a regex), and soft-masked (lowercase) base count. From the sorted length distribution
it computes:

* **N50/L50** and **N90/L90** -- length (N) and count (L) of the contig at which cumulative
  assembly length (summed longest-to-shortest) first reaches 50%/90% of total assembly size.
* **MIN / MAX / MEDIAN / MEAN** contig length, **CONTIG COUNT**, **TOTAL LENGTH**, **GC%**.
* **N GAP COUNT** / **TOTAL N BASES** -- number of distinct N-runs and total N bases (assembly
  gaps).
* **BASES MASKED / PERCENT MASKED** -- soft-masked (lowercase) base count; reported only when the
  assembly has soft-masked bases.
* **Telomere detection** -- for each contig, scans the first and last ``--telomere_window`` bp
  (default 200, at most half the contig) for >= ``-n/--telomere_n_repeat`` (default 2) matches of the
  ``-t/--telomere_monomer`` repeat motif (default ``TAAC{3,5}``, the canonical fungal telomere
  repeat) or its reverse complement. Reports counts of **TELOMERE FWD**, **TELOMERE REV**, and
  **T2T SCAFFOLDS** (contigs with a telomere repeat found at *both* ends -- fully
  telomere-to-telomere assembled chromosomes/scaffolds). This is the ``legacy`` mode. These
  three lines are printed in every mode, including the default ``motif``.

Telomere modes
==============

``--telomere_mode`` selects a stricter or a more general search. The ``motif``, ``denovo`` and
``auto`` modes add lines to the report after the legacy lines. The legacy lines do not change,
whichever mode is selected.

``legacy``
    The count described above. A match anywhere in the end window counts, so an interstitial
    repeat counts as a telomere, and the forward and reverse patterns are pooled to reach
    ``-n``. One motif only. Each window is ``min(--telomere_window, contig // 2)`` bp, as in the
    other searches, so no base is read from both ends; on a contig no longer than two windows
    the two windows tile the whole sequence and the count cannot tell a terminal repeat from an
    internal one. Kept so the three counts stay comparable with older reports.

``motif`` (default)
    Searches a built-in list of motifs: ``TTAGGG``, ``TTAGG``, ``TTAGGGTCAACA``, ``TTAGGGG``,
    ``TTGGGG``, ``TCAGGG`` and ``TTA[G]+GGG``, each with its reverse complement, at both ends. A
    ``-t`` value other than the default replaces the list. A tract must start within 30 bp of the
    contig end, have >= ``-n`` copies and be >= 36 bp. Copies separated by up to 8 bp form one
    tract, so variant copies and 1-bp indels do not break it. These three tract thresholds are
    fixed: they are shared with the Fungi_BFD scripts this search is ported from, and a call is
    only comparable between assemblies when they do not change. When several motifs match at one end, the motif whose copies cover the most bp
    is reported: ``TTAGGGTCAACA`` is named, not the ``TTAGGG`` inside it. Scans 5000 bp at each
    end (more with a larger ``--telomere_window``).

``denovo``
    Uses no motif list. Each end of a contig >= 5000 bp is read from the edge inward (2000 bp).
    The longest tandem repeat with a period of 4-40 bp that starts within 50 bp of the edge and
    keeps >= 0.85 match to itself shifted by the period is taken (minimum 60 bp), with a
    fallback for repeats broken by indels. The unit is reported as the G-rich strand in its
    minimum rotation (``TTAGGG`` is shown as ``AGGGTT``); a unit with equal G+T and C+A counts
    has no G-rich strand and is reported as the minimum rotation of both strands
    (``TTAGGGTCAACA`` is shown as ``AACATTAGGGTC``, ``CT`` as ``AG``). A unit is a candidate when it is at >= 2
    ends and its rate at the ends is >= 5 times its rate in 300 random internal windows. This
    mode keeps contigs >= 8000 bp in memory.

``auto``
    Runs both. A motif tract gives the call ``motif``. Without one, the de novo unit gives the
    call.

**TELOMERE CALL** is one of:

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Call
     - Meaning
   * - ``motif``
     - At least one terminal tract of a listed motif.
   * - ``denovo``
     - A de novo unit of >= 4 bp at >= 5 ends, with >= 80% of them in one orientation. The top
       unit is the first candidate (most ends first) that passes this test; without one it is
       the candidate at the most ends.
   * - ``denovo_few_ends``
     - Only a de novo unit of >= 4 bp at < 5 ends. Weak evidence: the orientation of so few ends
       is not informative.
   * - ``denovo_nonpolar``
     - Only a de novo unit of >= 4 bp at >= 5 ends, < 80% of them in one orientation (or without
       a defined orientation). Not the pattern of a telomere.
   * - ``short_unit_polar``
     - Only a de novo unit of <= 3 bp, at >= 5 ends, >= 80% of them in one orientation.
       Unresolved: a microsatellite or a real repeat.
   * - ``short_unit_nonpolar``
     - Only a de novo unit of <= 3 bp, at >= 5 ends, < 80% of them in one orientation. Likely
       low-complexity sequence.
   * - ``short_unit_few_ends``
     - Only a de novo unit of <= 3 bp, at < 5 ends or without a defined orientation (for example
       ``AT``).
   * - ``strand_biased``
     - No unit, but >= 2 ends whose first 100 bp are >= 90% C+A or G+T (irregular repeats such as
       yeast TG\ :sub:`1-3`).
   * - ``none``
     - No terminal repeat found.

The added report lines:

* **TELOMERE MODE**, **TELOMERE CALL** -- the mode used and the call.
* **TELOMERE UNIT** (for a ``motif`` call: the listed motif found at the most ends),
  **TELOMERE ENDS** (``ends with a terminal tract`` of ``ends searched``; for a ``motif`` call a
  tract of any listed motif counts), **TELO POLARITY** (share of those ends in the majority orientation, read from the
  edge inward; a telomere gives about 1.00), **TERMINAL T2T** (contigs with a terminal tract at
  both ends). Only a ``motif`` or ``denovo`` call sets these. For the other calls they
  stay ``none`` / 0.
* **DENOVO UNIT**, **DENOVO ENDS**, **DENOVO POLARITY**, **STRAND BIASED** -- the top de novo
  unit (also for the ``denovo_few_ends``, ``denovo_nonpolar`` and ``short_unit_*`` calls and
  when a motif gave the call), its ends, its
  polarity and the number of strand-biased ends. Printed when the de novo search ran.

With ``-r/--report`` and any mode but ``legacy``, one row per contig end with a tract is also
written to ``<report without its extension>.telomeres.tsv``, next to the report: ``scaffold``, ``end``
(``5prime`` / ``3prime``), ``strand``, ``monomer``, ``repeat_count``, ``tract_length``, ``start``,
``end_coord`` (0-based, end exclusive), ``terminal``, ``distance_to_end`` and ``method``
(``motif``, ``denovo_periodic`` or ``denovo_kmer_runs``). ``strand`` is ``+`` when the monomer
reads 5'->3' on the forward strand of the contig; a telomere has ``-`` at the 5' end and ``+`` at
the 3' end. Palindromic units have ``.`` (no orientation). A name ending in ``.gz`` is written gzip-compressed.

.. note::

   The search rules and thresholds are the ones used for the Fungi_BFD genome set. The gate
   thresholds (3 bp, 5 ends, 0.80) are working values.

   ``motif`` is the default because ``legacy`` calls a telomere from a match anywhere in the end
   window: on synthetic telomere-free contigs its false-positive rate per end is 0.4% at the
   default 200 bp window and rises to 25% at 2000 bp, while ``motif`` stays at 0% at every window
   size, since a tract must still start within 30 bp of the contig end. Recall of each mode is
   not yet measured on a curated set. Because ``motif`` requires a tract of at least 36 bp, a
   terminal array of only 3-5 copies is reported by ``legacy`` but not by ``motif``; both numbers
   are in the report.

Output is printed to stdout and, if ``-r/--report`` is given, also written to that file. The
input may be gzipped. A missing input raises ``FileNotFoundError`` (exit code 2) and an assembly
with no sequence raises ``ValueError`` (exit code 1). No work directory is used;
``./assess.log`` is written only with ``-v``.

Cutoffs / defaults
===================

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default
     - Meaning
   * - ``-t/--telomere_monomer``
     - ``TAAC{3,5}``
     - Telomere repeat motif to search for (regex; default matches the fungal ``TTAGGG``-family
       repeat with 3-5 ``C``\ s per monomer)
   * - ``-n/--telomere_n_repeat``
     - 2
     - Minimum monomer matches at a contig end (``legacy``: anywhere in the window, both strands
       pooled; ``motif``: copies within one tract)
   * - ``--telomere_window``
     - 200 (bp)
     - Window scanned at each contig end for telomere repeats, capped at half the contig
       (``motif``: at least 5000 bp, ``denovo``: at least 2000 bp)
   * - ``--telomere_mode``
     - ``motif``
     - ``motif``, ``legacy``, ``denovo`` or ``auto`` (see "Telomere modes")

Invocation
==========

.. code-block:: text

    AAFTF assess -i FASTA [-r FILE] [-t TELOMERE_MONOMER] [-n TELOMERE_N_REPEAT]
                 [--telomere_window TELOMERE_WINDOW] [--telomere_mode {legacy,motif,denovo,auto}]
                 [-q] [-v]

``-i/--input`` (alias ``--infile``) is required.

Example
=======

.. code-block:: bash

    AAFTF assess -i genomes/STRAINX.final.fasta -r genomes/STRAINX.stats.txt

    # non-fungal telomere motif, wider search window
    AAFTF assess -i genomes/STRAINX.final.fasta -t 'TTAGGG' --telomere_window 500

    # motif list first, de novo unit otherwise; one row per contig end with a tract
    AAFTF assess -i genomes/STRAINX.final.fasta --telomere_mode auto \
        -r genomes/STRAINX.stats.txt

The tract table is written beside the report as ``genomes/STRAINX.stats.telomeres.tsv``.

Optional next step: :doc:`depth` for a per-contig read coverage report.
