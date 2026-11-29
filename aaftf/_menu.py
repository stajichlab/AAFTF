"""Consolidated argparse subcommand parser (menu) definitions for AAFTF.

Each ``<name>_menu(subparsers)`` function below builds and registers one
AAFTF subcommand's argparse parser via ``subparsers.add_parser(...)``, and
binds that subtool's ``run()`` function to it via ``parser_x.set_defaults(
func=<module>.run)``. This keeps all CLI surface/wiring in one place,
separate from each subcommand module's own ``run(**kwargs)`` execution logic.
``aaftf.main`` invokes the selected subtool via ``args.func(**vars(args))``.

``add_verbosity_args()`` adds the two arguments common to every subcommand
(``-q/--quiet``, ``-v/--verbose``). Call it last, passing the
subcommand's own "optional arguments" group (not the parser itself), so these
common flags render as the final entries in that group instead of appearing
in a separate leading section.
"""

import argparse as ap

import aaftf.assemble as assemble
import aaftf.assess as assess
import aaftf.covpurge as covpurge
import aaftf.database as database
import aaftf.dependency as dependency
import aaftf.depth as depth
import aaftf.fcs_gx_purge as fcs_gx_purge
import aaftf.fcs_screen as fcs_screen
import aaftf.filter as aaftf_filter
import aaftf.fix_tbl as fix_tbl
import aaftf.mito as mito
import aaftf.pipeline as pipeline
import aaftf.polish as polish
import aaftf.rmdup as rmdup
import aaftf.sort as aaftf_sort
import aaftf.taxpurge as taxpurge
import aaftf.telomere as telomere
import aaftf.trim as trim
import aaftf.vecscreen as vecscreen
from aaftf.utility import CustomHelpFormatter, SubcommandGroup

__all__ = [
    "register_subcommands",
    "database_menu",
    "add_verbosity_args",
    "trim_menu",
    "mito_menu",
    "filter_menu",
    "assemble_menu",
    "vecscreen_menu",
    "fcs_screen_menu",
    "fcs_gx_purge_menu",
    "taxpurge_menu",
    "covpurge_menu",
    "rmdup_menu",
    "polish_menu",
    "sort_menu",
    "assess_menu",
    "fix_tbl_menu",
    "depth_menu",
    "pipeline_short_menu",
    "pipeline_long_menu",
    "pipeline_hybrid_menu",
    "dependency_menu",
]


def register_subcommands(parser: ap.ArgumentParser) -> ap._SubParsersAction:
    """Add every AAFTF subcommand to ``parser``, listed in ``AAFTF --help`` under four group titles.

    Args:
        parser: The top-level ``AAFTF`` parser.

    Returns:
        The subparsers action holding all the subcommands.
    """
    subparsers = parser.add_subparsers(dest="command", metavar="<command>", help=ap.SUPPRESS, prog=parser.prog)
    groups = [
        ("Setup (dependencies and databases)", [dependency_menu, database_menu]),
        (
            "Steps",
            [trim_menu, mito_menu, filter_menu, assemble_menu, vecscreen_menu, taxpurge_menu, covpurge_menu, fcs_screen_menu, rmdup_menu, polish_menu, sort_menu, assess_menu, depth_menu],
        ),
        ("Pipeline", [pipeline_short_menu, pipeline_long_menu, pipeline_hybrid_menu]),
        ("Utilities", [fcs_gx_purge_menu, fix_tbl_menu]),
    ]
    for title, menus in groups:
        first = len(subparsers._choices_actions)
        for menu in menus:
            menu(subparsers)
        # argparse lists every subcommand in one block; show this group's entries under its own title instead
        parser.add_argument_group(title)._group_actions.append(SubcommandGroup(subparsers._choices_actions[first:]))
    return subparsers


def add_verbosity_args(target: ap._ActionsContainer) -> ap._ActionsContainer:
    """Add the -q/--quiet and -v/--verbose arguments that every AAFTF subcommand has.

    ``target`` is normally a subcommand's "optional arguments" group (from
    ``parser.add_argument_group("optional arguments")``). Call this only
    after all of that subcommand's own optional arguments have been added,
    so ``-q/--quiet`` and ``-v/--verbose`` render as the final
    entries of that group.

    Args:
        target: The argument group (or parser) to add the arguments to.

    Returns:
        ``target``, for chaining.
    """
    target.add_argument("-q", "--quiet", action="store_true", dest="quiet", help="Only show warnings and errors")
    target.add_argument("-v", "--verbose", action="store_true", dest="debug", help="Show debug messages and tool stderr, and keep temporary working directories")
    return target


def database_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the database subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``database`` subcommand parser.
    """
    parser_database = subparsers.add_parser(
        "database",
        formatter_class=CustomHelpFormatter,
        description=(
            "List AAFTF reference databases (with no arguments), or download the named ones into the database folder ($AAFTF_DB, else ~/.cache/aaftf). Name databases by abbreviation or file name, or use a group: 'required', 'optional', 'taxpurge' (taxpurge's default sourmash databases) or 'all'. A sourmash database is downloaded with its lineage CSV."
        ),
        help="List or download AAFTF reference databases",
    )
    parser_database.add_argument(
        "databases",
        nargs="*",
        metavar="DATABASE",
        help="Databases to download, by abbreviation (e.g. contamdb, gtdb-reps-lite) or file name (e.g. contamdb.fa), or a group (required, optional, taxpurge, all). Omit to list the databases and where they are stored.",
    )
    optional = parser_database.add_argument_group("optional arguments")
    optional.add_argument(
        "--force",
        action="store_true",
        help="Re-download files even if they already exist",
    )
    optional.add_argument(
        "--no-build",
        dest="no_build",
        action="store_true",
        help="For sourmash databases without a published RocksDB index (gbk-fungi, gbk-fungi-lite, human-hg38), download the sketch file only instead of building the index from it (and removing it). The index needs much less memory in taxpurge.",
    )
    add_verbosity_args(optional)
    parser_database.set_defaults(func=database.run)
    return parser_database


def trim_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the trim subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``trim`` subcommand parser.
    """
    parser_trim = subparsers.add_parser(
        "trim",
        formatter_class=CustomHelpFormatter,
        description="This command trims reads in FASTQ format to remove low quality reads and trim adaptor sequences",
        help="Trim FASTQ input reads",
    )

    required = parser_trim.add_argument_group("required arguments")
    optional = parser_trim.add_argument_group("optional arguments")

    required.add_argument(
        "-1",
        "--read1",
        type=str,
        metavar="FASTQ",
        required=True,
        help="Read 1 (forward) FASTQ, or single-end FASTQ",
    )

    optional.add_argument("-2", "--read2", type=str, metavar="FASTQ", help="Read 2 (reverse) FASTQ for paired-end data")

    optional.add_argument("-o", "--out", type=str, dest="basename", help="Output file prefix; default: read 1's file name up to its first '_' (or first '.' if it has none)", metavar="PREFIX")

    optional.add_argument("-ml", "--minlen", type=int, metavar="BP", default=75, help="Minimum read length to keep after trimming")

    optional.add_argument(
        "-aq",
        "--avgqual",
        type=int,
        metavar="INT",
        default=10,
        help="Average Quality of reads must be > than this",
    )

    optional.add_argument(
        "--cutfront",
        action="store_true",
        help="Run fastp 5' trimming based on quality. WARNING: this operation will interfere deduplication for SE data",
    )

    optional.add_argument(
        "--cuttail",
        action="store_true",
        help="Run fastp 3' trimming based on quality. WARNING: this operation will interfere deduplication for SE data",
    )

    optional.add_argument(
        "--cutright",
        action="store_true",
        help="Run fastp move a sliding window from front to tail, if meet one window with mean quality < threshold. \nWARNING: this operation will interfere deduplication for SE data",
    )

    optional.add_argument("--method", default="bbduk", choices=["bbduk", "trimmomatic", "fastp"], help="Trimming method", type=str)

    optional.add_argument("-c", "--cpus", type=int, metavar="INT", default=1, help="Number of CPUs/threads to use")
    optional.add_argument("-m", "--memory", type=int, dest="memory", default=8, help="Max memory in GB", metavar="GB")
    add_verbosity_args(optional)

    trimmomatic_group = parser_trim.add_argument_group(title="Trimmomatic options")

    trimmomatic_group.add_argument("--trimmomatic_adaptors", type=str, default="TruSeq3-PE.fa", help="Trimmomatic adaptor file")

    trimmomatic_group.add_argument("--trimmomatic_clip", type=str, default="2:30:10", help="Trimmomatic ILLUMINACLIP argument")

    trimmomatic_group.add_argument("--trimmomatic_leadingwindow", type=int, default=3, help="Trimmomatic window processing arguments")

    trimmomatic_group.add_argument("--trimmomatic_trailingwindow", type=int, default=3, help="Trimmomatic window processing arguments")

    trimmomatic_group.add_argument(
        "--trimmomatic_slidingwindow",
        type=str,
        default="4:15",
        help="Trimmomatic window processing arguments",
    )

    trimmomatic_group.add_argument("--trimmomatic_quality", default="phred33", help="Trimmomatic quality encoding -phred33 or phred64")

    fastp_group = parser_trim.add_argument_group(title="Fastp options")

    fastp_group.add_argument(
        "--dedup",
        action="store_true",
        help="Run fastp deuplication of fastq reads (default uses ~4gb mem)",
    )

    fastp_group.add_argument("--merge", action="store_true", help="Merge paired end reads")

    parser_trim.set_defaults(func=trim.run)
    return parser_trim


def mito_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the mito subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``mito`` subcommand parser.
    """
    parser_mito = subparsers.add_parser(
        "mito",
        description="De novo assembly of mitochondrial genome using NOVOplasty, takes PE Illumina adapter trimmed data.",
        help="(Optional) De novo assembly of mitochondrial genome",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_mito.add_argument_group("required arguments")
    optional = parser_mito.add_argument_group("optional arguments")

    required.add_argument("-1", "--read1", metavar="FASTQ", type=str, required=True, help="Read 1 (forward) FASTQ; mito needs paired-end reads")

    required.add_argument("-2", "--read2", metavar="FASTQ", type=str, required=True, help="Read 2 (reverse) FASTQ for paired-end data")

    optional.add_argument(
        "-s",
        "--seed",
        type=str,
        metavar="FASTA",
        help="Seed for NOVOPlasty: a mitochondrial sequence (e.g. a gene, or a related species' mitochondrial genome) the assembly is extended from. Default: the bundled Aspergillus nidulans cob fragment",
    )

    optional.add_argument("-o", "--out", type=str, default="mito.fasta", help="Output mitochondrial genome FASTA", metavar="FASTA")

    optional.add_argument("-w", "--workdir", "--tmpdir", type=str, dest="workdir", help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument("--minlen", default=10000, type=int, help="Minimum expected genome size", metavar="BP")

    optional.add_argument("--maxlen", default=100000, type=int, help="Maximum expected genome size", metavar="BP")

    optional.add_argument(
        "--subsample",
        type=int,
        metavar="PAIRS",
        default=1_500_000,
        help="Randomly keep only this many read pairs (same pairs on every run) before assembling, since mitochondrial coverage is usually far higher than needed; 0 uses all reads",
    )

    optional.add_argument("-m", "--memory", type=int, dest="memory", default=8, help="Max memory in GB", metavar="GB")

    add_verbosity_args(optional)

    parser_mito.set_defaults(func=mito.run)
    return parser_mito


def filter_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the filter subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``filter`` subcommand parser.
    """
    parser_filter = subparsers.add_parser(
        "filter",
        description="Filter reads which match contaminant databases such as phiX",
        help="Filter contaminanting reads",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_filter.add_argument_group("required arguments")
    optional = parser_filter.add_argument_group("optional arguments")

    required.add_argument("-1", "--read1", metavar="FASTQ", type=str, required=True, help="Read 1 (forward) FASTQ, or single-end FASTQ")

    optional.add_argument("-2", "--read2", metavar="FASTQ", type=str, help="Read 2 (reverse) FASTQ for paired-end data")

    optional.add_argument("-o", "--out", dest="basename", type=str, help="Output file prefix; default: read 1's file name up to its first '_' (or first '.' if it has none)", metavar="PREFIX")

    optional.add_argument("-w", "--workdir", "--tmpdir", type=str, dest="workdir", help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument("--aligner", default="bbduk", choices=["bbduk", "bowtie2", "bwa", "minimap2"], help="Aligner for mapping reads to the contaminant sequences", type=str)

    optional.add_argument("-a", "--screen_accessions", type=str, nargs="*", help="GenBank accession(s) whose sequences are screened out of the reads", metavar="ACCESSION")

    optional.add_argument("-u", "--screen_urls", type=str, nargs="*", help="URL(s) of FASTA files whose sequences are screened out of the reads", metavar="URL")

    optional.add_argument("-s", "--screen_local", type=str, nargs="+", help="Local FASTA file(s) to use contamination screen")

    optional.add_argument("-c", "--cpus", type=int, metavar="INT", default=1, help="Number of CPUs/threads to use")

    optional.add_argument("-m", "--memory", type=int, dest="memory", default=8, help="Max memory in GB", metavar="GB")

    add_verbosity_args(optional)

    parser_filter.set_defaults(func=aaftf_filter.run)
    return parser_filter


def assemble_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the assemble subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``assemble`` subcommand parser.
    """
    parser_asm = subparsers.add_parser(
        "assemble",
        description="Run assembler on cleaned reads: Illumina reads (spades, megahit), Illumina plus optional long reads (unicycler) or long reads only (flye)",
        help="Assemble reads",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_asm.add_argument_group("required arguments")

    required.add_argument("-o", "--out", type=str, required=True, help="Output assembly FASTA", metavar="FASTA")  # think about sensible replacement in future

    required.add_argument("--method", type=str, choices=["spades", "megahit", "unicycler", "flye"], required=True, help="Assembly method: spades or megahit (Illumina reads), unicycler (Illumina plus optional long reads) or flye (long reads)")

    shortread_group = parser_asm.add_argument_group(title="short-read (Illumina) arguments: spades, megahit, unicycler")

    shortread_group.add_argument("-1", "--read1", metavar="FASTQ", type=str, help="Read 1 (forward) FASTQ, or single-end FASTQ; required for spades, megahit and unicycler")

    shortread_group.add_argument("-2", "--read2", metavar="FASTQ", type=str, help="Read 2 (reverse) FASTQ for paired-end data")

    shortread_group.add_argument("--merged", type=str, dest="merged", help="Merged reads from flash or fastp or just single end reads")

    longread_group = parser_asm.add_argument_group(title="long-read (ONT/PacBio) arguments: flye, unicycler (hybrid)")

    longread_group.add_argument("-lr", "--longreads", type=str, help="Long-read FASTQ (PacBio or ONT); required for flye, optional for unicycler", metavar="FASTQ")

    longread_group.add_argument("--longread_type", choices=list(assemble.FLYE_READ_TYPES), default="nano-hq", help="Long-read type for flye")

    longread_group.add_argument("--genome_size", type=str, help="Estimated genome size for flye, e.g. 40m; default: estimated by flye", metavar="SIZE")

    optional = parser_asm.add_argument_group("optional arguments")

    optional.add_argument("-w", "--workdir", type=str, dest="workdir", help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument("--tmpdir", type=str, help="Temporary directory for the assembler", metavar="DIR")

    optional.add_argument("--assembler_args", action="append", help="Extra argument passed to the assembler (repeat for several)", metavar="ARG", type=str)

    optional.add_argument("-c", "--cpus", type=int, metavar="INT", default=1, help="Number of CPUs/threads to use")

    optional.add_argument("-m", "--memory", type=int, dest="memory", default=32, help="Max memory in GB for the assembler", metavar="GB")

    add_verbosity_args(optional)

    spades_group = parser_asm.add_argument_group(title="SPAdes options")

    spades_group.add_argument(
        "--no-careful",
        action="store_false",
        default=True,
        dest="careful",
        help="Disable --careful mode in spades (default: --careful is on)",
    )

    spades_group.add_argument(
        "--no-isolate",
        action="store_false",
        default=True,
        dest="isolate",
        help="Disable --isolate mode in spades (default: --isolate is on)",
    )

    parser_asm.set_defaults(func=assemble.run)
    return parser_asm


def vecscreen_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the vecscreen subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``vecscreen`` subcommand parser.
    """
    parser_vecscreen = subparsers.add_parser(
        "vecscreen",
        description="Trim/split adaptor sequence out of contigs (BLASTN with NCBI's VecScreen settings against the contamdb database: NCBI's adaptors for eukaryote assemblies + BBTools adapters + PhiX + lambda, acted on with NCBI FCS-adaptor's rules)",
        help="BLASTN adaptor/vector screening of contigs",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_vecscreen.add_argument_group("required arguments")
    optional = parser_vecscreen.add_argument_group("optional arguments")

    required.add_argument("-i", "--input", "--infile", type=str, required=True, dest="infile", help="Input genome assembly FASTA", metavar="FASTA")

    required.add_argument("-o", "--outfile", type=str, required=True, help="Output vector-screened assembly FASTA", metavar="FASTA")

    optional.add_argument("-w", "--workdir", "--tmpdir", type=str, dest="workdir", help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument("-c", "--cpus", type=int, metavar="INT", default=1, help="Number of CPUs/threads to use")

    add_verbosity_args(optional)

    parser_vecscreen.set_defaults(func=vecscreen.run)
    return parser_vecscreen


def fcs_screen_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the fcs_screen subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``fcs_screen`` subcommand parser.
    """
    parser_fcs_screen = subparsers.add_parser(
        "fcs_screen",
        description="Screen with NCBI fcs tool contigs for vector and common contaminantion",
        help="(Optional) NCBI Foreign Contaminant Screening for Vector sequences in contigs",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_fcs_screen.add_argument_group("required arguments")
    optional = parser_fcs_screen.add_argument_group("optional arguments")

    required.add_argument("-i", "--input", "--infile", type=str, required=True, dest="infile", help="Input genome assembly FASTA", metavar="FASTA")

    required.add_argument("-o", "--outfile", type=str, required=True, help="Output adaptor-screened assembly FASTA", metavar="FASTA")

    optional.add_argument("-w", "--workdir", "--tmpdir", type=str, dest="workdir", help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument("--image", type=str, help="Container file (or will download and look in the database folder)")

    optional.add_argument(
        "--container_engine",
        type=str,
        default="singularity",
        choices=["singularity", "docker"],
        help="Container engine used to run fcs-adaptor",
    )

    optional.add_argument("--prok", action="store_true", help="Run in Prokaryote matching mode")

    optional.add_argument("--fcs_script", type=str, help="location of the run_fcsadaptor.sh script (or will download automatically)")

    add_verbosity_args(optional)

    parser_fcs_screen.set_defaults(func=fcs_screen.run)
    return parser_fcs_screen


def fcs_gx_purge_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the fcs_gx_purge subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``fcs_gx_purge`` subcommand parser.
    """
    parser_fcsgx = subparsers.add_parser(
        "fcs_gx_purge",
        description="Remove contaminant contigs from one or more assemblies with NCBI FCS-GX, on a large-memory node: the job needs about as much free memory as the database (~470 GB for the full gxdb) and stops early when there is not enough. A database on /dev/shm, or on storage that passes a quick random-read test, is used in place; otherwise it is copied once to a per-job folder in $TMPDIR (--copy_to), shared by all the assemblies and removed afterwards. Writes <input prefix>.fcsgx_cleaned.fasta for each input. To run several rounds with different -t/--taxid, copy the database to fast storage yourself first (e.g. /dev/shm or $TMPDIR) and pass that copy with -d: a database AAFTF copies is removed when each run ends, so every round would copy it again.",
        help="Purge contaminant contigs from assemblies with NCBI FCS-GX (needs RAM for the ~470 GB database)",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_fcsgx.add_argument_group("required arguments")
    optional = parser_fcsgx.add_argument_group("optional arguments")

    required.add_argument("-i", "--input", type=str, nargs="+", required=True, help="Input genome assembly FASTA files", metavar="FASTA")

    required.add_argument("-d", "--db", type=str, required=True, help="FCS-GX database: its path prefix (e.g. /path/gxdb/all for /path/gxdb/all.gxi, all.gxs, all.taxa.tsv, ...), or the folder holding it. All files sharing the prefix are used, and copied together when the database is copied", metavar="DB")

    required.add_argument("-t", "--taxid", type=int, required=True, help="NCBI taxonomy ID of the organism (or a parent taxon, e.g. 4890 for Ascomycota); FCS-GX judges contamination against it, so a wrong ID can drop real contigs", metavar="INT")

    optional.add_argument("-o", "--outdir", type=str, help="Directory for the cleaned assemblies and FCS-GX reports; default: next to each input", metavar="DIR")

    optional.add_argument("-w", "--workdir", "--tmpdir", type=str, dest="workdir", help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument("-c", "--cpus", type=int, metavar="INT", help="Number of CPUs/threads for run_gx.py (GX_NUM_CORES); default: all CPUs allocated to the job")

    optional.add_argument("--copy_to", type=str, help="Fast node-local folder for the per-job database copy, made only when the database is not on /dev/shm and fails a random-read speed test; default: $TMPDIR (the job's own folder under SLURM), or /scratch when it is not set", metavar="DIR")

    add_verbosity_args(optional)

    parser_fcsgx.set_defaults(func=fcs_gx_purge.run)
    return parser_fcsgx


def taxpurge_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the taxpurge subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``taxpurge`` subcommand parser.
    """
    parser_tax = subparsers.add_parser(
        "taxpurge",
        description="Remove contigs that sourmash classifies outside the given phyla; unclassified contigs are kept. Contigs are searched against sourmash databases with the branchwater plugin's fastmultigather and classified with sourmash tax genome.",
        help="Purge contigs by sourmash taxonomy",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_tax.add_argument_group("required arguments")
    optional = parser_tax.add_argument_group("optional arguments")

    required.add_argument("-i", "--input", type=str, required=True, help="Input genome assembly FASTA", metavar="FASTA")

    required.add_argument("-o", "--outfile", type=str, required=True, help="Output taxonomy-purged assembly FASTA", metavar="FASTA")

    required.add_argument("-p", "--phylum", required=True, nargs="+", help="Phylum or phyla whose contigs are kept, e.g. Ascomycota", metavar="PHYLUM", type=str)

    optional.add_argument("-w", "--workdir", "--tmpdir", type=str, dest="workdir", help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument(
        "--sourdb",
        type=str,
        nargs="+",
        help="sourmash databases to search (all k=31), installed with 'AAFTF database': gbk-fungi (GenBank fungi, scaled=1000, 5.3 GB) or gbk-fungi-lite (scaled=10000, 170 MB); gtdb-reps (GTDB rs226 representatives: bacteria and archaea, scaled=1000, 3.9 GB) or gtdb-reps-lite (scaled=10000, 447 MB); human-hg38 (55 MB). The lite databases are smaller and use less memory but only classify contigs of ~20 kb or more. Paths of sourmash sketch collections or RocksDB indexes also work (give their lineages with --taxonomy_csv). Default: gbk-fungi-lite gtdb-reps-lite human-hg38",
        metavar="DB",
    )

    optional.add_argument("--taxonomy_csv", type=str, nargs="+", help="Lineage CSV files for databases given as paths with --sourdb", metavar="CSV")

    optional.add_argument("-k", "--kmer", default="31", help="k-mer size of the contig sketches; must be one the databases contain (31 for the installed databases)")

    optional.add_argument("--min_hashes", type=int, default=2, help="Minimum number of sketch hashes a contig must share with a database genome to match it: about this many x 1 kb (scaled=1000 databases) or x 10 kb (lite databases) of matching sequence; contigs with less stay unclassified (and kept)", metavar="INT")

    optional.add_argument("-c", "--cpus", type=int, metavar="INT", default=1, help="Number of CPUs/threads to use")

    optional.add_argument("--just-show-taxonomy", dest="taxonomy", action="store_true", help="Show taxonomy information and exit")

    add_verbosity_args(optional)

    parser_tax.set_defaults(func=taxpurge.run)
    return parser_tax


def covpurge_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the covpurge subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``covpurge`` subcommand parser.
    """
    parser_cov = subparsers.add_parser(
        "covpurge",
        description="Map Illumina reads to the assembly with bwa and remove contigs whose coverage is low compared to the N50 contigs' average coverage",
        help="Purge contigs with low read coverage",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_cov.add_argument_group("required arguments")
    optional = parser_cov.add_argument_group("optional arguments")

    required.add_argument("-i", "--input", type=str, required=True, help="Input genome assembly FASTA", metavar="FASTA")

    required.add_argument("-o", "--outfile", type=str, required=True, help="Output coverage-purged assembly FASTA", metavar="FASTA")

    required.add_argument("-1", "--read1", type=str, required=True, help="Read 1 (forward) FASTQ, or single-end FASTQ", metavar="FASTQ")

    optional.add_argument("-2", "--read2", metavar="FASTQ", type=str, help="Read 2 (reverse) FASTQ for paired-end data")

    optional.add_argument("-w", "--workdir", "--tmpdir", type=str, dest="workdir", help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument("-mc", "--mincovpct", default=5, type=int, help="Remove contigs whose coverage is below this percent of the N50 contigs' average coverage", metavar="PCT")

    optional.add_argument("-c", "--cpus", type=int, metavar="INT", default=1, help="Number of CPUs/threads to use")

    add_verbosity_args(optional)

    parser_cov.set_defaults(func=covpurge.run)
    return parser_cov


def rmdup_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the rmdup subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``rmdup`` subcommand parser.
    """
    parser_rmdup = subparsers.add_parser(
        "rmdup",
        description="Remove duplicate contigs",
        help="Remove duplicate contigs",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_rmdup.add_argument_group("required arguments")
    optional = parser_rmdup.add_argument_group("optional arguments")

    required.add_argument("-i", "--input", type=str, required=True, help="Input genome assembly FASTA", metavar="FASTA")

    required.add_argument("-o", "--out", type=str, required=True, help="Output assembly FASTA with duplicate contigs removed", metavar="FASTA")

    optional.add_argument("-w", "--workdir", "--tmpdir", type=str, dest="workdir", help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument("-pid", "--percent_id", type=int, dest="percent_id", default=95, help="Minimum percent identity for a contig to count as a duplicate", metavar="PCT")

    optional.add_argument("-pcov", "--percent_cov", type=int, dest="percent_cov", default=95, help="Coverage of contig used to decide if it is redundant", metavar="PCT")

    optional.add_argument("-ml", "--minlen", type=int, default=500, help="Minimum contig length to keep", metavar="BP")

    optional.add_argument(
        "--exhaustive",
        action="store_true",
        help="Compute overlaps for every contig, otherwise only process contigs for L75 and below",
    )

    optional.add_argument("-c", "--cpus", type=int, metavar="INT", default=1, help="Number of CPUs/threads to use")

    add_verbosity_args(optional)

    parser_rmdup.set_defaults(func=rmdup.run)
    return parser_rmdup


def polish_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the polish subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``polish`` subcommand parser.
    """
    parser_polish = subparsers.add_parser(
        "polish",
        description="Polish contig sequences with Polypolish, pypolca, POLCA (polca.sh), NextPolish2 or Racon. Recommended for assemblies with long reads (or hybrid data); polishing a short-read-only assembly with the same short reads rarely helps and can introduce errors, so it is not part of AAFTF pipeline_short (pipeline_long and pipeline_hybrid run it).",
        help="(Optional) Polish contig sequences with short and/or long reads",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_polish.add_argument_group("required arguments")

    required.add_argument("-i", "--infile", "--input", type=str, dest="infile", required=True, help="Input genome assembly FASTA", metavar="FASTA")

    shortread_group = parser_polish.add_argument_group(title="polypolish / pypolca / polca / NextPolish2 required arguments")

    shortread_group.add_argument("-1", "--read1", metavar="FASTQ", type=str, help="Read 1 (forward) FASTQ, or single-end FASTQ; required for short-read polishing methods")

    shortread_group.add_argument("-2", "--read2", metavar="FASTQ", type=str, help="Read 2 (reverse) FASTQ for paired-end data; required for polypolish")

    longread_group = parser_polish.add_argument_group(title="NextPolish2 / Racon required arguments")

    longread_group.add_argument("-lr", "--longreads", type=str, help="Long-read FASTQ (PacBio or ONT); required for NextPolish2 (HiFi) and Racon", metavar="FASTQ")

    optional = parser_polish.add_argument_group("optional arguments")

    optional.add_argument("-o", "--out", "--outfile", type=str, dest="outfile", help="Output polished assembly FASTA", metavar="FASTA")

    optional.add_argument("-w", "--workdir", "--tmpdir", type=str, dest="workdir", help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument("--method", type=str, choices=["polypolish", "pypolca", "polca", "nextpolish2", "racon"], default="polypolish", help="Polishing method")

    optional.add_argument("-c", "--cpus", type=int, metavar="INT", default=1, help="Number of CPUs/threads to use")

    add_verbosity_args(optional)

    pypolca_group = parser_polish.add_argument_group(title="pypolca / polca options")

    pypolca_group.add_argument("-m", "--memory", type=int, default=16, dest="memory", help="Max memory in GB", metavar="GB")

    parser_polish.set_defaults(func=polish.run)
    return parser_polish


def sort_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the sort subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``sort`` subcommand parser.
    """
    parser_sort = subparsers.add_parser(
        "sort",
        description="Sort contigs by length and rename FASTA headers",
        help="Sort contigs by length and rename FASTA headers",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_sort.add_argument_group("required arguments")
    optional = parser_sort.add_argument_group("optional arguments")

    required.add_argument("-i", "--input", "--infile", type=str, required=True, dest="input", help="Input genome assembly FASTA", metavar="FASTA")

    required.add_argument("-o", "--out", "--output", type=str, required=True, dest="out", help="Output sorted and renamed assembly FASTA", metavar="FASTA")

    optional.add_argument("-ml", "--minlen", type=int, default=0, help="Minimum contig length to keep", metavar="BP")

    optional.add_argument("-n", "--name", "--basename", type=str, default="scaffold", dest="name", help="Basename to rename FASTA headers")

    add_verbosity_args(optional)

    parser_sort.set_defaults(func=aaftf_sort.run)
    return parser_sort


def assess_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the assess subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``assess`` subcommand parser.
    """
    parser_assess = subparsers.add_parser(
        "assess",
        description="Assess completeness of genome assembly",
        help="Assess completeness of genome assembly",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_assess.add_argument_group("required arguments")
    optional = parser_assess.add_argument_group("optional arguments")

    required.add_argument("-i", "--input", "--infile", type=str, required=True, help="Input genome assembly FASTA", metavar="FASTA")

    optional.add_argument("-r", "--report", type=str, help="Write the report to this file (default: print to stdout)", metavar="FILE")

    optional.add_argument("-t", "--telomere_monomer", type=str, help="Telomere monomer pattern to search for. With --telomere_mode motif or auto, a pattern other than the default replaces the built-in motif list.", default=telomere.LEGACY_MONOMER)

    optional.add_argument("-n", "--telomere_n_repeat", type=int, default=2, help="Telomere minimum number of monomer repeats.")

    optional.add_argument(
        "--telomere_window",
        type=int,
        default=200,
        help="Number of bp to scan at each end for telomere repeats. The motif, denovo and auto modes scan at least 5000 bp (motifs) and 2000 bp (de novo).",
    )

    optional.add_argument(
        "--telomere_mode",
        choices=telomere.MODES,
        default="legacy",
        help="Telomere search. legacy: count -t matches in the end window. motif: built-in motif list (or -t when it is given), "
        "tracts must reach the contig end. denovo: find the terminal tandem repeat unit without a motif list. "
        "auto: motif, then denovo. motif, denovo and auto add lines to the report after the legacy ones.",
    )

    optional.add_argument(
        "--telomere_terminal_tolerance",
        type=int,
        default=telomere.TERMINAL_TOLERANCE,
        help="Motif search: a tract must start within this many bp of the contig end.",
        metavar="BP",
    )

    optional.add_argument(
        "--telomere_merge_gap",
        type=int,
        default=telomere.MERGE_GAP,
        help="Motif search: merge monomer copies separated by up to this many bp into one tract (0: adjacent copies only).",
        metavar="BP",
    )

    optional.add_argument("--telomere_min_length", type=int, default=telomere.MIN_TRACT_LENGTH, help="Motif search: minimum tract length.", metavar="BP")

    optional.add_argument(
        "--telomere_tsv",
        type=str,
        help="Write one row per contig end with a telomere tract to this file (gzip when it ends in .gz); needs --telomere_mode motif, denovo or auto.",
        metavar="FILE",
    )

    add_verbosity_args(optional)

    parser_assess.set_defaults(func=assess.run)
    return parser_assess


def fix_tbl_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the fix_tbl subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``fix_tbl`` subcommand parser.
    """
    parser_fix = subparsers.add_parser(
        "fix_tbl",
        description="Fix NCBI tbl file from a trim report from NCBI-FCS",
        help="Fix the TBL file offsets from trimming",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_fix.add_argument_group("required arguments")
    optional = parser_fix.add_argument_group("optional arguments")

    required.add_argument("-t", "--table", "--infile", type=str, required=True, help="Annotation table in NCBI .tbl format")

    required.add_argument("-r", "--report", type=str, required=True, help="NCBI FCS action report (tab-separated: accession, length, action, range(s), ...)", metavar="FILE")

    required.add_argument("-o", "--output", type=str, required=True, help="Write fixed TBL file")

    add_verbosity_args(optional)

    parser_fix.set_defaults(func=fix_tbl.run)
    return parser_fix


def depth_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the depth subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``depth`` subcommand parser.
    """
    parser_depth = subparsers.add_parser(
        "depth",
        description=("Calculate depth of coverage by mapping Illumina and/or long reads to a genome assembly with minimap2 (or bwa), then running mosdepth to compute per-contig depth statistics.  Contigs with mean depth > assembly_mean + 3*SD are flagged as possible contaminants or organellar sequences."),
        help="(Optional) Calculate read depth of coverage for genome assembly",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_depth.add_argument_group("required arguments")
    optional = parser_depth.add_argument_group("optional arguments")

    required.add_argument("-i", "--input", "--infile", type=str, required=True, dest="input", help="Input genome assembly FASTA", metavar="FASTA")

    optional.add_argument(
        "-1",
        "--read1",
        metavar="FASTQ",
        type=str,
        help="Read 1 (forward) FASTQ, or single-end FASTQ (Illumina); give -1 and/or -lr/--longreads",
    )

    optional.add_argument(
        "-2",
        "--read2",
        metavar="FASTQ",
        type=str,
        help="Read 2 (reverse) FASTQ for paired-end data (Illumina)",
    )

    optional.add_argument("-lr", "--longreads", type=str, help="Long-read FASTQ (PacBio or ONT)", metavar="FASTQ")

    optional.add_argument("-o", "--out", "--report", type=str, default="coverage_stats.txt", dest="out", help="Output coverage report", metavar="FILE")

    optional.add_argument("-w", "--workdir", "--tmpdir", type=str, dest="workdir", help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument("--aligner", default="minimap2", choices=["minimap2", "bwa"], help="Aligner for mapping Illumina reads", type=str)

    optional.add_argument(
        "--min_contig_len",
        type=int,
        default=500,
        metavar="BP",
        help="Minimum contig length to include in depth outlier analysis",
    )

    optional.add_argument(
        "--plot-format",
        choices=["pdf", "svg", "png"],
        default="pdf",
        dest="plot_format",
        help="Output format for coverage plots (requires matplotlib)",
    )

    optional.add_argument(
        "--no-plot",
        action="store_true",
        dest="no_plot",
        help="Disable coverage plot generation",
    )

    optional.add_argument("--tagged", type=str, help="Also write the assembly here, with [location=mitochondrion] added to the header of each contig flagged MITO (no contig is removed)", metavar="FASTA")

    optional.add_argument("--mito_fold", type=float, default=5.0, metavar="X", help="MITO flag: minimum depth as a multiple of the nuclear baseline (median depth of contigs >= N50)")

    optional.add_argument("--mito_gc_drop", type=float, default=10.0, metavar="PCT", help="MITO flag: minimum GC drop below the assembly's GC, in percentage points")

    optional.add_argument("--mito_min_len", type=int, default=1000, metavar="BP", help="MITO flag: minimum contig length")

    optional.add_argument("-c", "--cpus", type=int, metavar="INT", default=1, help="Number of CPUs/threads to use")

    add_verbosity_args(optional)

    longread_group = parser_depth.add_argument_group(title="long-read options")

    longread_group.add_argument(
        "--longread_preset",
        choices=["map-ont", "map-pb", "map-hifi"],
        dest="longread_preset",
        help="minimap2 preset for long reads; required with -lr/--longreads",
    )

    parser_depth.set_defaults(func=depth.run)
    return parser_depth


def pipeline_short_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the pipeline_short subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``pipeline_short`` subcommand parser.
    """
    parser_pipeline = subparsers.add_parser(
        "pipeline_short",
        description="Run the AAFTF short-read (Illumina) pipeline: trim, filter, assemble, vecscreen, taxpurge (only with -p/--phylum), covpurge, rmdup, sort and assess. Each step uses its own defaults (see AAFTF <step> -h); only the options below override them.",
        help="Run the AAFTF pipeline on Illumina reads",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_pipeline.add_argument_group("required arguments")
    optional = parser_pipeline.add_argument_group("optional arguments")

    required.add_argument("-1", "--read1", metavar="FASTQ", type=str, required=True, help="Read 1 (forward) FASTQ, or single-end FASTQ")

    required.add_argument("-o", "--out", type=str, required=True, dest="basename", help="Output file prefix for every step's output files", metavar="PREFIX")

    optional.add_argument("-p", "--phylum", nargs="+", help="Phylum or phyla whose contigs are kept, e.g. Ascomycota; when given, taxpurge removes contigs that sourmash classifies outside them; default: taxpurge is not run", metavar="PHYLUM", type=str)

    optional.add_argument("-2", "--read2", metavar="FASTQ", type=str, help="Read 2 (reverse) FASTQ for paired-end data")

    optional.add_argument("-w", "--workdir", type=str, help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument("--tmpdir", type=str, help="Temporary directory for the assembler", metavar="DIR")

    optional.add_argument("--assembler_args", action="append", help="Extra argument passed to the assembler (repeat for several)", metavar="ARG", type=str)

    optional.add_argument("--method", type=str, choices=["spades", "megahit", "unicycler"], default="spades", help="Assembly method")

    optional.add_argument("-ml", "--minlen", type=int, default=75, help="Minimum read length to keep after trimming", metavar="BP")

    optional.add_argument("-a", "--screen_accessions", type=str, nargs="*", help="GenBank accession(s) whose sequences are screened out of the reads", metavar="ACCESSION")

    optional.add_argument("-u", "--screen_urls", type=str, nargs="*", help="URL(s) of FASTA files whose sequences are screened out of the reads", metavar="URL")

    optional.add_argument("-mc", "--mincontiglen", type=int, default=500, help="Minimum length of contigs to keep", metavar="BP")

    optional.add_argument(
        "--sourdb",
        type=str,
        nargs="+",
        choices=["gbk-fungi", "gbk-fungi-lite", "gtdb-reps", "gtdb-reps-lite", "human-hg38"],
        help="sourmash databases for taxpurge, installed with 'AAFTF database': gbk-fungi or gbk-fungi-lite, gtdb-reps or gtdb-reps-lite, human-hg38; default: taxpurge's default (gbk-fungi-lite gtdb-reps-lite human-hg38). For your own databases run AAFTF taxpurge itself",
        metavar="DB",
    )

    optional.add_argument("--fcs_screen", dest="fcs_screen_run", action="store_true", help="Screen the contigs for adaptors and vectors with NCBI FCS-adaptor (fcs_screen) instead of vecscreen; needs a container engine and 'AAFTF database fcs_script fcs_image'")

    optional.add_argument("--container_engine", choices=["singularity", "docker"], help="Container engine for --fcs_screen; default: fcs_screen's default (singularity)")

    optional.add_argument("--mincovpct", default=5, type=int, help="Remove contigs whose coverage is below this percent of the N50 contigs' average coverage", metavar="PCT")

    optional.add_argument("-c", "--cpus", type=int, metavar="INT", default=1, help="Number of CPUs/threads to use")

    optional.add_argument("-m", "--memory", type=int, dest="memory", help="Max memory in GB, passed to every step that has -m/--memory (trim, filter, assemble); default: each step's own default", metavar="GB")

    add_verbosity_args(optional)

    parser_pipeline.set_defaults(func=pipeline.run_short)
    return parser_pipeline


def pipeline_long_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the pipeline_long subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``pipeline_long`` subcommand parser.
    """
    parser_pipeline = subparsers.add_parser(
        "pipeline_long",
        description="Run the AAFTF long-read (ONT/PacBio) pipeline: assemble (flye), vecscreen, taxpurge (only with -p/--phylum), rmdup, polish (racon), sort and assess. covpurge is not run, since it needs Illumina reads. Each step uses its own defaults (see AAFTF <step> -h); only the options below override them.",
        help="Run the AAFTF pipeline on long reads",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_pipeline.add_argument_group("required arguments")
    optional = parser_pipeline.add_argument_group("optional arguments")

    required.add_argument("-lr", "--longreads", type=str, required=True, help="Long-read FASTQ (PacBio or ONT)", metavar="FASTQ")

    required.add_argument("-o", "--out", type=str, required=True, dest="basename", help="Output file prefix for every step's output files", metavar="PREFIX")

    optional.add_argument("--longread_type", choices=list(assemble.FLYE_READ_TYPES), default="nano-hq", help="Long-read type for flye")

    optional.add_argument("--genome_size", type=str, help="Estimated genome size for flye, e.g. 40m; default: estimated by flye", metavar="SIZE")

    optional.add_argument("-p", "--phylum", nargs="+", help="Phylum or phyla whose contigs are kept, e.g. Ascomycota; when given, taxpurge removes contigs that sourmash classifies outside them; default: taxpurge is not run", metavar="PHYLUM", type=str)

    optional.add_argument(
        "--sourdb",
        type=str,
        nargs="+",
        choices=["gbk-fungi", "gbk-fungi-lite", "gtdb-reps", "gtdb-reps-lite", "human-hg38"],
        help="sourmash databases for taxpurge, installed with 'AAFTF database': gbk-fungi or gbk-fungi-lite, gtdb-reps or gtdb-reps-lite, human-hg38; default: taxpurge's default (gbk-fungi-lite gtdb-reps-lite human-hg38). For your own databases run AAFTF taxpurge itself",
        metavar="DB",
    )

    optional.add_argument("--fcs_screen", dest="fcs_screen_run", action="store_true", help="Screen the contigs for adaptors and vectors with NCBI FCS-adaptor (fcs_screen) instead of vecscreen; needs a container engine and 'AAFTF database fcs_script fcs_image'")

    optional.add_argument("--container_engine", choices=["singularity", "docker"], help="Container engine for --fcs_screen; default: fcs_screen's default (singularity)")

    optional.add_argument("-w", "--workdir", type=str, help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument("--assembler_args", action="append", help="Extra argument passed to the assembler (repeat for several)", metavar="ARG", type=str)

    optional.add_argument("-mc", "--mincontiglen", type=int, default=500, help="Minimum length of contigs to keep", metavar="BP")

    optional.add_argument("-c", "--cpus", type=int, metavar="INT", default=1, help="Number of CPUs/threads to use")

    optional.add_argument("-m", "--memory", type=int, dest="memory", help="Max memory in GB, passed to every step that has -m/--memory (assemble, polish); default: each step's own default", metavar="GB")

    add_verbosity_args(optional)

    parser_pipeline.set_defaults(func=pipeline.run_long)
    return parser_pipeline


def pipeline_hybrid_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the pipeline_hybrid subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``pipeline_hybrid`` subcommand parser.
    """
    parser_pipeline = subparsers.add_parser(
        "pipeline_hybrid",
        description="Run the AAFTF hybrid (Illumina + long-read) pipeline: trim, filter, assemble (flye on the long reads), vecscreen, taxpurge (only with -p/--phylum), covpurge, rmdup, polish (racon, then polypolish for paired or pypolca for single-end Illumina reads), sort and assess. Polishing runs after the cleaning steps so discarded contigs are not polished. With --method unicycler both read types go to unicycler, which polishes its own assembly, so the polish steps are skipped. Each step uses its own defaults (see AAFTF <step> -h); only the options below override them.",
        help="Run the AAFTF pipeline on Illumina plus long reads",
        formatter_class=CustomHelpFormatter,
    )

    required = parser_pipeline.add_argument_group("required arguments")
    optional = parser_pipeline.add_argument_group("optional arguments")

    required.add_argument("-1", "--read1", metavar="FASTQ", type=str, required=True, help="Read 1 (forward) FASTQ, or single-end FASTQ")

    required.add_argument("-lr", "--longreads", type=str, required=True, help="Long-read FASTQ (PacBio or ONT)", metavar="FASTQ")

    required.add_argument("-o", "--out", type=str, required=True, dest="basename", help="Output file prefix for every step's output files", metavar="PREFIX")

    optional.add_argument("-p", "--phylum", nargs="+", help="Phylum or phyla whose contigs are kept, e.g. Ascomycota; when given, taxpurge removes contigs that sourmash classifies outside them; default: taxpurge is not run", metavar="PHYLUM", type=str)

    optional.add_argument("-2", "--read2", metavar="FASTQ", type=str, help="Read 2 (reverse) FASTQ for paired-end data")

    optional.add_argument("--method", type=str, choices=["flye", "unicycler"], default="flye", help="Assembly method")

    optional.add_argument("--longread_type", choices=list(assemble.FLYE_READ_TYPES), default="nano-hq", help="Long-read type for flye")

    optional.add_argument("--genome_size", type=str, help="Estimated genome size for flye, e.g. 40m; default: estimated by flye", metavar="SIZE")

    optional.add_argument("-w", "--workdir", type=str, help="Working directory for intermediate files; a temporary one is created and removed afterwards (kept with -v) when not given", metavar="DIR")

    optional.add_argument("--tmpdir", type=str, help="Temporary directory for the assembler", metavar="DIR")

    optional.add_argument("--assembler_args", action="append", help="Extra argument passed to the assembler (repeat for several)", metavar="ARG", type=str)

    optional.add_argument("-ml", "--minlen", type=int, default=75, help="Minimum read length to keep after trimming", metavar="BP")

    optional.add_argument("-a", "--screen_accessions", type=str, nargs="*", help="GenBank accession(s) whose sequences are screened out of the reads", metavar="ACCESSION")

    optional.add_argument("-u", "--screen_urls", type=str, nargs="*", help="URL(s) of FASTA files whose sequences are screened out of the reads", metavar="URL")

    optional.add_argument("-mc", "--mincontiglen", type=int, default=500, help="Minimum length of contigs to keep", metavar="BP")

    optional.add_argument(
        "--sourdb",
        type=str,
        nargs="+",
        choices=["gbk-fungi", "gbk-fungi-lite", "gtdb-reps", "gtdb-reps-lite", "human-hg38"],
        help="sourmash databases for taxpurge, installed with 'AAFTF database': gbk-fungi or gbk-fungi-lite, gtdb-reps or gtdb-reps-lite, human-hg38; default: taxpurge's default (gbk-fungi-lite gtdb-reps-lite human-hg38). For your own databases run AAFTF taxpurge itself",
        metavar="DB",
    )

    optional.add_argument("--fcs_screen", dest="fcs_screen_run", action="store_true", help="Screen the contigs for adaptors and vectors with NCBI FCS-adaptor (fcs_screen) instead of vecscreen; needs a container engine and 'AAFTF database fcs_script fcs_image'")

    optional.add_argument("--container_engine", choices=["singularity", "docker"], help="Container engine for --fcs_screen; default: fcs_screen's default (singularity)")

    optional.add_argument("--mincovpct", default=5, type=int, help="Remove contigs whose coverage is below this percent of the N50 contigs' average coverage", metavar="PCT")

    optional.add_argument("-c", "--cpus", type=int, metavar="INT", default=1, help="Number of CPUs/threads to use")

    optional.add_argument("-m", "--memory", type=int, dest="memory", help="Max memory in GB, passed to every step that has -m/--memory (trim, filter, assemble, polish); default: each step's own default", metavar="GB")

    add_verbosity_args(optional)

    parser_pipeline.set_defaults(func=pipeline.run_hybrid)
    return parser_pipeline


def dependency_menu(subparsers: ap._SubParsersAction) -> ap.ArgumentParser:
    """Add the dependency subcommand parser.

    Args:
        subparsers: The top-level subparsers action to add the parser to.

    Returns:
        The new ``dependency`` subcommand parser.
    """
    parser_dependency = subparsers.add_parser(
        "dependency",
        formatter_class=CustomHelpFormatter,
        description="Check whether all external tool and Python package dependencies required by AAFTF are installed.",
        help="Check that AAFTF dependencies are installed",
    )

    optional = parser_dependency.add_argument_group("optional arguments")
    add_verbosity_args(optional)

    parser_dependency.set_defaults(func=dependency.run)
    return parser_dependency
