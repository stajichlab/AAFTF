[![CI](https://github.com/stajichlab/AAFTF/actions/workflows/ci.yml/badge.svg?branch=main)][ci]
[![Python](https://img.shields.io/badge/python-3.11_%7C_3.12_%7C_3.13-blue?logo=python)][ci]
[![codecov](https://codecov.io/gh/stajichlab/AAFTF/graph/badge.svg)](https://codecov.io/gh/stajichlab/AAFTF)
[![License](https://img.shields.io/github/license/stajichlab/AAFTF?label=license)](https://github.com/stajichlab/AAFTF/blob/main/LICENSE)
[![PyPI](https://img.shields.io/pypi/v/AAFTF?label=PyPI)](https://pypi.org/project/AAFTF/)
[![Bioconda](https://img.shields.io/conda/vn/bioconda/aaftf?label=Bioconda)](https://bioconda.github.io/recipes/aaftf/README.html)
[![Container](https://ghcr-badge.egpl.dev/stajichlab/aaftf/latest_tag?ignore=latest,main,sha256-*,sha-*&trim=major&label=Image)](https://github.com/stajichlab/AAFTF/pkgs/container/aaftf)
[![Documentation Status](https://app.readthedocs.org/projects/aaftf/badge/?version=latest)][docs]
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.1620526.svg)][zenodo]

# AAFTF - Automatic Assembly For The Fungi
*Authors: Jason Stajich, Jon Palmer and Cheng-Hung Tsai*

![AAFTF logo](docs/AAFTF.png)

AAFTF automates draft genome assembly from Illumina short reads (optionally with long reads), with
read trimming and contaminant filtering, assembly, vector and contaminant screening of contigs,
duplicate removal, contig sorting and renaming, and summary statistics including telomere detection.
Each step is a subcommand that can be run on its own, or all together with `AAFTF pipeline_short` (Illumina), `pipeline_long` (ONT/PacBio) or `pipeline_hybrid`.

**Documentation:** [aaftf.readthedocs.io][docs]

# Install
AAFTF is on [bioconda][bioconda], together with the external tools the pipelines run by default, so
no checkout is needed. With conda (`mamba`/`micromamba` take the same arguments):

```
$ conda create -n aaftf -c conda-forge -c bioconda aaftf
$ conda activate aaftf
```

or with [pixi](https://pixi.sh), which records the versions it resolves in the workspace's
`pixi.lock` so the environment can be recreated exactly:

```
$ pixi init -c conda-forge -c bioconda aaftf && cd aaftf
$ pixi add aaftf
$ pixi shell                                     # or prefix commands with `pixi run`
```

Either way, check what was found:

```
$ AAFTF dependency
```

Tools used only by optional steps or non-default options (`mito`, `fcs_gx_purge`,
`trim --method fastp`/`trimmomatic`, `assemble --method megahit`/`unicycler`,
`polish --method nextpolish2`) are not part of the package; add the ones you need with
`conda install -n aaftf -c conda-forge -c bioconda ...` or `pixi add ...`:

```
fastp trimmomatic megahit unicycler novoplasty nextpolish2 yak ncbi-fcs-gx
```

From a checkout of this repository, `pixi install -e complete && pixi shell -e complete` instead
builds the environment this repository's own `pixi.lock` pins, with every optional tool already in
it -- the same one the container images are built from.

Docker and Singularity images, the pixi environments and the list of external tools are described in
[Installation](https://aaftf.readthedocs.io/en/latest/installation.html).

Then download the reference databases once (into `~/.cache/aaftf`, or the folder(s) in `$AAFTF_DB`):

```
$ AAFTF database required     # what the default pipelines need
$ AAFTF database taxpurge     # sourmash databases for taxpurge (pipelines with -p)
```

# Quick start

```
# Illumina reads
AAFTF pipeline_short -1 STRAINX_R1.fq.gz -2 STRAINX_R2.fq.gz -o STRAINX -p Ascomycota -c 16 -m 64

# long reads only
AAFTF pipeline_long -lr STRAINX_ont.fq.gz -o STRAINX --genome_size 40m -c 16

# Illumina + long reads
AAFTF pipeline_hybrid -1 STRAINX_R1.fq.gz -2 STRAINX_R2.fq.gz -lr STRAINX_ont.fq.gz -o STRAINX -c 16 -m 64
```

Each writes `STRAINX.final.fasta` and prints the assembly statistics. `-p/--phylum` is optional:
without it the taxonomic screen (`taxpurge`) is skipped. Steps whose output already exists are skipped,
so an interrupted run can simply be restarted. See
[Workflow](https://aaftf.readthedocs.io/en/latest/workflow.html) for each pipeline's steps and files,
and for running the steps one by one.

# Commands
`AAFTF -h` lists the subcommands; `AAFTF <command> -h` shows its options. Each is documented in
[Commands](https://aaftf.readthedocs.io/en/latest/commands/index.html).

| Group | Subcommands |
|---|---|
| Setup | `dependency`, `database` |
| Steps | `trim`, `mito`, `filter`, `assemble`, `vecscreen`, `taxpurge`, `fcs_screen`, `covpurge`, `rmdup`, `polish`, `sort`, `assess`, `depth` |
| Pipeline | `pipeline_short`, `pipeline_long`, `pipeline_hybrid` |
| Utilities | `fcs_gx_purge`, `fix_tbl` |

# Notes
This is partially a Python rewrite of [JAAWS](https://github.com/nextgenusfs/jaaws), a Unix shell based
cleanup and assembly tool written by Jon. Changes between versions are listed in [CHANGELOG.md](CHANGELOG.md).

# Authors
* Jason Stajich [@hyphaltip](https://github.com/hyphaltip) - http://lab.stajich.org, [@hyphaltip.bsky](https://bsky.app/profile/hyphaltip.bsky.social)
* Jon Palmer [@nextgenusfs](https://github.com/nextgenusfs) - [@jonpalmer.bsky](https://bsky.app/profile/jonpalmer.bsky.social)
* Cheng-Hung Tsai [@chtsai0105](https://github.com/chtsai0105) - https://chtsai0105.github.io

# Citation
Tsai C-H, Palmer JM and Stajich JE. (2026). Automatic Assembly For The Fungi (AAFTF) (v0.8.0-beta.0). Zenodo. doi: [10.5281/zenodo.1620526][zenodo]

[bioconda]: https://bioconda.github.io/recipes/aaftf/README.html
[ci]: https://github.com/stajichlab/AAFTF/actions/workflows/ci.yml
[docs]: https://aaftf.readthedocs.io/en/latest/
[zenodo]: https://doi.org/10.5281/zenodo.1620526
