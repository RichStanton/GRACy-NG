#!/usr/bin/env python
"""Run a folder of FASTQ pairs through the whole GRACy suite in one command (#234): reads filtering,
assembly, genotyping, annotation and SNP calling, sample by sample.

Every input is checked before anything runs. The output folder must be new or empty, or hold a run to
carry on with --resume (#236): the same command again, after the run was killed or had failures. Each
stage's outputs go to its own folder in --out, with run_summary.tsv (a row as each sample finishes each
stage), run_settings.txt (every value used) and run_state.jsonl (what a resume needs). Exit code 0 if
every sample completed every stage (warnings allowed), 1 otherwise.

  src/condaApp/bin/python src/scripts/run_pipeline.py --reads raw/ --out results/ \\
      --host-index /ref/GRCh38/GRCh38 --threads 16 --memory-gb 32
  src/condaApp/bin/python src/scripts/run_pipeline.py --reads raw/ --out results/ --no-host-removal
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "utils"))
import assemblyconf  # noqa: E402
import assemblylimits  # noqa: E402
import fullpipeline  # noqa: E402

INSTALLATION_DIRECTORY = os.path.dirname(os.path.dirname(HERE)) + "/"


def _at_least_1(text):
    try:
        value = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError("must be a whole number, not %r" % text)
    if value < 1:
        raise argparse.ArgumentTypeError("must be at least 1, not %d" % value)
    return value


def _memory_gb(text):
    value = _at_least_1(text)
    if value < assemblylimits.MIN_MEMORY_GB:
        raise argparse.ArgumentTypeError("must be at least %d, not %d: assembly can't run reliably in less"
                                         % (assemblylimits.MIN_MEMORY_GB, value))
    return value


def main(argv=None, run_all=fullpipeline.run_all):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reads", required=True, help="the folder of FASTQ pairs (uncompressed)")
    parser.add_argument("--out", required=True, help="the output folder: new or empty, or with --resume a run's")
    host = parser.add_mutually_exclusive_group(required=True)
    host.add_argument("--host-index", help="the host genome's bowtie2 index prefix (<prefix>.1.bt2 ...)")
    host.add_argument("--no-host-removal", action="store_true", help="keep the host reads")
    parser.add_argument("--threads", type=_at_least_1, default=8, help="for every stage (default 8)")
    parser.add_argument("--memory-gb", type=_memory_gb, default=16,
                        help="the limit for assembly's steps that use the most memory, at least 4 (default 16)")
    parser.add_argument("--adapter1", default="", help="read 1's adapter, at least 6 bases; give both or neither "
                                                          "(default: trim_galore detects them)")
    parser.add_argument("--adapter2", default="", help="read 2's adapter; if it is the same, give it twice")
    parser.add_argument("--poly-g", choices=("auto", "on", "off"), default="auto",
                        help="trim poly-G tails: auto decides each sample from its reads (the instrument, or how many "
                             "reads end in a G run), on or off for every sample (default auto)")
    parser.add_argument("--assembly-template", default=assemblyconf.DEFAULT_TEMPLATE,
                        help="the conf whose assembly settings every sample uses (default: the bundled assembly.conf)")
    parser.add_argument("--genotyping-db", default=None,
                        help="the genotyping k-mer database (default: the bundled mainDB_seqs_filtered.txt)")
    parser.add_argument("--resume", action="store_true",
                        help="carry on the run in --out: keep the stages that finished, run the rest, then retry the "
                             "failed ones. In a new or empty folder, start one")
    parser.add_argument("--allow-version-change", action="store_true",
                        help="with --resume: carry on even if GRACy has changed since the run was started")
    args = parser.parse_args(argv)
    if args.allow_version_change and not args.resume:
        parser.error("--allow-version-change only applies with --resume")

    settings = fullpipeline.RunSettings(
        reads_dir=args.reads, out_dir=args.out, host_index=args.host_index,
        installation_directory=INSTALLATION_DIRECTORY, threads=args.threads, memory_gb=args.memory_gb,
        adapter1=args.adapter1, adapter2=args.adapter2, poly_g=args.poly_g, assembly_template=args.assembly_template,
        genotyping_db=args.genotyping_db)
    result = run_all(settings, log=lambda text: print(text, flush=True), resume=args.resume,
                     allow_version_change=args.allow_version_change)
    if result.problems:
        sys.stderr.write("Nothing was run:\n" + "".join("  %s\n" % p for p in result.problems))
    return result.exit_code


if __name__ == "__main__":
    sys.exit(main())
