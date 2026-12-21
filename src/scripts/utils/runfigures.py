"""The key figures of run_table.tsv (#425): what a completed stage of the one-command pipeline made, in a
few words, read from its own files. "" where there is nothing to say.
"""

import re

from genomeends import read_fasta


def _number(statistics, label):
    """A read count of reads filtering's summary, or None if it has none: a step that wasn't switched on."""
    return int(float(statistics[label])) if label in statistics else None


def reads_filtering(statistics):
    """From the sample's column of summaryTable.txt, as row name -> value. Counts are of reads, not pairs."""
    original = _number(statistics, "Original reads")
    if original is None:
        return ""
    after_host = _number(statistics, "Number Reads after host reads removal")
    trimmed = _number(statistics, "Number Reads after adaptor trimming")
    deduplicated = _number(statistics, "Number Reads after deduplication")
    parts = ["%s reads" % format(original, ",")]
    if after_host is not None and original:
        parts.append("%.1f%% removed as host" % (100.0 * (original - after_host) / original))
    if trimmed is not None:
        parts.append("%s kept" % format(trimmed, ",")
                     + (", %s after deduplication" % format(deduplicated, ",") if deduplicated is not None else ""))
    return "; ".join(parts)


def assembly(genome):
    sequence = read_fasta(genome).upper()
    unknown = sequence.count("N")
    return "%s bp" % format(len(sequence), ",") + (", %s unknown (N)" % format(unknown, ",") if unknown else "")


def genotyping(id_card, log):
    """Coverage and breadth as the log gives them (an older GRACy's doesn't), and the genes with a call."""
    with open(log) as fh:
        text = fh.read()
    parts = []
    coverage = re.search(r"^Average coverage, over the reference positions reads reach: (\S+)$", text, re.M)
    if coverage:
        parts.append("%.1f-fold coverage" % float(coverage.group(1)))
    breadth = re.search(r"^Breadth \(Merlin covered by at least one read\): (\S+%)$", text, re.M)
    if breadth:
        parts.append("%s of Merlin covered" % breadth.group(1))
    with open(id_card) as fh:
        genes = [line.split() for line in fh if line.strip()]
    called = sum(len(gene) > 1 for gene in genes)
    parts.append("genotypes called in %d of %d gene%s" % (called, len(genes), "" if len(genes) == 1 else "s"))
    return "; ".join(parts)


def snp_calling(vcf):
    with open(vcf) as fh:
        count = sum(1 for line in fh if line.strip() and not line.startswith("#"))
    return "%s SNP%s" % (format(count, ","), "" if count == 1 else "s")
