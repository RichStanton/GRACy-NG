"""Check a sample genome's ends against the reference (Merlin) for a missing end (#116) or an overlong end
(#422).

A **missing end** is sequence the reference has before the genome's first base or after its last:
the genome starts later or ends earlier, because no assembled sequence reached that far. Stage 6
calls `check_ends` on the delivered genome and writes `warning_lines` to logFile.log.

How: HCMV's ends are repeats (TRL at the 5' end, TRS at the 3' end, each with an internal inverted
copy, and the *a* sequence at both), so the genome's ends can't be placed on Merlin directly.
Instead, unique Merlin stretches (anchors) just inside each terminal repeat, reaching REACH bp
inwards, are matched in the genome with tolerance for strain differences. The outermost anchor
found tells how much sequence the genome has beyond it; the **shortfall** is how much less that is
than Merlin has. Ordinary strains differ by a few hundred bp (mostly *a*-sequence copies), so only a
shortfall over THRESHOLD is a missing end.

An **overlong end** is the opposite, a shortfall below -THRESHOLD: the genome has sequence beyond its
terminal *a* that Merlin doesn't have there (#422). The assembly ran on into repeat sequence that belongs
inside the genome, *c* at the 5' end (the path the virus has at the internal *b'-a'-c'* junction and where
genome copies join end to end), *b* at the 3' end. Published genomes, apart from engineered ones and BAC
clones opened elsewhere, are within about 700 bp of Merlin at either end.

When no anchor within REACH matches, more than REACH may be missing, or the end may differ from Merlin.
Then the check looks in to DEEP_REACH, for matches on either strand (#309), and takes the outermost:
the right way round, it measures the end as before, and an end of about the expected length is one
unlike the reference; the wrong way round, the end is arranged differently. Both strands matter: a
forward-only search that deep reports false losses in genomes with a flipped segment.
"""

import collections
import os
import shutil
import tempfile

from toolrunner import ToolError

# Merlin (data/merlinReference/hcmv_genome.fasta, 235,646 bp): TRL is 1-1,324, TRS 233,109-235,646.
REFERENCE = "data/merlinReference/hcmv_genome.fasta"
TRL_END = 1324
TRS_START = 233109

ANCHOR = 500           # anchor length
REACH = 10000          # anchors cover this far inwards from each terminal repeat
DEEP_REACH = 50000     # ...and this far when none of those matches (#309)
MIN_IDENTITY = 85.0    # a match is accepted at this % identity or more...
MIN_MATCH = 400        # ...over at least this many bp of the anchor
THRESHOLD = 1000       # a shortfall over this is a missing end, under minus this an overlong end (#422)
REPEAT_OVERRUN = 3000  # an overlong end up to this long is likely repeat run on past the terminal *a* (#422)

COMPLETE = "complete"
MISSING = "missing end"
OVERLONG = "overlong end"
UNCHECKED = "could not check"

# end: "5'" or "3'"; outcome: COMPLETE, MISSING, OVERLONG or UNCHECKED; shortfall: bp (None if unchecked);
# reference_position: the Merlin position of the genome's first (5') or last (3') base, if known.
EndCheck = collections.namedtuple("EndCheck", "end outcome shortfall reference_position reason")


def read_fasta(path):
    with open(path) as fh:
        return "".join(l.strip() for l in fh if not l.startswith(">"))


def _anchors(reference, reach=REACH):
    """(name, Merlin start, Merlin end, sequence) for each anchor, 1-based inclusive; outermost first."""
    five = [("a5_%d" % s, s, s + ANCHOR - 1) for s in range(TRL_END + 1, TRL_END + 1 + reach, ANCHOR)]
    three = [("a3_%d" % e, e - ANCHOR + 1, e) for e in range(TRS_START - 1, TRS_START - 1 - reach, -ANCHOR)]
    return [[(n, s, e, reference[s - 1:e]) for n, s, e in side] for side in (five, three)]


def _matches(runner, anchors, genome_path, workdir, both_strands=False):
    """Best accepted match per anchor: name -> (qstart, qend, sstart, send). Forward-strand matches
    only, unless both_strands; a reverse-strand match has sstart > send."""
    query = os.path.join(workdir, "anchors.fasta")
    with open(query, "w") as fh:
        for name, _, _, seq in anchors:
            fh.write(">%s\n%s\n" % (name, seq))
    out = runner.run("blastn", "-query", query, "-subject", genome_path, "-task", "blastn",
                     "-outfmt", "6 qseqid pident length qstart qend sstart send bitscore")
    best = {}
    for line in out.splitlines():
        name, pident, length, qs, qe, ss, se, bits = line.split("\t")
        qs, qe, ss, se = int(qs), int(qe), int(ss), int(se)
        if float(pident) < MIN_IDENTITY or int(length) < MIN_MATCH or (se < ss and not both_strands):
            continue
        if name not in best or float(bits) > best[name][0]:
            best[name] = (float(bits), (qs, qe, ss, se))
    return {name: hit for name, (_, hit) in best.items()}


def _outcome(end, shortfall, reference_position):
    outcome = MISSING if shortfall > THRESHOLD else OVERLONG if shortfall < -THRESHOLD else COMPLETE
    return EndCheck(end, outcome, shortfall, reference_position, None)


def _measure(end, anchors, hits, reference_length, genome_length):
    """The end's outermost matching anchor: (shortfall, the Merlin position of the genome's end base, the
    genome bases beyond the anchor), or ("reverse",) if that match is on the reverse strand; None if no
    anchor matches."""
    for name, m_start, m_end, _ in anchors:
        if name not in hits:
            continue
        qs, qe, ss, se = hits[name]
        if se < ss:
            return ("reverse",)
        if end == "5'":
            beyond = ss - (qs - 1) - 1                # genome bases before the anchor
            shortfall = (m_start - 1) - beyond
            return shortfall, 1 + shortfall, beyond
        beyond = genome_length - (se + (ANCHOR - qe))   # genome bases after the anchor
        shortfall = (reference_length - m_end) - beyond
        return shortfall, reference_length - shortfall, beyond
    return None


def _deep_outcome(end, measured):
    """An end the REACH check found no anchor for, measured with DEEP_REACH's anchors on both strands."""
    if measured is None:
        return EndCheck(end, UNCHECKED, None, None,
                        "no reference anchor found within %d kb of the end" % (DEEP_REACH // 1000))
    if measured == ("reverse",):
        return EndCheck(end, UNCHECKED, None, None, "this part of the genome is arranged differently from the reference")
    shortfall, position, beyond = measured
    if shortfall > THRESHOLD:
        return _outcome(end, shortfall, position)
    # Longer or not, an end unlike Merlin for over 10 kb can't be diagnosed as an overlong end (#422).
    length = ("about %d kb longer than expected, and" % max(1, round(-shortfall / 1000)) if shortfall < -THRESHOLD
              else "about the expected length, but")
    return EndCheck(end, UNCHECKED, None, None, "%s its %s %d kb or so doesn't match the reference"
                    % (length, "first" if end == "5'" else "last", max(1, round(beyond / 1000))))


def check_ends(genome_path, runner):
    """Check both ends of the genome in `genome_path`; returns (5' EndCheck, 3' EndCheck).

    Best effort: the genome is already delivered, so a check that can't run (a tool fails, a file
    can't be read) gives UNCHECKED for both ends instead of raising (#116).
    """
    try:
        return _check_ends(genome_path, runner)
    except ToolError as exc:
        reason = ("%s exited %s" % (exc.tool, exc.returncode) if exc.returncode is not None
                  else "%s not installed" % exc.tool)
    except (OSError, ValueError) as exc:
        reason = "%s: %s" % (type(exc).__name__, exc)
    reason = "the end check failed: " + reason
    return EndCheck("5'", UNCHECKED, None, None, reason), EndCheck("3'", UNCHECKED, None, None, reason)


def _check_ends(genome_path, runner):
    reference = read_fasta(runner.installation_directory + REFERENCE)
    genome_length = len(read_fasta(genome_path))
    workdir = tempfile.mkdtemp(prefix="genomeends_")
    try:
        sides = _anchors(reference)
        hits = _matches(runner, sides[0] + sides[1], genome_path, workdir)
        checks = []
        for end, anchors in zip(("5'", "3'"), sides):
            measured = _measure(end, anchors, hits, len(reference), genome_length)
            checks.append(None if measured is None else _outcome(end, measured[0], measured[1]))
        if None in checks:   # no anchor within REACH of an end: look further in, on both strands (#309)
            deep = _anchors(reference, DEEP_REACH)
            deep_hits = _matches(runner, deep[0] + deep[1], genome_path, workdir, both_strands=True)
            for i, (end, anchors) in enumerate(zip(("5'", "3'"), deep)):
                if checks[i] is None:
                    checks[i] = _deep_outcome(end, _measure(end, anchors, deep_hits, len(reference), genome_length))
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    return tuple(checks)


HEADER = "WARNING! Genome ends unlike the reference (Merlin):\n"

# A **short genome** (#410): under this share of Merlin's length, every base counted, N included. Published
# HCMV genomes, lab strains with known deletions among them, are 94% or more (the shortest of the 320 in
# hcmv_genomes.fasta: Towne, 222,047 bp), so under 90% sequence is missing: at the ends, inside, or both.
# The end check can't say so, reaching only DEEP_REACH in from each end.
MERLIN_LENGTH = 235646
SHORT_GENOME = 0.90


def _short_share(genome_length):
    """A short genome's share of Merlin's length, in whole percent rounded down (so one under the bar never
    reads as 90%); None for a genome that isn't short."""
    if genome_length >= SHORT_GENOME * MERLIN_LENGTH:
        return None
    return genome_length * 100 // MERLIN_LENGTH


def short_genome_warnings(genome_length):
    """The batch summary's phrase for a short genome, or []."""
    share = _short_share(genome_length)
    return [] if share is None else ["genome %s bp, %d%% of Merlin's length" % ("{:,}".format(genome_length), share)]


def short_genome_lines(genome_length):
    """logFile.log's block for a short genome, written before the end check's, or []."""
    share = _short_share(genome_length)
    if share is None:
        return []
    return ["WARNING! Genome much shorter than the reference (Merlin):\n",
            "%s bp, %d%% of Merlin's %s bp (published genomes are 94%% or more)\n"
            % ("{:,}".format(genome_length), share, "{:,}".format(MERLIN_LENGTH)),
            "The end check below looks only %d kb in from each end, so sequence missing deeper inside, "
            "or between the ends, is not in its figures.\n" % (DEEP_REACH // 1000)]


def _size(check):
    """How far a missing or overlong end is from Merlin's, rounded to 100 bp: "1,700"."""
    return "{:,}".format(round(abs(check.shortfall), -2))


def _line(check):
    if check.outcome == UNCHECKED:
        return "%s end: %s (%s)\n" % (check.end, UNCHECKED, check.reason)
    if check.outcome == OVERLONG:
        where, repeat = (("before Merlin's start", "c repeat before") if check.end == "5'"
                         else ("after Merlin's end", "b repeat after"))
        if -check.shortfall <= REPEAT_OVERRUN:
            why = "often %s the terminal a, which belongs inside the genome; check before submitting" % repeat
        else:
            why = ("more than the terminal repeat can account for; the genome may be arranged differently "
                   "from the reference there")
        return "%s end: %s, about %s bp %s (%s)\n" % (check.end, OVERLONG, _size(check), where, why)
    where = "starts" if check.end == "5'" else "ends"
    return "%s end: %s, about %s bp (genome %s at Merlin ~%s)\n" % (
        check.end, MISSING, _size(check), where,
        "{:,}".format(round(check.reference_position, -1)))


def warning_lines(checks):
    """logFile.log's block for the ends that aren't complete: a header, then one line per end.
    [] when both ends are complete."""
    lines = [_line(c) for c in checks if c.outcome != COMPLETE]
    return [HEADER] + lines if lines else []


def summary_warnings(checks):
    """The batch summary's phrases for the ends that aren't complete (#123): a missing or overlong end
    (#422) with its size, an end that could not be checked as "not checked". [] when both ends are complete."""
    phrases = []
    for c in checks:
        if c.outcome == MISSING:
            phrases.append("%s missing end, about %s bp" % (c.end, _size(c)))
        elif c.outcome == OVERLONG:
            phrases.append("%s overlong end, about %s bp" % (c.end, _size(c)))
        elif c.outcome == UNCHECKED:
            phrases.append("%s end not checked" % c.end)
    return phrases
