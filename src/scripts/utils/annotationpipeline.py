"""The annotation pipeline, run without a window (#136, ADR-0007).

`annotate_batch` runs a batch of genomes (FASTA files); `annotate_genome` runs one. They take the
genome paths and the **run settings** (`RunSettings`), report progress through a `log` callable
(default `print`), and `annotate_batch` returns `batch.SampleResult`s. The annotation window
(`annotationQt.py`) is a thin layer over them; the smoke harness and scripts call them directly.
Nothing here imports Qt.

The pipeline was moved here from the window's `runAnnotation` without changing its logic (#136). It
is split along its existing stages (gene models, proteins, the GFF rewrite, lncRNA, outputs); each
locus's ~990 lines are still one function, `_annotate_locus` (splitting its two passes is #158). It
still works with relative paths in the **scratch folder**, which it changes into and gives back. Its
outputs go to the **batch folder**.
"""

import glob
import io
import os
import re
import shutil
import traceback
from collections import defaultdict, namedtuple
from dataclasses import dataclass
from os import listdir
from os.path import isfile, join

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner

# GRACy's bundled conda bins must be on PATH before any tool runs (#33). See toolpath.py.
from toolpath import ensure_tool_path
# Tools run through the command runner (#49, ADR-0004): a failure raises and fails that genome.
from toolrunner import ToolRunner, ToolError, SampleLog, remove_files, remove_all, concat_files
from textsort import sort_file_numeric_desc
import batch
import pathcheck


@dataclass(frozen=True)
class RunSettings:
	"""How a batch runs: what the window's fields set (#136). The genomes are the batch's other input."""
	batch_dir: str              # the batch folder: every genome's outputs ("Output folder"; made absolute)
	installation_directory: str
	scratch_dir: str            # the scratch folder: the pipeline works here, with relative paths


# A problem with the inputs, as the window's Warning dialog shows it: its text and detail text.
Problem = namedtuple("Problem", "text detail")


def check_inputs(genomes, settings):
	"""The checks made before a batch runs, in today's order; returns their problems (none: good to run)."""
	problems = []
	if not genomes:
		problems.append(Problem("No genome files has been selected.",
		                        "You should select at least one genome sequence to annotate in fasta format.\n "))
	if settings.batch_dir.strip() == "":   # a blank entry: no folder chosen (#150)
		problems.append(Problem("An output folder should be selected.",
		                        "You should open the folder where all the produced output files will be saved"))
	else:
		problem = pathcheck.folder_problem(settings.batch_dir, pathcheck.ANNOTATION)   # BLAST runs in it (#284)
		if problem:
			problems.append(Problem(problem, "In the output folder's path, letters without accents, digits, "
			                                 "'.', '_' and '-' always work.\nThe genomes can be anywhere."))
	return problems


def reverse_complement(sequence):
	outSequence = ""
	accepted = ["A","C","T","G","a","c","t","g","N","n"]
	for a in range(len(sequence)-1,-1,-1):
		if sequence[a]=="A" or sequence[a]=="a":
			outSequence+="T"
		elif sequence[a]=="T" or sequence[a]=="t":
			outSequence+="A"
		elif sequence[a]=="G" or sequence[a]=="g":
			outSequence+="C"
		elif sequence[a]=="C" or sequence[a]=="c":
			outSequence+="G"
		else:
			outSequence+="N"

	return outSequence


def check_cds(cds):
	for a in range(0,len(cds)-3,+3):
		if cds[a:a+3] == "TAA" or cds[a:a+3] == "TGA" or cds[a:a+3] == "TAG":
			return "Stop codon in CDS"
	if not float(len(cds))%3.0==0:
		return "Not multiple of 3 coding sequence length"



class MissingLocus(Exception):
	"""A locus with no alignment in this genome (no tblastn hit, or no exonerate alignment in the first
	pass or the refinement; #186), or whose best hit is too weak to be the gene (#212): a missing gene,
	e.g. a deletion. The locus is skipped. `message` is its warning line."""

	def __init__(self, locus, message=None):
		super().__init__(locus)
		self.locus = locus
		self.message = message or "Missing gene: locus "+locus+" did not provide any alignment"


# A local alignment scoring 1 per match, 0 per mismatch and nothing for gaps: what the deprecated
# pairwise2's localxx gave (#225).
_LOCALXX = PairwiseAligner(mode="local", match_score=1, mismatch_score=0, open_gap_score=0, extend_gap_score=0)


def _local_identity_score(a, b):
	"""How many residues of `a` and `b` a local alignment with free gaps matches: pairwise2's
	`localxx(a, b, score_only=True)` (#225). An empty sequence scores 0.0 (pairwise2 returned [])."""
	if len(a) == 0 or len(b) == 0:
		return 0.0
	return _LOCALXX.score(a, b)


class GenomeFileError(ValueError):
	"""A genome given to annotate that isn't one FASTA genome sequence (#225). The genome fails in stage
	"gene models" and the batch carries on."""


def check_genome(path, name):
	"""Refuse a genome file that isn't one FASTA genome sequence (#225): its first non-blank line must
	start with '>', it must hold exactly one record, and that record must have sequence. Only the genome
	given to annotate is checked. A leading comment is refused, not skipped: Biopython 1.86 skipped it
	and 1.87 on raises. Raises GenomeFileError calling it `name`: the user's file name, as `path` is the
	copy (#284)."""
	with open(path) as fh:
		lines = [line.strip() for line in fh if line.strip()]
	if not lines:
		raise GenomeFileError(name+" is empty")
	if not lines[0].startswith(">"):
		raise GenomeFileError(name+" is not a FASTA file: its first line doesn't start with '>'")
	records = sum(1 for line in lines if line.startswith(">"))
	if records > 1:
		raise GenomeFileError("annotation takes one genome sequence per file; %s has %d records" % (name, records))
	if len(lines) == 1:
		raise GenomeFileError(name+" has a header but no sequence")


# A locus whose best tblastn hit has a higher e-value is a missing gene (#212). Measured on 9 strains
# (Merlin and 8 from hcmv_genomes.fasta), every real gene's best hit is 1.7e-16 or lower (RL9A, a
# 47-aa protein, the worst); on a 10 kb slice of Merlin, the best hit of a gene that isn't in it is
# 8.8e-05, and UL128 cut out of Merlin gives 3.4. 1e-10 is about six orders of magnitude from both.
MAX_EVALUE = 1e-10


def _best_evalue(path):
	"""The lowest e-value (column 11) in a tblastn outfmt 6 file, or None if it has no hit."""
	values = [float(line.split("\t")[10]) for line in open(path).read().splitlines() if line.strip()]
	return min(values) if values else None


def _hit_models(path, protSeqs):
	"""The distinct models among the hits in a tblastn outfmt 6 file, {name: record}: the ones a gene's
	length (#221) and a protein cut at an early stop (#301) are compared with."""
	names = {line.split("\t")[0] for line in open(path).read().splitlines() if line.strip()}
	return {name: protSeqs[name] for name in names if name in protSeqs}


def _fits_a_model(cdsSeq, modelLengths):
	"""A gene's length is within 10 aa of one of the models (#221: of any model among the tblastn hits,
	not only the picked one, which can be an outlier: 111 aa for Merlin's 95-aa RL5A, 1294 for its
	1049-aa UL32)."""
	return any(abs(int(len(cdsSeq)/3) - length) < 10 for length in modelLengths)


def _codon_at(genomeSeq, start, end, reverse=False):
	"""genomeSeq[start:end] (reverse-complemented with `reverse`), or None where the slice passes the
	genome's edge (#212): a codon search reaching either end has found nothing. Unbounded, a negative
	index wrapped round to the genome's end (UL29's start at -297), and past the end gave short slices."""
	if start < 0 or end < 0 or max(start, end) > len(genomeSeq):
		return None
	codon = genomeSeq[start:end]
	return reverse_complement(codon) if reverse else codon


# Known non-ATG starts (#216). Merlin's GenBank record (NC_006273.2) has one among its 169 CDSs:
# UL30A, complement(37894..38133), starting ACG ("exception: alternative start codon", transl_except
# Met, from ribosome profiling). It replaces an RL6 TTG special case that never ran (its condition was
# always true) and wasn't needed: GenBank's RL6 starts ATG, at GRACy's coordinates.
ALTERNATIVE_STARTS = {"UL30A": "ACG"}


def is_start(codon, locus):
	"""Whether `codon` starts the locus's gene: ATG, or the locus's known alternative start (#216)."""
	return codon == "ATG" or codon == ALTERNATIVE_STARTS.get(locus)


def translate_cds(cds, locus):
	"""The CDS's protein; a gene starting with its alternative start codon begins with Met, as GenBank's
	transl_except gives it (plain translation would give ACG's T; #216)."""
	protein = str(Seq(cds).translate())
	if locus in ALTERNATIVE_STARTS and cds[:3] == ALTERNATIVE_STARTS[locus]:
		protein = "M" + protein[1:]
	return protein


CUT, INTERRUPTED = "cut", "interrupted"   # what _check_early_stop did with a gene's early stop


def _cut_exons(exons, length):
	"""`exons` ((start, end, strand), in genome order, without the gene's stop codon) cut to the first
	`length` coding bases from the gene's start, whose last three are an early stop codon (#300). The stop
	isn't included, as the GFF writer adds 3 bases to the last exon: one that holds only part of the stop
	comes back with its end before its start."""
	strand = exons[0][2]
	kept, left = [], length
	for start, end, _ in (exons if strand == "+" else reversed(exons)):   # as the gene is read
		start, end = int(start), int(end)
		take = min(left, end-start+1)
		kept.append([start, start+take-1] if strand == "+" else [end-take+1, end])
		left -= take
		if left == 0:
			break
	if strand == "+":
		kept[-1][1] -= 3
	else:
		kept[-1][0] += 3
		kept.reverse()
	return [(start, end, strand) for start, end in kept]


def _check_early_stop(cdsSeq, exons, locus, hitModels, picked, pickedSeq):
	"""(cdsSeq, exons, outcome, line) for a gene's first early stop codon (#300): None and "" without one.
	If the protein it leaves matches 80% of any of `hitModels` (#301: not of every model of the locus, as
	some are only parts of the protein), the gene ends there: the CDS and exons come back cut. If not, the
	stop interrupts the gene, and nothing after it is looked at. `line`, for the warnings file, compares
	the protein's length with the picked model's."""
	for a in range(0, len(cdsSeq)-3, 3):
		if cdsSeq[a:a+3] in ("TAA", "TGA", "TAG"):
			protein = translate_cds(cdsSeq[:a+3], locus)
			lengths = (" an early stop codon: %d aa, where the best-matching known version (%s) has %d\n"
			           % (a//3, picked, len(pickedSeq)))
			if any(_local_identity_score(protein, model.seq) / float(len(model.seq)) >= 0.8
			       for model in hitModels.values()):
				return cdsSeq[:a+3], _cut_exons(exons, a+3), CUT, "- Ends at"+lengths
			return cdsSeq, exons, INTERRUPTED, "- The coding sequence is interrupted by"+lengths
	return cdsSeq, exons, None, ""


class _CheckedGff:
	"""The GFF file, refusing a feature outside 1..genome length (#212): after the bounded searches only
	a bug can write one, so it fails the genome loudly (ADR-0004) rather than write invalid GFF."""

	def __init__(self, gffFile, genomeLength):
		self.gffFile, self.genomeLength = gffFile, genomeLength

	def write(self, text):
		for line in text.splitlines():
			fields = line.split("\t")
			if len(fields) > 4 and not all(1 <= int(n) <= self.genomeLength for n in fields[3:5]):
				raise ValueError("a GFF feature outside the genome (1..%d): %s" % (self.genomeLength, line))
		self.gffFile.write(text)


def _record_missing(ctx, missing):
	"""The genome's one warning for its missing genes, in the batch summary (#186)."""
	if missing:
		ctx.warnings.append("%d %s missing: %s" % (len(missing), "locus" if len(missing) == 1 else "loci",
		                                           ", ".join(missing)))


def _frameshift_count(attributes):
	"""The frameshifts exonerate notes in an exon's attributes ("... ; frameshifts 1"), 0 if none."""
	found = re.search(r"frameshifts (\d+)", attributes)
	return int(found.group(1)) if found else 0


def _window(sequence, cdsSeq):
	"""The codons a start or stop search reads: the model's length minus the gene's, plus 30; none when
	the gene is more than 30 codons longer (#260 reports it as "within 0 codons")."""
	return max(0, len(sequence)-int(len(cdsSeq)/3)+30)


def _codons(n):
	"""A refined codon count, one wording on both strands and in both passes (#247): "1 codon", "6 codons"."""
	return "%d codon%s" % (n, "" if n == 1 else "s")


def _frameshift_notes(exons):
	"""The lines for a locus's block in the warnings file: one per exon with frameshifts (#190)."""
	return "".join("Frameshift in exon %s-%s (%d frameshift%s, from exonerate)\n" % (start, end, n, "" if n == 1 else "s")
	               for start, end, n in exons)


# What the batch summary says about a genome's genes (#302), in its order: a kind's phrase for one gene
# and for several. A gene is at most one of the first three; a frameshift is reported as well (#190).
PSEUDOGENE = ("pseudogene", "pseudogenes")                  # interrupted by a stop, or not a multiple of 3
INCOMPLETE = ("incomplete gene", "incomplete genes")        # no start or stop, or an unusual length
SHORTENED = ("shortened gene", "shortened genes")           # valid, but cut at an early stop (#300)
FRAMESHIFTS = ("locus with frameshifts", "loci with frameshifts")


EXONERATE_FAILED = "exonerate failed"   # found's key for the loci an exonerate run failed on (#418)
REFINED = "outputExonerateRefined"      # the refinement's output, beside the first pass's until it works


def _exonerate(runner, logFile, locus, args, stdout):
	"""Run exonerate on `locus`'s query; None if it worked, else how it failed: "crashed (signal 11)" or
	"failed (exit 1)". A crash, killed by a signal, is retried once: the same command didn't always crash
	(#418). exonerate not installed still raises: the install is broken, not the locus."""
	for attempt in (1, 2):
		try:
			runner.run("exonerate", *args, stdout=stdout)
		except ToolError as exc:
			if exc.returncode is None:
				raise
			how = ("crashed (signal %d)" % -exc.returncode if exc.returncode < 0 else "failed (exit %d)" % exc.returncode)
			if exc.returncode >= 0 or attempt == 2:
				logFile.write("Locus %s: exonerate %s\n" % (locus, how))
				return how
			logFile.write("Locus %s: exonerate %s; retrying\n" % (locus, how))
			continue
		if attempt == 2:
			logFile.write("Locus %s: exonerate %s; retried, and the retry succeeded\n" % (locus, how))
		return None


def _record_exonerate_failures(ctx, found):
	"""The genome's warning for the loci an exonerate run failed on, which fell back (#418)."""
	loci = found.get(EXONERATE_FAILED)
	if loci:
		ctx.warnings.append("exonerate failed on %d %s: %s (see the warnings file)"
		                    % (len(loci), "locus" if len(loci) == 1 else "loci", ", ".join(loci)))


def _record_genes(ctx, found):
	"""The genome's warnings for the kinds of gene in `found`, {kind: loci}: one for each kind that has
	any, naming every gene (#302)."""
	for kind in (PSEUDOGENE, INCOMPLETE, SHORTENED, FRAMESHIFTS):
		loci = found.get(kind)
		if loci:
			ctx.warnings.append("%d %s: %s" % (len(loci), kind[len(loci) > 1], ", ".join(loci)))


def _check_cds(cdsSeq, exons, locus, hitModels, picked, pickedSeq):
	"""Whether a gene's CDS is intact: (cdsSeq, exons, kind, gffNote, lines). `kind` is PSEUDOGENE if a
	stop interrupts it or its length isn't a multiple of 3 (`gffNote` says why), SHORTENED if it is cut at
	an early stop (the CDS and exons come back cut), else None. `lines` are for the warnings file."""
	cdsSeq, exons, early, lines = _check_early_stop(cdsSeq, exons, locus, hitModels, picked, pickedSeq)
	kind = {INTERRUPTED: PSEUDOGENE, CUT: SHORTENED, None: None}[early]
	gffNote = "note=Stop codon interrupts coding sequence. " if early == INTERRUPTED else ""
	if len(cdsSeq) % 3 != 0:
		kind = PSEUDOGENE
		lines += "- The coding sequence length is not multiple of 3\n"
		gffNote = ("note= " if gffNote else ". ")+"The coding sequence length is not multiple of 3"
	return cdsSeq, exons, kind, gffNote, lines


def _outcome(locus, kind, orf):
	"""The gene's outcome line in the warnings file: `orf`, or that it's a pseudogene (#302)."""
	return "Gene "+locus+" is a pseudogene!\n" if kind == PSEUDOGENE else orf


def _codon_after(genomeSeq, exons):
	"""The 3 bases after the last exon as the gene is read, None past the genome's edge."""
	start, end, strand = int(exons[0][0]), int(exons[-1][1]), exons[0][2]
	return _codon_at(genomeSeq, end, end+3) if strand == "+" else _codon_at(genomeSeq, start-4, start-1, reverse=True)


def _with_stop(exons):
	"""`exons` (in genome order, without the gene's stop codon) with the last one, as the gene is read, 3
	bases longer: the stop codon. An exon that _cut_exons left with its end before its start, as it holds
	only part of the stop, gets back the part it holds."""
	exons = [(int(start), int(end), strand) for start, end, strand in exons]
	if exons[0][2] == "+":
		exons[-1] = (exons[-1][0], exons[-1][1]+3, "+")
	else:
		exons[0] = (exons[0][0]-3, exons[0][1], "-")
	return exons


def _write_gene(gffFile, cdsFile, assemblyName, genomeSeq, locus, exons, stop, feature, kind, gffNote, firstPass=False):
	"""A gene's lines in the GFF file and its record in the CDS file, which cover the same bases (#324):
	its exons and, if one was found (`stop`), its stop codon. `exons` are in genome order, without the
	stop. `feature` is its exons' type, always misc_feature for a pseudogene, whose lines say why
	(`gffNote`). _refine_gff later sets the `gene` and `mRNA` lines' positions from the exons'."""
	if stop:
		exons = _with_stop(exons)
	strand = exons[0][2]
	cdsSeq = "".join(genomeSeq[int(start)-1:int(end)] for start, end, _ in exons)
	if strand == "-":
		cdsSeq = reverse_complement(cdsSeq)
	name = ">"+locus+" "+strand
	geneNote = note = ""
	if kind == PSEUDOGENE:
		feature = "misc_feature"
		gffNote += "Pseudo "
		name += " Note: "+gffNote
		geneNote = note = ";Note:"+gffNote
		if firstPass and strand == "-":   # worded differently, always has been
			geneNote = ";"+gffNote+"-gene"

	def line(kindOfLine, start, end, attributes):
		gffFile.write("\t".join([assemblyName, "exonerate", kindOfLine, str(start), str(end), ".", strand, ".", attributes])+"\n")

	line("gene", exons[0][0], exons[-1][1], "ID="+locus+"_gene;Name="+locus+";Product="+locus+geneNote)
	line("mRNA", exons[0][0], exons[-1][1], "ID="+locus+"_mRNA;Parent="+locus+"_gene;Name="+locus+".1;Product="+locus+note)
	for number, (start, end, _) in enumerate(exons, 1):
		line(feature, start, end, "ID="+locus+"_cds"+str(number)+";Parent="+locus+"_mRNA;Name="+locus+".1;Product="+locus+note)
	cdsFile.write(name+"\n"+cdsSeq+"\n")


def _exonerate_exons(path, locus, frameshifts):
	"""The exons of exonerate's alignment in `path` (its GFF dump), as (start, end, strand) with whole
	numbers, in genome order. Each exon with frameshifts is added to `frameshifts` as (start, end, count)
	(#190). Sorted as numbers: as text, an exon ending at 10,005 came before one ending at 9,995 (#342).
	MissingLocus if the file ends first (#186)."""
	exons = []
	with open(path) as fh:
		lines = iter(fh)
		for raw in lines:
			if raw.rstrip() == "# --- START OF GFF DUMP ---":
				break
		else:
			raise MissingLocus(locus)
		for _ in range(10):   # the dump's comment lines
			next(lines, None)
		for raw in lines:
			line = raw.rstrip()
			if line == "# --- END OF GFF DUMP ---":
				break
			fields = line.split("\t")
			if fields[2] == "exon":
				start, end = int(fields[3]), int(fields[4])
				exons.append((start, end, fields[6]))
				if _frameshift_count(fields[8]):
					frameshifts.append((start, end, _frameshift_count(fields[8])))
		else:
			raise MissingLocus(locus)
	if not exons:
		raise KeyError(locus)   # as before: no exon lines fail the genome
	return sorted(exons, key=lambda exon: exon[0])


def _annotate_locus(f, genomeName, genomeSeq, assemblyName, file2AnnotateName, gffFile, warnFile, cdsFile, logFile,
                    runner, installationDirectory, log, found):
	"""One locus (proteinDB/<locus>_models.fasta) on one genome: the best model, its structure, start and
	stop codons, and its lines in the GFF, CDS and warnings files. Was the body of the per-locus loop.
	The locus is added to `found` ({kind: loci}) under what its written model is (#302) and, if it has
	frameshifts, under FRAMESHIFTS (#190); a first pass that's thrown away adds nothing."""
	numCodonRefines = 0
	#Find the best model for the gene *********************************************************
	locus = f.replace("_models.fasta","")
	# The model's exons with frameshifts, (start, end, count): reset for the refinement, so only the
	# written model's are reported (#190; the list was collected and never written).
	warnings = []
	protSeqs = SeqIO.to_dict(SeqIO.parse(installationDirectory+"src/scripts/annotation/proteinDB/"+f,"fasta"))

	log("\nSearching best match of "+f+" for "+file2AnnotateName+"....\n")

	logFile.write("\nLocus "+locus+"\n")
	runner.run("tblastn", "-query", installationDirectory+"src/scripts/annotation/proteinDB/"+f,
			   "-db", genomeName, "-outfmt", "6", "-max_intron_length", "350000", stdout="preOutputBlast.txt")
	# Was `tblastn | sort -k 12rn,12rn`, `head -20`, `sort -k 3rn,3rn -k12rn,12rn` (with
	# a 1 s sleep around head). Tied hits break as GNU sort breaks them (textsort), since
	# the first line picks the model.
	sort_file_numeric_desc("preOutputBlast.txt", "preOutputBlast2.txt", [12], head=20)
	sort_file_numeric_desc("preOutputBlast2.txt", "outputBlast.txt", [3, 12])
	remove_files("preOutputBlast.txt", "preOutputBlast2.txt")
	blastFile = open("outputBlast.txt")
	bestCoverage = 0
	blastLine = blastFile.readline().rstrip()
	if not blastLine:   # no hit: no model matches this genome (#186: was an IndexError that failed it)
		blastFile.close()
		raise MissingLocus(locus)
	bestEvalue = _best_evalue("outputBlast.txt")
	hitModels = _hit_models("outputBlast.txt", protSeqs)   # the early stop check's models (#301)
	modelLengths = {len(model.seq) for model in hitModels.values()}   # and the length check's (#221)
	if bestEvalue > MAX_EVALUE:   # noise, not the gene: it was annotated wherever the hit landed (#212)
		blastFile.close()
		raise MissingLocus(locus, "Missing gene: locus %s's best tblastn hit is too weak (e-value %s, above %s)"
		                   % (locus, "%g" % bestEvalue, "%g" % MAX_EVALUE))
	blastField = blastLine.split("\t")
	alignmentLength = int(blastField[7]) - int(blastField[6])
	bestCoverage = alignmentLength
	bestProt = blastField[0]

	for hit in range(5):
		if float(blastField[2]) > 99.8:
			break
		blastLine = blastFile.readline().rstrip()
		if not blastLine:
			break
		blastField = blastLine.split("\t")
		alignmentLength = int(blastField[7]) - int(blastField[6])
		if alignmentLength > bestCoverage:
			bestCoverage = alignmentLength
			bestProt = blastField[0]

	log("Found "+bestProt+"\n")

	sequence = str(protSeqs[bestProt].seq)
	tempFasta = open("tempFasta.fasta","w")
	tempFasta.write(">"+locus+"\n"+str(protSeqs[bestProt].seq)+"\n")
	tempFasta.close()

	#Run Exonerate on the best model *********************************************************

	log("Retrieving model....\n")

	failed = _exonerate(runner, logFile, locus, ["--model", "protein2genome", "tempFasta.fasta", genomeName, "--showtargetgff",
	                    "-s", "0", "-n", "1", "--forcegtag", "--minintron", "35", "--maxintron", "10000"], "outputExonerate")
	if failed:   # no model at all: a missing gene, not a failed genome (#418)
		found[EXONERATE_FAILED].append(locus)
		raise MissingLocus(locus, "Missing gene: locus "+locus+": exonerate "+failed)

	#Check Exonerate output *****************************************************************
	#Check the proteins gave a match in the target genome
	exResult = open("outputExonerate")
	line = exResult.readline().rstrip()
	while not "Query range:" in line:
		raw = exResult.readline()
		if raw == "":   # the end of the file: no alignment (#186: readline() gives "", never None)
			exResult.close()
			raise MissingLocus(locus)
		line = raw.rstrip()
	exResult.close()

	#Reconstruct Exons  **********************************************************************
	exon = {locus: _exonerate_exons("outputExonerate", locus, warnings)}

	#Reconstruct CDS  ***********************************************************
	cdsSeq = ""
	if exon[locus][0][2]=="+":   #************* Positive strand
		for item in exon[locus]:
			cdsSeq+=genomeSeq[int(item[0])-1:int(item[1])]
		cdsSeq += _codon_at(genomeSeq, int(item[1]), int(item[1])+3) or ""   # nothing at the genome's edge (#324)

	else: # *********************** Negative Strand
		for a in range(len(exon[locus])-1,-1,-1):
			cdsSeq+= reverse_complement(genomeSeq[ int(exon[locus][a][0])-1: int(exon[locus][a][1]) ])
		cdsSeq += _codon_at(genomeSeq, int(exon[locus][a][0])-4, int(exon[locus][a][0])-1, reverse=True) or ""

	notes = ""

	# Check CDS integrity *********************************************************
	foundStartCodon = True
	foundStopCodon = True
	if not is_start(cdsSeq[:3], locus) or not (cdsSeq[-3:]=="TGA" or cdsSeq[-3:]=="TAA" or cdsSeq[-3:]=="TAG" ):

		notes = "\n"+locus+"\n"
		notes += "Either the start or the stop codon was not found. Searching nearby....\n"

		# Look for ATG at the beginning of the sequence or closely ********************
		if exon[locus][0][2]=="+":   #************* Positive strand
			if not is_start(cdsSeq[:3], locus):
				foundStartCodon = False
				notes += "- Looking for start codon upstream....\n"   # as the negative strand (#251)
				for a in range(_window(sequence, cdsSeq)):
					newStart = _codon_at(genomeSeq, int(exon[locus][0][0])-1-a*3-3, int(exon[locus][0][0])-1-a*3)
					if newStart is None:   # the genome's edge: not found (#212)
						foundStartCodon = False
						notes += "- Reached the genome's edge while searching for start codon upstream!\nStart codon could not be found upstream\n"
						break
					if is_start(newStart, locus):
						notes += "Valid start codon found upstream!\n"
						exon[locus][0]=(int(exon[locus][0][0])-a*3-3,exon[locus][0][1],exon[locus][0][2])
						cdsSeq = ""
						for item in exon[locus]:
							cdsSeq+=genomeSeq[int(item[0])-1:int(item[1])]
						foundStartCodon = True
						notes += "- Start codon refined "+_codons(a)+" upstream\n"
						numCodonRefines = a
						break
					if newStart == "TGA" or newStart == "TAA" or newStart=="TAG":
						foundStartCodon = False
						notes += "- Found a stop codon while searching for start codon upstream!\nStart codon could not be found upstream\n"
						break
				else:   # ran out of its window without a start, a stop or the genome's edge (#260)
					notes += "- No start codon within "+_codons(_window(sequence, cdsSeq))+" upstream!\nStart codon could not be found upstream\n"
				#If the new start codon was not found in the region upstream then the downstream region is searched
				if foundStartCodon == False:
					notes += "- Looking for start codon downstream....\n"
					for a in range(_window(sequence, cdsSeq)):
						newStart = _codon_at(genomeSeq, int(exon[locus][0][0])-1+a*3, int(exon[locus][0][0])-1+a*3+3)
						if newStart is None:   # the genome's edge: not found (#212)
							foundStartCodon = False
							notes += "- Reached the genome's edge while searching for start codon downstream!\nStart codon could not be found downstream\n"
							break
						if is_start(newStart, locus):
							notes += "Valid start codon found downstream!\n"
							exon[locus][0]=(int(exon[locus][0][0])+a*3,exon[locus][0][1],exon[locus][0][2])
							cdsSeq = ""
							for item in exon[locus]:
								cdsSeq+=genomeSeq[int(item[0])-1:int(item[1])]
							foundStartCodon = True
							notes += "- Start codon refined "+_codons(a)+" downstream\n"
							numCodonRefines = a
							break
						if newStart == "TGA" or newStart == "TAA" or newStart=="TAG":
							foundStartCodon = False
							notes += "- Found a stop codon while searching for start codon downstream!\nStart codon could not be found downstream\n"
							break
					else:   # ran out of its window without a start, a stop or the genome's edge (#260)
						notes += "- No start codon within "+_codons(_window(sequence, cdsSeq))+" downstream!\nStart codon could not be found downstream\n"
					if foundStartCodon == False:
						notes += "Start codon could not be found at this stage\n"

		else: # *********************** Negative Strand
			# As the positive strand: search only if the start isn't one (#216: `not ATG or not (TTG and
			# RL6)` was always true, so every negative-strand gene's start was searched for).
			if not is_start(cdsSeq[:3], locus):
				foundStartCodon = False
				notes += "- Looking for start codon upstream....\n"
				for a in range(_window(sequence, cdsSeq)):
					newStart = _codon_at(genomeSeq, int(exon[locus][-1][1])+a*3, int(exon[locus][-1][1])+a*3+3, reverse=True)
					if newStart is None:   # the genome's edge: not found (#212)
						foundStartCodon = False
						notes += "- Reached the genome's edge while searching for start codon upstream!\nStart codon could not be found upstream\n"
						break
					if is_start(newStart, locus):
						notes += "Valid start codon found upstream!\n"
						exon[locus][-1]=(int(exon[locus][-1][0]),int(exon[locus][-1][1])+a*3+3,exon[locus][-1][2])
						cdsSeq = ""
						for a1 in range(len(exon[locus])-1,-1,-1):
							cdsSeq+=reverse_complement(genomeSeq[ int(exon[locus][a1][0])-1: int(exon[locus][a1][1]) ])
						foundStartCodon = True
						notes += "- Start codon refined "+_codons(a)+" upstream\n"
						numCodonRefines = a
						break
					if newStart == "TGA" or newStart == "TAA" or newStart=="TAG":
						foundStartCodon = False
						notes += "- Found a stop codon while searching for start codon upstream!\nStart codon could not be found upstream\n"
						break
				else:   # ran out of its window without a start, a stop or the genome's edge (#260)
					notes += "- No start codon within "+_codons(_window(sequence, cdsSeq))+" upstream!\nStart codon could not be found upstream\n"
			#If the new start codon was not found in the region upstream then the downstream region is searched
				if foundStartCodon == False:
					notes += "- Looking for start codon downstream....\n"

					for a in range(_window(sequence, cdsSeq)):
						newStart = _codon_at(genomeSeq, int(exon[locus][-1][1])-a*3-3, int(exon[locus][-1][1])-a*3, reverse=True)
						if newStart is None:   # the genome's edge: not found (#212)
							foundStartCodon = False
							notes += "- Reached the genome's edge while searching for start codon downstream!\nStart codon could not be found downstream\n"
							break

						if is_start(newStart, locus):
							notes += "Valid start codon found downstream!\n"
							exon[locus][-1]=(int(exon[locus][-1][0]),int(exon[locus][-1][1])-a*3,exon[locus][-1][2])
							cdsSeq = ""
							for a1 in range(len(exon[locus])-1,-1,-1):
								cdsSeq+=reverse_complement(genomeSeq[ int(exon[locus][a1][0])-1: int(exon[locus][a1][1]) ])
							foundStartCodon = True
							notes += "- Start codon refined "+_codons(a)+" downstream\n"
							numCodonRefines = a
							break
						# Inside the search's loop, as in the other three start searches (#167): it stops at the
						# first stop codon. It sat after the loop, so the search ran past stops (taking an ATG
						# beyond one), and a window ending on a stop returned True, ending the loop over the loci.
						if newStart == "TGA" or newStart == "TAA" or newStart=="TAG":
							foundStartCodon = False
							notes += "- Found a stop codon while searching for start codon downstream!\nStart codon could not be found downstream\n"
							break
					else:   # ran out of its window without a start, a stop or the genome's edge (#260)
						notes += "- No start codon within "+_codons(_window(sequence, cdsSeq))+" downstream!\nStart codon could not be found downstream\n"

					if foundStartCodon == False:
						notes += "Start codon could not be found at this stage\n"

		# Look for Stop codon at the end of the sequence or closely ********************
		if exon[locus][0][2]=="+":   #************* Positive strand
			if not cdsSeq[-3:]=="TGA" and not cdsSeq[-3:]=="TAA" and not cdsSeq[-3:]=="TAG":
				notes += "- Looking for stop codon downstream....\n"
				foundStopCodon = False
				for a in range(_window(sequence, cdsSeq)):
					newStop = _codon_at(genomeSeq, int(exon[locus][-1][1])+a*3, int(exon[locus][-1][1])+a*3+3)
					if newStop is None:   # the genome's edge: not found (#212)
						notes += "- Reached the genome's edge while searching for stop codon downstream!\n"
						break
					if newStop == "TAA" or newStop=="TGA" or newStop=="TAG":
						notes += "Valid stop codon found downstream!\n"
						# The last exon ends at the stop (#223: the new end went to the first exon).
						exon[locus][-1] = (int(exon[locus][-1][0]), int(exon[locus][-1][1])+a*3, exon[locus][-1][2])
						cdsSeq = ""
						for item in exon[locus]:
							cdsSeq+=genomeSeq[int(item[0])-1:int(item[1])]
						foundStopCodon = True
						notes += "- Stop codon refined "+_codons(a)+" downstream\n"
						break
				else:   # ran out of its window without a start, a stop or the genome's edge (#260)
					notes += "- No stop codon within "+_codons(_window(sequence, cdsSeq))+" downstream!\n"

		else: # *********************** Negative Strand
			if not cdsSeq[-3:]=="TGA" and not cdsSeq[-3:]=="TAA" and not cdsSeq[-3:]=="TAG":
				notes += "- Looking for stop codon downstream....\n"
				foundStopCodon = False   # as the other three stop searches: it stayed True, so a stop not found was a valid ORF (#260)
				for a in range(_window(sequence, cdsSeq)):
					newStop = _codon_at(genomeSeq, int(exon[locus][0][0])-1-a*3-3, int(exon[locus][0][0])-1-a*3, reverse=True)
					if newStop is None:   # the genome's edge: not found (#212)
						notes += "- Reached the genome's edge while searching for stop codon downstream!\n"
						break
					if newStop == "TAA" or newStop=="TGA" or newStop=="TAG":
						notes += "Valid stop codon found downstream!\n"
						exon[locus][0]=(int(exon[locus][0][0])-a*3,exon[locus][0][1],exon[locus][0][2])
						cdsSeq = ""
						for b in range(len(exon[locus])-1,-1,-1):
							cdsSeq+=reverse_complement(genomeSeq[ int(exon[locus][b][0])-1: int(exon[locus][b][1]) ])
						foundStopCodon = True
						notes += "- Stop codon refined "+_codons(a)+" downstream\n"
						break
				else:   # ran out of its window without a start, a stop or the genome's edge (#260)
					notes += "- No stop codon within "+_codons(_window(sequence, cdsSeq))+" downstream!\n"

	if foundStartCodon == True and foundStopCodon == True and numCodonRefines <5 and _fits_a_model(cdsSeq, modelLengths) : # Write gff and cds file ********************
		#  ******************* Check CDS integrity
		cdsSeq, exon[locus], kind, gffNote, lines = _check_cds(cdsSeq, exon[locus], locus, hitModels, bestProt, sequence)
		stop = kind == SHORTENED or (foundStopCodon and _codon_after(genomeSeq, exon[locus]) in ("TAA", "TGA", "TAG"))
		cdsGood = kind != PSEUDOGENE
		notes += _outcome(locus, kind, "A valid ORF has been found for gene "+locus+"!\n")+lines

		_write_gene(gffFile, cdsFile, assemblyName, genomeSeq, locus, exon[locus], stop, "CDS", kind, gffNote, firstPass=True)

		warnFile.write(notes+_frameshift_notes(warnings)+"\n")

	else:
		notes += "The prediction was not successful! Now attempting a refinement....\n"

		log("Annotation needs refinement....\n")

		exResult.close()
		#  ***************************************************************************
		#  ************************* Annotation refinement ***************************
		#  ***************************************************************************

		failed = _exonerate(runner, logFile, locus, ["--model", "protein2genome", "tempFasta.fasta", genomeName, "--showtargetgff",
		                    "-s", "0", "-n", "1", "--refine", "full", "--forcegtag", "--minintron", "35", "--maxintron", "10000"], REFINED)
		if failed:   # the first pass's model, written as a refinement that fails its checks is (#418)
			remove_files(REFINED)
			cdsSeq, exon[locus], kind, gffNote, lines = _check_cds(cdsSeq, exon[locus], locus, hitModels, bestProt, sequence)
			stop = kind == SHORTENED or (foundStopCodon and _codon_after(genomeSeq, exon[locus]) in ("TAA", "TGA", "TAG"))
			kind = kind if kind == PSEUDOGENE else INCOMPLETE
			warnFile.write(locus+": exonerate's refinement "+failed+"; the first pass's model is written, as "
			               +("a pseudogene" if kind == PSEUDOGENE else "an incomplete gene")+"\n"+lines+_frameshift_notes(warnings))
			_write_gene(gffFile, cdsFile, assemblyName, genomeSeq, locus, exon[locus], stop, "misc_feature", kind, gffNote)
			found[kind].append(locus)
			found[EXONERATE_FAILED].append(locus)
			if warnings:
				found[FRAMESHIFTS].append(locus)
			return
		os.replace(REFINED, "outputExonerate")
		warnings = []   # the first pass's model is thrown away: its frameshifts with it (#190)

		#Check Exonerate output *****************************************************************
		#Check the proteins gave a match in the target genome
		exResult = open("outputExonerate")
		line = exResult.readline().rstrip()
		while not "Query range:" in line:
			raw = exResult.readline()
			if raw == "":   # the end of the file: no alignment (#186: readline() gives "", never None)
				exResult.close()
				raise MissingLocus(locus)
			line = raw.rstrip()
		exResult.close()

		#Reconstruct Exons  **********************************************************************
		exon = {locus: _exonerate_exons("outputExonerate", locus, warnings)}

		#Reconstruct CDS  ***********************************************************
		cdsSeq = ""
		if exon[locus][0][2] == "+":  # ************* Positive strand
			for item in exon[locus]:
				cdsSeq += genomeSeq[int(item[0]) -
									1:int(item[1])]
			cdsSeq += _codon_at(genomeSeq, int(item[1]), int(item[1])+3) or ""   # nothing at the genome's edge (#324)

		else:  # *********************** Negative Strand
			for a in range(len(exon[locus])-1, -1, -1):
				cdsSeq += reverse_complement(
					genomeSeq[int(exon[locus][a][0])-1: int(exon[locus][a][1])])
			cdsSeq += _codon_at(genomeSeq, int(exon[locus][a][0])-4, int(exon[locus][a][0])-1, reverse=True) or ""

		# Check CDS integrity *********************************************************
		foundStartCodon = True
		foundStopCodon = True
		searched = False   # a refinement that searched writes its notes; one that didn't, only the outcome (#246)
		if not is_start(cdsSeq[:3], locus) or not (cdsSeq[-3:] == "TGA" or cdsSeq[-3:] == "TAA" or cdsSeq[-3:] == "TAG"):

			notes += "Either the start or the stop codon was not found. Searching nearby....\n"

			# Look for ATG at the beginning of the sequence or closely ********************
			if exon[locus][0][2] == "+":  # ************* Positive strand
				if not is_start(cdsSeq[:3], locus):
					foundStartCodon = False
					notes += "- Looking for start codon upstream....\n"   # as the negative strand (#251)
					for a in range(_window(sequence, cdsSeq)):
						newStart = _codon_at(genomeSeq, int(exon[locus][0][0])-1-a*3-3, int(exon[locus][0][0])-1-a*3)
						if newStart is None:   # the genome's edge: not found (#212)
							foundStartCodon = False
							notes += "- Reached the genome's edge while searching for start codon upstream!\nStart codon could not be found upstream\n"
							break
						if is_start(newStart, locus):
							notes += "Valid start codon found upstream!\n"
							exon[locus][0] = (
								int(exon[locus][0][0])-a*3-3, exon[locus][0][1], exon[locus][0][2])
							cdsSeq = ""
							for item in exon[locus]:
								cdsSeq += genomeSeq[int(
									item[0])-1:int(item[1])]
							foundStartCodon = True
							notes += "- Start codon refined "+_codons(a)+" upstream\n"
							numCodonRefines = a
							break
						if newStart == "TGA" or newStart == "TAA" or newStart == "TAG":
							foundStartCodon = False
							notes += "- Found a stop codon while searching for start codon upstream!\nStart codon could not be found upstream\n"
							break
					else:   # ran out of its window without a start, a stop or the genome's edge (#260)
						notes += "- No start codon within "+_codons(_window(sequence, cdsSeq))+" upstream!\nStart codon could not be found upstream\n"
					#If the new start codon was not found in the region upstream then the downstream region is searched
					if foundStartCodon == False:
						notes += "- Looking for start codon downstream....\n"
						for a in range(_window(sequence, cdsSeq)):
							# As pass 1's (#223: the slice's ends were swapped, so every codon was "" and
							# no start was ever found; the start moved to +a*3+3, the note said "upstream"; now pass 2's
							# own spelling, "dowstream", as the negative strand's).
							newStart = _codon_at(genomeSeq, int(exon[locus][0][0])-1+a*3, int(exon[locus][0][0])-1+a*3+3)
							if newStart is None:   # the genome's edge: not found (#212)
								foundStartCodon = False
								notes += "- Reached the genome's edge while searching for start codon downstream!\nStart codon could not be found downstream\n"
								break
							if is_start(newStart, locus):
								notes += "Valid start codon found downstream!\n"
								exon[locus][0] = (
									int(exon[locus][0][0])+a*3, exon[locus][0][1], exon[locus][0][2])
								cdsSeq = ""
								for item in exon[locus]:
									cdsSeq += genomeSeq[int(
										item[0])-1:int(item[1])]
								foundStartCodon = True
								notes += "- Start codon refined "+_codons(a)+" downstream\n"
								numCodonRefines = a
								break
							if newStart == "TGA" or newStart == "TAA" or newStart == "TAG":
								foundStartCodon = False
								notes += "- Found a stop codon while searching for start codon downstream!\nStart codon could not be found downstream\n"
								break
						else:   # ran out of its window without a start, a stop or the genome's edge (#260)
							notes += "- No start codon within "+_codons(_window(sequence, cdsSeq))+" downstream!\nStart codon could not be found downstream\n"
					if foundStartCodon == False:   # as the negative strand, and pass 1 on both (#251)
						notes += "Start codon could not be found at this stage\n"

			else:  # *********************** Negative Strand
				# As the positive strand: search only if the start isn't one (#216; was always true).
				if not is_start(cdsSeq[:3], locus):
					foundStartCodon = False
					notes += "- Looking for start codon upstream....\n"
					for a in range(_window(sequence, cdsSeq)):
						newStart = _codon_at(genomeSeq, int(exon[locus][-1][1])+a*3, int(exon[locus][-1][1])+a*3+3, reverse=True)
						if newStart is None:   # the genome's edge: not found (#212)
							foundStartCodon = False
							notes += "- Reached the genome's edge while searching for start codon upstream!\nStart codon could not be found upstream\n"
							break
						if is_start(newStart, locus):
							notes += "Valid start codon found upstream!\n"
							exon[locus][-1] = (int(exon[locus][-1][0]), int(
								exon[locus][-1][1])+a*3+3, exon[locus][-1][2])
							cdsSeq = ""
							for a1 in range(len(exon[locus])-1, -1, -1):
								cdsSeq += reverse_complement(
									genomeSeq[int(exon[locus][a1][0])-1: int(exon[locus][a1][1])])
							foundStartCodon = True
							notes += "- Start codon refined "+_codons(a)+" upstream\n"
							numCodonRefines = a
							break
						if newStart == "TGA" or newStart == "TAA" or newStart == "TAG":
							foundStartCodon = False
							notes += "- Found a stop codon while searching for start codon upstream!\nStart codon could not be found upstream\n"
							break
					else:   # ran out of its window without a start, a stop or the genome's edge (#260)
						notes += "- No start codon within "+_codons(_window(sequence, cdsSeq))+" upstream!\nStart codon could not be found upstream\n"
				#If the new start codon was not found in the region upstream then the downstream region is searched
					if foundStartCodon == False:
						notes += "- Looking for start codon downstream....\n"
						for a in range(_window(sequence, cdsSeq)):
							newStart = _codon_at(genomeSeq, int(exon[locus][-1][1])-a*3-3, int(exon[locus][-1][1])-a*3, reverse=True)
							if newStart is None:   # the genome's edge: not found (#212)
								foundStartCodon = False
								notes += "- Reached the genome's edge while searching for start codon downstream!\nStart codon could not be found downstream\n"
								break
							if is_start(newStart, locus):
								notes += "Valid start codon found downstream!\n"
								exon[locus][-1] = (int(exon[locus][-1][0]), int(exon[locus][-1][1])-a*3, exon[locus][-1][2])
								cdsSeq = ""
								for a1 in range(len(exon[locus])-1, -1, -1):
									cdsSeq += reverse_complement(
										genomeSeq[int(exon[locus][a1][0])-1: int(exon[locus][a1][1])])
								foundStartCodon = True
								notes += "- Start codon refined "+_codons(a)+" downstream\n"
								numCodonRefines = a
								break
							if newStart == "TGA" or newStart == "TAA" or newStart == "TAG":
								foundStartCodon = False
								notes += "- Found a stop codon while searching for start codon downstream!\nStart codon could not be found downstream\n"
								break
						else:   # ran out of its window without a start, a stop or the genome's edge (#260)
							notes += "- No start codon within "+_codons(_window(sequence, cdsSeq))+" downstream!\nStart codon could not be found downstream\n"
					if foundStartCodon == False:
						notes += "Start codon could not be found at this stage\n"

			# Look for Stop codon at the end of the sequence or closely ********************
			if exon[locus][0][2] == "+":  # ************* Positive strand
				if not cdsSeq[-3:] == "TGA" and not cdsSeq[-3:] == "TAA" and not cdsSeq[-3:] == "TAG":
					notes += "- Looking for stop codon downstream....\n"
					foundStopCodon = False
					for a in range(_window(sequence, cdsSeq)):
						newStop = _codon_at(genomeSeq, int(exon[locus][-1][1])+a*3, int(exon[locus][-1][1])+a*3+3)
						if newStop is None:   # the genome's edge: not found (#212)
							notes += "- Reached the genome's edge while searching for stop codon downstream!\n"
							break
						if newStop == "TAA" or newStop == "TGA" or newStop == "TAG":
							notes += "Valid stop codon found downstream!\n"
							# The last exon ends at the stop (#223: the new end went to the first exon).
							exon[locus][-1] = (int(exon[locus][-1][0]), int(exon[locus][-1][1])+a*3, exon[locus][-1][2])
							cdsSeq = ""
							for item in exon[locus]:
								cdsSeq += genomeSeq[int(
									item[0])-1:int(item[1])]
							foundStopCodon = True
							notes += "- Stop codon refined "+_codons(a)+" downstream\n"
							break
					else:   # ran out of its window without a start, a stop or the genome's edge (#260)
						notes += "- No stop codon within "+_codons(_window(sequence, cdsSeq))+" downstream!\n"

			else:  # *********************** Negative Strand
				if not cdsSeq[-3:] == "TGA" and not cdsSeq[-3:] == "TAA" and not cdsSeq[-3:] == "TAG":
					foundStopCodon = False
					notes += "- Looking for stop codon downstream....\n"
					for a in range(_window(sequence, cdsSeq)):
						newStop = _codon_at(genomeSeq, int(exon[locus][0][0])-1-a*3-3, int(exon[locus][0][0])-1-a*3, reverse=True)
						if newStop is None:   # the genome's edge: not found (#212)
							notes += "- Reached the genome's edge while searching for stop codon downstream!\n"
							break

						if newStop == "TAA" or newStop == "TGA" or newStop == "TAG":
							notes += "Valid stop codon found downstream!\n"

							exon[locus][0] = (
								int(exon[locus][0][0])-a*3, exon[locus][0][1], exon[locus][0][2])

							cdsSeq = ""
							for b in range(len(exon[locus])-1, -1, -1):
								cdsSeq += reverse_complement(
									genomeSeq[int(exon[locus][b][0])-1: int(exon[locus][b][1])])
							foundStopCodon = True
							notes += "- Stop codon refined "+_codons(a)+" downstream\n"
							break
					else:   # ran out of its window without a start, a stop or the genome's edge (#260)
						notes += "- No stop codon within "+_codons(_window(sequence, cdsSeq))+" downstream!\n"

			searched = True

		# Write gff and cds file ********************
		if foundStartCodon == True and foundStopCodon == True and _fits_a_model(cdsSeq, modelLengths):

			# The block is written once, at the end (#246): it was written here, then again in full when
			# the CDS failed its check, with a second wording of this line.
			#  ******************* Check CDS integrity
			cdsSeq, exon[locus], kind, gffNote, lines = _check_cds(cdsSeq, exon[locus], locus, hitModels, bestProt, sequence)
			stop = kind == SHORTENED or (foundStopCodon and _codon_after(genomeSeq, exon[locus]) in ("TAA", "TGA", "TAG"))
			cdsGood = kind != PSEUDOGENE
			outcome = _outcome(locus, kind, "A valid ORF for gene "+locus+" after prediction refinement!\n")+lines
			notes += outcome

			if not cdsGood:
				warnFile.write(notes+_frameshift_notes(warnings))   # the CDS check's lines are in notes
			_write_gene(gffFile, cdsFile, assemblyName, genomeSeq, locus, exon[locus], stop, "CDS", kind, gffNote)

		else:
			#  ******************* Check CDS integrity
			cdsSeq, exon[locus], kind, gffNote, lines = _check_cds(cdsSeq, exon[locus], locus, hitModels, bestProt, sequence)
			stop = kind == SHORTENED or (foundStopCodon and _codon_after(genomeSeq, exon[locus]) in ("TAA", "TGA", "TAG"))
			kind = kind if kind == PSEUDOGENE else INCOMPLETE
			cdsGood = kind != PSEUDOGENE
			outcome = _outcome(locus, kind, "An incomplete ORF for gene "+locus+" after prediction refinement!\n")+lines
			notes += outcome

			if not cdsGood:
				warnFile.write(notes+_frameshift_notes(warnings))   # the CDS check's lines are in notes
			_write_gene(gffFile, cdsFile, assemblyName, genomeSeq, locus, exon[locus], stop, "misc_feature", kind, gffNote)

		if cdsGood:   # a failed CDS's block was written above, frameshifts included (#190)
			warnFile.write((notes if searched else outcome)+_frameshift_notes(warnings))

	if kind is not None:   # what was written, by either pass (#302)
		found[kind].append(locus)
	if warnings:
		found[FRAMESHIFTS].append(locus)



def _input_copy(ctx, file2Annotate):
	"""The genome every tool gets: a copy in the scratch folder's input/ subfolder, where makeblastdb
	and the lncRNA step write their BLAST databases, never beside the user's genome, whose folder may be
	read-only (#160). In a subfolder, so _deliver's <genome file name>* can't see it. Always called
	genome.fasta, as makeblastdb can't read a file with a space in its name (#284). Its sequence is in
	capitals, as codons are compared in capitals: a gene in lowercase had no start or stop (#303). Stage
	"gene models", the first to read the genome, as before."""
	ctx.stage = "gene models"
	remove_all("input")
	os.mkdir("input")
	copy = os.path.join("input", "genome.fasta")
	with open(file2Annotate, "rb") as source, open(copy, "wb") as fh:   # bytes: any encoding, any line ending
		for line in source.read().splitlines(keepends=True):
			fh.write(line if line.startswith(b">") else line.upper())
	return copy


def _write_paragraph(warnFile, text):
	"""A locus's warnings as one paragraph: no blank line before it, one after (#246). Its writes ended
	with none, one or two newlines, so the next locus's messages could join its paragraph."""
	text = text.strip("\n")
	if text:
		warnFile.write(text+"\n\n")


def _gene_models(ctx, genomeName, prot2map, file2AnnotateName, gffFile, warnFile, cdsFile, logFile, runner,
                 installationDirectory, log):
	"""Stage "gene models": every locus in proteinDB/, in sorted file-name order (#246)."""
	ctx.stage = "gene models"
	check_genome(genomeName, file2AnnotateName)

	remove_files(installationDirectory+"src/scripts/annotation/proteinDB/._*")

	# check_genome, above, has made sure there is one record (#225). Bound before the loop anyway, as
	# _annotate_locus needs them (#136).
	genomeSeq = assemblyName = None
	for seq_record in SeqIO.parse(genomeName,"fasta"):
		genomeSeq = str(seq_record.seq)
		assemblyName = str(seq_record.id)

	# Sorted: listdir()'s order is the filesystem's, so it differed between machines (#246).
	onlyfiles = [f for f in sorted(listdir(installationDirectory+"src/scripts/annotation/proteinDB/")) if isfile(join(installationDirectory+"src/scripts/annotation/proteinDB/", f))]
	for f in onlyfiles:
		if f[-13:] == "_models.fasta":
			prot2map.append(f)

	gffFile = _CheckedGff(gffFile, len(genomeSeq or ""))   # no feature outside the genome (#212)
	# The BLAST database every locus's tblastn searches: built once per genome, beside the copy (#160).
	runner.run("makeblastdb", "-dbtype", "nucl", "-in", genomeName)
	missing, found = [], defaultdict(list)
	for f in prot2map:   # every locus: none ends the loop (#167)
		paragraph = io.StringIO()   # the locus's warnings, written as one paragraph (#246)
		try:
			_annotate_locus(f, genomeName, genomeSeq, assemblyName, file2AnnotateName, gffFile, paragraph, cdsFile,
			                logFile, runner, installationDirectory, log, found)
		except MissingLocus as gone:   # a missing gene: skipped, the others annotated (#186)
			message = gone.message
			paragraph.write(message+"\n")
			logFile.write(message+"\n")
			log(message+"\n")
			missing.append(gone.locus)
		_write_paragraph(warnFile, paragraph.getvalue())
	_record_missing(ctx, missing)
	_record_genes(ctx, found)
	_record_exonerate_failures(ctx, found)
	remove_files("tempFasta.fasta", "outputExonerate", REFINED, "outputBlast.txt")



def _proteins(ctx, suffixName, gffFile, warnFile, cdsFile, protFile):
	"""Stage "proteins": close the gene-model files and translate the CDSs that aren't pseudogenes: their
	name lines say "Pseudo" (#302: the check was for "pseudo", so every pseudogene had a protein here)."""
	ctx.stage = "proteins"

	#Annotate lncRNA

	cdsFile.close()
	gffFile.close()
	warnFile.close()

	#Translate valid cds in proteins

	sequences = SeqIO.to_dict(SeqIO.parse(suffixName+"_cds.fasta","fasta"))

	for seq in sequences:
		if not "Pseudo" in str(sequences[seq].description):
			protSeq = translate_cds(str(sequences[seq].seq), sequences[seq].id)   # Met for a known alternative start (#216)
			protFile.write(">"+str(sequences[seq].description)+"\n"+str(protSeq)+"\n")

	protFile.close()



def _refine_gff(suffixName):
	"""Still stage "proteins": rewrite the GFF with one gene and mRNA line per locus, spanning its exons."""

	##refine gff file
	geneInfo = {}
	mRNAInfo = {}
	cdsInfo = {}
	cdsExons = {}
	geneCoord = {}
	geneDirection = {}
	exonCoordAll = {}

	inputFileGFF = suffixName+"_annotation.gff"

	infileGFF = open(inputFileGFF)
	line = infileGFF.readline()
	fields = line.split("\t")
	genomeName = fields[0]
	infileGFF.close()

	infileGFF = open(inputFileGFF)
	while True:
		line = infileGFF.readline().rstrip()
		if not line:
			break
		fields = line.split("\t")

		if fields[2] == "gene":
			infoField = fields[-1]
			if  infoField[:4]=="note":
				infoField = fields[-2]
			locus = ((infoField.split("ID="))[-1].split("_"))[0]
			if not locus in geneInfo:
				geneInfo[locus] = infoField

			if not locus in geneDirection:
				geneDirection[locus]  = (fields[5],fields[6],fields[7])

		if fields[2] == "mRNA":
			infoField = fields[-1]
			if infoField[:4]=="note":
				infoField = fields[-2]
			locus = ((infoField.split("ID="))[-1].split("_"))[0]
			if not locus in mRNAInfo:
				mRNAInfo[locus] = infoField

		if fields[2] == "CDS":
			infoField = fields[-1]
			if infoField[:4]=="note":
				infoField = fields[-2]
			locus = ((infoField.split("ID="))[-1].split("_"))[0]

			if not locus in cdsInfo:
				cdsInfo[locus] = []
			if int(fields[3]) > int(fields[4]):
				temp =  fields[3]
				fields[3] = fields[4]
				fields[4] = temp

			if not locus in exonCoordAll:
				exonCoordAll[locus] = []
			exonCoordAll[locus].append(int(fields[3]))
			exonCoordAll[locus].append(int(fields[4]))

			newCDSLine = ""
			for a in fields:
				newCDSLine +=a+"\t"

			cdsInfo[locus].append(newCDSLine)

		if fields[2] == "misc_feature":
			infoField = fields[-1]
			if infoField[:4]=="note":
				infoField = fields[-2]
			locus = ((infoField.split("ID="))[-1].split("_"))[0]

			if not locus in cdsInfo:
				cdsInfo[locus] = []
			if int(fields[3]) > int(fields[4]):
				temp =  fields[3]
				fields[3] = fields[4]
				fields[4] = temp

			if not locus in exonCoordAll:
				exonCoordAll[locus] = []
			exonCoordAll[locus].append(int(fields[3]))
			exonCoordAll[locus].append(int(fields[4]))

			newCDSLine = ""
			for a in fields:
				newCDSLine +=a+"\t"

			cdsInfo[locus].append(newCDSLine)

	for cds in exonCoordAll:
		geneCoord[cds] = (min(exonCoordAll[cds]),max(exonCoordAll[cds]))

	#rewrite the gfffile
	outfile = open("temp140875.gff","w")
	for locus in geneCoord:
		outfile.write(genomeName+"\tGRACy\tgene\t"+str(geneCoord[locus][0])+"\t"+str(geneCoord[locus][1])+"\t")
		for item in geneDirection[locus]:
			outfile.write(item+"\t")
		outfile.write(geneInfo[locus]+"\n")

		if not "misc_feature" in cdsInfo[locus][0]:
			outfile.write(genomeName+"\tGRACy\tmRNA\t"+str(geneCoord[locus][0])+"\t"+str(geneCoord[locus][1])+"\t")
			for item in geneDirection[locus]:
				outfile.write(item+"\t")
			outfile.write(mRNAInfo[locus]+"\n")

		for cds in cdsInfo[locus]:
			outfile.write(cds+"\n")

	outfile.close()
	os.replace("temp140875.gff", suffixName+"_annotation.gff")

	infileGFF.close()



def _lncrna(ctx, genomeName, suffixName, runner, installationDirectory):
	"""Stage "lncRNA": lncRNA_annotation.py, appended to the CDS and GFF files. An RNA that it left out is
	reported in the warnings file, after the genes, and in the batch summary (#304)."""
	ctx.stage = "lncRNA"
	runner.run("python3", installationDirectory+"src/scripts/annotation/lncRNA_annotation.py",
			   "-f", installationDirectory+"src/scripts/annotation/proteinDB/lncRNAs.fasta",
			   "-i", genomeName, "-o", "lncRNA140875", "-d", installationDirectory)
	concat_files("temp_cds.fasta", suffixName+"_cds.fasta", "lncRNA140875_lncrna_seqs.fasta")
	concat_files("temp_gff.gff", suffixName+"_annotation.gff", "lncRNA140875_lncrna_gff3.gff")
	os.replace("temp_cds.fasta", suffixName+"_cds.fasta")

	os.replace("temp_gff.gff", suffixName+"_annotation.gff")

	with open("lncRNA140875_lncrna_left_out.txt") as fh:
		leftOut = sorted(line.rstrip("\n").split("\t") for line in fh)
	with open(suffixName+"_annotationWarnings.txt", "a") as warnFile:
		for rna, why in leftOut:
			_write_paragraph(warnFile, rna+" was left out: "+why)
	if leftOut:
		ctx.warnings.append("%d %s not annotated: %s" % (len(leftOut), "RNA" if len(leftOut) == 1 else "RNAs",
		                                                 ", ".join(rna for rna, _ in leftOut)))

	remove_all("lncRNA140875*", "outputBlast.txt", "tempFasta.fasta")



def _deliver(ctx, suffixName, outputFolder):
	"""Stage "outputs": the genome's files (<genome file name>*) to the batch folder."""
	ctx.stage = "outputs"
	# was `mv <genome>* <outputFolder>`; escaped, as a file name may have [, * or ? in it (#284)
	for path in sorted(glob.glob(glob.escape(suffixName)+"*")):
		shutil.move(path, os.path.join(outputFolder, os.path.basename(path)))



def _annotate_genome(file2Annotate, ctx, settings, log, outputFolder, on_sample=None):
	"""One genome's setup and stages, in the scratch folder; its outputs go to outputFolder."""
	installationDirectory = settings.installation_directory
	file2AnnotateName = (file2Annotate.split("/"))[-1]
	if on_sample is not None: on_sample(file2Annotate)

	log("Starting annotation on sample "+file2AnnotateName+"....\n")

	prot2map = []
	suffixName = (file2Annotate.split("/"))[-1]   # the output names come from the user's file name

	gffFile = open(suffixName+"_annotation.gff","w") #To change from the command line
	warnFile = open(suffixName+"_annotationWarnings.txt","w") #To change from the command line
	cdsFile = open(suffixName+"_cds.fasta","w") #To change from the command line
	protFile = open(suffixName+"_proteins.fasta","w") #To change from the command line
	ctx.files += [gffFile, warnFile, cdsFile, protFile]
	# All genomes share the output folder, so the FAILED marker is named per genome. The logs
	# are written there directly (they survive a failure); the annotation files are moved
	# there only when the genome succeeds.
	ctx.name = suffixName
	ctx.sample_dir = outputFolder
	ctx.details = suffixName+"_annotationWarnings.txt"   # what the batch summary's warnings point to (#302)
	ctx.marker_name = suffixName+"_FAILED"
	remove_files(glob.escape(os.path.join(outputFolder, ctx.marker_name)))   # a re-run starts without the old marker
	logFile = open(os.path.join(outputFolder, suffixName+"_logFile.txt"), "w")
	ctx.files.append(logFile)
	ctx.logFile = logFile
	toolsLog = os.path.join(outputFolder, suffixName+"_tools.log")
	open(toolsLog, "w").close()
	runner = ToolRunner(installationDirectory, log=SampleLog(logFile, toolsLog))
	genomeName = _input_copy(ctx, file2Annotate)
	_gene_models(ctx, genomeName, prot2map, file2AnnotateName, gffFile, warnFile, cdsFile, logFile, runner,
	             installationDirectory, log)
	_proteins(ctx, suffixName, gffFile, warnFile, cdsFile, protFile)
	_refine_gff(suffixName)
	_lncrna(ctx, genomeName, suffixName, runner, installationDirectory)
	remove_all("input")   # the copy and its BLAST databases
	_deliver(ctx, suffixName, outputFolder)

def annotate_genome(genome, settings, log=print):
	"""Annotate one genome: its outputs go to settings.batch_dir. Works in settings.scratch_dir.
	Raises whatever made the genome fail, after closing its files. Gives the caller's working
	directory back either way."""
	ensure_tool_path(settings.installation_directory)
	outputFolder = os.path.abspath(settings.batch_dir)
	os.makedirs(outputFolder, exist_ok=True)
	ctx = batch.SampleContext(os.path.basename(genome))
	here = os.getcwd()
	try:
		os.chdir(settings.scratch_dir)
		_annotate_genome(genome, ctx, settings, log, outputFolder)
	finally:
		ctx.close()
		os.chdir(here)


def annotate_one(genome, settings, log=print, on_sample=None):
	"""Annotate one genome as the batch does, and return its batch.SampleResult (#234): a failed
	genome gets its <genome file name>_FAILED marker and a log line, and doesn't raise; a completed one
	keeps its warnings. `on_sample(genome)` is called as it starts. The inputs aren't checked here
	(check_inputs). Works in settings.scratch_dir and gives the caller's working directory back."""
	outputFolder = os.path.abspath(settings.batch_dir)
	os.makedirs(outputFolder, exist_ok=True)
	ctx = batch.SampleContext((genome.split("/"))[-1])
	here = os.getcwd()
	try:
		os.chdir(settings.scratch_dir)
		_annotate_genome(genome, ctx, settings, log, outputFolder, on_sample)
		return batch.record_success(ctx)
	except Exception as exc:   # not KeyboardInterrupt / SystemExit: those still stop the run
		result = batch.record_failure(ctx, exc, traceback.format_exc())
		log("\n\nGenome "+ctx.name+" FAILED in stage "+ctx.stage+": "+batch.short_reason(exc)+"\n")
		return result
	finally:
		ctx.close()
		os.chdir(here)


def annotate_batch(genomes, settings, log=print, on_sample=None):
	"""Annotate every genome in turn, in the order given; return one batch.SampleResult each
	(ADR-0004 decision 2).

	The inputs are checked first (check_inputs): with any problem, ValueError lists them all and
	nothing runs or is written. A genome that fails gets a <genome file name>_FAILED marker and an
	ok=False result, and the batch moves on. At the end batch_summary.txt is written to the batch
	folder. `on_sample(genome)` is called as each genome starts, before anything else. Works in
	settings.scratch_dir and gives the caller's working directory back.
	"""
	problems = check_inputs(genomes, settings)
	if problems:
		raise ValueError("\n".join(p.text for p in problems))
	ensure_tool_path(settings.installation_directory)

	outputFolder = os.path.abspath(settings.batch_dir)
	os.makedirs(outputFolder, exist_ok=True)
	here = os.getcwd()
	try:
		os.chdir(settings.scratch_dir)
		workingDirectory = os.getcwd()

		results = []
		for file2Annotate in genomes:
			# Every genome starts from the batch's folder, and one failed genome never stops the batch.
			os.chdir(workingDirectory)
			results.append(annotate_one(file2Annotate, settings, log, on_sample))
		os.chdir(workingDirectory)

		log("\n\nAnnotations completed!\n")
		summary = batch.format_summary(results)
		batch.write_summary(outputFolder, results)
		print(summary)
		return results
	finally:
		os.chdir(here)
