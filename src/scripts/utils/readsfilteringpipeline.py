"""The reads filtering pipeline, run without a window (#133, ADR-0007).

`filter_batch` runs a batch of read pairs; `filter_sample` runs one. They take the pairs (paths of
read 1 and read 2, paired by the caller) and the **run settings** (`RunSettings`), report progress
through a `log` callable (default `print`), and `filter_batch` returns `batch.SampleResult`s. The
reads filtering window (`readsFilteringQt.py`) is a thin layer over them; the smoke harness and
scripts call them directly. Nothing here imports Qt, numpy or matplotlib (the coverage plots import
them when they're drawn).

The pipeline was moved here from the window's `runTool` without changing its logic (#133): the
sample's steps are still one function, and it still works with relative paths in the **scratch
folder**, which it changes into and gives back. Its outputs go to the **batch folder**.
"""

import glob
import os
import shutil
import traceback
from collections import namedtuple
from dataclasses import dataclass

# GRACy's bundled conda bins must be on PATH before any tool runs (#33). See toolpath.py.
from toolpath import ensure_tool_path
# Tools run through the command runner (#46, ADR-0004): a failure raises and fails that sample.
from toolrunner import ToolRunner, SampleLog, remove_files
# Each sample's reads are checked before any tool reads them (#86, ADR-0006).
from fastqcheck import check_pair
from alignment import align_pe
from bamfastq import bam_to_fastq
from shellfree import average_depth, count_lines   # were `| awk` and `| wc -l` stages
from percent import format_percent   # summary percentages, rounded to 2 decimals (#75)
from readpairs import get_prefix
import batch
import polygdecision


# Length of the HCMV reference genome (bp), used to turn aligned breadth into a
# coverage percentage (#75; was a fraction). Defined once and shared by both coverage calculations (BUG-5,
# issue #6); was previously hardcoded as a magic number at each site.
HCMV_GENOME_SIZE = 235646.0


# The shortest adapter accepted (#288): Trim Galore given a 5-base one removed 7% of the bases of reads
# with no adapter, and a 3-base one 73%.
MIN_ADAPTER = 6


def filtered_reads_label(hostRemoval, trimming):
	"""What the reads are after the filtering steps that ran, for the summary rows of their Merlin
	alignment (#76): e.g. "reads after host reads removal and adaptor trimming"; None if neither ran
	(the filtered reads would then be the original reads)."""
	steps = [name for name, on in (("host reads removal", hostRemoval), ("adaptor trimming", trimming)) if on]
	return "reads after " + " and ".join(steps) if steps else None


@dataclass(frozen=True)
class RunSettings:
	"""How a batch runs: what the window's widgets set (#133). The pairs are the batch's other input."""
	threads: int
	batch_dir: str              # the batch folder: every sample's outputs ("Output folder"; made absolute)
	host_removal: bool
	name_recoding: bool
	trimming: bool
	deduplication: bool
	merlin_alignment: bool
	installation_directory: str
	scratch_dir: str            # the scratch folder: the pipeline works here, with relative paths
	adapter1: str = ""          # both, or neither ("") to let trim_galore detect them (#288)
	adapter2: str = ""
	poly_g: str = "auto"        # poly-G trimming: "auto" (polygdecision decides per sample), "on" or "off" (#417)
	bowtie_index: str = ""      # the host index's .rev.1.bt2 file, as chosen; the suffix is stripped
	recoding_file: str = ""     # two tab-separated columns: file name, new file name


# A problem with the inputs, as the window's Warning dialog shows it: its text and detail text.
Problem = namedtuple("Problem", "text detail")


def _suffix(settings):
	"""What the outputs' names say was done to the reads, before deduplication."""
	return ("_nh" if settings.host_removal else "") + ("_tr" if settings.trimming else "")


def reads_files(prefix, settings):
	"""The names of the reads files a sample delivers (#287): the filtered pair, and with
	deduplication the deduplicated pair. The steps write these names and check_inputs compares them."""
	filtered = prefix + _suffix(settings)
	pairs = [(filtered+"_1.fastq", filtered+"_2.fastq")]
	if settings.deduplication:
		pairs.append((filtered+"_dd_1.fastq", filtered+"_dd_2.fastq"))
	return pairs


def check_inputs(pairs, settings):
	"""The checks made before a batch runs, in order; returns their problems (none: good to run)."""
	problems = []
	if not pairs:
		problems.append(Problem("No fastq files has been selected.",
		                        "You should select at least one paired end reads dataset.\n "))
	if settings.batch_dir.strip() == "":   # a blank entry: no folder chosen (#150)
		problems.append(Problem("An output folder should be selected.",
		                        "You should open the folder where all the produced output files will be saved"))
	if settings.recoding_file == "" and settings.name_recoding:
		problems.append(Problem("A valid recoding table should be provided",
		                        "It seems like you chose to recode the your sequencing data filenames but you did not provide any recoding table file.\n You should select a file reporting two tab separated columns (see manual) "))
	if settings.recoding_file != "" and settings.name_recoding:
		problem = _recoding_table_problem(pairs, settings.recoding_file)
		if problem:
			problems.append(problem)
	problem = _overwritten_problem(pairs, settings)
	if problem:
		problems.append(problem)
	adapters = [a for a in (settings.adapter1, settings.adapter2) if a != ""]
	if settings.trimming and adapters:   # without trimming they aren't used (#288)
		if any(set(a) - set("agctAGCT") for a in adapters):
			problems.append(Problem("One of the adapter contains non-canonical DNA bases",
			                        "Only bases A, G, C and T are allowed in the adapter string "))
		if len(adapters) == 1:
			problems.append(Problem("Only one adapter was given",
			                        "Give both, or leave both blank to let Trim Galore detect them. If they are the same, enter it twice."))
		if any(len(a) < MIN_ADAPTER for a in adapters):
			problems.append(Problem("An adapter is too short",
			                        "An adapter needs at least %d bases: a shorter one also matches real sequence by chance." % MIN_ADAPTER))
	if settings.bowtie_index == "" and settings.host_removal:
		problems.append(Problem("A valid bowtie2 index for the human reference genome should be specified",
		                        "It seems like you chose to remove the human reads but no bowtie2 index for the human reference genome was specified. Please select the file ending with the suffix \".rev.1.bt2\" "))
	return problems


def read_recoding_table(path):
	"""The recoding table (#146): two tab-separated columns per line, a file name and the new file name
	its outputs take. Returns (codes, problems): codes maps each first column's basename to its new
	names, in table order, each once; problems are lines without a tab ("line N has no tab: ..."). Blank
	lines are skipped (they used to end the table), as are columns after the second. A table that
	can't be read gives (None, [its error])."""
	try:
		with open(path) as table:
			lines = table.read().split("\n")
	except (OSError, UnicodeDecodeError) as error:
		return None, ["%s: %s" % (path, error)]
	codes, problems = {}, []
	for number, line in enumerate(lines, 1):
		line = line.rstrip()
		if not line:
			continue
		if "\t" not in line:
			problems.append("line %d has no tab: %s" % (number, line))
			continue
		fields = line.split("\t")
		names = codes.setdefault(fields[0].split("/")[-1], [])
		if fields[1] not in names:
			names.append(fields[1])
	return codes, problems


# The recoding table's faults, in the order check_inputs names the first one found (#146).
_TABLE_FAULTS = (
	"The recoding table can't be read",
	"Some lines of the recoding table have no tab",
	"Some selected files aren't in the recoding table",
	"Some new names in the recoding table aren't read 1 names",
	"Two selected samples get the same new name",
	"A selected file is listed twice in the recoding table with different new names",
)


def _recoding_table_problem(pairs, path):
	"""One Problem for everything wrong with the recoding table, or None. Only the rows for the
	selected read-1 files are checked for names, so one table can serve many batches."""
	codes, lines = read_recoding_table(path)
	faults = {0: lines} if codes is None else {1: lines}
	if codes is not None:
		missing, not_read1, twice, samples = [], [], [], {}
		for one, _ in pairs:
			name = one.split("/")[-1]
			new = codes.get(name)
			if not new:
				missing.append("%s: not in the table" % name)
			elif len(new) > 1:
				twice.append("%s: listed as %s" % (name, ", ".join(new)))
			elif get_prefix(new[0]) is None:
				not_read1.append("%s: %s isn't a read 1 name" % (name, new[0]))
			else:
				samples.setdefault(get_prefix(new[0]), []).append(name)
		faults[2] = missing
		faults[3] = not_read1
		faults[4] = ["%s: all become sample %s" % (", ".join(names), sample)
		             for sample, names in sorted(samples.items()) if len(names) > 1]
		faults[5] = twice
	found = [kind for kind in sorted(faults) if faults[kind]]
	if not found:
		return None
	detail = []
	for kind in found:
		detail.append(_TABLE_FAULTS[kind] + ":")
		detail.extend("  " + line for line in faults[kind])
		if kind == 3:
			detail.append("  A new name must end with _1.fastq, _R1_001.fastq, _1.fq or _R1_001.fq.")
	return Problem(_TABLE_FAULTS[found[0]], "%s\n\n%s" % (path, "\n".join(detail)))


def _overwritten_problem(pairs, settings):
	"""One Problem for every reads file this batch would replace (#287), or None: those already in the
	output folder, selected or not, and those that two samples would write. None too while the samples'
	names aren't known (a fault in the recoding table, reported by itself)."""
	if settings.name_recoding and (settings.recoding_file == "" or _recoding_table_problem(pairs, settings.recoding_file)):
		return None
	codes = read_codes(pairs, settings)
	writers = {}   # reads file -> the samples that would write it
	for one, _ in pairs:
		prefix = get_prefix(codes[one.split("/")[-1]])
		for names in reads_files(prefix, settings):
			for name in names:
				writers.setdefault(name, []).append(prefix)
	existing = []
	if settings.batch_dir.strip() != "":
		existing = [name for name in writers if os.path.lexists(os.path.join(settings.batch_dir, name))]
	shared = ["%s: %s" % (name, " and ".join(samples)) for name, samples in writers.items() if len(samples) > 1]
	detail = []
	for title, lines in (("Already in the output folder:", existing), ("Written by two selected samples:", shared)):
		if lines:
			detail += [title] + ["  " + line for line in sorted(lines)] + [""]
	if not detail:
		return None
	return Problem("Some reads files would be overwritten",
	               "\n".join(detail + ["Choose a new, empty output folder. Nothing was run."]))


def read_codes(pairs, settings):
	"""File name -> the name its outputs take: from the recoding table (check_inputs has checked
	it), or each file's own name."""
	codes = {}
	if settings.name_recoding == True:
		table, _ = read_recoding_table(settings.recoding_file)
		codes = {name: new[0] for name, new in table.items()}
	else:
		for item in pairs:
			justFile = item[0].split("/")[-1]
			if not justFile in codes:
				codes[justFile] = justFile
			justFile = item[1].split("/")[-1]
			if not justFile in codes:
				codes[justFile] = justFile
	return codes


def _statistics_rows(settings):
	"""The summary table's row names for these settings, and the filtered reads' label (#76)."""
	statisticsToReport = []
	statisticsToReport.append("Original reads")
	filteredReads = None
	numTasks = 1
	if settings.host_removal == True:
		numTasks += 4
		statisticsToReport.append("Number Reads after host reads removal")
		statisticsToReport.append("Percentage Reads after host reads removal")
	if settings.trimming == True:
		numTasks += 2
		statisticsToReport.append("Number Reads after adaptor trimming")
		statisticsToReport.append("Percentage Reads after adaptor trimming")
	if settings.deduplication == True:
		numTasks += 2
		statisticsToReport.append("Number Reads after deduplication")
		statisticsToReport.append("Percentage Reads after deduplication")
	if settings.merlin_alignment == True:
		numTasks += 5
		statisticsToReport.append("Merlin coverage for original reads")
		statisticsToReport.append("Number Original reads mapping to Merlin")
		statisticsToReport.append("Percentage Original reads mapping to Merlin")
		statisticsToReport.append("Number of bases covered by original reads")
		statisticsToReport.append("Percentage of bases covered by original reads")

		# The original reads are aligned before any filtering; the filtered reads get their own rows (#76).
		filteredReads = filtered_reads_label(settings.host_removal, settings.trimming)
		if filteredReads is not None:
			numTasks += 5
			statisticsToReport.append("Merlin coverage for "+filteredReads)
			statisticsToReport.append("Number of "+filteredReads+" mapping to Merlin")
			statisticsToReport.append("Percentage of "+filteredReads+" mapping to Merlin")
			statisticsToReport.append("Number of bases covered by "+filteredReads)
			statisticsToReport.append("Percentage of bases covered by "+filteredReads)

		if settings.deduplication == True:
			numTasks += 5
			statisticsToReport.append("Merlin coverage for deduplicated reads")
			statisticsToReport.append("Number of deduplicated reads mapping to Merlin")
			statisticsToReport.append("Percentage of deduplicated reads mapping to Merlin")
			statisticsToReport.append("Number of bases covered by deduplicated reads")
			statisticsToReport.append("Percentage of bases covered by deduplicated reads")
	return statisticsToReport, filteredReads


class _Sample:
	"""What every step of one sample needs (#161, as assembly's): fixed for the sample, and, as
	attributes, what the steps set for the later ones."""

	def __init__(self, dataset, ctx, settings, log, runner, logFile, prefix, outputFolder, datasetStatistics, filteredReads):
		self.dataset = dataset
		self.ctx = ctx
		self.settings = settings
		self.log = log
		self.runner = runner
		self.logFile = logFile
		self.prefix = prefix
		self.suffixCode = _suffix(settings)
		self.noReadsLeft = False   # set by the step that removed the last one (#289)
		self.readsFiles = reads_files(prefix, settings)   # the filtered pair, then any deduplicated one
		self.outputFolder = outputFolder
		self.datasetStatistics = datasetStatistics   # the sample's summary values: datasetStatistics[dataset]
		self.filteredReads = filteredReads           # the filtered reads' row label, or None (_statistics_rows)
		self.installationDirectory = settings.installation_directory
		self.bowtie2Ref = settings.bowtie_index


def _warn(s, text, reason):
	"""Give the completed sample a warning: in its log, the batch summary and the log area. `reason`
	says why the later modules have nothing to work on (batch.NO_...; the first one stands)."""
	s.ctx.warnings.append(text)
	s.ctx.no_reads = s.ctx.no_reads or reason
	s.logFile.write("WARNING: "+text+"\n")
	s.log("Warning: "+text)


def _count_left(s, reads1, step):
	"""The read pairs left after a step, and their two summary values. A step that leaves none gives a
	warning, and the later steps have nothing to do (#289)."""
	s.numberOfReads = count_lines(reads1)/2
	s.datasetStatistics.append(str(s.numberOfReads))
	s.datasetStatistics.append(format_percent(s.numberOfReads, s.originalReadsNumber))
	s.log( "Done!...... Number of reads: "+str(s.numberOfReads)+"")
	if s.numberOfReads == 0 and not s.noReadsLeft:
		s.noReadsLeft = True
		_warn(s, "no reads left after "+step, batch.NO_READS_LEFT)


def _merlin_statistics(s, reads1, reads2, plotName, readsNumber, description, plot):
	"""Align a read pair to Merlin and, if `plot`, plot its coverage: only the most-filtered reads are
	plotted (#400). Returns the five summary values: mean depth, reads mapping, % of readsNumber (the
	pair's own read count, #76), bases covered, % of Merlin. All 0, with no plot, when there are no reads
	or none matches HCMV (#289)."""
	if s.noReadsLeft:
		return ["0.0", "0.0", "0.00", "0.0", "0.00"]
	s.log( "Performing alignment for "+description)
	def alignmentProgress(step):
		s.log( "Done!")
		if step == "view":
			s.log( "Convert sam to bam....")
		elif step == "sort":
			s.log( "Sorting bam....")
	# The shared chain (#13); the SAM stays for the mapped-reads count below.
	align_pe(s.runner, s.installationDirectory+"data/merlinReference/hcmv", reads1, reads2, "alignment_140875", threads=str(s.settings.threads), progress=alignmentProgress)
	s.log( "Calculating coverage for "+description)
	# Was three pipes: `samtools depth -d 10000000 | awk` (mean depth) and `... | wc -l`
	# (breadth) on the same output, now one depth file read in Python (#46).
	s.runner.run("samtools", "depth", "-d", "10000000", "alignment_140875_sorted.bam", stdout="depth_140875.txt")
	s.runner.run("samtools", "depth", "-a", "-d", "10000000", "alignment_140875_sorted.bam", stdout="coverage_140875.txt")
	avCov = average_depth("depth_140875.txt")
	if avCov is None:
		avCov = 0.0
		if s.ctx.no_reads is None:   # one warning, for the first reads with none
			_warn(s, "no %s match HCMV (Merlin)" % ("reads" if description == "original reads" else description),
			      batch.NO_HCMV_READS)
		if plot:
			s.logFile.write("No coverage plot for "+description+": none of them match HCMV\n")
	elif plot:
		from coverageplot import plot_coverage   # numpy and matplotlib only when a plot is drawn (#133)
		plot_coverage("coverage_140875.txt", plotName)
	s.log( "Done!")
	s.log("Average coverage for "+description+" "+str(avCov))
	# Was `samtools view -F 4 | wc -l`: -c counts the same records.
	readsMapping = float(int(s.runner.run("samtools", "view", "-c", "-F", "4", "alignment_140875.sam")))
	breadthValue = float(count_lines("depth_140875.txt"))
	return [avCov, str(readsMapping), format_percent(readsMapping, readsNumber),
	        str(breadthValue), format_percent(breadthValue, HCMV_GENOME_SIZE)]


def _copy_reads(s):
	"""Step "copy reads": the pair into the scratch folder, headers fixed, and its read count."""
	s.ctx.stage = "copy reads"

	s.log("Starting filtering for reads in dataset "+s.prefix)

	shutil.copyfile(s.dataset[0], "tempReads_140875_1.fastq")
	shutil.copyfile(s.dataset[1], "tempReads_140875_2.fastq")
	#Check the format of the input fastq file header
	fqfile = open("tempReads_140875_1.fastq")
	header = fqfile.readline().rstrip()
	if " 1" in header:
		s.runner.run("python3", s.installationDirectory+"src/scripts/readsFiltering/utils/changeHeaderFormat.py", "tempReads_140875_1.fastq", "tempReads_140875_2.fastq")

	s.log( "Calculating the number of reads")

	lineCount = count_lines(s.dataset[0])   # was `wc -l`

	s.numberOfReads = lineCount/2
	s.originalReadsNumber = s.numberOfReads
	s.datasetStatistics.append(s.numberOfReads)

	s.log( "Done!\nNumber of reads: "+str(s.numberOfReads)+"")


def _merlin_original(s):
	"""Step "Merlin alignment (original reads)"."""
	# The original reads' Merlin statistics come from the reads as given, before host removal and
	# trimming replace tempReads_140875_* (#76); they are reported after the filtering rows.
	if s.settings.merlin_alignment == True:
		s.ctx.stage = "Merlin alignment (original reads)"
		s.originalMerlinStatistics = _merlin_statistics(s, "tempReads_140875_1.fastq", "tempReads_140875_2.fastq", s.prefix, s.originalReadsNumber, "original reads", plot=s.filteredReads is None and not s.settings.deduplication)


def _host_removal(s):
	"""Step "host removal": only the reads that don't map to the host genome are kept."""
	if s.settings.host_removal == True:
		s.ctx.stage = "host removal"

		s.log( "Removing human reads from dataset "+s.prefix)

		s.log( "Mapping reads to the host reference genome....")

		s.runner.run("bowtie2", "--local", "-x", s.bowtie2Ref.replace(".rev.1.bt2",""), "-1", "tempReads_140875_1.fastq", "-2", "tempReads_140875_2.fastq", "-p", str(s.settings.threads), "-S", "hostAlignment_140875.sam")

		s.log( "Converting alignment format for reads")

		s.runner.run("samtools", "view", "-bS", "-h", "hostAlignment_140875.sam", stdout="hostAlignment_140875.bam")

		s.log( "Done!")

		s.log( "Extracting unmapped reads")

		bam_to_fastq(s.runner, "hostAlignment_140875.bam", "unmapped_140875", which="unaligned")   # #200

		s.log( "Done!")

		os.replace("unmapped_140875_1.fastq", "tempReads_140875_1.fastq")
		os.replace("unmapped_140875_2.fastq", "tempReads_140875_2.fastq")
		remove_files("hostAlignment_140875.bam")

		s.log( "Calculating the number of host free reads")

		_count_left(s, "tempReads_140875_1.fastq", "host reads removal")


def _trimming(s):
	"""Step "trimming": trim_galore, with the adapters given (or its own detection)."""
	if s.settings.trimming == True:
		s.log( "Trimming reads for dataset "+s.prefix)

		s.ctx.stage = "trimming"
		if s.noReadsLeft:
			s.log( "Skipped: no reads left")   # trim_galore fails on empty files (#289)
		else:
			# #417: GRACy decides poly-G trimming from the user's own read 1 (polygdecision), and --poly_g forces
			# it, so Trim Galore's own detection never decides (#215: it switched on for a four-colour sample).
			polyG = polygdecision.decide(s.dataset[0], s.settings.poly_g)
			s.log("Poly-G trimming %s: %s" % ("on" if polyG.trim else "off", polyG.reason))
			polyGOption = "--poly_g" if polyG.trim else "--no_poly_g"
			s.log("Performing trim_galore")
			if s.settings.adapter1 and s.settings.adapter2:   # both or neither: check_inputs
				adpt1 = s.settings.adapter1
				adpt2 = s.settings.adapter2
				s.runner.run("trim_galore", "--paired", polyGOption, "-a", adpt1, "-a2", adpt2, "tempReads_140875_1.fastq", "tempReads_140875_2.fastq")

			else:
				s.runner.run("trim_galore", "--paired", polyGOption, "tempReads_140875_1.fastq", "tempReads_140875_2.fastq")

			s.log( "Done!")

			os.replace("tempReads_140875_1_val_1.fq", "tempReads_140875_1.fastq")
			os.replace("tempReads_140875_2_val_2.fq", "tempReads_140875_2.fastq")
			# Trim Galore 2.x writes a JSON report beside each text one.
			remove_files(*("tempReads_140875_%d.fastq_trimming_report.%s" % (m, ext) for m in (1, 2) for ext in ("txt", "json")))

		s.log( "Calculating the number reads after trimming")

		_count_left(s, "tempReads_140875_1.fastq", "adaptor trimming")

	s.filteredReadsNumber = s.numberOfReads   # after host removal and trimming, whichever ran (#76)


def _deduplication(s):
	"""Step "deduplication": fastuniq, into <prefix><suffix>_dd_{1,2}.fastq."""
	if s.settings.deduplication == True:

		s.log( "Performing deduplication on dataset "+s.prefix)

		s.ctx.stage = "deduplication"
		s.dedupFileName1, s.dedupFileName2 = s.readsFiles[1]
		if s.noReadsLeft:
			s.log( "Skipped: no reads left")
			for name in s.readsFiles[1]:   # delivered, empty, like the filtered reads (#289)
				open(name, "w").close()
		else:
			with open("dedupTemplate.txt", "w") as fh:
				fh.write("tempReads_140875_1.fastq\ntempReads_140875_2.fastq\n")
			s.runner.run("fastuniq", "-i", "dedupTemplate.txt", "-t", "q", "-o", s.dedupFileName1, "-p", s.dedupFileName2)
			remove_files("dedupTemplate.txt")

			s.log( "Done!")

		s.log( "Calculating the number reads after deduplicating for dataset "+s.prefix)

		_count_left(s, s.dedupFileName1, "deduplication")
		s.dedupReadsNumber = s.numberOfReads


def _merlin_filtered(s):
	"""Steps "Merlin alignment (filtered reads)" and "(deduplicated)", after the original reads' values."""
	if s.settings.merlin_alignment == True:
		s.datasetStatistics.extend(s.originalMerlinStatistics)
		if s.filteredReads is not None:
			s.ctx.stage = "Merlin alignment (filtered reads)"
			s.datasetStatistics.extend(_merlin_statistics(s, "tempReads_140875_1.fastq", "tempReads_140875_2.fastq", s.prefix+s.suffixCode, s.filteredReadsNumber, s.filteredReads, plot=not s.settings.deduplication))
		if s.settings.deduplication == True:
			# The plot is named after the reads it shows (was always "_nh_tr_dd", whatever ran).
			s.ctx.stage = "Merlin alignment (deduplicated)"
			s.datasetStatistics.extend(_merlin_statistics(s, s.dedupFileName1, s.dedupFileName2, s.prefix+s.suffixCode+"_dd", s.dedupReadsNumber, "deduplicated reads", plot=True))


def _outputs(s):
	"""Step "outputs": the filtered (and deduplicated) reads and the sample's plots to the batch folder."""
	s.ctx.stage = "outputs"
	shutil.move("tempReads_140875_1.fastq", os.path.join(s.outputFolder, s.readsFiles[0][0]))
	shutil.move("tempReads_140875_2.fastq", os.path.join(s.outputFolder, s.readsFiles[0][1]))
	if s.settings.deduplication == True:
		shutil.move(s.dedupFileName1, os.path.join(s.outputFolder, s.dedupFileName1))
		shutil.move(s.dedupFileName2, os.path.join(s.outputFolder, s.dedupFileName2))
	# This sample's plots only: <prefix>* would also take what a failed sample left, as s* takes s2's (#287).
	for plot in (s.prefix, s.prefix+s.suffixCode, s.prefix+s.suffixCode+"_dd"):
		for path in sorted(glob.glob(glob.escape(plot)+"_covPlot.*")):
			shutil.move(path, os.path.join(s.outputFolder, path))

	remove_files("*.sam", "*.bam", "readsMapping", "avCoverage.txt", "breadth.txt")


def _filter_sample(dataset, ctx, codes, settings, log, datasetStatistics, statisticsToReport, filteredReads, outputFolder):
	"""One sample's steps, in the scratch folder. Appends its summary values to datasetStatistics[dataset]."""
	installationDirectory = settings.installation_directory
	if not dataset in datasetStatistics:
		datasetStatistics[dataset] = []

	prefix = get_prefix(codes[(dataset[0].split("/"))[-1]])
	# All samples share the output folder, so the FAILED marker is named per sample. The logs are
	# written there directly (they survive a failure); the reads are moved there on success.
	ctx.name = prefix
	ctx.sample_dir = outputFolder
	ctx.marker_name = prefix+"_FAILED"
	remove_files(os.path.join(outputFolder, ctx.marker_name))   # a re-run starts without the old marker
	logFile = open(os.path.join(outputFolder, prefix+"_logFile.txt"), "w")
	ctx.files.append(logFile)
	ctx.logFile = logFile
	toolsLog = os.path.join(outputFolder, prefix+"_tools.log")
	open(toolsLog, "w").close()
	runner = ToolRunner(installationDirectory, log=SampleLog(logFile, toolsLog))
	ctx.stage = "input check"
	check_pair(dataset[0], dataset[1])

	# One function per step, in order (#161); the steps share the sample's state through s.
	s = _Sample(dataset, ctx, settings, log, runner, logFile, prefix, outputFolder, datasetStatistics[dataset], filteredReads)
	_copy_reads(s)
	_merlin_original(s)
	_host_removal(s)
	_trimming(s)
	_deduplication(s)
	_merlin_filtered(s)
	_outputs(s)


def filter_sample(pair, codes, settings, log=print):
	"""Filter one read pair; return its summary values (its column of summaryTable.txt).

	`codes` maps file names to the names the outputs take (filter_batch reads them from the recoding
	table). Works in settings.scratch_dir; its outputs go to settings.batch_dir. Raises whatever made
	the sample fail, after closing its log. Gives the caller's working directory back either way.
	"""
	ensure_tool_path(settings.installation_directory)
	outputFolder = os.path.abspath(settings.batch_dir)
	os.makedirs(outputFolder, exist_ok=True)
	statisticsToReport, filteredReads = _statistics_rows(settings)
	datasetStatistics = {}
	ctx = batch.SampleContext((pair[0].split("/"))[-1])
	here = os.getcwd()
	try:
		os.chdir(settings.scratch_dir)
		_filter_sample(pair, ctx, codes, settings, log, datasetStatistics, statisticsToReport, filteredReads, outputFolder)
		return datasetStatistics[pair]
	finally:
		ctx.close()
		os.chdir(here)


def filter_one(pair, codes, settings, log=print, statistics=None):
	"""Filter one read pair as the batch does, and return its batch.SampleResult (#234): a failed
	sample gets its <prefix>_FAILED marker and a log line, and doesn't raise. `codes` as read_codes
	gives them. A completed sample's column of summaryTable.txt goes into `statistics[pair]`, if given;
	a failed one adds nothing. The inputs aren't checked here (check_inputs). Works in
	settings.scratch_dir and gives the caller's working directory back."""
	ensure_tool_path(settings.installation_directory)
	outputFolder = os.path.abspath(settings.batch_dir)
	os.makedirs(outputFolder, exist_ok=True)
	statisticsToReport, filteredReads = _statistics_rows(settings)
	columns = {}
	ctx = batch.SampleContext((pair[0].split("/"))[-1])
	here = os.getcwd()
	try:
		os.chdir(settings.scratch_dir)
		_filter_sample(pair, ctx, codes, settings, log, columns, statisticsToReport, filteredReads, outputFolder)
		if statistics is not None:
			statistics[pair] = columns[pair]
		return batch.record_success(ctx)
	except Exception as exc:   # not KeyboardInterrupt / SystemExit: those still stop the run
		# A failed sample's partial statistics stay out of summaryTable.txt (the batch summary names it).
		result = batch.record_failure(ctx, exc, traceback.format_exc())
		log("\n\nSample "+ctx.name+" FAILED in stage "+ctx.stage+": "+batch.short_reason(exc)+"\n")
		return result
	finally:
		ctx.close()
		os.chdir(here)


def write_summary_table(outputFolder, statistics, codes, settings):
	"""summaryTable.txt in outputFolder: a row per statistic these settings report, a column per
	completed sample (`statistics`: pair -> its column, in order), named by its code (#234)."""
	statisticsToReport, _ = _statistics_rows(settings)
	with open(os.path.join(outputFolder, "summaryTable.txt"), "w") as outfile:
		outfile.write("Statistics\t")
		for item in statistics:
			outfile.write(get_prefix(codes[(item[0].split("/"))[-1]])  +"\t")
		outfile.write("\n")
		for a in range(len(statisticsToReport)):
			outfile.write(statisticsToReport[a]+"\t")
			for item in statistics:
				outfile.write(str(statistics[item][a])+"\t")
			outfile.write("\n")


def filter_batch(pairs, settings, log=print, on_sample=None):
	"""Filter every read pair in turn; return one batch.SampleResult each (ADR-0004 decision 2).

	The inputs are checked first (check_inputs): with any problem, ValueError lists them all and
	nothing runs or is written. A sample that fails gets a <prefix>_FAILED marker and an ok=False
	result, and the batch moves on. At the end summaryTable.txt (the completed samples) and
	batch_summary.txt are written to the batch folder. `on_sample(pair)` is called as each sample
	starts. Works in settings.scratch_dir and gives the caller's working directory back.
	"""
	problems = check_inputs(pairs, settings)
	if problems:
		raise ValueError("\n".join(p.text for p in problems))
	ensure_tool_path(settings.installation_directory)
	codes = read_codes(pairs, settings)

	outputFolder = os.path.abspath(settings.batch_dir)
	os.makedirs(outputFolder, exist_ok=True)
	here = os.getcwd()
	try:
		os.chdir(settings.scratch_dir)
		workingDirectory = os.getcwd()

		datasetStatistics = {}   # each completed sample's column of summaryTable.txt
		results = []
		for dataset in pairs:
			# Every sample starts from the batch's folder, and one failed sample never stops the batch.
			os.chdir(workingDirectory)
			if on_sample is not None:
				on_sample(dataset)
			results.append(filter_one(dataset, codes, settings, log, datasetStatistics))
		os.chdir(workingDirectory)
		write_summary_table(outputFolder, datasetStatistics, codes, settings)
		remove_files("coverage.txt", "*140875*")

		log( "\n\nFiltering complete on all datasets!\n")
		summary = batch.format_summary(results)
		batch.write_summary(outputFolder, results)
		print(summary)
		return results
	finally:
		os.chdir(here)
