"""The assembly pipeline, run without a window (#14, ADR-0007).

`assemble_batch` runs a batch of samples; `assemble_sample` runs one. Both take the checked confs
(`assemblyconf.load_all`, #15) and the **run settings** (`RunSettings`), report progress through a
`log` callable (default `print`), and return `batch.SampleResult`s. The assembly window
(`assemblyQt.py`) is a thin layer over them; the smoke harness and scripts call them directly.
Nothing here imports Qt.

The stages were moved here from the window's `performAssembly` without changing their logic (#14):
each is one function, in order, and they still move between the sample's stage folders with
relative `os.chdir`s. Both public functions give the caller's working directory back.
"""

import datetime
import glob
import os
import shutil
import traceback
from dataclasses import dataclass, replace

from Bio import SeqIO

# GRACy's bundled conda bins must be on PATH before any tool runs (#33). See toolpath.py.
from toolpath import ensure_tool_path
# #12 / ADR-0004: tools fail loudly; a failed sample doesn't stop the batch.
from toolrunner import ToolRunner, SampleLog, ToolError, remove_files
# Each sample's reads are checked before any tool reads them (#86, ADR-0006).
from fastqcheck import check_pair
import assemblylimits
import scaffoldcheck
import qualityfilter
import duplicatedregions
import lowcoverage
import genomeends
import intermediates
import pathcheck
import gapreport
import nblocks
import gapends
import pileupcap
import endrebuild
from alignment import PILEUP_PAIRS, bowtie2_index, align_pe
from bamfastq import bam_to_fastq
import batch


@dataclass(frozen=True)
class RunSettings:
	"""The **run settings** of a batch (choices that apply to every sample, never in a `.conf`), plus
	where GRACy is installed and the **batch folder**, where sample folders and batch_summary.txt go."""
	threads: int
	memory_gb: int
	keep_intermediate: bool
	installation_directory: str   # ends with "/": paths are built by concatenation
	batch_dir: str


def consensus_portions(assemblyLength):
	"""The three portions stages 4 and 6 call consensus on, as (start, end, label, VCF name, filtered
	VCF name). The names are inconsistent ("_firstPortion_filtered" but "_filtered_secondPortion") and
	kept exactly: users and later steps read them (#60)."""
	lastStart = str(assemblyLength - 10000)
	return [("1", "15001", "first", "output_firstPortion.vcf", "output_firstPortion_filtered.vcf"),
	        ("15001", lastStart, "second", "output_secondPortion.vcf", "output_filtered_secondPortion.vcf"),
	        (lastStart, "2000000", "third", "output_thirdPortion.vcf", "output_filtered_thirdPortion.vcf")]


def portion_reference(start, end):
	"""The portion's sequence file, as extractSeqByRange.py names it."""
	return "finalScaffold_"+start+"_"+end+"_f.txt"


def insert_size(metricsFile):
	"""picard CollectInsertSizeMetrics' MEAN_INSERT_SIZE, as text, found by name: the row after the
	header row that starts MEDIAN_INSERT_SIZE (#196). It was line 8, column 6, which depends on the
	comment lines picard writes above the table."""
	with open(metricsFile) as metrics:
		lines = metrics.read().split("\n")
	for number, line in enumerate(lines[:-1]):
		header = line.rstrip("\r").split("\t")
		if header[0] == "MEDIAN_INSERT_SIZE" and "MEAN_INSERT_SIZE" in header:
			values = lines[number + 1].rstrip("\r").split("\t")
			column = header.index("MEAN_INSERT_SIZE")
			if column < len(values) and values[column].strip():
				return values[column].strip()
			break
	raise RuntimeError("no insert size in insert_size_metrics.txt (picard CollectInsertSizeMetrics)")


def bowtiePE(reference,read1,read2,numTh,runner,bowtie2_args=()):
	installationDirectory = runner.installation_directory
	# Through the command runner (#42), so a failed alignment fails the sample; the shared chain (#13).
	bowtie2_index(runner, installationDirectory, reference, "reference", quiet=True)
	align_pe(runner, "reference", read1, read2, "test", threads=numTh, bowtie2_args=bowtie2_args)

def consensusPortion(runner, installationDirectory, threads, log, start, end, label, vcfName, filteredVcfName):
	"""Consensus on one portion of finalScaffold.fasta, in the current folder (stages 4 and 6, #60):
	extract it, align the clean reads, deduplicate, call variants with varscan, filter, and apply
	them. Leaves <portion>_con.fasta and the two VCFs (renamed to vcfName / filteredVcfName).
	Returns how many of the portion's positions reached the mpileup cap (#208)."""
	reference = portion_reference(start, end)
	log("*  Analysing "+label+" portion....")
	runner.run("python3", "extractSeqByRange.py", "finalScaffold.fasta", "finalScaffold", start, end, "f")

	log("*  *  Aligning reads to the assembly")
	bowtiePE(reference,"../1_cleanReads/qualityFiltered_1.fq","../1_cleanReads/qualityFiltered_2.fq",threads,runner,PILEUP_PAIRS)   # #321

	log("*  *  Extracting mapped reads")
	runner.run("samtools", "view", "-bF", "4", "test_sorted.bam", stdout="mapped.bam")

	log("*  *  Adding group names")
	runner.run("picard", "AddOrReplaceReadGroups", "I=mapped.bam", "O=rg_added_sorted.bam", "SO=coordinate", "RGID=id", "RGLB=library", "RGPL=Ilumina", "RGPU=machine", "RGSM=Consensus")

	log("*  *  Deduplicating")
	runner.run("picard", "MarkDuplicates", "I=rg_added_sorted.bam", "O=dedupped.bam", "CREATE_INDEX=true", "VALIDATION_STRINGENCY=SILENT", "M=output.metrics")

	log("*  *  Calling polymorphisms")
	remove_files("*.dict")   # picard refuses to overwrite an existing .dict
	runner.run("picard", "CreateSequenceDictionary", "R="+reference)
	runner.run("samtools", "faidx", reference)
	# -d 8000: samtools' default since 1.9, pinned (#208; 1.3.1's 250 was kept by #194 until then).
	runner.run("samtools", "mpileup", "-d", "8000", "-f", reference, "dedupped.bam", stdout="pileup.txt")
	atCap = pileupcap.positions_at_cap("pileup.txt")
	# A base is called from 2 reads (#321, ADR-0012): varscan's defaults wanted 8, and about 5 agreeing ones
	# (its p-value), so at low coverage bases most reads contradict were kept. varscanFilter.py keeps a change
	# only where more reads show it than the current base, and an insertion or deletion only with the
	# evidence these defaults asked for.
	runner.run("varscan", "mpileup2cns", "pileup.txt", "--variants", "--output-vcf", "1", "--strand-filter", "0", "--p-value", "1", "--min-coverage", "2", stdout="output.vcf")
	runner.run("python3", installationDirectory+"src/scripts/assembly/utils/varscanFilter.py", "-i", "output.vcf", "-o", "output_filtered.vcf")
	runner.run("perl", installationDirectory+"src/scripts/assembly/utils/vcf-sort", "output_filtered.vcf", stdout="temp.vcf")
	shutil.move("temp.vcf", "output_filtered.vcf")
	runner.run("bgzip", "-c", "output_filtered.vcf", stdout="output_filtered.vcf.gz")
	runner.run("tabix", "-f", "output_filtered.vcf.gz")

	log("*  *  Creating consensus")
	runner.run("bcftools", "consensus", "-s", "-", "-f", reference, "output_filtered.vcf.gz", stdout=reference+"_con.fasta")   # -f, not stdin; -s -: every ALT, no IUPAC (#197)
	shutil.move("output.vcf", vcfName)
	shutil.move("output_filtered.vcf", filteredVcfName)
	remove_files("test*")
	remove_files("*.dict")
	return atCap

GAPFILLER_OUTPUT = "standard_output/standard_output.gapfilled.final.fa"


def _sequence(path):
	"""The first record of the FASTA file `path`, as a string."""
	return str(next(SeqIO.parse(path, "fasta")).seq)


def gap_fill(runner, installationDirectory, genome, insertSize, threads, logFile):
	"""GapFiller on `genome`, which it reads from the working folder, with the assembly reads; the file to carry
	forward. N blocks fewer than nblocks.MIN_APART bases apart are merged first, each merge logged (#383). If
	GapFiller changed the genome's ends (gapends, #384), its output is kept aside as GAPFILLER_OUTPUT +
	".rejected", the line is logged, and `genome`, as given, goes forward with its gaps."""
	for merge in nblocks.merge_file(genome, SeqIO):
		logFile.write(nblocks.log_line(merge))
	with open("gapfillerlib.txt", "w") as gfFile:
		gfFile.write("lib1 bwa ../1_cleanReads/qualityFiltered_1.fq ../1_cleanReads/qualityFiltered_2.fq "+ insertSize+" 0.25 FR")
	runner.run("perl", installationDirectory+"src/scripts/assembly/utils/GapFiller", "-B", runner.argv("bwa")[0], "-l", "gapfillerlib.txt", "-s", genome, "-T", threads)
	change = gapends.ends_changed(_sequence(genome), _sequence(GAPFILLER_OUTPUT))
	if change is None:
		return GAPFILLER_OUTPUT
	shutil.move(GAPFILLER_OUTPUT, GAPFILLER_OUTPUT + ".rejected")
	logFile.write(gapends.log_line(change))
	return genome


def bwaPE(reference,read1,read2,alName,numThreads,editDist,runner):
	installationDirectory = runner.installation_directory
	# Through the command runner (#44), so a failed alignment fails the sample.
	runner.run("bwa", "index", reference)
	runner.run("bwa", "aln", reference, read1, "-t", numThreads, "-n", editDist, "-k", editDist, stdout="read1.sai")
	runner.run("bwa", "aln", reference, read2, "-t", numThreads, "-n", editDist, "-k", editDist, stdout="read2.sai")
	runner.run("bwa", "sampe", reference, "read1.sai", "read2.sai", read1, read2, stdout=alName+".sam")
	runner.run("python3", installationDirectory+"src/scripts/assembly/utils/cleanSoftAndUnmapped.py", alName+".sam")
	runner.run("samtools", "view", "-bS", alName+".sam_cleaned.sam", stdout=alName+".bam")
	runner.run("samtools", "sort", "-o", alName+"_sorted.bam", alName+".bam")
	runner.run("samtools", "index", alName+"_sorted.bam")


def _has_casava_names(read1):
	"""The one rule for Casava 1.8 read names: the first header holds " 1" (#132)."""
	with open(read1) as fh:
		return " 1" in fh.readline().rstrip()


def _fix_casava_names(read1, read2, runner, installationDirectory):
	"""If the pair's reads have Casava 1.8 names, rewrite them in place as `name/1`, `name/2`; return
	whether it did (#132). Both files are addressed by path."""
	if not _has_casava_names(read1):
		return False
	runner.run("python3", installationDirectory+"src/scripts/readsFiltering/utils/changeHeaderFormat.py", read1, read2)
	return True


def _clean_reads(s):
	config, ctx, log, runner, logFile, projectName, installationDirectory, read1, read2 = s.config, s.ctx, s.log, s.runner, s.logFile, s.projectName, s.installationDirectory, s.read1, s.read2
	#***************************************************************
	#**************** 1 Reads quality filtering ********************
	ctx.stage = "1 (clean reads)"
	#***************************************************************

	logFile.write("Quality filtering: "+("yes" if config.quality_filter else "no")+"\n")

	if config.quality_filter:

		log("Starting filtering for sample "+projectName)

		now = datetime.datetime.now()
		logFile.write("Quality filtering started at "+now.strftime("%H:%M")+"\n")

		log("*  Running prinseq.....")

		qualityfilter.quality_filter(config, read1, read2, projectName, runner)
		os.makedirs("1_cleanReads", exist_ok=True)
		_fix_casava_names(projectName+"_hq_1.fastq", projectName+"_hq_2.fastq", runner, installationDirectory)

		shutil.move(projectName+"_hq_1.fastq", "./1_cleanReads/qualityFiltered_1.fq")
		shutil.move(projectName+"_hq_2.fastq", "./1_cleanReads/qualityFiltered_2.fq")

		now = datetime.datetime.now()
		logFile.write("Quality filtering ended at "+now.strftime("%H:%M")+"\n\n")
		remove_files("badReads1.fastq", "badReads2.fastq", "*filterStats.txt", "paired_normalized.fq", "paired.fq")

		log("Filtering completed for sample "+projectName+"!!")

	else:

		log("No quality filtering required on project  "+projectName+"")

		# Stage 1 never changes folder, so stages 2-6 start in the sample folder whatever happens here (#132).
		clean1, clean2 = "./1_cleanReads/qualityFiltered_1.fq", "./1_cleanReads/qualityFiltered_2.fq"
		if os.path.isdir("./1_cleanReads/"):
			# A re-run: "off" means reuse the earlier run's output, as for stages 2-6. If that run filtered,
			# its filtered reads are used, not the conf's raw ones; the log says so.
			for path in (clean1, clean2):
				if not os.path.isfile(path):
					raise FileNotFoundError("quality filtering is off but "+path+" does not exist")
			message = "Quality filtering off: using the reads already in 1_cleanReads/ from an earlier run"
			log(message)
			logFile.write(message+"\n")
		else:
			os.mkdir("1_cleanReads")
			if _has_casava_names(read1):   # converted copies; the user's own reads are never changed
				shutil.copy(read1, clean1)
				shutil.copy(read2, clean2)
				_fix_casava_names(clean1, clean2, runner, installationDirectory)
			else:
				# to the reads themselves: these links are kept, readLinks/ isn't (#284)
				os.symlink(s.conf_reads[0], clean1)
				os.symlink(s.conf_reads[1], clean2)


def _denovo_assembly(s):
	config, settings, ctx, log, runner, logFile, projectName, installationDirectory = s.config, s.settings, s.ctx, s.log, s.runner, s.logFile, s.projectName, s.installationDirectory
	#***************************************************************
	#*********************** 2 Denovo assembly *********************
	ctx.stage = "2 (de novo assembly)"
	#***************************************************************
	if config.denovo_assembly:

		log("\nPerforming denovo assembly on sample "+projectName+"")
		log("*  Normalising reads....")

		now = datetime.datetime.now()
		logFile.write("De novo assembly started at "+now.strftime("%H:%M")+"\n")
		log("\nPerforming denovo assembly.......")
		runner.run("interleave-reads.py", "1_cleanReads/qualityFiltered_1.fq", "1_cleanReads/qualityFiltered_2.fq", "-o", "paired.fq")
		runner.run("normalize-by-median.py", "-k", "17", "-C", "200", "-M", assemblylimits.normalisation_memory(settings.memory_gb), "-p", "-o", "-", "paired.fq", stdout="paired_normalized.fq")
		runner.run("python3", installationDirectory+"src/scripts/assembly/utils/splitIntervealed.py", "paired_normalized.fq")
		shutil.move("newRead_1.fastq", "./1_cleanReads/"+projectName+"_hq_1.fastq")
		shutil.move("newRead_2.fastq", "./1_cleanReads/"+projectName+"_hq_2.fastq")
		remove_files("paired_normalized.fq", "paired.fq")

		log("*  Running SPAdes....")

		now = datetime.datetime.now()
		runner.run("python3", installationDirectory+"src/scripts/assembly/utils/getBestAssembly.py", "./1_cleanReads/"+projectName+"_hq_1.fastq", "./1_cleanReads/"+projectName+"_hq_2.fastq", "assemblyStatistics.txt", installationDirectory, s.threads, settings.memory_gb)
		spadesRuns, spadesFailures = assemblylimits.read_spades_failures()   # some may fail (#298)
		if spadesFailures:
			ctx.warnings.append(assemblylimits.spades_warning(spadesRuns, spadesFailures))
			logFile.write("\n"+"".join(assemblylimits.spades_log_lines(spadesRuns, spadesFailures, settings.memory_gb))+"\n")
		os.makedirs("2_spadesAssembly", exist_ok=True)
		shutil.move("scaffolds.fasta", "./2_spadesAssembly/scaffolds.fasta")
		remove_files(assemblylimits.FAILURES_FILE, "numReads.txt", "subsample_1.fq", "subsample_2.fq", "null", "N50.txt")
		shutil.move("assemblyStatistics.txt", "./2_spadesAssembly/assemblyStatistics.txt")
		# SPAdes' folders, whatever "Leave intermediate files" says, as always; best effort (#412)
		notRemoved = assemblylimits.remove_spades_output()
		if notRemoved:
			logFile.write("\n"+"".join(notRemoved)+"\n")
			ctx.warnings.append(intermediates.NOT_ALL_REMOVED)

		log("De novo assembly completed on sample "+projectName+"!!")
		log("Normalising reads....")

	else:

		log("\nNo de novo required for sample "+projectName+"")

		if os.path.isfile("./2_spadesAssembly/scaffolds.fasta") == False:
			raise FileNotFoundError("de novo assembly is off but ./2_spadesAssembly/scaffolds.fasta is not there")
	if os.path.isfile("./2_spadesAssembly/scaffolds.fasta") == False:
		raise RuntimeError("de novo assembly produced no ./2_spadesAssembly/scaffolds.fasta")
	else:
		shutil.rmtree("./2_spadesAssembly/corrected", ignore_errors=True)
		now = datetime.datetime.now()
		logFile.write("De novo assembly ended at "+now.strftime("%H:%M")+"\n\n")


def _scaffold(s):
	config, ctx, log, runner, logFile, projectName, installationDirectory, threads = s.config, s.ctx, s.log, s.runner, s.logFile, s.projectName, s.installationDirectory, s.threads
	#***************************************************************
	#******************* 3 Scaffold Orientation ********************
	ctx.stage = "3 (scaffolding)"
	#***************************************************************
	if config.scaffolding:
		now = datetime.datetime.now()
		logFile.write("Scaffolding started at "+now.strftime("%H:%M")+"\n")

		log("\nPerforming scaffolding on sample "+projectName)

		os.makedirs("3_scaffoldsOrientation", exist_ok=True)

		shutil.copy(installationDirectory+"src/scripts/assembly/utils/createCenterScaffold.py", "./3_scaffoldsOrientation/")
		shutil.copy(installationDirectory+"data/merlinReference/merlinGenome_190000_200000_f.txt", "./3_scaffoldsOrientation/")
		shutil.copy(installationDirectory+"src/scripts/assembly/utils/extractSeqByRange.py", "./3_scaffoldsOrientation/")
		shutil.copy(installationDirectory+"src/scripts/assembly/utils/gapPrediction.py", "./3_scaffoldsOrientation/")
		for genomesFile in glob.glob(installationDirectory+"data/merlinReference/hcmv_genomes.fasta*"):
			shutil.copy(genomesFile, "./3_scaffoldsOrientation/")

		os.chdir("3_scaffoldsOrientation")
		log("Calculating the average insert size......")

		log("*  Calculating the average insert size")

		bowtiePE("../2_spadesAssembly/scaffolds.fasta","../1_cleanReads/qualityFiltered_1.fq","../1_cleanReads/qualityFiltered_2.fq",threads,runner)
		runner.run("picard", "CollectInsertSizeMetrics", "I=test_sorted.bam", "O=insert_size_metrics.txt", "H=insert_size_histogram.pdf", "M=0.5")
		insertSize = insert_size("insert_size_metrics.txt")
		log("insertSize "+insertSize)

		log("*  Insert size = "+insertSize)

		log("\nAligning the contigs to the merlin reference genome......")

		log("*  Aligning contigs to reference")

		try:
			runner.run("python3", "createCenterScaffold.py", projectName, installationDirectory, threads, s.settings.memory_gb)
		except ToolError as exc:
			# Ragout placing no contig at all is this sample being too thin, not a tool fault, and it
			# leaves no scaffold to measure: it fails as 0 known bases (#407). Its error stays in
			# tools.log either way.
			if not scaffoldcheck.nothing_placed(exc):
				# The step can also fail before any scaffold exists: on a sample with almost no HCMV
				# the centre read set is too thin for SPAdes, which aborts rather than assembling
				# nothing. The floor then has nothing to measure, so judge the evidence the scaffold
				# would have been built from -- the sample's own contigs (#431, ADR-0015 addendum).
				# Above the floor the failure is a fault to investigate, and stays a plain ToolError.
				contigs = "../2_spadesAssembly/scaffolds.fasta"
				problem = (scaffoldcheck.contigs_too_short(scaffoldcheck.known_bases_in(contigs))
				           if os.path.exists(contigs) else None)
				if problem:
					raise scaffoldcheck.ScaffoldTooShort(problem) from exc
				raise
			raise scaffoldcheck.ScaffoldTooShort(scaffoldcheck.too_short(0)) from exc
		# The scaffold must hold enough of the sample's own sequence to build a genome from (#407,
		# ADR-0015). Checked here, before gapPrediction.py fills its N blocks from published strains,
		# which would count borrowed sequence as the sample's.
		scaffoldcheck.check_scaffold("newFinalScaffold.fasta")
		shutil.copy("newFinalScaffold.fasta", "longestScaffold.fasta")

		log("*  Filling gaps from existing sequences")

		runner.run("python3", "gapPrediction.py", "longestScaffold.fasta", "../1_cleanReads/qualityFiltered_1.fq", "../1_cleanReads/qualityFiltered_2.fq", installationDirectory)

		finalScaffoldFile = open("finalScaffold.fasta","w")
		finalScaffoldFile.write(">finalScaffold\n")
		gapPresent = 0
		for seq_record in SeqIO.parse("filledGenome.fasta","fasta"):
			finalScaffoldFile.write(str(seq_record.seq))
			if "N" in str(seq_record.seq):
				gapPresent = 1
		finalScaffoldFile.close()
		if gapPresent == 1:

			log("*  Filling gaps with existing sequences")

			shutil.move("finalScaffold.fasta", "finalScaffold.fasta_beforeGapfilling")
			shutil.copy(gap_fill(runner, installationDirectory, "filledGenome.fasta", insertSize, threads, logFile), "./finalScaffold.fasta")

		now = datetime.datetime.now()

		log("Scaffolding completed on sample "+projectName+"!!")

		logFile.write("Scaffolding ended at "+now.strftime("%H:%M")+"\n")
		os.chdir("../")
	else:

		log("\nNo scaffolding required for sample "+projectName)

		if os.path.isfile("./3_scaffoldsOrientation/finalScaffold.fasta") == False:
			raise FileNotFoundError("scaffolding is off but ./3_scaffoldsOrientation/finalScaffold.fasta is not there")


def _first_consensus(s):
	config, ctx, log, runner, logFile, projectName, installationDirectory, threads = s.config, s.ctx, s.log, s.runner, s.logFile, s.projectName, s.installationDirectory, s.threads
	#***************************************************************
	#********************** 4 Create Consensus *********************
	ctx.stage = "4 (first consensus)"
	#***************************************************************
	if config.first_consensus:
		now = datetime.datetime.now()
		logFile.write("First consensus calling started at "+now.strftime("%H:%M")+"\n\n")

		log("\nFirst round of consensus calling on sample "+projectName)

		os.makedirs("4_createConsensus", exist_ok=True)
		shutil.copy("./3_scaffoldsOrientation/finalScaffold.fasta", "./4_createConsensus")
		shutil.copy(installationDirectory+"src/scripts/assembly/utils/extractSeqByRange.py", "./4_createConsensus")
		os.chdir("4_createConsensus")

		# The same floor as stage 3's, for a run with scaffolding switched off (#407, ADR-0015): the
		# portions below are cut by fixed coordinates, so a short scaffold makes an empty one and
		# bowtie2-build fails on it with nothing to say about the sample.
		scaffoldcheck.check_scaffold("finalScaffold.fasta")

		for seq_record in SeqIO.parse("finalScaffold.fasta","fasta"):
			assemblyLength = len(str(seq_record.seq))

		# The three portions, each through the same steps (#60; were three copies of them).
		atCap = 0
		for portion in consensus_portions(assemblyLength):
			atCap += consensusPortion(runner, installationDirectory, threads, log, *portion)

		finalSequence = ""

		for start, end, _, _, _ in consensus_portions(assemblyLength):
			for seq_record in SeqIO.parse(portion_reference(start, end)+"_con.fasta","fasta"):
				finalSequence+=str(seq_record.seq)

		outfile = open(projectName+"_genome.fasta","w")
		outfile.write(">finalScaffold\n"+finalSequence)
		outfile.close()

		log("First round of consensus calling completed on sample "+projectName+"!!")

		# The portions are disjoint pieces of the genome, so their counts add up (#208).
		logFile.write(pileupcap.cap_line(atCap))
		now = datetime.datetime.now()
		logFile.write("First consensus calling ended at "+now.strftime("%H:%M")+"\n\n")
		os.chdir("../")
	else:
		if os.path.isfile("./4_createConsensus/"+projectName+"_genome.fasta")==False:
			raise FileNotFoundError("first consensus is off but ./4_createConsensus/"+projectName+"_genome.fasta is not there")


def _refine_assembly(s):
	config, ctx, log, runner, logFile, projectName, installationDirectory, threads, read1, read2, read1_toFill, read2_toFill = s.config, s.ctx, s.log, s.runner, s.logFile, s.projectName, s.installationDirectory, s.threads, s.read1, s.read2, s.read1_toFill, s.read2_toFill
	#***************************************************************
	#********************** 5 Refine Consensus *********************
	ctx.stage = "5 (refine assembly)"
	#***************************************************************
	if config.refine_assembly:
		now = datetime.datetime.now()
		logFile.write("Assembly sequence refining started at "+now.strftime("%H:%M")+"\n\n")

		os.makedirs("5_refineAssembly", exist_ok=True)
		shutil.copy("./4_createConsensus/"+projectName+"_genome.fasta", "./5_refineAssembly/finalScaffold.fasta")
		shutil.copy(installationDirectory+"src/scripts/assembly/utils/joinScaffolds_careful.py", "./5_refineAssembly/")
		shutil.copy(installationDirectory+"src/scripts/assembly/utils/joinScaffolds.py", "./5_refineAssembly/")
		shutil.copy(installationDirectory+"src/scripts/utils/biomodule.py", "./5_refineAssembly/")
		shutil.copy(installationDirectory+"src/scripts/assembly/utils/maskLowCoverage.py", "./5_refineAssembly/")
		shutil.copy(installationDirectory+"src/scripts/assembly/utils/cleanSoftAndUnmapped.py", "./5_refineAssembly/")
		shutil.copy(installationDirectory+"data/merlinReference/sequence_a.fasta", "./5_refineAssembly/")
		shutil.copy(installationDirectory+"src/scripts/assembly/utils/revComp.py", "./5_refineAssembly/")
		os.chdir("5_refineAssembly")

		#Start the refine assembly algorithm

		log("\nRefining assembly on sample "+projectName)

		notRefined = open("notRefined.txt","w")

		shutil.copy("finalScaffold.fasta", "newReference.fasta")
		for seq_record in SeqIO.parse("finalScaffold.fasta","fasta"):
					reference = str(seq_record.seq)

		newBits = []
		previousEnd = []
		# Ranges up to 50 bp past the last one picked are skipped (its coordinates shift a
		# little once a gap is closed). Start below -50 so the first pass skips nothing: with
		# 0, a gap starting at 1-50 (e.g. an uncovered start, #103) was never picked.
		previousEnd.append(-51)
		eof = 0
		while True and eof == 0:
			for seq_record in SeqIO.parse("newReference.fasta","fasta"):
					reference = str(seq_record.seq)

			log("Performing Alignment....")

			log("*  Aligning reads on assembly")

			bwaPE("newReference.fasta",read1,read2,"test",threads,"0.02",runner) #Change here the number of threads
			runner.run("samtools", "faidx", "newReference.fasta")
			log("Calculating coverage on assembly....")

			log("*  Looking for low coverage regions ")

			# -d 8000: samtools' default since 1.9, pinned (#208; 1.3.1's 250 was kept by #194 until then).
			runner.run("samtools", "mpileup", "-d", "8000", "-f", "newReference.fasta", "test_sorted.bam", stdout="finalPileup.txt")

			log("*  Masking low coverage regions ")

			runner.run("python3", "./maskLowCoverage.py", "newReference.fasta", "finalPileup.txt")
			ranges = open("Nranges_smooth.txt")
			line = ranges.readline().rstrip()
			if not line:
				break
			fields = line.split("\t")

			while int(fields[0]) <= previousEnd[len(previousEnd)-1]+50:
				line = ranges.readline().rstrip()
				if not line:
					eof = 1
					break
				fields = line.split("\t")

			previousEnd.append(int(fields[1]))
			log("Refining the range "+line)
			log("Length assembly "+str(len(reference))+" From "+fields[0]+" To "+fields[1])

			log("*  Filling region "+line+"....")

			edgeTaper = len(line)>2 and gapreport.edge_taper(int(fields[0]), int(fields[1]), len(reference))
			nearEnd = len(line)>2 and gapreport.near_end(int(fields[0]), int(fields[1]), len(reference))
			if edgeTaper:
				# Reads just run out over the genome's first or last few bases: not a gap (#103).
				log("Edge of the genome, not a gap: range "+line)
			elif nearEnd:
				# The joiners need a flank on both sides, so this gap is left open, and reported (#103).
				log("Within 3 kb of a genome end, not tried: range "+line)
				notRefined.write(gapreport.not_closed_line(fields[0], fields[1], gapreport.NEAR_END))
			elif len(line)>2:
				runner.run("python3", installationDirectory+"src/scripts/assembly/utils/extractSeqByRange.py", "newReference.fasta", "finalScaffold", str(int(fields[0])-1500), str(int(fields[0])-500), "f")
				runner.run("python3", installationDirectory+"src/scripts/assembly/utils/extractSeqByRange.py", "newReference.fasta", "finalScaffold", str(int(fields[1])+500), str(int(fields[1])+1500), "f")

				log("Performing joinScaffold_careful algorithm on range "+line+" ....")
				joiner = "joinScaffolds_careful.py"   # whichever joiner made the joined piece (#102)
				# Joining is best-effort per range: a crash is logged and the existing fallback
				# below handles the missing joined_* file, as before (#44).
				runner.run_best_effort(logFile, "joinScaffolds_careful.py on range "+line, "python3", "joinScaffolds_careful.py", "join", read1_toFill, read2_toFill, "finalScaffold_"+str(int(fields[0])-1500)+"_"+str(int(fields[0])-500)+"_f.txt", "f", "finalScaffold_"+str(int(fields[1])+500)+"_"+str(int(fields[1])+1500)+"_f.txt", "f", installationDirectory, threads)
				if os.path.isfile("joined_finalScaffold_"+str(int(fields[0])-1500)+"_"+str(int(fields[0])-500)+"_f.txt_finalScaffold_"+str(int(fields[1])+500)+"_"+str(int(fields[1])+1500)+"_f.txt")==False:
					log("Refining range "+fields[0]+" "+fields[1]+" with joinScaffold_careful failed. Now trying joinScaffold on range "+line+" ....")
					joiner = "joinScaffolds.py"
					# Joining is best-effort per range: a crash is logged and the existing fallback
					# below handles the missing joined_* file, as before (#44).
					runner.run_best_effort(logFile, "joinScaffolds.py on range "+line, "python3", "joinScaffolds.py", "join", read1_toFill, read2_toFill, "finalScaffold_"+str(int(fields[0])-1500)+"_"+str(int(fields[0])-500)+"_f.txt", "f", "finalScaffold_"+str(int(fields[1])+500)+"_"+str(int(fields[1])+1500)+"_f.txt", "f", installationDirectory, threads)
					if os.path.isfile("joined_finalScaffold_"+str(int(fields[0])-1500)+"_"+str(int(fields[0])-500)+"_f.txt_finalScaffold_"+str(int(fields[1])+500)+"_"+str(int(fields[1])+1500)+"_f.txt")==False:
						log("Both algorithms failed on range, "+line)
						# The gap is left open: record it for logFile.log's warning below (#99).
						notRefined.write(gapreport.not_closed_line(fields[0], fields[1], gapreport.BOTH_FAILED))

					else:
						log("The algorithm joinScaffold was successful on range "+line)
				else:
					log("The algorithm joinScaffold_careful was successful on range "+line)

				if os.path.isfile("joined_"+"finalScaffold_"+str(int(fields[0])-1500)+"_"+str(int(fields[0])-500)+"_f.txt_finalScaffold_"+str(int(fields[1])+500)+"_"+str(int(fields[1])+1500)+"_f.txt")==True:
					for seq_record in SeqIO.parse("joined_"+"finalScaffold_"+str(int(fields[0])-1500)+"_"+str(int(fields[0])-500)+"_f.txt_finalScaffold_"+str(int(fields[1])+500)+"_"+str(int(fields[1])+1500)+"_f.txt","fasta"):
						newBit = str(seq_record.seq)
					tooShort = gapreport.too_short_reason(len(newBit), joiner)
					if tooShort is None:
						# Splice it in only if its ends lie in their flanks (#112).
						newReference, misplaced = gapreport.splice(reference, newBit, fields[0], fields[1], joiner)
						if misplaced is None:
							newRef = open("newReference.fasta","w")
							newRef.write(">finalScaffold\n"+newReference)
							newRef.close()
						else:
							# The piece isn't used, so the gap is left open: report it (#112).
							log("Joined piece doesn't fit its flanks, not used on range "+line)
							notRefined.write(gapreport.not_closed_line(fields[0], fields[1], misplaced))
					else:
						# The piece isn't used, so the gap is left open: report it (#102).
						log("Joined piece too short ("+str(len(newBit))+" bp), not used on range "+line)
						notRefined.write(gapreport.not_closed_line(fields[0], fields[1], tooShort))

		notRefined.close()
		noRef = []
		infile2 = open("notRefined.txt")
		while True:
			line = infile2.readline()
			if not line:
				break
			noRef.append(line)
		infile2.close()
		if len(noRef) >0:
			ctx.warnings.append(gapreport.gaps_warning(len(noRef)))   # for the batch summary (#123)
			logFile.write(gapreport.stage5_line(len(noRef)))   # stage 6 gives their positions (#296)

		for seq_record in SeqIO.parse("newReference.fasta","fasta"):
			newRefSeq = str(seq_record.seq)
		finalScaffoldFile = open("finalScaffold.fasta","w")
		finalScaffoldFile.write(">finalScaffold\n"+newRefSeq)
		finalScaffoldFile.close()

		now = datetime.datetime.now()
		logFile.write("Assembly sequence refining ended at "+now.strftime("%H:%M")+"\n")

		os.chdir("../")

	else:
		if os.path.isfile("./5_refineAssembly/finalScaffold.fasta")==False:
			raise FileNotFoundError("refine assembly is off but ./5_refineAssembly/finalScaffold.fasta is not there")


def _complete_genome_command(installationDirectory, config, threads):
	"""Stage 6's end rebuild (completeGenome2.py, run in 6_createConsensus/): the quality-filtered
	assembly reads, and the fill reads for its retry, "none" without (#122)."""
	fill = (config.read1_to_fill, config.read2_to_fill) if config.read1_to_fill else ("none", "none")
	return ["python3", "completeGenome2.py", installationDirectory, "finalScaffold.fasta", "0",
	        "../1_cleanReads/qualityFiltered_1.fq", "../1_cleanReads/qualityFiltered_2.fq", fill[0], fill[1], threads]


def _log_ends_from_fill(logFile):
	"""An end rebuilt from the fill reads gets a logFile.log line, so a strange end can be traced (#122)."""
	if os.path.isfile(endrebuild.FROM_FILL):
		with open(endrebuild.FROM_FILL) as fh:
			for end in fh.read().split():
				logFile.write(end+" end rebuilt from the fill reads (the assembly reads didn't reach it)\n")


def _gaps_left_open(genome):
	"""The gaps stage 5 listed, each with its position in `genome`, the file stage 6 delivered (#296)."""
	if not os.path.isfile("../5_refineAssembly/notRefined.txt"):
		return []
	with open("../5_refineAssembly/notRefined.txt") as listed:
		gaps = [line for line in listed if line.strip()]
	if not gaps:
		return []
	stage5, delivered = ("".join(str(record.seq) for record in SeqIO.parse(path, "fasta"))
	                     for path in ("../5_refineAssembly/finalScaffold.fasta", genome))
	return gapreport.delivered_positions(stage5, delivered, gaps)


def _check_low_coverage(s, genome):
	"""The low-coverage stretches of `genome`, the file stage 6 delivered, with their two files written
	beside it (#297). If either can't be, the check failed: neither is left."""
	fill = (s.config.read1_to_fill, s.config.read2_to_fill)
	found = lowcoverage.check_low_coverage(
		genome, ("../1_cleanReads/qualityFiltered_1.fq", "../1_cleanReads/qualityFiltered_2.fq"),
		fill if fill[0] is not None else None, s.threads, s.runner)
	if found.failure is None:
		try:
			lowcoverage.write_files(genome, found.stretches)
		except OSError as exc:
			lowcoverage.remove_files(genome)
			return lowcoverage.LowCoverage([], None, "%s: %s" % (type(exc).__name__, exc))
	return found


def _final_consensus(s):
	config, ctx, log, runner, logFile, projectName, installationDirectory, threads, batch_dir = s.config, s.ctx, s.log, s.runner, s.logFile, s.projectName, s.installationDirectory, s.threads, s.batch_dir
	#***************************************************************
	#********************** 6 Create Consensus *********************
	ctx.stage = "6 (final consensus)"
	#***************************************************************
	if config.second_consensus:
		now = datetime.datetime.now()
		logFile.write("Second consensus calling started at "+now.strftime("%H:%M")+"\n\n")

		log("\nSecond round of consensus calling on sample "+projectName)

		os.makedirs("6_createConsensus", exist_ok=True)
		shutil.copy("5_refineAssembly/finalScaffold.fasta", "./6_createConsensus")
		shutil.copy(installationDirectory+"src/scripts/assembly/utils/extractSeqByRange.py", "./6_createConsensus")
		shutil.copy(installationDirectory+"src/scripts/assembly/utils/revComp.py", "./6_createConsensus/")
		shutil.copy(installationDirectory+"src/scripts/assembly/utils/completeGenome2.py", "./6_createConsensus/")
		shutil.copy(installationDirectory+"src/scripts/utils/biomodule.py", "./6_createConsensus/")

		os.chdir("6_createConsensus")

		#Attempts five and three prime ends reconstruction
		runner.run(*_complete_genome_command(installationDirectory, config, threads))
		_log_ends_from_fill(logFile)
		if os.path.isfile("newGenome2.fasta") == True:
			for seq_record in SeqIO.parse("newGenome2.fasta","fasta"):
				newGenome2seq = str(seq_record.seq)
				break

			if "N" in newGenome2seq:
				# Was `head -40000 reads > subsample` (the first 10,000 reads of each mate).
				for mateReads, subsample in (("../1_cleanReads/qualityFiltered_1.fq", "subsample_1.fastq"), ("../1_cleanReads/qualityFiltered_2.fq", "subsample_2.fastq")):
					with open(mateReads) as fullReads, open(subsample, "w") as subReads:
						for lineNumber, readLine in enumerate(fullReads):
							if lineNumber >= 40000:
								break
							subReads.write(readLine)
				bowtiePE("newGenome2.fasta","subsample_1.fastq","subsample_2.fastq",threads,runner)
				runner.run("picard", "CollectInsertSizeMetrics", "I=test_sorted.bam", "O=insert_size_metrics.txt", "H=insert_size_histogram.pdf", "M=0.5")
				insertSize = insert_size("insert_size_metrics.txt")
				log(insertSize)
				filled = gap_fill(runner, installationDirectory, "newGenome2.fasta", insertSize, threads, logFile)
				if filled != "newGenome2.fasta":
					shutil.copy(filled, "newGenome2.fasta")
				for seq_record in SeqIO.parse("newGenome2.fasta","fasta"):
					newGenome2seq = str(seq_record.seq)
					break

			shutil.move("finalScaffold.fasta", "finalScaffold_noEnds.fasta")
			fs = open("finalScaffold.fasta","w")
			fs.write(">finalScaffold\n"+newGenome2seq)
			fs.close()

		for seq_record in SeqIO.parse("finalScaffold.fasta","fasta"):
			assemblyLength = len(str(seq_record.seq))

		# The three portions, each through the same steps (#60; were three copies of them).
		atCap = 0
		for portion in consensus_portions(assemblyLength):
			atCap += consensusPortion(runner, installationDirectory, threads, log, *portion)

		finalSequence = ""

		for start, end, _, _, _ in consensus_portions(assemblyLength):
			for seq_record in SeqIO.parse(portion_reference(start, end)+"_con.fasta","fasta"):
				finalSequence+=str(seq_record.seq)

		outfile = open(projectName+"_genome.fasta","w")
		outfile.write(">finalScaffold_"+projectName+"\n"+finalSequence+"\n")
		outfile.close()

		log("*  Last consensus calling....")

		log("*  *  Aligning reads to the assembly")

		bowtiePE(projectName+"_genome.fasta","../1_cleanReads/qualityFiltered_1.fq","../1_cleanReads/qualityFiltered_2.fq",threads,runner,PILEUP_PAIRS)   # #321; varscan below keeps its defaults

		log("*  *  Extracting mapped reads")

		runner.run("samtools", "view", "-bF", "4", "test_sorted.bam", stdout="mapped.bam")

		log("*  *  Adding group names")

		runner.run("picard", "AddOrReplaceReadGroups", "I=mapped.bam", "O=rg_added_sorted.bam", "SO=coordinate", "RGID=id", "RGLB=library", "RGPL=Ilumina", "RGPU=machine", "RGSM=Consensus")

		log("*  *  Deduplicating")

		runner.run("picard", "MarkDuplicates", "I=rg_added_sorted.bam", "O=dedupped.bam", "CREATE_INDEX=true", "VALIDATION_STRINGENCY=SILENT", "M=output.metrics")

		log("*  *  Calling polymorphisms")

		remove_files("*.dict")   # picard refuses to overwrite an existing .dict
		runner.run("picard", "CreateSequenceDictionary", "R="+projectName+"_genome.fasta")
		runner.run("samtools", "faidx", projectName+"_genome.fasta")
		runner.run("samtools", "view", "-b", "-h", "-F", "1024", "dedupped.bam", stdout="dedupped_nodup.bam")
		bam_to_fastq(runner, "dedupped_nodup.bam", "deduppedReads", which="aligned")   # #200
		# -d 8000: samtools' default since 1.9, pinned (#208; 1.3.1's 250 was kept by #194 until then).
		runner.run("samtools", "mpileup", "-d", "8000", "-f", projectName+"_genome.fasta", "dedupped.bam", stdout="pileup.txt")
		# Both pileups cover the same genome, so the stage reports the larger count, not their sum (#208).
		logFile.write(pileupcap.cap_line(max(atCap, pileupcap.positions_at_cap("pileup.txt"))))
		runner.run("varscan", "mpileup2cns", "pileup.txt", "--variants", "--output-vcf", "1", "--strand-filter", "0", stdout="output.vcf")
		runner.run("python3", installationDirectory+"src/scripts/assembly/utils/varscanFilter.py", "-i", "output.vcf", "-o", "output_filtered.vcf", "-1", "deduppedReads_1.fastq", "-g", "1", "-2", "deduppedReads_2.fastq", "-r", projectName+"_genome.fasta", "-p", installationDirectory, "-t", threads)
		runner.run("perl", installationDirectory+"src/scripts/assembly/utils/vcf-sort", "output_filtered.vcf", stdout="temp.vcf")
		shutil.move("temp.vcf", "output_filtered.vcf")
		runner.run("bgzip", "-c", "output_filtered.vcf", stdout="output_filtered.vcf.gz")
		runner.run("tabix", "-f", "output_filtered.vcf.gz")
		log("*  *  Creating consensus")

		runner.run("bcftools", "consensus", "-s", "-", "-f", projectName+"_genome.fasta", "output_filtered.vcf.gz", stdout=projectName+"_genome.fasta_con.fasta")   # -f, not stdin; -s -: every ALT, no IUPAC (#197)
		shutil.move("output.vcf", "completeGenome.vcf")
		shutil.move("output_filtered.vcf", "completeGenome_filtered.vcf")
		remove_files("test*")
		remove_files("*.dict")

		log("Second round of consensus calling completed on sample "+projectName+"!!\n")

		lowcoverage.remove_files(batch_dir+"/"+projectName+"_genome.fasta")   # an earlier genome's
		shutil.copy(projectName+"_genome.fasta_con.fasta", batch_dir+"/"+projectName+"_genome.fasta")
		ctx.genome = batch_dir+"/"+projectName+"_genome.fasta"   # this run delivered it (#14)
		# Where in the delivered genome are the gaps stage 5 left open (#296)? Read from its list, so a run
		# of stage 6 alone warns of them too; after stage 5, the summary already counts them.
		gapLines = gapreport.warning_lines(projectName+"_genome.fasta", _gaps_left_open(ctx.genome))
		if gapLines:
			logFile.write("".join(gapLines)+"\n")
			gapsWarning = gapreport.gaps_warning(len(gapLines)-1)
			if gapsWarning not in ctx.warnings:
				ctx.warnings.append(gapsWarning)
		# Is the delivered genome much shorter than Merlin (#410)? Said first: it is the biggest thing wrong,
		# and the end check below sees only 50 kb in from each end.
		genomeLength = len(genomeends.read_fasta(ctx.genome))
		ctx.warnings[:0] = genomeends.short_genome_warnings(genomeLength)
		shortLines = genomeends.short_genome_lines(genomeLength)
		if shortLines:
			logFile.write("".join(shortLines)+"\n")
		# Is either end of the delivered genome shorter than the reference's (a missing end), or longer (an
		# overlong end, #422)?
		# Best effort: reported here, never fails the sample (#116).
		endChecks = genomeends.check_ends(batch_dir+"/"+projectName+"_genome.fasta", runner)
		endLines = genomeends.warning_lines(endChecks)
		ctx.warnings += genomeends.summary_warnings(endChecks)   # for the batch summary (#123)
		if endLines:
			logFile.write("".join(endLines)+"\n")
		# Does it hold a region twice, as a mixed infection's genome can? Best effort too (#282).
		duplicates = duplicatedregions.check_duplicates(batch_dir+"/"+projectName+"_genome.fasta", runner)
		duplicateLines = duplicatedregions.warning_lines(duplicates)
		ctx.warnings += duplicatedregions.summary_warnings(duplicates)
		if duplicateLines:
			logFile.write("".join(duplicateLines)+"\n")
		# Which parts rest on few reads (#297)? Listed beside the genome, with a copy that has them as N.
		# Best effort too.
		log("*  Looking for low-coverage stretches")
		thin = _check_low_coverage(s, ctx.genome)
		ctx.warnings += lowcoverage.summary_warnings(thin)
		thinLines = lowcoverage.warning_lines(thin, projectName+"_genome.fasta")
		if thinLines:
			logFile.write("".join(thinLines)+"\n")
		now = datetime.datetime.now()
		logFile.write("Second consensus calling ended at "+now.strftime("%H:%M")+"\n\n")
		os.chdir("../")
	else:
		if os.path.isfile("./6_createConsensus/"+projectName+"_genome.fasta")==False:
			raise FileNotFoundError("final consensus is off but ./6_createConsensus/"+projectName+"_genome.fasta is not there")


class _Sample:
	"""What every stage of one sample needs: its conf, with the reads linked (_link_reads), the paths the
	conf gave for the reads to assemble, the run settings and the open log and runner."""

	def __init__(self, config, conf_reads, settings, ctx, log, runner, logFile):
		self.config = config
		self.settings = settings
		self.ctx = ctx
		self.log = log
		self.runner = runner
		self.logFile = logFile
		self.projectName = config.project_name
		self.installationDirectory = settings.installation_directory
		self.threads = str(settings.threads)
		self.batch_dir = settings.batch_dir
		self.conf_reads = conf_reads
		self.read1, self.read2 = config.read1, config.read2
		self.read1_toFill, self.read2_toFill = config.read1_to_fill, config.read2_to_fill   # None: not given


def _link_reads(config, sample_dir, logFile):
	"""`config` with its reads replaced by links to them with plain names, in the sample's readLinks folder,
	so that they can be anywhere and called anything (#284): prinseq passes its input's path to `sh`. A
	folder that can't hold links (e.g. on exFAT) gets the reads' own paths, as before."""
	folder = os.path.join(sample_dir, intermediates.READ_LINKS)
	links = {}
	try:
		intermediates.remove_read_links(sample_dir)   # an earlier run's, perhaps to other reads
		os.makedirs(folder, exist_ok=True)
		for field, name in (("read1", "assembly_1.fastq"), ("read2", "assembly_2.fastq"),
		                    ("read1_to_fill", "fill_1.fastq"), ("read2_to_fill", "fill_2.fastq")):
			path = getattr(config, field)
			if path is not None:
				links[field] = os.path.join(folder, name)
				os.symlink(path, links[field])
	except OSError as exc:
		logFile.write("The reads could not be linked into "+intermediates.READ_LINKS+"/, so the tools get their own paths: "+str(exc)+"\n")
		return config
	return replace(config, **links)


def _run_sample(config, settings, log, ctx):
	"""One sample, from the batch folder, through every stage; raises if it fails. `ctx` records
	how far it got, for the batch's FAILED marker."""
	os.chdir(settings.batch_dir)
	projectName = config.project_name
	ctx.name = projectName
	os.makedirs(projectName, exist_ok=True)
	try:
		shutil.copy(config.source_path, projectName)
	except shutil.SameFileError:
		pass   # the conf already lives in its sample folder
	os.chdir(projectName)
	ctx.sample_dir = os.getcwd()
	remove_files(batch.MARKER_NAME)   # a re-run starts without the old FAILED marker
	logFile = open('logFile.log','w')
	ctx.files.append(logFile)
	ctx.logFile = logFile
	open('tools.log', 'w').close()
	runner = ToolRunner(settings.installation_directory, log=SampleLog(logFile, os.path.join(ctx.sample_dir, 'tools.log')))
	read1, read2, read1_toFill, read2_toFill = config.read1, config.read2, config.read1_to_fill, config.read2_to_fill

	now = datetime.datetime.now()
	logFile.write("Date: "+now.strftime("%Y-%m-%d")+"\n")
	logFile.write("Sample name: "+projectName+"\n")
	logFile.write("Read1 fastq: "+read1+"\n")
	logFile.write("Read2 fastq: "+read2+"\n")
	if read1_toFill is not None:
		logFile.write("Fill read1 fastq: "+read1_toFill+"\n")
		logFile.write("Fill read2 fastq: "+read2_toFill+"\n")
	logFile.write("\n\n")

	# Both pairs the conf names, whichever stages are switched on (#86): the reads to assemble,
	# and the reads stage 5 fills gaps with (often the same files; optional with stage 5 off, #15).
	ctx.stage = "input check"
	check_pair(read1, read2)
	if read1_toFill is not None and (read1_toFill, read2_toFill) != (read1, read2):
		check_pair(read1_toFill, read2_toFill)

	s = _Sample(_link_reads(config, ctx.sample_dir, logFile), (read1, read2), settings, ctx, log, runner, logFile)
	_clean_reads(s)
	_denovo_assembly(s)
	_scaffold(s)
	_first_consensus(s)
	_refine_assembly(s)
	_final_consensus(s)

	# The sample completed: with "Leave intermediate files: No" (the default) remove its intermediate
	# files, once, now. A sample that failed never gets here, so it keeps them for diagnosis. Best
	# effort: a file that can't be removed is a warning, not a failure (#129).
	if not settings.keep_intermediate:
		removed, warnings = intermediates.clean_up(ctx.sample_dir, projectName)
		logFile.write(removed)
		ctx.warnings += [w for w in warnings if w not in ctx.warnings]   # for the batch summary (#123); once, if stage 2 gave it too

	log("\n\nAll processes completed on sample "+projectName+"!!\n")


def assemble_sample(config, settings, log=print):
	"""Assemble one sample; return its batch.SampleResult (warnings, log, the genome it delivered).

	Raises whatever made the sample fail, after closing its log. Gives the caller's working
	directory back either way.
	"""
	ensure_tool_path(settings.installation_directory)
	ctx = batch.SampleContext(os.path.basename(config.source_path or config.project_name))
	here = os.getcwd()
	try:
		_run_sample(config, settings, log, ctx)
		return batch.record_success(ctx)
	finally:
		ctx.close()
		os.chdir(here)


def assemble_one(config, settings, log=print):
	"""Assemble one sample as the batch does, and return its batch.SampleResult (#234): a failed
	sample gets its FAILED marker and a log line, and doesn't raise; a completed one keeps its warnings
	(#123) and the genome it delivered. Gives the caller's working directory back."""
	ensure_tool_path(settings.installation_directory)
	ctx = batch.SampleContext(os.path.basename(config.source_path or config.project_name))
	here = os.getcwd()
	try:
		_run_sample(config, settings, log, ctx)
		return batch.record_success(ctx)   # with its warnings, if any (#123)
	except Exception as exc:   # not KeyboardInterrupt / SystemExit: those still stop the run
		result = batch.record_failure(ctx, exc, traceback.format_exc())
		log("\n\nSample "+ctx.name+" FAILED in stage "+ctx.stage+": "+batch.short_reason(exc)+"\n")
		return result
	finally:
		ctx.close()
		os.chdir(here)


def assemble_batch(configs, settings, log=print, on_sample=None):
	"""Assemble every sample in turn; return one batch.SampleResult each (ADR-0004 decision 2).

	A sample that fails gets a FAILED marker and an ok=False result, and the batch moves on. At the
	end the summary is written to batch_summary.txt in the batch folder and passed to `log`.
	`on_sample(config)` is called as each sample starts. Gives the caller's working directory back.
	Raises ValueError, before anything runs, if the batch folder's path is one the tools can't handle.
	"""
	problem = pathcheck.folder_problem(settings.batch_dir, pathcheck.ASSEMBLY)   # SPAdes and BLAST run in it (#284)
	if problem:
		raise ValueError(problem)
	ensure_tool_path(settings.installation_directory)
	here = os.getcwd()
	results = []
	try:
		for config in configs:
			if on_sample is not None:
				on_sample(config)
			results.append(assemble_one(config, settings, log))
		batch.write_summary(settings.batch_dir, results)
		log(batch.format_summary(results))
	finally:
		os.chdir(here)
	return results
