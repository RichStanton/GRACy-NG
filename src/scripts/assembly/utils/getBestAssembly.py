import sys
import os
import shutil
from Bio import SeqIO

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "utils"))
import assemblylimits  # noqa: E402
from toolrunner import ToolRunner, ToolError  # noqa: E402


import numpy

read1 = sys.argv[1]
read2 = sys.argv[2]
installationDirectory = sys.argv[4]
numThreads = sys.argv[5]
memoryGb = sys.argv[6]
runner = ToolRunner(installationDirectory)   # #12: tool failures raise instead of passing silently

outfile = open(sys.argv[3],"w")
outfile.write("RunNumber\tSubSampledReads\tN50\tLongestScaffold\tN\n")

#get total number of reads
print("Retrieving number of reads....")
with open(read1, "rb") as fh:   # was `wc -l`: count newline characters
    numReads = float(sum(chunk.count(b"\n") for chunk in iter(lambda: fh.read(1 << 20), b"")))/4
print("The dataset contains ",numReads,"reads")


bestAssemblyN50 = ""
bestN50 = 0
bestLength = 0
bestAssembly_length = 0
runs = 0
failures = []
for b in range(2):
    for a in range(int(numReads*0.1),int(numReads*1),int(numReads*0.2)):
        print("Subsampling ",a,"reads....")
        runner.run("seqtk", "sample", "-s"+str(a*b), read1, str(a), stdout="subsample_1.fq")
        runner.run("seqtk", "sample", "-s"+str(a*b), read2, str(a), stdout="subsample_2.fq")
        print("Performing de novo assembly....")
        # SPAdes runs from its own env (src/condaSpades, SPAdes 4.x) — the pinned 3.12 build
        # segfaults on modern glibc, and 4.x needs a newer Python than the py37 base. See ADR-0002.
        # A failed subsample is tolerated (the best of the others is used) and listed for the pipeline
        # to report (#298); if no subsample assembles at all, this script fails (see the end).
        runs += 1
        try:
            runner.run("spades.py", "-1", "subsample_1.fq", "-2", "subsample_2.fq", "--cov-cutoff", "auto",
                       "--careful", "-k", "53,63,73,83", *assemblylimits.spades_args(numThreads, memoryGb),
                       "-o", "outputSpades_"+str(a)+"_"+str(b))
        except ToolError as exc:
            print("SPAdes run for subsample %s (pass %s) failed; trying the others.\n%s" % (a, b, exc),
                  file=sys.stderr)
            outOfMemory = assemblylimits.ran_out_of_memory("outputSpades_"+str(a)+"_"+str(b))
            failures.append(assemblylimits.SpadesFailure(
                a, b+1, assemblylimits.OUT_OF_MEMORY if outOfMemory else "exit "+str(exc.returncode)))
        scaffolds = "./outputSpades_"+str(a)+"_"+str(b)+"/scaffolds.fasta"
        # Each run's scaffolds, read once (#427: one scaffold, or an empty file, crashed the old reading).
        # Closed when read: on NFS an open file keeps its folder from being removed (#412).
        sequences = []
        if os.path.isfile(scaffolds):
            with open(scaffolds) as fh:   # SeqIO.parse given a path leaves it open
                sequences = [str(record.seq) for record in SeqIO.parse(fh, "fasta")]
        if not sequences:
            if not (failures and failures[-1][:2] == (a, b+1)):   # SPAdes ended well but assembled nothing (#427)
                failures.append(assemblylimits.SpadesFailure(a, b+1, assemblylimits.NO_SCAFFOLDS))
            continue
        lengths = sorted((len(seq) for seq in sequences), reverse=True)
        longestScaffold = lengths[0]
        if longestScaffold > bestLength:
            bestLength = longestScaffold
            bestAssembly_length = scaffolds
        # N50: the length of the scaffold that takes the running total, longest first, to half the total.
        csum = numpy.cumsum(lengths)
        n50 = lengths[int(numpy.argmax(csum >= int(sum(lengths)/2)))]
        numN = str(sum(seq.upper().count("N") for seq in sequences))
        print(a,n50,longestScaffold,numN)
        outfile.write(str(b)+"\t"+str(a)+"\t"+str(n50)+"\t"+str(longestScaffold)+"\t"+numN+"\n")
        if n50 > bestN50:
            bestN50 = n50
            bestAssemblyN50 = scaffolds


outfile.close()
print("The best assembly for N50 is in ",bestAssemblyN50)
print("The best assembly for longest scaffold is in ",bestAssembly_length)
if bestAssemblyN50 == "":
    message = "SPAdes produced no assembly for any subsample (see the SPAdes errors above)."
    if any(failure.reason == assemblylimits.OUT_OF_MEMORY for failure in failures):
        message += "\n"+assemblylimits.out_of_memory_advice(memoryGb)
    sys.exit(message)
assemblylimits.write_spades_failures(runs, failures)
shutil.copy(bestAssemblyN50, ".")
# The pipeline's stage 2 removes the outputSpades_* folders, best effort, and reports any it can't (#412).

