# 7. Annotation

## What it does

Annotation finds the genes in an HCMV genome. For each genome, you get the position of every gene, its
coding sequence, its protein, and notes on genes that are missing, broken or unusual.

## How it works

GRACy has a list of 170 HCMV protein-coding genes. For each gene, or **locus**, it has a set of known
versions of the protein, from many strains. It takes the loci one at a time:

1. **Find the gene.** The known proteins are compared with the genome, translated in all six reading
   frames. The version that matches best is used from here on. If nothing matches well enough, the gene
   is reported as **missing**.
2. **Find its exons.** That protein is aligned to the genome again, this time allowing for introns.
3. **Check the start and the stop.** The gene should begin with a start codon and end with a stop codon.
   If it doesn't, GRACy looks for one nearby.
4. **Check the length.** The protein should be within 10 amino acids of a known version. If it isn't, if
   a codon is missing, or if the start had to be moved far, GRACy aligns the protein again with a
   slower, more exact method and repeats the checks. This is the **refinement**.
5. **Look for early stops.** A stop codon in the middle makes the gene a **pseudogene**, unless the
   protein up to that stop is still at least 80% of a closely matching known version.

Last, GRACy looks for four long non-coding RNAs: RNA1.2, RNA2.7, RNA4.9 and RNA5.0. These are matched by
their DNA sequence, and at least 80% of the RNA must be found in one stretch.

Annotation only finds genes that are on its list. It doesn't predict new ones.

For code-level detail, see [ARCHITECTURE.md](../../operations/architecture/ARCHITECTURE.md).

## Walkthrough

This annotates the two genomes you made in [chapter 6's
walkthrough](06-de-novo-assembly.md#walkthrough). It takes about 10 minutes.

1. In the launcher, click **Annotation**.
2. Press **Select files** and select `merlin_genome.fasta` and `merlinVar_genome.fasta`, in
   `/home/ana/hcmv/assembly`.
3. Press **Open folder** and choose an output folder, such as `/home/ana/hcmv/annotation`.

![The annotation window, ready to run the walkthrough](img/annotation-window.png)

4. Press **Run**, and wait for the message **2 of 2 samples completed, 2 with warnings**. The warnings are
   expected, and are explained below.

The output folder now has six files for each genome, and the batch summary. Both genomes have all 170
protein-coding genes and all 4 RNAs.

The batch summary has one warning for `merlin_genome.fasta`: `1 pseudogene: UL128`. To see why, open
`merlin_genome.fasta_annotationWarnings.txt`. Nearly every line says that a valid ORF (open reading
frame) has been found, which is what you want. `UL128` is the exception:

```
Gene UL128 is a pseudogene!
- The coding sequence is interrupted by an early stop codon: 130 aa, where the best-matching known version (UL128_tr|Q6SX08|Q6SX08_HCMV) has 171
```

This is correct. The Merlin reference genome has a known mutation that breaks `UL128`.

Now look at the summary for `merlinVar`. It has 72 pseudogenes. This is because `merlinVar` isn't a real
virus: it was made by changing about 4,000 bases of Merlin at random, and many of the changes broke a
gene. **A real strain never looks like this.** In the eight published strains we tried, there were never
more than two pseudogenes.

## Inputs and settings

| Setting | What to choose |
|:---|:---|
| **Genomes to annotate** | One or more genomes, as `.fasta`, `.fa` or `.fas` files. Selecting again replaces the list. |
| **Output folder** | Where the results go. The folder is made if it doesn't exist. |

There are no other settings.

Each genome file must have:

- **One sequence only.** A file with several is refused, so an assembly in pieces has to be joined
  first, or split into one file for each piece.
- **A name line**, starting with `>`, before the sequence. The first word after the `>` is used as the
  sequence's name in the results.

The sequence can be in capital or small letters. The results are always in capitals.

A genome that is empty, has no name line or has several sequences fails, and the others carry on. The
summary says why. For example:

```
annotation takes one genome sequence per file; pieces.fasta has 2 records
```

The genome files can be in any folder and have any name. The output folder needs a [plain
path](03-launching-and-the-gui.md#naming-output-folders-and-samples), without spaces.

The genome can be in either direction. It doesn't have to be complete, but genes in the parts that
aren't there are reported as missing.

## Outputs

Each result's name starts with the full name of the genome file, such as
`merlin_genome.fasta_annotation.gff`. In this table, `…` stands for `merlin_genome.fasta`:

| File | What it is |
|:---|:---|
| `…_annotation.gff` | **The annotation:** the position of every gene. |
| `…_cds.fasta` | The coding sequence of each gene, with its introns removed, and the sequences of the four RNAs. |
| `…_proteins.fasta` | The protein of each gene, except pseudogenes. |
| `…_annotationWarnings.txt` | **The warnings file:** how the search for each gene went. |
| `…_logFile.txt` | The log: when each step ran, and any missing genes. |
| `…_tools.log` | Every command run, with what it printed. |
| `batch_summary.txt` | How each genome ended, with [its missing, broken and unusual genes](#what-the-batch-summary-says). |

[SNP calling](08-snp-calling.md) needs both the annotation and the coding sequences. GRACy doesn't make a
GenBank file.

A genome that fails leaves `merlin_genome.fasta_FAILED` ([chapter
3](03-launching-and-the-gui.md#finding-out-why-a-sample-failed)). Running a genome again into the same
folder replaces its results, but only if it completes. So if you see a `_FAILED` file *and* an
annotation, the annotation is from an earlier run.

### The annotation file

This is a table in the **GFF** format, which genome viewers such as IGV can show on top of the genome.
Each gene has several lines:

| Type (third column) | What it marks |
|:---|:---|
| `gene` | The whole gene, from its start codon to the end of its stop codon, including any introns. |
| `mRNA` | The same stretch. Only complete genes have this line. |
| `CDS` | One exon's coding sequence. A gene with three exons has three of these lines. |
| `misc_feature` | Used in place of `CDS` when the gene is a pseudogene or is incomplete. |
| `lncRNA` | A long non-coding RNA. |

**A gene's positions and its coding sequence always cover the same bases.** This is true of pseudogenes
and incomplete genes too. Both end with the stop codon. If GRACy found no stop codon, both end where the
match with the known protein ends.

Columns 4 and 5 are the first and last position, and column 7 is the strand. The last column has the
gene's name. For a pseudogene, it also has the word `Pseudo`, and the reason.

**SNP calling ignores genes marked `misc_feature`.** If you use this annotation there, variants in those
genes are found, but their effect on the protein isn't.

### The coding sequences and proteins

In both files, each name line has the gene and its strand, such as `>UL55 -`. The sequence of a gene or an
RNA on the minus strand is already reversed, so it can be read from start to end.

- **`*` in a protein is a stop codon,** and is always at the end.
- **`X` in a protein is an unknown amino acid,** from an `N` in the genome. GRACy gives no warning for
  these.
- **No `*` at the end** means that GRACy found no stop codon, so the gene is incomplete. Its real end may
  be further on.
- `UL30A` starts with `ACG` instead of `ATG`. This is its known start.
- **In files from older versions of GRACy, RNAs on the minus strand are in the wrong direction.** In most
  genomes these are RNA1.2, RNA2.7 and RNA5.0. Reverse-complement them, or annotate the genome again.
- **Older versions of GRACy also treated stop codons differently.** Some genes, such as `UL30A`, lack
  their stop codon in these two files though GRACy had found it, and a pseudogene's positions end 3 bases
  early. In a gene with no stop codon, the coding sequence has 3 extra bases. [SNP
  calling](08-snp-calling.md) still accepts these annotations.

**Pseudogenes are left out of the proteins file.** Their coding sequences are in the other file, with
`Pseudo` in the name line. Incomplete and shortened genes are in both files.

## Reading the results

### The warnings file

Despite its name, this file has a paragraph for *every* gene, in the order of the gene's names. Look for
the paragraphs that say something more than "A valid ORF has been found".

**The outcome.** Each paragraph has one of these:

| Outcome | What it means |
|:---|:---|
| `A valid ORF has been found for gene …` | The gene has a start, a stop and a normal length. If a line about an early stop follows, the gene is [shortened](#shortened-genes). |
| `A valid ORF for gene … after prediction refinement!` | The same, but it took the second, slower try. This is as good as the first. |
| `An incomplete ORF for gene … after prediction refinement!` | The start or the stop wasn't found, or the length is unusual. The position is the best that GRACy could find. Look at this gene yourself. |
| `Gene … is a pseudogene!` | The gene is broken. The next lines say why. |
| `Missing gene: …` | The gene wasn't found. See [below](#missing-genes). |
| `UL70: exonerate's refinement crashed (signal 11); the first pass's model is written, as an incomplete gene` | The second try failed (or `failed (exit 1)`), so the first try's position is written, as an incomplete gene. See [below](#exonerate-failed). |

**Problems with the gene.** These follow the outcome:

| Line | What it means |
|:---|:---|
| `Ends at an early stop codon: 226 aa, where the best-matching known version (…) has 247` | The gene is shorter than usual, but still counts as valid. The lengths are in amino acids (aa). See [below](#shortened-genes). |
| `The coding sequence is interrupted by an early stop codon: 130 aa, where the best-matching known version (…) has 171` | This makes the gene a pseudogene. The first length is up to the early stop. |
| `The coding sequence length is not multiple of 3` | Bases have been gained or lost, so the reading frame shifts. This also makes the gene a pseudogene. |
| `Frameshift in exon 10139-11333 (1 frameshift, from exonerate)` | The reading frame changes inside this exon. See [below](#frameshifts). |

**How the search went.** These come before the outcome, and only for genes whose start or stop wasn't
where it was expected:

| Line | What it means |
|:---|:---|
| `Either the start or the stop codon was not found. Searching nearby....` | The search begins. |
| `Looking for start codon upstream....` | GRACy first looks before the gene, then inside it (*downstream*). Stop codons are only looked for downstream. |
| `Valid start codon found downstream!` | It was found. |
| `Start codon refined 7 codons downstream` | How far it moved. 0 means that it was the very next codon, which is normal. |
| `Found a stop codon while searching for start codon upstream!` | That search ended, as a gene can't go past a stop codon. The other direction is tried next. |
| `No start codon within 30 codons upstream!` | That search found nothing nearby. |
| `Reached the genome's edge while searching…` | That search ended because the genome does. |
| `The prediction was not successful! Now attempting a refinement....` | The second, slower try begins. The same lines can then appear again. |

These lines can look alarming, but **only the outcome matters.** In Merlin, the genes `RL5A`, `RL6`,
`UL30A` and `UL73` all have them, and all four are found correctly.

**RNAs.** An RNA that was found isn't mentioned. One that wasn't annotated has a line at the end of the
file:

| Line | What it means |
|:---|:---|
| `RNA5.0 was left out: the longest stretch found is 29% of it (80% needed)` | Too little of the RNA was found in one stretch. The rest may be nearby, in separate pieces. |
| `RNA5.0 was left out: no match was found` | Nothing in the genome matches this RNA. |

### What the batch summary says

The batch summary names every gene that isn't simply intact, and every RNA that was left out. For example, this is the published strain
KP745655:

```
KP745655.fasta: 1 pseudogene: RL5A; 1 shortened gene: UL9; 2 loci with frameshifts: RL5A, UL9
```

| Phrase | What it means |
|:---|:---|
| `2 loci missing: …` | The genes weren't found. See [below](#missing-genes). |
| `2 pseudogenes: …` | A stop codon interrupts the gene, or its length isn't a multiple of 3. |
| `2 incomplete genes: …` | The start or the stop wasn't found, or the length is unusual. The gene isn't a pseudogene. |
| `2 shortened genes: …` | The gene is valid, but ends at an early stop. See [below](#shortened-genes). |
| `2 loci with frameshifts: …` | The reading frame changes inside the gene. See [below](#frameshifts). |
| `exonerate failed on 2 loci: … (see the warnings file)` | A tool failed on these genes, so each is incomplete or missing. See [below](#exonerate-failed). |
| `2 RNAs not annotated: …` | Less than 80% of each RNA was found in one stretch. Much of it may still be there: see [the warnings file](#the-warnings-file). |

A gene is in only one of the first four groups. One with a frameshift can be in two, as `RL5A` and `UL9` are
here.

The line ends with the place of the warnings file, which explains each gene. **Expect some warnings:** all
eight strains in [What to expect](#what-to-expect) had at least one. They are about the genes, and don't mean
that the run went wrong.

### Missing genes

A gene is missing if none of its known versions matches the genome well enough. The line says which of
two things happened:

- `did not provide any alignment`: nothing matched at all.
- `best tblastn hit is too weak (e-value 0.19, above 1e-10)`: the best match was no better than chance.
- `exonerate crashed (signal 11)` or `exonerate failed (exit 1)`: the tool that places the gene failed. See [below](#exonerate-failed).

There are three possible reasons:

- **The strain really lacks the gene.** Deletions are common in strains that have been grown in the lab
  for a long time.
- **The genome has a gap there.** Look for a block of `N`, or for a [gap left
  open](06-de-novo-assembly.md#gaps-left-open) in the assembly log.
- **The genome is incomplete,** and the gene is in the part that isn't there.

To tell them apart, look at the genes on either side in the annotation file. If they are closer together
than in Merlin, and there are no `N` between them, the gene has probably been deleted.

A gene that is only partly deleted is usually reported as incomplete instead.

**A damaged gene can be joined to its relative.** Some HCMV genes resemble each other, such as the
neighbours `US27` and `US28`. When we deleted part of `US28`, GRACy reported a valid `US28` that began
in `US27` and ended in `US28`, with an intron between them that doesn't exist. Suspect this if two genes
overlap in an unusual way, or if a gene has an intron that it doesn't have in Merlin.

### Exonerate failed

Each gene is placed by a tool called exonerate, sometimes twice: a second, slower try (the *refinement*)
when the first doesn't give a clean gene. Rarely, exonerate crashes, more often on a genome with many gaps.
GRACy tries a crash once more, and the log says so. If it fails again, only that gene is affected:

- **The second try failed:** the first try's position is written, as an incomplete gene.
- **The first try failed:** the gene is missing.

The rest of the genome is annotated as usual. Exonerate doesn't always crash in the same place, so
annotating the genome again may place the gene properly.

### Frameshifts

A frameshift is a place where one or two bases have been gained or lost, so everything after it is read
in the wrong frame. It is either a real mutation or a mistake in the genome, often in a long run of the
same base. To find out, look at the reads there ([chapter 6](06-de-novo-assembly.md#the-sample-folder)
says which files to open).

**A gene with a frameshift can still be listed as valid.** The wrong frame soon runs into a stop codon.
If enough of the protein is left, GRACy accepts it, as with any [shortened
gene](#shortened-genes). So check the protein of every gene that the summary lists with a frameshift, unless
it is also a pseudogene.

### Shortened genes

When a gene has an early stop, GRACy compares the protein up to that stop with the known versions that are
closest to this genome's gene, up to 20 of them:

- **If at least 80% of one of those proteins is still there,** the gene is kept. It ends at the new stop and
  is called valid. This is useful for genes whose length differs between strains.
- **If not, the gene is a pseudogene.** Its full length is kept, up to its usual stop codon.

What counts is the number of amino acids that match, not only the length. So a gene that is a little longer
than 80% can still be a pseudogene if it also differs in other places.

The warnings file gives the length in both cases. For example, this is `US9` in the published strain
KP745645, which is shortened but valid:

```
A valid ORF has been found for gene US9!
- Ends at an early stop codon: 226 aa, where the best-matching known version (US9_tr|A0A140D1H6|A0A140D1H6_HCMV) has 247
```

**A valid gene can still have lost up to about a fifth of its protein,** and GRACy can't tell whether what is
left works. So look at the genes that the batch summary calls shortened, above all those that matter to you.
The best-matching version can itself be unusually long, so check the gene's length in Merlin too.

### What to expect

We annotated eight published strains from GRACy's reference set. Each took about 5 minutes; a genome
with many damaged genes takes longer, as each refinement can take a minute. Of the 170 genes, each
strain had:

| | Genes |
|:---|:---|
| Missing | 0 |
| Pseudogenes | 0 to 2 |
| Incomplete | 0 to 3, most often `RL5A` or `RL6` |
| With a frameshift | 0 to 2 |
| Shortened | 0 or 1 |

The shortened genes were `UL9` (194 amino acids, where the best-matching
known version has 229) and `US9` (226 of 247).

`RL5A` and `RL6` differ greatly between strains, so they are often hard to find exactly. If your genome
has many more problems than this, suspect the assembly: check its coverage and its
[warnings](06-de-novo-assembly.md#warnings) before you draw conclusions about its genes.
