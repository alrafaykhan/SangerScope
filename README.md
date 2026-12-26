<img src="sangerscope/assets/icon.png" width="96" align="right">

SangerScope Ver 1.0.0
======================
**Analyse Sanger sequencing traces: variants, organism identification and CRISPR editing.**<br>
SangerScope is a free software for Sanger sequencing analysis in clinical environment.<br>
It supports automatic detection of variants including SNVs and indel variants (homozygous and heterozygous).<br>
Detected variants are provided in the form of HGVS (Human Genome Variation Society) nomenclature.

It runs in the browser and from the command line.

<img src="fig/fig_web_interface.png">

# 1. How to Run
**Windows: the setup program.** Download `SangerScope-1.0.0-Setup.exe` from the [latest release](https://github.com/alrafaykhan/SangerScope/releases/latest) and double-click it. Nothing else needs to be installed. The setup is small (about 2 MB) and downloads SangerScope (about 150 MB) while it installs, so keep the internet connected.

**Requires 64-bit Windows 10 (version 1803 or later) or Windows 11.** Windows 7, 8 and 8.1 are not supported.

Because SangerScope is new and not yet code-signed, Windows first shows a blue warning screen. This is normal for new programs and does not mean SangerScope is harmful. Follow these four steps:

<img src="fig/install_step1.png" width="640" alt="Step 1: on the blue Windows protected your PC screen, click More info">

<img src="fig/install_step2.png" width="640" alt="Step 2: click Run anyway; the setup opens">

<img src="fig/install_step3.png" width="640" alt="Step 3: the setup downloads SangerScope; keep the internet connected, then click Finish">

<img src="fig/install_step4.png" width="640" alt="Step 4: double-click the SangerScope icon on the desktop; it opens in the web browser">

SangerScope opens in your web browser, without a black window. When you are done, just close the browser tab: SangerScope stops by itself about a minute later. It can be removed like any other program (Settings → Apps).

Code signing: free code signing provided by [SignPath.io](https://signpath.io), certificate by [SignPath Foundation](https://signpath.org) (see the [code signing policy](CODE_SIGNING_POLICY.md)).

**macOS and Linux:** open a terminal, paste this line and press Enter:

```bash
curl -LsSf https://raw.githubusercontent.com/alrafaykhan/SangerScope/master/packaging/unix/install.sh | sh
```

It installs SangerScope for your user account (no administrator rights needed), using Python 3.11 or newer if it is there and otherwise a private copy of Python. On a Mac, start SangerScope from your Applications folder (~/Applications); on Linux from the application menu or with `sangerscope-app`. A terminal window opens; keep it open while you work and close it to stop. Run the same line again to update. To remove it, delete `~/Library/Application Support/SangerScope` and `~/Applications/SangerScope.app` (Mac), or `~/.local/share/sangerscope`, `~/.local/bin/sangerscope-app` and `~/.local/share/applications/sangerscope.desktop` (Linux).

**On a laboratory server (Docker):** the repository contains a `Dockerfile`:

```bash
docker build -t sangerscope .
docker run -d -p 8501:8501 -v sangerscope-data:/data --name sangerscope sangerscope
```

Everyone on the network then opens `http://SERVER:8501` in a browser. The history, the lab settings and the downloaded reference sets are kept in the `sangerscope-data` volume. SangerScope has no user accounts: put the server behind your institution's login (for example a reverse proxy with authentication). Without Docker, `sangerscope app --address 0.0.0.0 --no-browser` does the same.

**Any system, from the source code:** you need [Python](https://www.python.org) 3.11 or higher.

```bash
git clone https://github.com/alrafaykhan/SangerScope.git
cd SangerScope
pip install -e .
sangerscope app
```

`sangerscope app` starts the browser interface on your own computer (http://localhost:8501). Trace files are not sent anywhere else.<br>
On start, SangerScope asks GitHub once whether a newer version exists and shows a notice if so; set `SANGERSCOPE_NO_UPDATE_CHECK=1` to switch this off.<br>
The bundled reference transcripts are read from the `reference` folder of the repository; set `SANGERSCOPE_REFERENCE_DIR` to use another folder.

# 2. How to Use
1. Choose a reference sequence:<br>
&nbsp;&nbsp;- **Human genes:** search 53,657 human RefSeq transcripts by gene name or accession. The installer does not carry their sequences: each transcript is downloaded the first time you use it (a few seconds) and kept on your computer, so it works offline afterwards. Each downloaded sequence is checked against a fingerprint of the published file, so a page from a web filter or a damaged download is never used as a reference.<br>
&nbsp;&nbsp;- **Any organism (NCBI):** bacteria, viruses or any other organism. Search by organism and gene name (for example "Mycobacterium tuberculosis" and "rpoB"), or give the accession of a genome, plasmid or gene record (for example NC_045512.2) and pick a gene from its list. The gene is downloaded from NCBI with 500 bases on each side, turned to read forwards if it lies on the reverse strand, and numbered from its start codon. The protein effect uses the genetic code of the organism. Only the search words or the accession are sent to NCBI; trace files stay on your computer.<br>
&nbsp;&nbsp;- **My saved references:** every gene downloaded from NCBI is kept on your computer (in the `.sangerscope/references` folder of your user folder) and works without internet afterwards.<br>
&nbsp;&nbsp;- **My own file:** a FASTA (coding regions in upper case, everything else in lower case) or GenBank file.<br>
2. Add a forward and/or reverse trace file (.ab1).<br>
3. Check the trimming of the low-quality ends.<br>
Proper trimming is important for the correct identification of a heterozygous indel variant.<br>
Since bases with double peaks have low phred scores, the initial suggestion is to trim out the superimposed area generated by a heterozygous indel variant.<br>
In cases with heterozygous indel variants, adjust the "Bases to use" slider in order to include the maximal number of valid bases (including double peaks) and the minimal number of noise signals.<br>
4. Click 'Find variants'.<br>
5. The variant table is shown. The filter buttons above it work like Excel filters: each opens a search box and a list of the values in that column with a checkbox and a count, n (%), for example "Heterozygous — 15 (79%)"; type to narrow the list, untick values to hide those rows, or use "Select all" and "Clear". Filters stay in place while you click through the variants; "Reset filters" clears them all at once. Select a row to see the variant in the traces. The "Peak height" slider makes the peaks taller, so that weak signals and small second peaks are easier to see; it changes the picture only. The "Alignment" tab shows the aligned sequences, and the "Heterozygous indel" tab shows the two alleles separated from the double peaks.<br>
6. For every variant SangerScope gives:<br>
&nbsp;&nbsp;- the name in HGVS nomenclature and the **protein effect**, for example `p.(Ser450Leu)`, `p.(Phe924=)` for a silent change, `p.(Met1?)` for a changed start codon, `p.(Arg97Profs*23)` for a frameshift;<br>
&nbsp;&nbsp;- the **effect type**: missense, synonymous, nonsense, frameshift, in-frame deletion/insertion, start lost, stop lost, splice site (first two intron bases), splice region, intronic, 5' UTR or 3' UTR;<br>
&nbsp;&nbsp;- for heterozygous SNVs, a rough estimate of the **proportion of the signal** that carries the variant, from the peak heights;<br>
&nbsp;&nbsp;- for genes downloaded from NCBI, the **position on the genome** record; for human transcripts, a link that searches the variant in **ClinVar**, its position on the genome (hg38 and hg19), and a link that opens it in **Franklin** (Genoox). The genome position is looked up at NCBI when the variant is shown; only the variant name is sent. Intronic variants, which NCBI cannot place, are placed by counting from a nearby coding base along the built-in reference, and the link is shown only when the genome sequence around the variant matches the reference.<br>
7. Every variant has a **signal quality** rating: Good (clean signal), Check (look at the trace before reporting) or Poor (do not report without repeating the sequencing or confirming on the other strand). The rating uses the base quality values at and around the variant, double peaks in the surrounding bases, the size of the second peak for heterozygous calls, and whether the other trace shows the variant. Variants rated Poor are shown and marked in red; a switch above the table hides them. A warning is shown when a whole trace is of poor quality. The rating is a guide, not a validated cut-off, and it does not change which variants are called.<br>
**Wrong gene check.** SangerScope checks how much of each trace's good-quality read lines up with the chosen reference. Traces of the right gene match almost completely; traces of another gene match less than half. Below 60% the analysis stops with a red error, "These traces do not match the selected reference", and lists no variants; below 85% it warns.<br>
<img src="fig/fig_wrong_gene.png" width="640" alt="TP53 traces analysed against BRCA1: the analysis stops with a red error and lists no variants"><br>
8. **Peak shape.** Not every double peak is a heterozygote, and not every single peak is a clean homozygous change, so SangerScope checks the peak behind every SNV and shows the result in its own column (🟢 typical, 🟠 check, 🔴 not typical).<br>
&nbsp;&nbsp;- A **heterozygous** call needs two peaks centred on the same position, a second peak of normal width and roughly symmetric (not a broad dye blob or a one-sample spike), a second peak well above the background of its colour, a second colour that is not simply bleed-through (the same small signal under the other peaks of the main colour), and a main peak reduced by the share of the signal the second allele takes (to about half of nearby single peaks for a 50% heterozygote, less for a low-level or mosaic variant, which is therefore not penalised).<br>
&nbsp;&nbsp;- A **homozygous** call needs a peak of its own centred on the base, of normal width and roughly symmetric, of a height similar to the peaks around it, clearly above the background, and without a hidden peak of the reference base (15% of the main peak or more suggests a low-level second allele or contamination).<br>
&nbsp;&nbsp;A peak that fails these checks is rated "not typical" and its signal quality is set to Poor, with the reason shown. The variant stays in the list, so that a real but unusual call is not lost; the decision remains with the reviewer, ideally with confirmation on the other strand.<br>
9. For human genes, every variant gets its **exon or intron number** (from the transcript's NCBI record, so untranslated exons are counted), an **automated ACMG classification** with its criteria and points (for example "Pathogenic (25)"), and its **ClinVar** classification. The ACMG classification comes from [GeneBe](https://genebe.net), which applies the ACMG/AMP criteria with population, prediction, ClinVar and gene-specific data; GeneBe states that it is intended only for research purposes. When GeneBe has no answer, SangerScope shows its own partial scoring instead (PVS1, PM4, PP3/BP4 from REVEL, PM2/BS1/BA1 from gnomAD), marked as such. An automated classification is a starting point for a qualified reviewer, **not a final classification**: segregation, de novo status, phenotype and laboratory evidence must still be added. The lookups need an internet connection and take several seconds per sample; only the genome positions of the variants and the transcript name are sent (to NCBI, GeneBe, gnomAD and MyVariant.info).<br>
10. **Known variants.** In the "Known variants" tab, enter variants in c. notation (one per line, for example the familial variant `c.743G>A`, or `c.357_368del`). For each, SangerScope reads the genotype at exactly that position and reports it as **heterozygous**, **homozygous**, **not present** (only the reference base, read with good quality), **not covered**, or **check the traces** (the two traces disagree, the base quality is low, or the reference base differs from the one in the name). This is how familial variants are tested and NGS results confirmed: a "not present" result is stated explicitly, not only by the absence of a variant call. Insertions and deletions are looked up among the variants detected. The results are printed in the report.<br>
11. **Coverage.** The "Coverage" tab, and the report, state what was analysed: the c. ranges read with good quality (Q20 or higher in at least one trace), the part read on both strands, the coding bases analysed (for each coding exon and for the whole transcript), and whether a variant was detected there — for example "Analysed with good quality: c.673-62 to c.782+162 (334 bases). Coding bases analysed: 110 of 1,182 in the transcript (9%). No variant was detected in the analysed region." Coding parts that are not analysed need another read or primer pair.<br>
12. **Primer design.** Under the reference, "Design PCR / sequencing primers" designs primer pairs with [Primer3](https://primer3.org) for any coding exon or c. range: Tm 57–63 °C, products of 350–900 bases, primers at least 60 bases (adjustable) from the target so that the unreadable start of a read does not fall on it; long targets are split into overlapping amplicons. The built-in references keep only 300 intron bases on each side of an exon, so primers and products are kept within the real sequence; references downloaded from NCBI are complete. Common SNPs in the primer sites are not checked: check the primers (for example with SNPCheck or UCSC In-Silico PCR) before ordering.<br>
13. **Drug-resistance mutations.** For genes of bacteria downloaded from NCBI (or a FASTA file whose header names the organism), the variants are checked against a short, conservative catalogue of well-established resistance mutations: for *Mycobacterium tuberculosis* from the WHO catalogue of mutations (2nd edition, 2023) — *rpoB* (rifampicin; the RRDR codons 426–452, I491F, V170F), *katG* S315 and loss of function (isoniazid), the *fabG1-inhA* promoter and *inhA* S94A (isoniazid, ethionamide), *embB* M306/G406/Q497 (ethambutol), *pncA* (pyrazinamide), *gyrA* A90/S91/D94/G88 and *gyrB* E501 (fluoroquinolones), *rpsL* K43/K88 (streptomycin), *ethA*, *atpE* A63P and *Rv0678* (bedaquiline), *rplC* C154R (linezolid) — and the quinolone-resistance regions of *gyrA* / *parC* (*grlA*) in Enterobacterales, *Pseudomonas aeruginosa*, *Staphylococcus aureus*, *Neisseria gonorrhoeae* and *Helicobacter pylori*, as well as *rpoB* H481 in *S. aureus*. A mutation is reported only when the organism matches and the reference amino acid at that codon is the expected one. Absence of a listed mutation does not prove susceptibility; phenotypic testing remains the reference.<br>
14. The "Download" tab gives a printable report (PDF) with your sample ID and name, the analysed region, the known variants checked, resistance mutations and the variants, and the variant table (TSV, JSON).

**Many samples (batch):** choose "Many samples (batch)" at the top, pick one reference and add the trace files of all samples at once. Forward and reverse files are paired by their names (`sample_F.ab1` / `sample_R.ab1`, also `Fwd` / `Rev`, `Forward` / `Reverse`; a plate well after the direction is ignored). Check the pairing table and run. The "All variants" table lists the variants of every sample; click a row to see that variant's peaks in its sample's traces. Download one table with all variants and a zip with one PDF report per sample. In batch mode the suggested trimming is applied without review, so heterozygous indels whose double peaks are trimmed away are not detected; samples marked "trimming needs review" should be opened as one sample.

In batch mode, the known variants entered are genotyped in every sample (one column per variant, and a "Known variants" tab), each sample shows the region analysed and the coding bases covered, and resistance mutations get their own column. **Several amplicons per patient:** when the samples of one patient are named alike (`P01_ex2_F.ab1`, `P01_ex3_F.ab1`, …), tick "Several amplicons per patient" to see, per patient, all variants and how much of the coding sequence the amplicons cover together, with the exons still missing. **Plate:** when the file names contain the well (`…_A01.ab1`), the "Plate" tab shows the 96- or 384-well plate coloured by trace quality, so that failed wells stand out.

<img src="fig/fig_batch.png">

**Identify organism:** choose "Identify organism" at the top and add the trace files: one sample, or many samples at once. Forward and reverse reads of a sample are paired by their names (`sample_F.ab1` / `sample_R.ab1`, as in batch mode) and **combined into one longer sequence**: the reverse read is turned around, the overlap is aligned, and where the two reads disagree the base with the higher quality value is kept. A longer sequence (often 1,200 bases or more of 16S instead of about 500) separates more species. Choose the database and press "Search" (or "Identify N samples").<br>
&nbsp;&nbsp;- **On this computer**, in seconds: **bacteria and archaea** (16S rRNA, type strains), **fungi** (ITS), **fungi and yeasts** (28S rRNA, D1/D2 region) and **viruses** (RefSeq viral genomes, about half a minute per search). These are NCBI's curated RefSeq reference sequences, the same as the BLAST databases "16S_ribosomal_RNA", "ITS_RefSeq_Fungi", "28S_fungal_sequences" and "ref_viruses_rep_genomes". Each set is downloaded once from NCBI's file server (8 MB for 16S, 3 MB for ITS, 2 MB for 28S; 180 MB for the viral genomes, about 600 MB on disk) and kept in the `.sangerscope/identify` folder of your user folder; after that it works offline and the sequences are not sent anywhere. The date of the download and the number of sequences are shown and printed on the report; "Update" downloads the latest version. The search works like BLAST: the reference sequences sharing the most 12-base words with the read, on either strand, are aligned to it. Positions where the reference itself has an ambiguous base (N) are left out of the identity, so for such references the identity can be slightly higher than NCBI BLAST shows.<br>
&nbsp;&nbsp;- **At NCBI BLAST**: all virus sequences in GenBank, or any organism. This sends the sequence itself to NCBI. When NCBI is busy its queue for automated searches can be hours long; SangerScope then says so at once and gives the link where the queued search can be opened later. "Search on the NCBI BLAST website" opens the BLAST web page with the sequence filled in.<br>
The result gives the best matches with their percent identity and how much of the read they cover, and a one-line conclusion. For 16S, the common rule of thumb (CLSI MM18) is at least 99% identity for a species and at least 97% for a genus.<br>
&nbsp;&nbsp;- **Species that cannot be told apart.** Closely related species can share the same sequence of the gene sequenced. SangerScope lists the species that match nearly as well and says whether they all belong to one genus. For well-known groups that one gene cannot separate (for example *E. coli* / *Shigella*, the *Bacillus cereus* group, the *Streptococcus mitis* group with *S. pneumoniae*, the *Burkholderia cepacia* complex, the *Enterobacter cloacae* and *Klebsiella pneumoniae* complexes, the *Mycobacterium tuberculosis* complex, *Brucella*, *Aspergillus* sections *Fumigati* and *Nigri*) it names the group and the usual way to confirm the species, and points out where a reference laboratory is needed.<br>
&nbsp;&nbsp;- **Mixed samples.** Many double peaks along a read suggest more than one organism (a mixed culture or contamination). SangerScope counts them and marks such a sample "Check: possibly mixed sample", with a warning; a few double peaks are normal (differences between the gene copies of one organism). Low average base quality is reported too.<br>
&nbsp;&nbsp;- **Reports.** A printable PDF per sample (sample ID, analyst, files, read quality, the sequence searched, the database and its download date, the matches and the conclusion); for many samples a table of all samples (TSV) and a zip with one PDF per sample.<br>
&nbsp;&nbsp;- **Distance tree.** "Show a distance tree of the best matches" draws a neighbour-joining tree of the sample and the best-matching reference of each species (from pairwise differences in the region read), with the difference of the sample from each candidate. It is a quick picture from one gene, not a phylogenetic analysis.<br>
From the command line: `sangerscope identify S1_F.ab1 S1_R.ab1 S2_F.ab1 --database 16s --table results.tsv --report reports` (databases: `16s`, `its`, `28s`, `virus`; `virus-ncbi` and `all` search NCBI BLAST).<br>
**Validation:** `tests/test_validation_identify.py` checks 36 organisms (18 bacteria, 8 fungi by ITS, 4 by 28S and 6 viruses, among them *S. aureus*, *P. aeruginosa*, *M. tuberculosis*, *C. albicans*, *Candidozyma auris*, SARS-CoV-2 and HIV-1) and a mixed sample against NCBI's real reference sets, with simulated forward and reverse traces that contain sequencing errors. It runs on every change on GitHub; set `SANGERSCOPE_VALIDATE=1` to run it yourself.

<img src="fig/fig_identify.png">

<img src="fig/fig_identify_batch.png">

**CRISPR editing:** choose "CRISPR editing" at the top, add the trace of the unedited control, the trace(s) of the edited sample(s) (same PCR product and primer) and the guide sequence (protospacer, 5'→3', without the PAM). SangerScope finds the guide in the control read (either strand), places the cut site 3 bases before the PAM (SpCas9; adjustable), aligns the edited trace to the control before the cut and decomposes its peaks after the cut into shifted copies of the control (insertions and deletions of up to 10 bases, adjustable), by non-negative least squares — the TIDE method (Brinkman et al., Nucleic Acids Research 2014). The result gives the **editing efficiency**, the share of each indel size, the most likely inserted base of a +1 insertion, the fit quality (R²; below 0.9 the result is marked unreliable) and the aberrant signal along the read; one PDF report per edited sample and a table for all. From the command line: `sangerscope crispr control.ab1 edited1.ab1 edited2.ab1 --guide GAGTCCGAGCAGAAGAAGAA --report reports`.

**History:** every report or table downloaded is also kept on the computer, with the date and time, the computer account, the analyst and a summary ("History" at the top). Entries can be searched by sample, reference, analyst, result or date, opened, and their files downloaded again; deleting one is a deliberate action. The history is kept in the `.sangerscope/history` folder of your user folder and can be switched off in the lab settings.

**Lab settings:** the laboratory name, address and logo, the report title, a note under the title (for example the accreditation number), a note at the end and sign-off lines ("Analysed by", "Reviewed and approved by", each with name, signature and date) are printed on every PDF report. They are kept in `.sangerscope/lab_settings.json` and `lab_logo.png`; copy these files to use the same layout on other computers.

For human genes, ★ marks the **MANE Select** transcript, the one recommended for clinical reporting (MANE v1.5). The built-in transcripts date from 2021; where the current MANE Select version is newer, the current version number is shown.

# 3. Command Line
One sample:

```bash
sangerscope run --ref BRCA2 --fwd sample_F.ab1 --rev sample_R.ab1 --report sample.pdf
```

`--ref` takes a FASTA/GenBank file, a built-in transcript name such as `NM_000059.3(BRCA2)`, or a gene symbol (its MANE Select transcript is used). A reference for another organism is downloaded once with `sangerscope fetch` and then used by name:

```bash
sangerscope fetch --organism "Mycobacterium tuberculosis" --gene rpoB
sangerscope run --ref "NC_000962.3(rpoB)" --fwd sample_F.ab1 --rev sample_R.ab1
```

`sangerscope fetch --accession NC_045512.2` lists the genes of a record; add `--gene S` to download one. The variant table is written to standard output (`--format tsv|csv|json`, `--out FILE`).

Many samples, listed in a CSV or TSV manifest with the columns `sample`, `reference`, `forward`, `reverse`:

```bash
sangerscope batch manifest.csv --out results.tsv --report-dir reports
```

The same batch analysis is available in the browser interface. Add `--known "c.743G>A,c.733G>A"` to `run` or `batch` to genotype known variants (printed in the report and on the terminal).

Primers for the coding exons of a reference, or for a c. range:

```bash
sangerscope primers --ref TP53 --exon 5 7 --out primers.tsv
sangerscope primers --ref TP53 --range c.376-20:c.672+15
```

# 4. Parameter optimization
Generally SangerScope works fine with default parameters.<br>
However, parameters described below could be adjusted for the refinement of results.<br>
1. Cutoff for double peak detection (Advanced settings)<br>
To detect somatic variants, lower value than default value, such as 0.1~0.2 may be required.<br>
This adjustment could result in increased number of false positive variant calls. <br>
2. Gap opening penalty (Advanced settings)<br>
Manual adjustment of gap opening penalty is not necessary.<br>
When a higher value of gap opening penalty is required, SangerScope automatically applies a higher gap opening penalty and notifies the user that the heterozygous indel optimization mode is activated. <br>
3. Number of consecutive matches for finishing the search for the end of delins variant<br>
In normal cases, use of default value 5 is recommended. (range 1-10)<br>
In High quality traces, using higher values will give correct delins variant calling. <br>
In Poor Quality traces, increasing this value will result in the tendency of calling delins variants with longer insertion sequences. Decreasing this value will result in the tendency of calling delins variants with shorter insertion sequence or ins/del variant instead of delins variant. <br> 

# 5. Validation
The analysis was checked against the reference implementation of the method (see Acknowledgement): both were run on the same input and gave the same alignment and the same variant calls, on 2,500 simulated cases (SNVs, insertions, deletions, duplications and delins variants, homozygous and heterozygous, on one or both strands) and on four public real traces.

Simulated traces are cleaner than real ones. Before clinical use, validate SangerScope on your own traces with known variants, as for any analysis software.

Run the tests with `pip install -e ".[test]"` and `pytest`.

# 6. Utilized Libraries
NumPy, Biopython (GenBank files), Streamlit and Plotly (browser interface), fpdf2 (PDF report)<br>

# 7. License and Acknowledgement
Copyright 2026. Rafay Khan and Young-gon Kim. All rights reserved.<br>
SangerScope is distributed under the Apache License, Version 2.0 (see LICENSE and NOTICE).<br>
The analysis method and the bundled reference sequences are derived from SnackVar by Young-gon Kim. If you use SangerScope in published work, please cite:<br>
Kim YG, Kim MJ, Lee JS, Lee JA, Song JY, Cho SI, Park SS, Seong MW. SnackVar: An Open-Source Software for Sanger Sequencing Analysis Optimized for Clinical Use. J. Mol. Diagn. 2021;23:140-8. <br>

# 8. Updates
**Ver. 1.0.0** (first release)<br>
Browser interface for one sample or many samples (batch), and a command line tool <br>
References: built-in human RefSeq transcripts with MANE Select marked, any organism from NCBI by organism and gene name or by accession, or your own FASTA/GenBank file <br>
Detection of SNVs and of homozygous and heterozygous insertions, deletions, duplications and delins variants, named in HGVS nomenclature <br>
Protein effect and effect type for every variant, including splice site and splice region; codons interrupted by an intron handled correctly <br>
Signal quality rating for every variant, peak shape check for heterozygous and homozygous calls, and a warning for poor traces <br>
Colour-coded tables: signal quality and peak shape (🟢 good · 🟠 check · 🔴 poor) and clinical significance from ACMG and ClinVar (🔴 pathogenic or likely pathogenic · 🟠 uncertain or conflicting · 🟢 benign or likely benign) <br>
Trimming view of the whole trace, peak height control, heterozygous indel view and alignment view <br>
ClinVar and Franklin links and genome positions (hg38, hg19) for human variants <br>
Exon/intron number, automated ACMG classification (GeneBe) and ClinVar classification for human variants <br>
PDF report, variant table (TSV, CSV) and JSON export <br>
Organism identification: bacteria, fungi and viruses on this computer, forward and reverse reads combined, mixed-sample warning, known look-alike groups, distance tree, many samples at once, PDF reports <br>
Known-variant genotyping, coverage statement ("no variant detected in c.X to c.Y"), amplicons combined per patient, plate overview <br>
Drug-resistance mutations (WHO catalogue for M. tuberculosis; quinolone resistance in other bacteria) <br>
Primer design (Primer3), CRISPR editing analysis (TIDE), history of issued reports, laboratory report layout <br>
Windows installer, installation by one PowerShell line, installation on macOS and Linux by one terminal line, and a Docker image for laboratory servers <br>

# 9. Contact
Found a bug, or have an idea to improve SangerScope? Please write to **alrafaykhan@gmail.com** or open an issue at [github.com/alrafaykhan/SangerScope/issues](https://github.com/alrafaykhan/SangerScope/issues).<br>
For a bug report, please say what you did, what you expected and what happened, and attach the trace files (.ab1) if you can share them.<br>
