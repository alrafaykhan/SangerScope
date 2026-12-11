# Code signing policy

The Windows installer of SangerScope is built from the source code in this
repository by the "Windows installer" GitHub Actions workflow
(`.github/workflows/windows-installer.yml`). Only installers produced by that
workflow from the `master` branch are published as releases.

Free code signing provided by [SignPath.io](https://signpath.io), certificate by
[SignPath Foundation](https://signpath.org).

## Team roles

- Committers and reviewers: [alrafaykhan](https://github.com/alrafaykhan)
- Approvers of signing requests: [alrafaykhan](https://github.com/alrafaykhan)

## Privacy

SangerScope runs on the user's own computer. Trace files and results are not
sent anywhere. The program contacts other servers only in these cases:

- NCBI, when the user searches for or downloads a reference sequence: only the
  search words or the accession are sent.
- GitHub, once on start, to ask whether a newer version exists. This can be
  switched off by setting `SANGERSCOPE_NO_UPDATE_CHECK=1`.
- NCBI Variation Services, when a human variant is shown, to find its position on the
  genome for the Franklin link: only the variant name (transcript and c. change) is sent.
  For intronic variants, a nearby coding position of the transcript and a short stretch of the
  public genome sequence are requested instead.
- GeneBe, gnomAD and MyVariant.info, after the analysis of a human gene, for the automated
  ACMG classification: only the genome positions of the variants are sent.
- NCBI, after the analysis of a human gene, for the exon structure of the transcript: only the
  transcript accession is sent.
- NCBI's file server, the first time a database is used in "Identify organism" (bacteria, fungi or
  viruses), or when the user presses "Update": the reference sequences are downloaded; nothing is
  sent. The search itself runs on the computer.
- NCBI BLAST, only when the user searches viruses or any organism in "Identify organism": the
  trimmed sequence of that trace is sent, and the taxonomy IDs of the matches are looked up.
- ClinVar and Franklin, only when the user clicks the link of a variant.
- Everything else (known-variant checks, coverage, resistance mutations, primer design, CRISPR analysis,
  the history of reports and the lab settings) runs and is stored on the computer only.
