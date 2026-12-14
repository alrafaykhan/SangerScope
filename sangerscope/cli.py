"""Command line interface: single runs, batch runs and launching the browser interface."""

from __future__ import annotations

import argparse
import os
import csv
import subprocess
import sys
from pathlib import Path

from . import __version__
from .analysis import AnalysisError, Settings, analyze
from .export import COLUMNS, to_delimited, to_html_report, to_json, to_pdf_report, variant_rows
from .reference import ReferenceError
from .refs import resolve


def _settings(args) -> Settings:
    return Settings(
        second_peak_cutoff=args.cutoff,
        gap_open_penalty=args.gap_open_penalty,
        delins_cutoff=args.delins_cutoff,
        first_number=args.first_number,
    )


def _add_settings(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--cutoff", type=float, default=0.30, help="cutoff for double peak detection (default 0.30; 0.1-0.2 for somatic variants)")
    parser.add_argument("--gap-open-penalty", type=int, default=30, help="gap opening penalty (default 30; raised automatically when needed)")
    parser.add_argument("--delins-cutoff", type=int, default=5, help="consecutive matches that end a delins variant (default 5, range 1-10)")
    parser.add_argument("--first-number", type=int, default=1, help="coding DNA number of the first coding base of a custom reference (default 1)")
    parser.add_argument("--reference-dir", type=Path, default=None, help="folder or references.zip with the built-in references (default ./reference)")


def _read(path: str | None) -> bytes | None:
    return Path(path).read_bytes() if path else None


def cmd_run(args) -> int:
    if not args.fwd and not args.rev:
        print("error: give at least one of --fwd and --rev", file=sys.stderr)
        return 2
    try:
        reference = resolve(args.ref, args.reference_dir)
        if not reference.is_ready:
            if args.transcript is None:
                print("error: the GenBank reference has several transcripts; choose one with --transcript N:", file=sys.stderr)
                for i, tv in enumerate(reference.transcripts, 1):
                    print(f"  {i}: {tv.description} ({tv.size} bp)", file=sys.stderr)
                return 2
            reference.select_transcript(args.transcript - 1)
        result = analyze(reference, _read(args.fwd), _read(args.rev), _settings(args))
    except (AnalysisError, ReferenceError, OSError, IndexError) as ex:
        print(f"error: {ex}", file=sys.stderr)
        return 1
    from . import exons

    exons.annotate(result)

    for message in result.messages:
        print(f"note: {message}", file=sys.stderr)
    from .coverage import check_known, coverage, parse_list
    from .resistance import annotate as resistance_hits

    print(coverage(result).statement, file=sys.stderr)
    known = check_known(result, parse_list(args.known)) if args.known else []
    for call in known:
        print(f"known variant {call.variant}: {call.label}. {call.detail}", file=sys.stderr)
    hits = resistance_hits(result)
    for hit in hits:
        print(f"resistance: {hit.variant} {hit.protein}: {hit.drug}, {hit.level} ({hit.source})", file=sys.stderr)
    fwd_name = Path(args.fwd).name if args.fwd else ""
    rev_name = Path(args.rev).name if args.rev else ""
    if args.format == "json":
        text = to_json(result, fwd_name, rev_name)
    else:
        text = to_delimited(result, "," if args.format == "csv" else "\t")
    if args.out:
        Path(args.out).write_text(text)
    else:
        sys.stdout.write(text if text.endswith("\n") else text + "\n")
    if args.report:
        if args.report.lower().endswith(".pdf"):
            Path(args.report).write_bytes(to_pdf_report(result, fwd_name, rev_name, known=known, resistance=hits))
        else:
            Path(args.report).write_text(to_html_report(result, fwd_name, rev_name))
    return 0


def cmd_batch(args) -> int:
    manifest = Path(args.manifest)
    base = manifest.parent
    with open(manifest, newline="") as handle:
        sample_text = handle.read()
    dialect = csv.Sniffer().sniff(sample_text.splitlines()[0], delimiters=",\t;")
    rows = list(csv.DictReader(sample_text.splitlines(), dialect=dialect))
    required = {"sample", "reference"}
    if not rows or not required.issubset(rows[0]):
        print("error: the manifest needs the columns: sample, reference, forward, reverse", file=sys.stderr)
        return 2

    delimiter = "," if str(args.out).lower().endswith(".csv") else "\t"
    failures = 0
    with open(args.out, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=["sample", "exon_intron", "status"] + [c for c in COLUMNS if c != "exon_intron"],
                                delimiter=delimiter, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            sample = (row.get("sample") or "").strip()

            def path(key: str) -> str | None:
                value = (row.get(key) or "").strip()
                if not value:
                    return None
                p = Path(value)
                return str(p if p.is_absolute() else base / p)

            fwd, rev = path("forward"), path("reverse")
            try:
                ref_spec = row["reference"].strip()
                ref_path = base / ref_spec
                reference = resolve(str(ref_path) if ref_path.is_file() else ref_spec, args.reference_dir)
                if not reference.is_ready:
                    raise ReferenceError("GenBank reference with several transcripts is not supported in batch mode")
                if not fwd and not rev:
                    raise AnalysisError("no trace file given")
                result = analyze(reference, _read(fwd), _read(rev), _settings(args))
                from . import exons

                exons.annotate(result)
            except (AnalysisError, ReferenceError, OSError, IndexError) as ex:
                failures += 1
                writer.writerow({"sample": sample, "status": "error: " + str(ex).splitlines()[0]})
                print(f"{sample}: error: {str(ex).splitlines()[0]}", file=sys.stderr)
                continue
            variants = variant_rows(result)
            status = "ok" if not result.messages else "ok; " + " / ".join(m.splitlines()[0] for m in result.messages)
            if not variants:
                writer.writerow({"sample": sample, "status": status + "; no variant detected"})
            for v in variants:
                writer.writerow({"sample": sample, "status": status, **v})
            if args.report_dir:
                Path(args.report_dir).mkdir(parents=True, exist_ok=True)
                from .coverage import check_known, parse_list
                from .resistance import annotate as resistance_hits

                known = check_known(result, parse_list(args.known)) if args.known else []
                (Path(args.report_dir) / f"{sample}.pdf").write_bytes(
                    to_pdf_report(result, Path(fwd).name if fwd else "", Path(rev).name if rev else "", sample,
                                  known=known, resistance=resistance_hits(result))
                )
            print(f"{sample}: {len(variants)} variant(s)", file=sys.stderr)
    print(f"{len(rows) - failures} of {len(rows)} samples analysed; results in {args.out}", file=sys.stderr)
    return 1 if failures else 0


def cmd_fetch(args) -> int:
    """Download a reference from NCBI and save it for later runs."""
    from . import ncbi

    try:
        if args.accession:
            info = ncbi.record_info(args.accession)
            if not args.gene:
                print(f"{info.accession}  {info.title}  ({len(info.genes)} coding sequences)")
                for g in info.genes:
                    print("  " + g.label)
                print("Choose one with --gene NAME.", file=sys.stderr)
                return 0
            matches = ncbi.find_gene(info, args.gene)
            if not matches:
                print(f"error: {info.accession} has no coding sequence named {args.gene}", file=sys.stderr)
                return 1
            reference = ncbi.reference_for_cds(info.accession, matches[0])
        elif args.organism and args.gene:
            hits = ncbi.search_genes(args.organism, args.gene)
            if hits:
                if len(hits) > 1:
                    print("Several genes match; using the first. Use --accession to choose another:", file=sys.stderr)
                    for h in hits[:8]:
                        print("  " + h.label, file=sys.stderr)
                reference = ncbi.reference_for_hit(hits[0])
            else:
                records = ncbi.search_records(args.organism, args.gene)
                if not records:
                    print(f"error: NCBI has no gene {args.gene} for {args.organism}", file=sys.stderr)
                    return 1
                print("NCBI Gene has no entry, but these sequence records carry the gene. Fetch one with", file=sys.stderr)
                print("  sangerscope fetch --accession ACCESSION --gene " + args.gene, file=sys.stderr)
                for r in records:
                    print("  " + r.label, file=sys.stderr)
                return 1
        else:
            print("error: give --organism and --gene, or --accession (and --gene)", file=sys.stderr)
            return 2
        path = ncbi.save_reference(reference)
    except (ncbi.NcbiError, ReferenceError, OSError) as ex:
        print(f"error: {ex}", file=sys.stderr)
        return 1
    print(f"{reference.name}\t{path}")
    print(f"Saved. Use it with: sangerscope run --ref \"{reference.name}\" ...", file=sys.stderr)
    return 0


IDENTIFY_DATABASES = ["16s", "its", "28s", "virus", "virus-ncbi", "all"]


def cmd_identify(args) -> int:
    """Identify the organism of one or more samples; forward and reverse reads (…_F / …_R) are combined."""
    from pathlib import Path

    from . import identify, idreport
    from .pairing import pair_files
    from .trace import Trace

    database = dict(zip(IDENTIFY_DATABASES, identify.DATABASES))[args.database]
    paths = {Path(p).name: Path(p) for p in args.traces}
    pairs = pair_files(list(paths))
    where = "on this computer" if identify.is_local(database) else "with NCBI BLAST"
    print(f"Identifying {len(pairs)} sample(s) {where} ({database})...", file=sys.stderr)
    samples, failed = [], 0
    for pair in pairs:
        sample = idreport.Sample(pair.sample, [n for n in (pair.forward, pair.reverse) if n])
        try:
            reads = []
            for label, name in (("Forward", pair.forward), ("Reverse", pair.reverse)):
                if name:
                    trace = Trace.from_file(paths[name])
                    reads.append(identify.read_trace(trace, trace.suggested_trim(), label, name))
            sample.query = identify.build_query(reads)
            sample.result = identify.identify(
                sample.query.sequence, database,
                lambda rid, waited, est: print(f"  request {rid}: {waited} s", file=sys.stderr),
                lambda f: print(f"\r  downloading reference sequences: {f:.0%}", end="", file=sys.stderr),
            )
        except (identify.BlastError, OSError, ValueError) as ex:
            sample.error = str(ex)
            failed += 1
        samples.append(sample)
        print(f"\n== {sample.name}" if len(pairs) > 1 else "", end="\n" if len(pairs) > 1 else "")
        if sample.error:
            print(f"error: {sample.error}", file=sys.stderr)
            continue
        for note in sample.query.notes:
            print(f"warning: {note}", file=sys.stderr)
        result = sample.result
        print(f"Searched: {sample.query.description}")
        print(result.summary)
        if result.genus_summary:
            print(result.genus_summary)
        if result.group:
            print(f"Known group: {result.group}. {result.group_advice}")
        if result.url:
            print(f"Full result: {result.url}")
        if result.database_info:
            print(f"Reference sequences: {result.database_info}")
        print("organism\tidentity\tquery_cover\taccession\tdescription")
        for h in result.hits[: args.top]:
            print(f"{h.species}\t{identify.identity_text(h).rstrip('%')}\t{h.coverage:.0f}\t{h.accession}\t{h.title}")
    if args.table:
        Path(args.table).parent.mkdir(parents=True, exist_ok=True)
        Path(args.table).write_text(idreport.to_tsv(samples), encoding="utf-8")
        print(f"Table written to {args.table}", file=sys.stderr)
    if args.report:
        folder = Path(args.report)
        folder.mkdir(parents=True, exist_ok=True)
        for sample in samples:
            (folder / f"{sample.name}_identification.pdf").write_bytes(idreport.to_pdf(sample, args.analyst or ""))
        print(f"PDF reports written to {folder}", file=sys.stderr)
    return 1 if failed == len(samples) else 0


def cmd_crispr(args) -> int:
    """Editing efficiency of edited traces against a control (TIDE decomposition)."""
    from . import crispr
    from .trace import Trace

    try:
        control = Trace.from_file(args.control)
    except (OSError, ValueError) as ex:
        print(f"error: control trace: {ex}", file=sys.stderr)
        return 1
    settings = crispr.Settings(cut_offset=args.cut_after, max_indel=args.max_indel, window_length=args.window)
    rows = []
    for path in args.edited:
        try:
            rows.append((Path(path).name, crispr.analyse(control, Trace.from_file(path), args.guide, settings), ""))
        except (crispr.CrisprError, OSError, ValueError) as ex:
            rows.append((Path(path).name, None, str(ex)))
            print(f"{Path(path).name}: error: {ex}", file=sys.stderr)
    text = crispr.to_tsv(rows)
    if args.out:
        Path(args.out).write_text(text)
    else:
        sys.stdout.write(text)
    if args.report:
        folder = Path(args.report)
        folder.mkdir(parents=True, exist_ok=True)
        for name, result, _ in rows:
            if result is not None:
                (folder / f"{Path(name).stem}_crispr.pdf").write_bytes(crispr.to_pdf(name, Path(args.control).name, result))
    for name, result, _ in rows:
        if result is not None:
            print(f"{name}: editing efficiency {100 * result.efficiency:.1f}% (R² {result.r_squared:.2f}); "
                  + ", ".join(f"{crispr.size_label(s)} {100 * f:.0f}%" for s, f in result.components[:5]), file=sys.stderr)
    return 1 if all(r is None for _, r, _ in rows) else 0


def cmd_primers(args) -> int:
    """PCR / sequencing primers for the coding exons (or a c. range) of a reference."""
    from . import primers

    try:
        reference = resolve(args.ref, args.reference_dir)
    except (ReferenceError, OSError) as ex:
        print(f"error: {ex}", file=sys.stderr)
        return 1
    if args.range:
        lookup = {primers.c_notation(reference, g): g for g in range(1, len(reference.sequence) + 1)}
        try:
            first_c, last_c = [p.strip() for p in args.range.split(":")]
            wanted = [(f"{first_c} to {last_c}", lookup[first_c], lookup[last_c])]
        except (ValueError, KeyError):
            print("error: give the range as FIRST:LAST in c. notation, for example c.376-20:c.672+15", file=sys.stderr)
            return 2
    else:
        wanted = [(label.split(" (")[0], a, b) for label, a, b in primers.targets(reference)]
        if args.exon:
            wanted = [t for t in wanted if t[0].split()[-1] in {str(e) for e in args.exon}]
    amplicons, failed = [], 0
    for label, a, b in wanted:
        try:
            amplicons += primers.design(reference, a, b, label, args.margin, count=args.pairs)
        except primers.PrimerError as ex:
            failed += 1
            print(f"{label}: {ex}", file=sys.stderr)
    text = primers.to_tsv(amplicons)
    if args.out:
        Path(args.out).write_text(text)
    else:
        sys.stdout.write(text)
    return 1 if failed and not amplicons else 0


def _free_port(preferred: int) -> int:
    """`preferred` if nothing listens on it, otherwise a free port chosen by the system."""
    import socket

    with socket.socket() as probe:
        if probe.connect_ex(("127.0.0.1", preferred)) != 0:
            return preferred
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        return sock.getsockname()[1]


def _open_browser_when_ready(url: str, timeout: float = 90.0) -> None:
    import threading
    import time
    import urllib.request
    import webbrowser

    def wait() -> None:
        deadline = time.time() + timeout
        while time.time() < deadline:
            try:
                urllib.request.urlopen(url + "/_stcore/health", timeout=2).read()
                webbrowser.open(url)
                return
            except OSError:
                time.sleep(0.5)

    threading.Thread(target=wait, daemon=True).start()


def windows_shortcut(quiet: bool = False) -> int:
    """Create or update the desktop shortcut "SangerScope" (Windows), with the SangerScope icon.

    The shortcut starts SangerScope without a window (pythonw.exe) and in the folder that holds the program
    files, so that it works wherever the portable folder was unpacked; it is updated when the folder moves."""
    if os.name != "nt":
        if not quiet:
            print("Desktop shortcuts are made on Windows only.", file=sys.stderr)
        return 1
    python_dir = Path(sys.executable).resolve().parent
    pythonw = python_dir / "pythonw.exe"
    root = python_dir.parent
    icon = root / "SangerScope.ico"
    if not pythonw.exists():
        if not quiet:
            print("pythonw.exe was not found next to this Python.", file=sys.stderr)
        return 1
    desktop = Path(os.environ.get("USERPROFILE", str(Path.home()))) / "Desktop"
    script = (
        "$s = (New-Object -ComObject WScript.Shell).CreateShortcut([Environment]::GetFolderPath('Desktop') + '\\SangerScope.lnk');"
        f"$s.TargetPath = '{pythonw}';"
        "$s.Arguments = '-m sangerscope app --exit-when-closed';"
        f"$s.WorkingDirectory = '{root}';"
        + (f"$s.IconLocation = '{icon}';" if icon.exists() else "")
        + "$s.Description = 'SangerScope: Sanger sequencing analysis'; $s.Save()"
    )
    try:
        subprocess.run(["powershell", "-NoProfile", "-NonInteractive", "-Command", script], check=True,
                       stdin=subprocess.DEVNULL, capture_output=True,
                       creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0), timeout=60)
    except (OSError, subprocess.SubprocessError) as ex:
        if not quiet:
            print(f"The shortcut could not be created: {ex}", file=sys.stderr)
        return 1
    if not quiet:
        print(f"Desktop shortcut created: {desktop / 'SangerScope.lnk'}")
    return 0


def _shortcut_points_here() -> bool:
    """True when the desktop shortcut exists and already starts this copy of SangerScope."""
    link = Path(os.environ.get("USERPROFILE", str(Path.home()))) / "Desktop" / "SangerScope.lnk"
    if not link.exists():
        return False
    try:
        text = link.read_bytes().decode("utf-16-le", errors="ignore") + link.read_bytes().decode("latin-1", errors="ignore")
    except OSError:
        return False
    return str(Path(sys.executable).resolve().parent) in text


def cmd_shortcut(args) -> int:
    return windows_shortcut()


def _windowless() -> bool:
    """True when started without a console window (pythonw.exe, as the Windows shortcuts do)."""
    return sys.stdout is None or sys.stderr is None or Path(sys.executable).name.lower() == "pythonw.exe"


def cmd_app(args) -> int:
    log = None
    if _windowless():
        # Without a window, nothing would be seen: messages and any error go to a log file instead.
        from .labsettings import home_dir

        try:
            home_dir().mkdir(parents=True, exist_ok=True)
            log = open(home_dir() / "sangerscope.log", "w", encoding="utf-8", buffering=1)
        except OSError:
            log = open(os.devnull, "w")
        sys.stdout = sys.stderr = log
    try:
        return _run_app(args, log)
    except Exception:
        if log is None:
            raise
        import traceback

        log.write("SangerScope could not start:\n" + traceback.format_exc())
        return 1
    finally:
        if log is not None:
            log.close()


def _run_app(args, log) -> int:
    app = Path(__file__).resolve().parent / "app.py"
    port = args.port or _free_port(8501)
    url = f"http://{'localhost' if args.address in ('localhost', '127.0.0.1', '0.0.0.0') else args.address}:{port}"
    print(f"SangerScope {__version__} is starting at {url} (Python: {sys.executable}, folder: {os.getcwd()})")
    command = [
        sys.executable, "-m", "streamlit", "run", str(app),
        "--server.port", str(port),
        "--server.address", args.address,
        "--server.headless", "true",
        "--browser.gatherUsageStats", "false",
        "--server.fileWatcherType", "none",
        "--client.toolbarMode", "minimal",
        "--theme.base", "light",
        "--theme.primaryColor", "#0f766e",
        "--theme.backgroundColor", "#f3f7f6",
        "--theme.secondaryBackgroundColor", "#e6eeec",
        "--theme.textColor", "#10302c",
    ]
    if args.create_shortcut and os.name == "nt" and not _shortcut_points_here():
        print("creating the desktop shortcut:", "done" if windows_shortcut(quiet=True) == 0 else "failed")
    env = dict(os.environ)
    marker = None
    if args.exit_when_closed:
        import tempfile

        env["SANGERSCOPE_EXIT_WHEN_CLOSED"] = "1"
        marker = os.path.join(tempfile.gettempdir(), f"sangerscope-{os.getpid()}-{port}.started")
        env["SANGERSCOPE_LIFETIME_MARKER"] = marker
    if log is None:
        if args.exit_when_closed:
            print("It stops by itself about a minute after its last browser tab is closed (or press Ctrl+C).")
        else:
            print("Keep this window open while you use it; close it (or press Ctrl+C) to stop.")
    if not args.no_browser:
        _open_browser_when_ready(url)
    try:
        # stdin is given explicitly: a program started without a window has no valid console handles to pass on
        process = subprocess.Popen(command, env=env, stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                                   creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0) if log is not None else 0)
        if marker:
            from .lifetime import first_page_guard

            first_page_guard(process, marker)
        code = process.wait()
        print(f"SangerScope stopped (exit code {code}).")
        return code
    except KeyboardInterrupt:
        return 0
    finally:
        if marker and os.path.exists(marker):
            os.remove(marker)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="sangerscope", description="Analyse Sanger sequencing traces: variants, organism identification and CRISPR editing")
    parser.add_argument("--version", action="version", version=f"SangerScope {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    run = sub.add_parser("run", help="analyse one sample")
    run.add_argument("--ref", required=True, help="reference: FASTA/GenBank file, bundled name such as 'NM_000059.3(BRCA2)', a gene symbol with one bundled transcript, or a reference saved with 'sangerscope fetch'")
    run.add_argument("--fwd", help="forward trace (.ab1)")
    run.add_argument("--rev", help="reverse trace (.ab1)")
    run.add_argument("--transcript", type=int, help="transcript number for a GenBank reference with several")
    run.add_argument("--format", choices=["tsv", "csv", "json"], default="tsv")
    run.add_argument("--out", help="write the variant table to this file instead of standard output")
    run.add_argument("--report", help="also write a report to this file (.pdf or .html)")
    run.add_argument("--known", help="known variants to genotype, comma-separated, for example \"c.743G>A,c.733G>A\"")
    _add_settings(run)
    run.set_defaults(func=cmd_run)

    batch = sub.add_parser("batch", help="analyse the samples listed in a manifest (CSV/TSV with columns: sample, reference, forward, reverse)")
    batch.add_argument("manifest")
    batch.add_argument("--out", required=True, help="output table (.tsv or .csv)")
    batch.add_argument("--report-dir", help="also write one PDF report per sample into this folder")
    batch.add_argument("--known", help="known variants to genotype in every sample (printed in the reports)")
    _add_settings(batch)
    batch.set_defaults(func=cmd_batch)

    fetch = sub.add_parser("fetch", help="download a reference for any organism from NCBI and save it")
    fetch.add_argument("--organism", help="organism name, for example \"Mycobacterium tuberculosis\"")
    fetch.add_argument("--gene", help="gene name, for example rpoB")
    fetch.add_argument("--accession", help="NCBI nucleotide accession, for example NC_000962.3")
    fetch.set_defaults(func=cmd_fetch)

    ident = sub.add_parser(
        "identify", help="identify the organism of one or more samples (16S, ITS, 28S and viruses on this computer)")
    ident.add_argument("traces", nargs="+", help="trace files (.ab1); forward and reverse reads of a sample are "
                                                 "paired by name (sample_F.ab1, sample_R.ab1) and combined")
    ident.add_argument("--database", choices=IDENTIFY_DATABASES, default="16s",
                       help="16s: bacteria and archaea (default); its: fungi; 28s: fungi and yeasts (D1/D2); "
                            "virus: RefSeq viral genomes (180 MB download on first use); virus-ncbi: all virus "
                            "sequences, and all: any organism, both at NCBI BLAST (sends the sequence to NCBI)")
    ident.add_argument("--top", type=int, default=10, help="number of matches to list (default 10)")
    ident.add_argument("--table", help="write a table of all samples (TSV) to this file")
    ident.add_argument("--report", help="write one PDF report per sample into this folder")
    ident.add_argument("--analyst", help="analyst name printed on the PDF reports")
    ident.set_defaults(func=cmd_identify)

    crispr = sub.add_parser("crispr", help="CRISPR editing efficiency of edited traces against a control (TIDE)")
    crispr.add_argument("control", help="trace of the unedited control (.ab1)")
    crispr.add_argument("edited", nargs="+", help="trace(s) of the edited sample(s), read with the same primer")
    crispr.add_argument("--guide", required=True, help="guide sequence (protospacer, 5'->3', without the PAM)")
    crispr.add_argument("--cut-after", type=int, default=17, help="cut after this base of the guide (default 17, SpCas9)")
    crispr.add_argument("--max-indel", type=int, default=10, help="largest insertion/deletion searched (default 10)")
    crispr.add_argument("--window", type=int, default=100, help="decomposition window in bases (default 100)")
    crispr.add_argument("--out", help="write the table (TSV) to this file instead of standard output")
    crispr.add_argument("--report", help="write one PDF report per edited sample into this folder")
    crispr.set_defaults(func=cmd_crispr)

    prim = sub.add_parser("primers", help="design PCR/sequencing primers for the coding exons of a reference (Primer3)")
    prim.add_argument("--ref", required=True, help="reference, as for 'run'")
    prim.add_argument("--exon", type=int, nargs="+", help="only these exon numbers (default: all coding exons)")
    prim.add_argument("--range", help="a c. range instead of exons, for example c.376-20:c.672+15")
    prim.add_argument("--margin", type=int, default=60, help="distance of the primers from the target (default 60)")
    prim.add_argument("--pairs", type=int, default=1, help="primer pairs per amplicon (default 1)")
    prim.add_argument("--out", help="write the table (TSV) to this file instead of standard output")
    prim.add_argument("--reference-dir", type=Path, default=None, help="folder or references.zip with the built-in references")
    prim.set_defaults(func=cmd_primers)

    shortcut = sub.add_parser("shortcut", help="Windows: create a desktop shortcut that starts SangerScope without a window")
    shortcut.set_defaults(func=cmd_shortcut)

    app = sub.add_parser("app", help="start the browser interface")
    app.add_argument("--port", type=int, default=None)
    app.add_argument("--no-browser", action="store_true", help="do not open the browser automatically")
    app.add_argument("--create-shortcut", action="store_true",
                     help="Windows: put a SangerScope shortcut with its icon on the desktop if there is none (portable version)")
    app.add_argument("--exit-when-closed", action="store_true",
                     help="stop by itself about a minute after the last browser tab is closed (used by the shortcuts)")
    app.add_argument("--address", default="localhost",
                     help="network address to listen on (default localhost: this computer only; 0.0.0.0 makes it "
                          "reachable from other computers, for a laboratory server)")
    app.set_defaults(func=cmd_app)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
