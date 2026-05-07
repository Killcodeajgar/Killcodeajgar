#!/usr/bin/env python3
"""
Gene Sequence Lookup Tool — Educational Edition
================================================
Query nucleotide (DNA/mRNA) and amino acid (protein) sequences for any gene
by typing its symbol, common name, or database ID.

Data sources used:
  NCBI Entrez   →  nucleotide sequences (mRNA, CDS)  via Biopython
  UniProt API   →  amino acid (protein) sequences    via requests

Run:
  python gene_lookup.py

Try genes like: BRCA1, TP53, insulin, HBB, EGFR, ACE2, APOE, GAPDH
"""

import sys
import time
import textwrap
from typing import Optional

# ─── Dependency checks with helpful install instructions ──────────────────────
# We check imports explicitly so the user sees a clear error instead of a
# cryptic traceback if a package is missing.
try:
    from Bio import Entrez, SeqIO
    from Bio.SeqRecord import SeqRecord
except ImportError:
    print("\nERROR: Biopython is not installed.")
    print("Fix : pip install biopython\n")
    sys.exit(1)

try:
    import requests
except ImportError:
    print("\nERROR: requests library is not installed.")
    print("Fix : pip install requests\n")
    sys.exit(1)


# ─── NCBI Entrez email requirement ────────────────────────────────────────────
# NCBI's policy requires every Entrez user to identify themselves with an email.
# This is NOT for spam — NCBI uses it to contact you if your script hammers their
# servers. Without it, NCBI may block your IP. Biopython stores this as a
# module-level variable (Bio.Entrez.email) shared across all Entrez calls.
# ──────────────────────────────────────────────────────────────────────────────
DEFAULT_EMAIL = "gene.lookup.app@example.com"


# ═════════════════════════════════════════════════════════════════════════════
# HELPER: Educational explanation printer
# ═════════════════════════════════════════════════════════════════════════════

def _explain(title: str, body: str) -> None:
    """
    Print a framed 'LEARN' panel to explain what is happening and why.

    WHY textwrap.fill?
    textwrap is a Python standard-library module. .fill() takes a long string
    and wraps it to a fixed column width, adding indentation. This is the
    right tool for formatting paragraphs in terminal output — no third-party
    library needed.
    """
    width = 72
    print(f"\n{'─' * width}")
    print(f"  LEARN: {title}")
    print(f"{'─' * width}")
    for line in body.strip().split("\n"):
        stripped = line.strip()
        if stripped:
            print(textwrap.fill(stripped, width=width - 2,
                                initial_indent="  ", subsequent_indent="  "))
        else:
            print()
    print(f"{'─' * width}\n")


# ═════════════════════════════════════════════════════════════════════════════
# MAIN CLASS
# ═════════════════════════════════════════════════════════════════════════════

class GeneSequenceLookup:
    """
    Fetches nucleotide and amino acid sequences from public bioinformatics databases.

    Design decision — why a class instead of plain functions?
    We need to share state across methods: the user's email, verbosity flag,
    and request-delay setting. A class groups this shared state cleanly.
    Plain functions would require passing these values to every call.
    """

    # UniProt REST API endpoint — stored as a class constant because it never
    # changes. Class constants (UPPER_CASE by convention) make it easy to spot
    # magic strings and update them in one place if the URL ever changes.
    UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"

    def __init__(self, email: str, verbose: bool = True) -> None:
        # Set the Entrez email at the module level (Biopython's requirement).
        Entrez.email = email
        self.verbose = verbose

        # NCBI rate limit: 3 requests/second without an API key, 10 with one.
        # Sleeping 0.35 s between calls keeps us safely under the 3/s limit.
        # Exceeding the limit causes HTTP 429 errors and eventual IP bans.
        self._delay = 0.35

    # ── Internal helpers ──────────────────────────────────────────────────────

    def _log(self, msg: str) -> None:
        """Print a status arrow only when verbose mode is on."""
        if self.verbose:
            print(f"  → {msg}")

    @staticmethod
    def _preview(seq: str, n: int = 120) -> str:
        """Return the first n characters of a sequence with a trailing ellipsis."""
        return seq[:n] + ("…" if len(seq) > n else "")

    # ══════════════════════════════════════════════════════════════════════════
    # STEP 1 — Nucleotide sequence from NCBI
    # ══════════════════════════════════════════════════════════════════════════

    def get_nucleotide_sequence(self, query: str,
                                organism: str = "Homo sapiens") -> Optional[dict]:
        """
        Fetch a RefSeq mRNA (NM_) nucleotide sequence from NCBI.

        Returns a dict with accession, description, organism, sequence length,
        full mRNA sequence, and CDS (coding sequence) if available.
        Returns None if nothing is found.
        """
        if self.verbose:
            _explain(
                "NCBI Entrez — a two-step search+fetch pattern",
                """
                NCBI's Entrez system works in two stages:

                  1. esearch  →  sends your query to an NCBI database and gets
                                 back a list of matching record IDs. Think of this
                                 as a library catalog lookup: you get call numbers,
                                 not the books themselves. It's fast and lightweight.

                  2. efetch   →  downloads the actual record for a specific ID.
                                 This is fetching the book off the shelf.

                Separating these steps avoids downloading megabytes of data just to
                check whether a gene exists.

                WHY the Nucleotide database (db='nucleotide')?
                The Gene database stores metadata (organism, aliases, references).
                The Nucleotide database stores actual sequences in formats like
                GenBank and FASTA — that's what we need.

                WHY NM_ accessions (RefSeq mRNA)?
                NCBI has two types of sequences:
                  • GenBank  — raw researcher submissions, variable quality
                  • RefSeq   — NCBI-curated reference sequences, high quality
                NM_ = manually reviewed mRNA RefSeq. Researchers cite these
                accessions in publications because they are stable and reliable.
                """
            )

        # ── esearch: find matching RefSeq mRNA IDs ────────────────────────────
        # [Gene Name] and [Organism] are NCBI field tags that restrict the search
        # to specific record fields, reducing false positives from unrelated records.
        # NM_[Filter] restricts to curated mRNA RefSeq entries.
        search_term = (f"{query}[Gene Name] AND {organism}[Organism] "
                       f"AND NM_[Filter]")
        self._log(f"esearch nucleotide: {search_term!r}")

        # Entrez.esearch returns a handle — a file-like stream object.
        # WHY a handle? NCBI streams data over HTTP; we read it like a file.
        handle = Entrez.esearch(db="nucleotide", term=search_term, retmax=5)

        # Entrez.read() parses NCBI's XML response into a Python dict.
        # WHY not handle.read()? That gives raw XML bytes. Entrez.read() gives
        # us a ready-to-use Python dict with keys like 'IdList', 'Count', etc.
        record = Entrez.read(handle)
        handle.close()          # Always close handles — same principle as closing files.
        time.sleep(self._delay) # Respect NCBI rate limit.

        id_list = record.get("IdList", [])

        # Fallback: drop the NM_ filter if no RefSeq mRNAs found.
        if not id_list:
            self._log("No RefSeq mRNA found — broadening search (dropping NM_ filter)…")
            fallback_term = f"{query}[Gene Name] AND {organism}[Organism]"
            handle = Entrez.esearch(db="nucleotide", term=fallback_term, retmax=5)
            record = Entrez.read(handle)
            handle.close()
            time.sleep(self._delay)
            id_list = record.get("IdList", [])

        # Second fallback: try searching across all fields (not just Gene Name).
        if not id_list:
            self._log("Still no results — trying free-text search…")
            handle = Entrez.esearch(db="nucleotide",
                                    term=f"{query}[All Fields] AND {organism}[Organism]",
                                    retmax=5)
            record = Entrez.read(handle)
            handle.close()
            time.sleep(self._delay)
            id_list = record.get("IdList", [])

        if not id_list:
            return None

        seq_id = id_list[0]
        self._log(f"efetch nucleotide record ID: {seq_id}")

        if self.verbose:
            _explain(
                "efetch + SeqIO.read() — downloading and parsing GenBank format",
                """
                efetch downloads the full record for a given ID.

                  rettype='gb'   → GenBank format: includes sequence AND annotations
                                   (gene features, CDS coordinates, exon positions,
                                   organism, references). Like a lab notebook entry.
                  rettype='fasta'→ FASTA format: just a header + raw sequence. Simpler
                                   but no annotation. We use GenBank to get the CDS.

                  retmode='text' → plain text response (not XML), required for GenBank.

                WHY SeqIO.read() and not SeqIO.parse()?
                  SeqIO.parse()  — generator for files with MULTIPLE sequences.
                                   Use when you have a FASTA file with many records.
                  SeqIO.read()   — for files with EXACTLY ONE sequence. Raises an
                                   error if zero or more than one record is found.
                                   Since we fetched by a single ID, one record is
                                   guaranteed — read() enforces this contract for us.

                CDS (Coding Sequence) feature:
                  GenBank records list 'features' — annotated regions on the sequence.
                  The CDS feature marks the protein-coding region (start codon to stop
                  codon). feature.extract(seq) cuts it out, handling splicing and
                  strand direction automatically.
                """
            )

        # efetch downloads the record in GenBank text format.
        handle = Entrez.efetch(db="nucleotide", id=seq_id,
                               rettype="gb", retmode="text")
        seq_record: SeqRecord = SeqIO.read(handle, "genbank")
        handle.close()
        time.sleep(self._delay)

        # Extract the CDS (coding sequence) from the GenBank feature annotations.
        # WHY loop over features? GenBank records have many feature types:
        # 'gene', 'mRNA', 'CDS', 'exon', 'UTR', etc. We want specifically 'CDS'.
        cds_sequence: Optional[str] = None
        for feature in seq_record.features:
            if feature.type == "CDS":
                # feature.extract() handles multi-exon genes (splicing) and
                # reverse-complement (genes on the minus strand) automatically.
                cds_sequence = str(feature.extract(seq_record.seq))
                break

        return {
            "accession":    seq_record.name,                              # e.g. NM_007294
            "description":  seq_record.description,
            "organism":     seq_record.annotations.get("organism", organism),
            "length":       len(seq_record.seq),
            "full_sequence": str(seq_record.seq),
            "cds_sequence":  cds_sequence,
            "source":       "NCBI RefSeq",
        }

    # ══════════════════════════════════════════════════════════════════════════
    # STEP 2 — Amino acid sequence from UniProt
    # ══════════════════════════════════════════════════════════════════════════

    def get_protein_sequence(self, query: str,
                             organism: str = "Homo sapiens") -> Optional[dict]:
        """
        Fetch an amino acid (protein) sequence from UniProt.

        Returns a dict with UniProt accession, gene name, protein name,
        organism, sequence length, and full amino acid sequence.
        Returns None if nothing is found.
        """
        if self.verbose:
            _explain(
                "UniProt REST API — the gold standard for protein sequences",
                """
                UniProt is the world's most comprehensive protein database.
                It has two tiers:
                  Swiss-Prot — manually curated, expert-reviewed entries.
                               High confidence. ~570,000 proteins.
                  TrEMBL     — computationally annotated. Massive (>250 million)
                               but less reliable than Swiss-Prot.

                We query Swiss-Prot first (reviewed:true) for maximum reliability.
                If nothing is found, we fall back to all of UniProt.

                WHY requests instead of urllib (Python's built-in HTTP module)?
                  urllib works but requires more boilerplate:
                    • Encoding params manually into the URL
                    • Reading and decoding the response stream
                    • Parsing JSON with json.loads()
                  requests does all of this in one clean call and is the
                  de facto standard for HTTP in Python.

                WHY params dict instead of building the URL manually?
                  requests.get(url, params={...}) URL-encodes the params safely.
                  Manual concatenation risks encoding bugs: spaces → %20 missing,
                  special characters breaking the URL silently.

                WHY response.raise_for_status()?
                  HTTP errors (404 Not Found, 500 Server Error) do NOT raise Python
                  exceptions by default — the response object just has a bad status
                  code. raise_for_status() converts those into Python exceptions so
                  the error is visible immediately instead of silently returning
                  empty or malformed data.

                Amino acid sequence format:
                  Single-letter codes: MTEYKLVVVGAGGVG…
                  Each letter represents one amino acid (M=Methionine, T=Threonine…)
                  The sequence always starts with M (Methionine, the start codon AUG).
                """
            )

        # Build the UniProt query string.
        # gene_exact: matches the exact gene name (avoids partial matches).
        # organism_name: restricts to the specified organism.
        # reviewed:true: Swiss-Prot only (highest quality tier).
        is_reviewed = True
        params = {
            "query":  (f"gene_exact:{query} AND "
                       f"organism_name:{organism} AND reviewed:true"),
            "format": "json",
            # 'fields' limits which columns UniProt returns — like SELECT in SQL.
            # Requesting only what we need keeps the response small and fast.
            "fields": "accession,gene_names,organism_name,sequence,protein_name,length",
            "size":   1,
        }

        self._log(f"Querying UniProt Swiss-Prot for: {query} in {organism}")
        response = requests.get(self.UNIPROT_SEARCH_URL, params=params, timeout=15)
        response.raise_for_status()

        # response.json() deserialises the JSON body into a Python dict.
        # Equivalent to json.loads(response.text) but shorter.
        results = response.json().get("results", [])

        # Fallback 1: remove reviewed filter (include TrEMBL).
        if not results:
            self._log("No Swiss-Prot entry — trying full UniProt (including TrEMBL)…")
            is_reviewed = False
            params["query"] = f"gene_exact:{query} AND organism_name:{organism}"
            response = requests.get(self.UNIPROT_SEARCH_URL, params=params, timeout=15)
            response.raise_for_status()
            results = response.json().get("results", [])

        # Fallback 2: broaden to any field match.
        if not results:
            self._log("Still no results — trying broad name search…")
            params["query"] = f"({query}) AND organism_name:{organism}"
            response = requests.get(self.UNIPROT_SEARCH_URL, params=params, timeout=15)
            response.raise_for_status()
            results = response.json().get("results", [])

        if not results:
            return None

        # ── Parse the nested JSON response ────────────────────────────────────
        # UniProt returns deeply nested JSON. We navigate it with .get() chaining
        # and provide defaults at each level so a missing key never raises KeyError.
        entry = results[0]

        accession = entry.get("primaryAccession", "N/A")

        # Gene names structure: {"geneName": {"value": "BRCA1"}, "synonyms": [...]}
        gene_info  = entry.get("genes", [{}])[0]
        gene_name  = gene_info.get("geneName", {}).get("value", query)

        # Protein name: try recommendedName first, then submittedName.
        prot_desc  = entry.get("proteinDescription", {})
        rec_name   = prot_desc.get("recommendedName", {})
        prot_name  = rec_name.get("fullName", {}).get("value", "")
        if not prot_name:
            submitted = prot_desc.get("submittedNames", [{}])[0]
            prot_name = submitted.get("fullName", {}).get("value", "Unknown protein")

        seq_info   = entry.get("sequence", {})
        aa_seq     = seq_info.get("value", "")
        aa_length  = seq_info.get("length", len(aa_seq))

        org_name   = entry.get("organism", {}).get("scientificName", organism)

        return {
            "accession":    accession,
            "gene_name":    gene_name,
            "protein_name": prot_name,
            "organism":     org_name,
            "length":       aa_length,
            "sequence":     aa_seq,
            "source":       "UniProt Swiss-Prot" if is_reviewed else "UniProt TrEMBL",
        }

    # ══════════════════════════════════════════════════════════════════════════
    # PUBLIC: Full lookup + display
    # ══════════════════════════════════════════════════════════════════════════

    def lookup(self, query: str, organism: str = "Homo sapiens") -> None:
        """Run a full lookup (nucleotide + protein) and display the results."""
        print(f"\n{'═' * 72}")
        print(f"  GENE LOOKUP: {query.upper()}  ({organism})")
        print(f"{'═' * 72}")

        print("\n[1/2] Fetching nucleotide sequence from NCBI…")
        nuc = None
        try:
            nuc = self.get_nucleotide_sequence(query, organism)
        except Exception as exc:
            print(f"  ✗ Nucleotide lookup error: {exc}")

        print("\n[2/2] Fetching amino acid sequence from UniProt…")
        prot = None
        try:
            prot = self.get_protein_sequence(query, organism)
        except Exception as exc:
            print(f"  ✗ Protein lookup error: {exc}")

        self._display_results(query, nuc, prot)

    def _display_results(self, query: str,
                         nuc: Optional[dict],
                         prot: Optional[dict]) -> None:
        """Format and print the final sequence results."""
        print(f"\n{'═' * 72}")
        print(f"  RESULTS FOR: {query.upper()}")
        print(f"{'═' * 72}")

        # ── Nucleotide section ────────────────────────────────────────────────
        if nuc:
            print("\n  NUCLEOTIDE SEQUENCE (mRNA)")
            print(f"  {'─' * 68}")
            print(f"  Accession   : {nuc['accession']}")
            desc = nuc['description']
            print(f"  Description : {desc[:64]}…" if len(desc) > 64 else f"  Description : {desc}")
            print(f"  Organism    : {nuc['organism']}")
            print(f"  Length      : {nuc['length']:,} nucleotides (full mRNA)")
            print(f"  Source      : {nuc['source']}")

            seq_label = "CDS (coding region)"
            display_seq = nuc.get("cds_sequence") or nuc["full_sequence"]
            if not nuc.get("cds_sequence"):
                seq_label = "Full mRNA"

            print(f"\n  {seq_label} — first 120 nucleotides:")
            # textwrap.fill wraps the sequence string to fit within 68 columns,
            # adding indentation so it aligns with the label above.
            print(textwrap.fill(self._preview(display_seq),
                                width=68, initial_indent="  ",
                                subsequent_indent="  "))
        else:
            print("\n  NUCLEOTIDE SEQUENCE: Not found")
            print("  (Try a different gene symbol or organism)")

        # ── Protein section ───────────────────────────────────────────────────
        if prot:
            print(f"\n  AMINO ACID SEQUENCE (Protein)")
            print(f"  {'─' * 68}")
            print(f"  UniProt ID  : {prot['accession']}")
            print(f"  Gene name   : {prot['gene_name']}")
            pname = prot['protein_name']
            print(f"  Protein     : {pname[:64]}…" if len(pname) > 64 else f"  Protein     : {pname}")
            print(f"  Organism    : {prot['organism']}")
            print(f"  Length      : {prot['length']:,} amino acids")
            print(f"  Source      : {prot['source']}")
            print(f"\n  Sequence — first 120 amino acids:")
            print(textwrap.fill(self._preview(prot["sequence"]),
                                width=68, initial_indent="  ",
                                subsequent_indent="  "))
        else:
            print("\n  AMINO ACID SEQUENCE: Not found")
            print("  (Try a different gene symbol or organism)")

        print(f"\n{'═' * 72}\n")

        # Educational wrap-up after showing results.
        if self.verbose and (nuc or prot):
            _explain(
                "Reading the sequence output",
                """
                Nucleotide sequence (A, T, G, C):
                  The mRNA sequence uses the bases Adenine (A), Thymine (T),
                  Guanine (G), and Cytosine (C). In RNA, T is replaced by Uracil (U),
                  but GenBank stores mRNA sequences with T for historical reasons.

                  CDS (Coding Sequence) = the portion translated into protein.
                  It always starts with ATG (start codon → Methionine) and ends
                  with a stop codon (TAA, TAG, or TGA).

                Amino acid sequence (single-letter codes):
                  Each letter = one amino acid. The genetic code translates every
                  3 nucleotides (codon) into one amino acid:
                    ATG → M (Methionine, always the first amino acid)
                    GAA → E (Glutamic acid)
                    TGG → W (Tryptophan, the only amino acid with one codon)
                    ...and so on for all 20 standard amino acids.

                  A 1,200 nt CDS encodes roughly 400 amino acids (1200 / 3 = 400).
                """
            )


# ═════════════════════════════════════════════════════════════════════════════
# INTERACTIVE CLI
# ═════════════════════════════════════════════════════════════════════════════

def _print_banner() -> None:
    print("""
╔══════════════════════════════════════════════════════════════════════╗
║          Gene Sequence Lookup Tool — Educational Edition             ║
║                                                                      ║
║  Databases: NCBI Entrez (nucleotide)  ·  UniProt (protein)           ║
║  Learn what happens at every step as the program runs.               ║
╚══════════════════════════════════════════════════════════════════════╝

  Try genes like: BRCA1  TP53  HBB  EGFR  ACE2  APOE  GAPDH  insulin
  Type 'quit' to exit.  Type 'verbose off' to silence explanations.
""")


def main() -> None:
    _print_banner()

    # ── Collect email ─────────────────────────────────────────────────────────
    # NCBI requires an email. We prompt the user but fall back to a default
    # so casual users can just press Enter.
    print("NCBI Entrez requires an email address to identify API users.")
    print(f"Press Enter to use the default ({DEFAULT_EMAIL}).\n")
    email = input("Your email: ").strip() or DEFAULT_EMAIL
    print()

    verbose = True
    lookup = GeneSequenceLookup(email=email, verbose=verbose)

    print("Ready! Enter a gene name, symbol, or NCBI Gene ID.\n")

    while True:
        try:
            raw = input("Gene ❯ ").strip()
        except (EOFError, KeyboardInterrupt):
            print("\nGoodbye.")
            break

        if not raw:
            continue

        # ── Meta-commands ──────────────────────────────────────────────────────
        if raw.lower() in ("quit", "exit", "q"):
            print("Goodbye.")
            break

        if raw.lower() == "verbose off":
            lookup.verbose = False
            print("Educational explanations disabled. Type 'verbose on' to re-enable.\n")
            continue

        if raw.lower() == "verbose on":
            lookup.verbose = True
            print("Educational explanations enabled.\n")
            continue

        if raw.lower() == "help":
            print("\n  Commands:")
            print("    <gene name>          look up sequences for that gene")
            print("    verbose off / on     toggle step-by-step explanations")
            print("    quit                 exit the program\n")
            print("  Examples:")
            print("    Gene ❯ BRCA1")
            print("    Gene ❯ TP53")
            print("    Gene ❯ insulin")
            print("    Gene ❯ HBB\n")
            continue

        # ── Optional organism override ─────────────────────────────────────────
        # Syntax: "BRCA1 | Mus musculus"  (pipe separates gene from organism)
        if "|" in raw:
            parts = raw.split("|", 1)
            gene_query = parts[0].strip()
            organism   = parts[1].strip()
        else:
            gene_query = raw
            organism   = "Homo sapiens"

        print(f"\nLooking up: {gene_query!r}  (organism: {organism})")

        lookup.lookup(gene_query, organism)


if __name__ == "__main__":
    main()
