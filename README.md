# openpathogen

openpathogen is a free and open-source web app for finding antimicrobial resistance genes, resistance mutations, and virulence genes in sequencing reads. Everything runs locally in your browser, so your files will always stay in your own computer.

Open [openpathogen.org](https://openpathogen.org), add your FASTQ files (Illumina or Nanopore) or a public accession number, and click **Run**. No installation or account is needed. Full documentation, notes, and citations are on the [About page](https://openpathogen.org/about.html).

## How it works

- Compiles [fastp](https://github.com/OpenGene/fastp), [Deacon](https://github.com/bede/deacon), [KMA](https://bitbucket.org/genomicepidemiology/kma), [ARGjacent](https://github.com/amulyabaral/argjacent), [minimap2](https://github.com/lh3/minimap2), and [Prodigal](https://github.com/hyattpd/Prodigal) from source to WebAssembly and pairs them with ready-to-use database indexes.
- Runs entirely on your own computer (no big, bulky servers anywhere!), with no accounts, queues, or data compliance headaches.
- Works offline once the page and databases are cached, even on a smartphone.
- Pick only the steps you need: fastp for QC and adapter trimming, Deacon for human read removal, KMA for database alignment, and ARGjacent (with minimap2 and Prodigal) on paired-end runs for ±10 kb flanking context and MGE/replicon/integron/chromosomal annotation.
- Identity and coverage cutoffs adjust live in the browser.
- Runs in modern Chrome, Firefox, Edge, and Safari on desktop and mobile. Safari and mobile browsers have tighter memory limits than desktop Chrome, Edge, or Firefox, so smaller files work best there.
- Build details are in `fastp/WASM_BUILD.md`, `kma/WASM_BUILD.md`, `deacon/WASM_BUILD.md`, `argjacent/WASM_BUILD.md`, `annotator/WASM_BUILD.md`, and `prodigal/WASM_BUILD.md`.

### Databases

- **ResFinder** and **CARD** for acquired antimicrobial resistance genes.
- **VFDB** for bacterial virulence factors.
- **[PointFinder](https://bitbucket.org/genomicepidemiology/pointfinder_db)** for chromosomal resistance mutations in ten species and genera (*E. coli* / *Shigella*, the *K. pneumoniae* complex, *Salmonella*, *S. aureus*, *Campylobacter*, *E. faecalis* and *E. faecium*, *H. pylori*, *M. tuberculosis*, and *N. gonorrhoeae*).

Each database downloads once from `data.openpathogen.org` (Cloudflare R2; archival indexes also on [Zenodo](https://zenodo.org/records/22102687)), is verified for integrity against pinned SHA-256 hashes, and stays cached in your browser for repeat runs.

### Results and reports

- Printable summary report grouping resistance genes by drug class (with affected antibiotics from ResFinder's table), drug classes with no acquired genes found, and virulence factors by category.
- Per-database gene tables and a gene viewer for coverage, consensus sequence, alignment, variants, and flanking locus context.
- fastp and Deacon reports plus a ZIP download of all raw outputs.
- Tested resistance rates from [CABBAGE](https://doi.org/10.1093/nar/gkag780) (Dickens et al., NAR 2026) when a species is set (automatic for public runs). CABBAGE links 170,750 sequenced isolates to 1.7 million lab susceptibility tests (for example, *mecA* in *S. aureus*: 97.7% of 1,792 tested isolates were resistant to methicillin).
- Rates appear only for antibiotics the gene is known to affect when at least 20 isolates were tested, and are saved in the ZIP as `cabbage_predictions.csv`. Browse the full dataset on the [EMBL-EBI AMR portal](https://www.ebi.ac.uk/amr).

### Gene calls and quality checks

- Every match is checked at the read level before it enters the report.
- Genes with missing regions, early stop codons, or frameshifts go into a separate partial-genes section.
- Reads split across two closely related alleles are merged into one call.
- Very low-depth hits that may be contamination are flagged so you can check the alignment.
- Default cutoffs are 90% identity and 90% coverage (matching ResFinder), adjustable with sliders. See the [About page](https://openpathogen.org/about.html#notes) for read-level checks and reference-genome benchmarks.

### Point mutations

- For species covered by PointFinder, openpathogen screens for known chromosomal resistance mutations (such as *gyrA* or *parC* for quinolones).
- Each detected mutation lists affected antibiotics, PointFinder notes, and CABBAGE rates when available.
- Positions with too few reads are marked as not covered rather than absent.

### Removing human reads

- Choose **Yes** at the human reads step for clinical samples such as swabs or tissue to filter out human DNA with Deacon before screening.
- The 239 MB human index downloads once and stays cached in your browser.
- The report shows how many reads were removed. By default, trimmed and host-depleted FASTQs pass uncompressed between steps and are discarded after alignment for speed.
- Choose **Yes** at the intermediate FASTQ files step to save `.fastq.gz` outputs from fastp or Deacon.
- Deacon does not catch every human read, so check local privacy rules before sharing filtered files. See [Human read removal](https://openpathogen.org/about.html#human-reads) and `deacon/WASM_BUILD.md` for details.

### hAMRonization export

All gene hits and PointFinder mutations can be exported in [PHA4GE hAMRonization](https://github.com/pha4ge/hAMRonization) format (TSV on the results page, or TSV and JSON in the ZIP) to combine with other AMR tools using `hamronize summarize`.

### AI Dossier, CLI & Local MCP Server

openpathogen is designed to pair cleanly with AI assistants and coding agents while keeping raw sequencing reads 100% local:

- **In the browser (Layer 1):** Click **Copy for AI** on the results page to copy a compact, de-identified Markdown dossier (zero raw reads or host DNA) containing read-level audit flags, CABBAGE empirical resistance rates, PointFinder undetermined loci, ARGjacent ±10 kb MGE/plasmid context, and interpretation guardrails—ready to paste into ChatGPT, Claude, or Gemini. Full `ai_dossier.json` and `ai_dossier.md` are also bundled in the ZIP, and public runs support deep links such as `https://openpathogen.org/?run=SRR10341524&species=Staphylococcus+aureus&dbs=resfinder,pointfinder&context=1&autorun=1` (documented in [llms.txt](llms.txt)).
- **Headless Node.js CLI & Agent Skill (Layer 2):** Runs the exact same WebAssembly engines and SHA-256-pinned databases locally via Node.js ≥ 20 (zero Conda/Docker/compiler setup, zero external npm dependencies):
  ```bash
  # Profile local paired-end reads → structured AI Dossier JSON
  npx -y openpathogen run sample_1.fastq.gz sample_2.fastq.gz \
    --species "Klebsiella pneumoniae" --deplete-host --context --format dossier-json

  # Instant CABBAGE empirical resistance-rate lookup (no FASTQ needed)
  npx -y openpathogen cabbage --species "Staphylococcus aureus" --gene mecA

  # Standalone local human read removal (Deacon panhuman-1)
  npx -y openpathogen deplete swab_1.fastq.gz swab_2.fastq.gz --out-dir ./clean
  ```
  Agent instructions and scientific guardrails are in [SKILL.md](SKILL.md).
- **Local MCP Server (Layer 3):** Add `npx -y openpathogen mcp` (or `openpathogen-mcp`) to Claude Desktop, Cursor, or any Model Context Protocol host to expose `profile_reads`, `inspect_gene_evidence`, `deplete_host_reads`, `lookup_cabbage_phenotype`, `list_databases`, and `generate_web_link` over local stdio.

## FAQ

### Is my sequencing data uploaded anywhere?

No. Your FASTQ files stay on your computer, and temporary files in browser storage are cleared when you start a new run or close the tab. The app only downloads itself, the databases, and any public run you fetch from ENA. Every network request is listed in the [privacy section](https://openpathogen.org/about.html#privacy) so you can check it in your browser's network inspector.

### Which inputs are supported?

Local plain or gzipped FASTQ files from Illumina (paired or single-end) or Oxford Nanopore, including multi-GB isolates and large metagenomes streamed straight from disk without staging raw reads into memory. You can also fetch any public run by SRA or ENA accession (SRR, ERR, or DRR, up to 1 GB per file).

### Is there an example I can try?

Yes. Click **Try an example (MRSA)** on the main page to load a 48 MB MiSeq dataset of *S. aureus* USA300_TCH1516 ([SRR10341524](https://www.ebi.ac.uk/ena/browser/view/SRR10341524)). It downloads from ENA and stays cached in your browser.

### Can I run it on my own machine?

Clone this repository and serve it with any static file server:

```bash
python3 -m http.server 8000
```

Then open `http://localhost:8000`. On your first visit, the page reloads once to enable the features WebAssembly needs.

Deacon's human reference index is too large for GitHub. Run `deacon/build.sh --index` to download and prepare it in `databases/deacon/`. Helper scripts for updating CABBAGE data, PointFinder files, and integrity hashes are in `scripts/`.

### How do I cite openpathogen?

A short paper is in preparation. For now, please cite [KMA](https://doi.org/10.1186/s12859-018-2336-6), [fastp](https://doi.org/10.1093/bioinformatics/bty560), [CABBAGE](https://doi.org/10.1093/nar/gkag780), [Deacon](https://doi.org/10.1101/2025.06.09.658732) (if used), [PointFinder](https://doi.org/10.1093/jac/dkx217) (if used), and the databases you used. Database citations and licenses are in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). openpathogen is released under the MIT license.
