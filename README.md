# openpathogen

openpathogen is a free, open-source web app for finding antimicrobial resistance genes, resistance mutations, and virulence genes in sequencing reads. Everything runs directly in your browser on your own computer, so your files are never uploaded anywhere.

To run an analysis, just open [openpathogen.org](https://openpathogen.org), add your FASTQ files (Illumina or Nanopore) or fetch a public run by its accession number, and click **Run**. You don't need to install anything or create an account. For more background, detailed notes, and citations, see the [About page](https://openpathogen.org/about.html).

## How does openpathogen work?

openpathogen uses [fastp](https://github.com/OpenGene/fastp), [Deacon](https://github.com/bede/deacon), [KMA](https://bitbucket.org/genomicepidemiology/kma), [ARGjacent](https://github.com/amulyabaral/argjacent), [minimap2](https://github.com/lh3/minimap2), and [Prodigal](https://github.com/hyattpd/Prodigal) compiled from source to WebAssembly, along with ready-to-use database files. Because of this, your sequencing data is processed entirely on your own computer (which means there are no big, bulky servers anywhere!). You don't need to worry about accounts, queueing, or data compliance. Once you load the site and download the databases, you can even disconnect from the internet and it will still work, even on a smartphone.

You can pick whichever steps you need: fastp for quality control and adapter trimming, Deacon to remove human DNA from clinical samples, KMA to map your reads against the databases you select (ResFinder, CARD, VFDB, and PointFinder if your species is supported), and ARGjacent + the 3-layer flank annotator to reconstruct certified ±10 kb flanking genomic contexts, predict *de novo* flanking ORFs, identify mobile genetic elements, plasmid replicons, integrons, and chromosomal core markers, and render interactive GFA neighborhood graphs on paired-end runs. Identity and coverage cutoffs can be adjusted directly in the browser.

openpathogen works in modern desktop and mobile browsers (Chrome, Firefox, Edge, and Safari). Mobile browsers and Safari have tighter memory limits than desktop Chrome, Edge, or Firefox, so smaller files work best there. If you want the technical build details, see `fastp/WASM_BUILD.md`, `kma/WASM_BUILD.md`, `deacon/WASM_BUILD.md`, `argjacent/WASM_BUILD.md`, `annotator/WASM_BUILD.md`, and `prodigal/WASM_BUILD.md`.

### Databases

openpathogen includes four databases:

- **ResFinder** and **CARD** for acquired antimicrobial resistance genes.
- **VFDB** for bacterial virulence factors.
- **[PointFinder](https://bitbucket.org/genomicepidemiology/pointfinder_db)** for known chromosomal resistance mutations in ten species and genera (*E. coli* / *Shigella*, the *K. pneumoniae* complex, *Salmonella*, *S. aureus*, *Campylobacter*, *E. faecalis* and *E. faecium*, *H. pylori*, *M. tuberculosis*, and *N. gonorrhoeae*).

Each database is downloaded once (from this site or [Zenodo](https://zenodo.org/records/22102687)), verified for integrity, and saved in your browser so repeat runs start right away.

### Results and reports

When a run finishes, you get a summary report that groups resistance genes by drug class and lists the antibiotics they affect, based on ResFinder's curated table. It also lists the drug classes where no acquired resistance genes were found, along with any virulence factors grouped by category. You can print the report or save it as a PDF.

Below the report, you can view the full gene tables for each database, click any gene to inspect its coverage, consensus sequence, alignment, and variants, check the fastp and Deacon reports, or download a ZIP file with all raw outputs.

If you enter a species (or fetch a public run, which fills it in automatically), each gene also shows how often isolates of that species carrying it tested resistant in [CABBAGE](https://doi.org/10.1093/nar/gkag780) ([Dickens et al., NAR 2026](https://doi.org/10.1093/nar/gkag780)), a database linking 170,750 sequenced isolates to 1.7 million lab susceptibility tests. For example, if *mecA* is found in *S. aureus*, the report shows that 97.7% of 1,792 tested *S. aureus* isolates carrying *mecA* were resistant to methicillin. Rates are only shown for antibiotics the gene is known to affect, and only when at least 20 isolates were tested. They are also included in the download ZIP as `cabbage_predictions.csv`. To browse the full dataset, visit the [EMBL-EBI AMR portal](https://www.ebi.ac.uk/amr).

### Gene calls and quality checks

Before adding a gene to the report, openpathogen checks the reads supporting each match. Genes with missing regions, early stop codons, or frameshifts are listed separately as partial genes instead of intact calls. When reads split across two closely related variants of the same gene, openpathogen merges them into one call rather than reporting duplicates. Very low-depth hits that may be contamination are flagged so you can check the alignment.

By default, openpathogen uses 90% identity and 90% coverage (matching ResFinder), and you can adjust both cutoffs with sliders. For details on how hits are checked and how this was tested against reference genomes, see the [About page](https://openpathogen.org/about.html#notes).

### Point mutations

If you enter a species covered by PointFinder, openpathogen also checks your reads for known chromosomal resistance mutations (such as *gyrA* or *parC* mutations for quinolones). Each detected mutation is shown with the antibiotics it affects, PointFinder notes, and CABBAGE resistance rates when available. Any position with too few reads is marked as not covered rather than treated as missing. More details on how point mutations are handled are on the [About page](https://openpathogen.org/about.html#notes).

### Removing human reads

Clinical samples like swabs or tissue often contain human DNA. If you check **Remove human reads**, Deacon filters out reads that match the human genome before screening the databases. This runs on your own computer just like the rest of the pipeline. The human reference index (239 MB) downloads once and stays cached in your browser.

The report shows how many reads were removed. By default, trimmed and host-depleted intermediate FASTQ files pass uncompressed between steps and are discarded right after alignment so runs finish faster; if you want to download the filtered `.fastq.gz` files from fastp or Deacon, tick **Keep intermediate FASTQ files for download** in Settings before running. Keep in mind that Deacon removes most human reads, not every single one, so check your local privacy rules before sharing filtered reads. More details are on the [About page](https://openpathogen.org/about.html#human-reads) and in `deacon/WASM_BUILD.md`.

### hAMRonization export

You can download all gene hits and PointFinder mutations in the standard [PHA4GE hAMRonization](https://github.com/pha4ge/hAMRonization) format (TSV on the results page, or both TSV and JSON in the ZIP). That lets you combine openpathogen results with output from other AMR tools, for example using `hamronize summarize`.

## Frequently asked questions

### Is my sequencing data uploaded anywhere?

No. Your FASTQ files stay on your own computer during the run, and any temporary working files in the browser's private storage are cleared when you start a new run or close the tab. The app only downloads the site itself, the databases, and any public run you ask to fetch from ENA. The [privacy section](https://openpathogen.org/about.html#privacy) on the About page lists every network request the site makes, so you can verify it in your browser's network inspector.

### Which inputs are supported?

You can drop or choose local plain or gzipped FASTQ files from Illumina (paired-end or single-end) or Oxford Nanopore — including multi-GB isolates and large metagenomes, which stream directly from disk without staging raw reads into browser memory. You can also fetch any public run using its SRA or ENA accession number (SRR, ERR, or DRR, up to 1 GB per file).

### Is there an example I can try?

Yes. Click **Try an example (MRSA)** on the main page to load a 48 MB MiSeq dataset of *S. aureus* USA300_TCH1516 ([SRR10341524](https://www.ebi.ac.uk/ena/browser/view/SRR10341524)). It downloads directly from ENA and is cached in your browser.

### Can I run it on my own machine?

Yes. Clone this repository and serve it with any static file server, for example:

```bash
python3 -m http.server 8000
```

Then open `http://localhost:8000` in your browser. On your first visit, the page reloads once automatically so the browser enables the features WebAssembly needs.

One file is not in the repository: the human reference index for Deacon is too large for GitHub. If you want local human read removal, run `deacon/build.sh --index` to download and prepare it in `databases/deacon/`. Helper scripts for updating the CABBAGE data, PointFinder files, and integrity hashes are in `scripts/`.

### How do I cite openpathogen?

A short paper is in preparation. In the meantime, please cite [KMA](https://doi.org/10.1186/s12859-018-2336-6), [fastp](https://doi.org/10.1093/bioinformatics/bty560), [CABBAGE](https://doi.org/10.1093/nar/gkag780), [Deacon](https://doi.org/10.1101/2025.06.09.658732) (if you removed human reads), [PointFinder](https://doi.org/10.1093/jac/dkx217) (if you checked point mutations), and the databases you used. Database citations and licenses are listed in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). openpathogen itself is released under the MIT license.
