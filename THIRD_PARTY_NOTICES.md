# Third-party notices

The openpathogen application code is released under the MIT license (see
LICENSE). The components below are distributed with or used by the app and
remain under their own licenses and terms — the MIT license does not apply
to them. Please cite the publications below if you use openpathogen results
in published work.

## Tools (WebAssembly ports)

### fastp — MIT license
- Source: https://github.com/OpenGene/fastp
- Quality filtering and adapter trimming.
- Cite: Chen S., Zhou Y., Chen Y., Gu J. (2018). fastp: an ultra-fast
  all-in-one FASTQ preprocessor. *Bioinformatics* 34(17): i884–i890.

### KMA 1.5.1 — Apache License 2.0
- Source: https://bitbucket.org/genomicepidemiology/kma
- K-mer-based read mapping for gene detection.
- Cite: Clausen P.T.L.C., Aarestrup F.M., Lund O. (2018). Rapid and precise
  alignment of raw reads against redundant databases with KMA. *BMC
  Bioinformatics* 19: 307.
- Full Apache 2.0 license text: https://www.apache.org/licenses/LICENSE-2.0

### Deacon 0.18.0 (deacon-wasm) — MIT license
- Source: https://github.com/bede/deacon (unmodified; built by
  deacon/build.sh, see deacon/WASM_BUILD.md)
- Human read removal by minimizer comparison with a host index. Its
  minimizers come from SimdMinimizers (packed-seq, simd-minimizers; MIT).
- Cite: Constantinides B., Lees J., Crook D.W. (2025). Deacon: fast sequence
  filtering and contaminant depletion. *bioRxiv* 2025.06.09.658732.
  Also: Groot Koerkamp R., Martayan I. (2025). SimdMinimizers: computing
  random minimizers, fast. *bioRxiv* 2025.01.27.634998.

### ARGjacent 0.6.0 — MIT license
- Source: https://github.com/amulyabaral/argjacent (see argjacent/WASM_BUILD.md)
- Certified flanking genomic context reconstruction, two-sided pairing, and
  compacted GFA v1.0 neighborhood graphs directly from paired-end short reads.

### minimap2 2.28 — MIT license
- Source: https://github.com/lh3/minimap2 (see annotator/WASM_BUILD.md)
- Base-level nucleotide sequence alignment of certified flanking sequences
  against plasmid replicon, insertion sequence, transposon, and integron
  reference templates.
- Cite: Li H. (2018). Minimap2: pairwise alignment for nucleotide sequences.
  *Bioinformatics* 34(18): 3094–3100.

### Prodigal 2.6.3 — GNU GPL v3.0 (standalone WebAssembly module)
- Source: https://github.com/hyattpd/Prodigal (compiled as an isolated
  WebAssembly binary in prodigal/prodigal.wasm with bugfix patches from
  Pyrodigal; see prodigal/WASM_BUILD.md)
- Metagenomic (*-p meta*) *de novo* prokaryotic open reading frame prediction
  on certified flanking sequences.
- Cite: Hyatt D., Chen G.-L., LoCascio P.F., Land M.L., Larimer F.W.,
  Hauser L.J. (2010). Prodigal: prokaryotic gene recognition and translation
  initiation site identification. *BMC Bioinformatics* 11: 119.

## Databases

### Deacon panhuman-1 human index (k=31, w=61) — CC0 1.0
- Source: https://github.com/bede/deacon-indexes (panhuman-1 workflow;
  the w=15 build is Zenodo record 17288185). Built from HPRC year 1
  assemblies, CHM13v2.0 and GRCh38.p14, minus minimizers shared with
  FDA-ARGOS bacteria and RefSeq viruses. openpathogen ships it frozen into
  a 16-bit binary fuse filter (deacon index freeze -b 16).

### ResFinder 2.7.0 — Apache License 2.0
- Source: https://bitbucket.org/genomicepidemiology/resfinder_db
- Acquired antimicrobial resistance genes.
- Cite: Zankari E., et al. (2012). Identification of acquired antimicrobial
  resistance genes. *Journal of Antimicrobial Chemotherapy* 67(11): 2640–2644.

### CARD 4.0.1 (Protein Homolog model) — CARD Terms of Use
- Source: https://card.mcmaster.ca
- Antimicrobial resistance determinants. CARD data are freely available for
  personal and public **non-commercial use only**, under the terms of use at
  https://card.mcmaster.ca/about; commercial use requires a written license
  from McMaster University.
- Cite: Alcock B.P., et al. (2023). CARD 2023: expanded curation, support
  for machine learning, and resistome prediction at the Comprehensive
  Antibiotic Resistance Database. *Nucleic Acids Research* 51(D1): D690–D699.

### VFDB core set A — CC BY-NC 4.0
- Source: https://www.mgc.ac.cn/VFs/
- Virulence factors. Licensed under the Creative Commons
  Attribution-NonCommercial 4.0 International license; commercial use
  requires a separate license from the VFDB team.
- Cite: Chen L., Yang J., Yu J., Yao Z., Sun L., Shen Y., Jin Q. (2005).
  VFDB: a reference database for bacterial virulence factors. *Nucleic Acids
  Research* 33(S1): D325–D328.

### PointFinder 4.2.0 — Apache License 2.0
- Source: https://bitbucket.org/genomicepidemiology/pointfinder_db (commit
  3bd7d5e, 2026-11-11; VERSION 4.2.0)
- Chromosomal point mutations associated with resistance, and the wild-type
  reference genes they are found in, for ten species and genera.
  openpathogen ships, per species, a KMA index of the reference genes and a
  catalogue of the mutation table (scripts/build-pointfinder.py), which
  corrects four rows (a template name typo and three positions given in
  E. coli numbering) and leaves out the rows whose reference does not match
  the template; both are listed in each catalogue. The Klebsiella gyrA and
  parC templates (E. coli sequences in pointfinder_db) are replaced by the
  genes of K. pneumoniae ATCC 13883 from NCBI RefSeq (GCF_000742135.1;
  scripts/pointfinder-references.fsa).
- Rows are marked where NCBI AMRFinderPlus curates the same mutation, from
  the AMRFinderPlus database's AMRProt-mutation.tsv (2026-10-29.1; a US
  government work, public domain): https://github.com/ncbi/amr
- Cite: Zankari E., Allesøe R., Joensen K.G., Cavaco L.M., Lund O.,
  Aarestrup F.M. (2017). PointFinder: a novel web tool for WGS-based
  detection of antimicrobial resistance associated with chromosomal point
  mutations in bacterial pathogens. *Journal of Antimicrobial Chemotherapy*
  72(10): 2764–2768.

The KMA indexes built from these databases are derived works and carry the
same terms, including the copies served from `data.openpathogen.org` (Cloudflare
R2) and the archival Zenodo index record (https://zenodo.org/records/22102687).
The Zenodo record's own licence field does not extend CARD's or VFDB's terms;
for commercial use, obtain a licence from McMaster University and the VFDB team.

## Formats

### hAMRonization — GNU LGPL v3
- Source: https://github.com/pha4ge/hAMRonization
- openpathogen writes its gene hits in the hAMRonization 1.3.1 format (the
  PHA4GE AMR gene and variant specification). No hAMRonization code is
  included; js/hamronize.js is an independent implementation of the format.

## Vendored JavaScript

### fflate — MIT license
- Source: https://github.com/101arrowz/fflate
- Decompression of downloaded database archives.

### plotly.js 1.2.0 — MIT license
- Source: https://github.com/plotly/plotly.js (the minified build that
  fastp's HTML report loads from opengene.org, served here from js/vendor/
  instead so the report needs nothing beyond this site)
- Copyright 2012-2015 Plotly, Inc. Draws the plots in the fastp quality report.

### CABBAGE (AMR genotype–phenotype database) — see data-source terms
- Source: https://www.ebi.ac.uk/amr (EMBL-EBI Antimicrobial Resistance
  portal); processing scripts https://github.com/Leonardini/CABBAGE
- Experimental antimicrobial susceptibility phenotypes linked to sequenced
  isolates, plus NCBI AMRFinderPlus in silico genotype predictions. The app
  ships a compact snapshot pinned to a portal release (release id in
  databases/cabbage/manifest.json). Data originates from BV-BRC/PATRIC,
  NCBI Pathogen Detection, PubMLST, EUCAST and literature curation; please
  respect the terms of the portal and the original data submitters, and
  use the live portal for the current release.
- Cite: Dickens E., et al. (2026). A comprehensive AMR genotype–phenotype
  database (CABBAGE). *Nucleic Acids Research* 54(16): gkag780.

### Flank annotation databases (`databases/flank_annot/`, built by `scripts/build-flank-db.py`)
- **PlasmidFinder 2.2.0** — Apache License 2.0
  (https://bitbucket.org/genomicepidemiology/plasmidfinder_db; Carattoli A.,
  et al., *Antimicrobial Agents and Chemotherapy* 2014; 58(7): 3895–3903).
- **MGEdb 1.1.1 / MobileElementFinder / ISfinder** — Apache License 2.0 /
  source database terms (https://bitbucket.org/mhkjeldsen/mgedb; Johansson
  M.H.K., et al., *Clinical Microbiology and Infection* 2021; 27(3): 470–476;
  Siguier P., et al., *Nucleic Acids Research* 2006; 34: D32–D36).
- **NCBI AMRFinderPlus reference sequences** — Public Domain (US Government
  work; https://github.com/ncbi/amr; Feldgarden M., et al., *Scientific
  Reports* 2021; 11: 12728).
- **mobileOG-db (beatrix-1.6)** — MIT / CC BY 4.0
  (https://github.com/clb21565/mobileOG-db; Brown C.L., et al., *Applied and
  Environmental Microbiology* 2022; 88(18): e00991-22).
- **UniProtKB/Swiss-Prot curated bacterial reference proteins** — CC BY 4.0
  (https://www.uniprot.org; The UniProt Consortium, *Nucleic Acids Research*
  2023; 51(D1): D523–D531; bacterial core set curated via Prokka, GPL-3.0).
