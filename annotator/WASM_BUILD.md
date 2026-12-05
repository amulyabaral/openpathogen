# Building the Flank Annotator (`annotator.wasm`)

`annotator/` compiles two MIT-licensed C engines into a single portable `wasm32` SIMD128 WebAssembly module (`annotator.js` + `annotator.wasm`, ~250 KB) that runs natively across desktop Chrome/Firefox/Edge (`wasm64`) and Safari/iOS (`wasm32`):

1. **`minimap2` v2.28** (MIT, Heng Li, <https://github.com/lh3/minimap2>): base-level (`MM_F_CIGAR`) nucleotide contig mapper (`asm20`, `k=13, w=5`) for mobile genetic elements, plasmid replicons, integron cassettes, heavy-metal/biocide resistance genes, `oriT` sites, and chromosomal tRNA insertion hotspots.
2. **`protsearch.c`** (MIT, openpathogen): dual-spaced-seed reduced-alphabet (`SE-B(11)`) + ungapped BLOSUM62 X-drop + banded/full affine-gap Smith-Waterman (`BLOSUM62`, `-11/-1`, Karlin-Altschul bitscore and E-value) protein homology search engine for *de novo* ORFs called on certified flanks.

*De novo* prokaryotic ORF calling (`Prodigal 2.6.3 -p meta`, GPL-3.0) is compiled separately in `../prodigal/` so each upstream tool remains cleanly isolated under its own license.

## Rebuilding

```bash
source /path/to/emsdk/emsdk_env.sh
git clone --depth 1 --branch v2.28 https://github.com/lh3/minimap2.git annotator/build-src/minimap2
cd annotator
emmake make -f Makefile.wasm clean all
rm -rf build-obj build-src
```
