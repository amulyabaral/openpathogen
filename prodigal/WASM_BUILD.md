# Building Prodigal 2.6.3 (`prodigal.wasm`)

`prodigal/` compiles Doug Hyatt's **Prodigal 2.6.3** (`-p meta` metagenomic gene predictor, GNU GPL v3.0) with Pyrodigal's bugfix patches (`7b8614d`, `b34b63b`, and empty-path guard `max_ndx == -1` in `dprog.c`) into a standalone ~65 KB WebAssembly module (`prodigal.js` + `prodigal.wasm`).

Instead of linking Prodigal's 25.7 MB unrolled `training.c` into WASM code space, the 50 pre-trained metagenomic GC/hexamer models (`struct _training[50]`) are serialized losslessly into ABI-independent little-endian IEEE-754 `double` format (`databases/flank_annot/prodigal_meta.bin.gz`, ~507 KB gzipped), verified against SHA-256 pins in `js/integrity.js`, cached in IndexedDB, and loaded once per Worker via `prodigal_load_meta()`. Output is 100% bit-identical to native `prodigal -p meta -f gff -a ... -q`.

## Rebuilding

```bash
source /path/to/emsdk/emsdk_env.sh
cd prodigal
PROD_SRC=/path/to/Prodigal emmake make -f Makefile.wasm clean all
rm -rf build-obj
```
