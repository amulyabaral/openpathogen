# Building ARGjacent for WebAssembly

`argjacent/` compiles the three C stages of ARGjacent v0.6.0 (`aw`, `awx`, `awv`) into a single multithreaded WebAssembly engine (`argjacent.js` + `argjacent.wasm` for `wasm64`, and `argjacent32.js` + `argjacent32.wasm` for `wasm32` Safari/iOS).

## Architecture

- **`aw.c` (anchor walk):** Streams paired-end FASTQ/FASTQ.GZ files via Emscripten `WORKERFS` (`gzbuffer` set to **4 MiB** so `FileReaderSync` issues ~256 reads per GB rather than hundreds of thousands of 8 KB reads). Zero bytes of raw FASTQ are copied into WASM linear memory, and if the anchor graph exceeds `-m MB`, `aw` automatically partitions the hash space into $P$ streaming passes over `WORKERFS` with bit-identical output, writing `aw.map` to OPFS and querying node/edge blocks out-of-core via `pread` so multi-GB maps never allocate a full copy in linear memory.
- **`awx.c` (context proposer):** Extends up to 16 branching candidate arms per gene end (`redo = 0, 300`). Frees all read/k-mer index memory on completion before `awv` starts.
- **`awv.c` (read-to-candidate verifier):** Single-pass dual strict + tolerant (`-q -Z`) verification, writing binary `.i32`, `.idx`, `.ent`, `.lev`, `.tpl` records to `MEMFS` for `js/argjacent-verify.js`.

## Rebuilding

```bash
source /path/to/emsdk/emsdk_env.sh
cd argjacent

# 64-bit Memory64 engine (Chrome, Firefox, Edge)
emmake make -f Makefile.wasm clean
emmake make -f Makefile.wasm -j2

# 32-bit fallback engine (Safari / iOS WebKit)
emmake make -f Makefile.wasm32 clean
emmake make -f Makefile.wasm32 -j2

# Remove intermediate object directories before deploying if desired
rm -rf build64 build32
```
