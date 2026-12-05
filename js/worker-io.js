/* worker-io.js — Shared streaming I/O utilities for classic Web Workers
 * (`fastp-runner`, `kma-runner`, `argjacent-runner`).
 *
 * Exposes `self.WorkerIO` with:
 *   1. `isGzipBlob(blob)`       — magic-byte (1f 8b) gzip check on any File/Blob
 *   2. `stageInputFiles(...)`   — zero-copy WORKERFS input mounting (0 bytes of
 *                                 raw FASTQ in WASM RAM), with preallocated MEMFS
 *                                 fallback for non-WorkerFS test harnesses
 *   3. `mountOpfsPreopened(...)`— custom Emscripten FS backed by pre-opened OPFS
 *                                 FileSystemSyncAccessHandles so multi-GB outputs
 *                                 and out-of-core maps read/write straight to SSD
 */

(function (global) {
  'use strict';

  const TMP_ROOT_NAME = 'openpathogen-tmp';
  const DIR_MODE = 16895;   // S_IFDIR | 0777
  const FILE_MODE = 33206;  // S_IFREG | 0666
  const EEXIST = 20;
  const EINVAL = 28;
  const EIO = 29;
  const EISDIR = 31;
  const ENOENT = 44;

  function isSharedBuffer(buf) {
    return typeof SharedArrayBuffer !== 'undefined' && buf instanceof SharedArrayBuffer;
  }

  async function isGzipBlob(blob) {
    if (!blob || typeof blob.slice !== 'function') return false;
    const head = new Uint8Array(await blob.slice(0, 2).arrayBuffer());
    return head.length >= 2 && head[0] === 0x1f && head[1] === 0x8b;
  }

  function mkdirSafe(FS, path) {
    try { FS.mkdir(path); } catch (_) { /* already exists */ }
  }

  async function writeFileStreamed(FS, path, file) {
    const stream = FS.open(path, 'w');
    try {
      if (file.size > 0) FS.ftruncate(stream.fd, file.size);
      const reader = file.stream().getReader();
      let position = 0;
      for (;;) {
        const { done, value } = await reader.read();
        if (done) break;
        FS.write(stream, value, 0, value.length, position);
        position += value.length;
      }
    } finally {
      FS.close(stream);
    }
  }

  // Mount input File/Blob handles zero-copy via Emscripten WORKERFS when
  // available, falling back to preallocated MEMFS writes in Node harnesses.
  async function stageInputFiles(Module, entries, mountDir = '/mnt') {
    const FS = Module.FS;
    mkdirSafe(FS, mountDir);
    const workerfs = Module.WORKERFS || FS.filesystems?.WORKERFS;
    const canMountWorkerfs = Boolean(
      workerfs
      && typeof FileReaderSync !== 'undefined'
      && entries.length > 0
      && entries.every(e => e.file && typeof e.file.slice === 'function'),
    );

    if (canMountWorkerfs) {
      FS.mount(workerfs, {
        blobs: entries.map(e => ({ name: e.name, data: e.file })),
      }, mountDir);
      return {
        workerfs: true,
        paths: entries.map(e => `${mountDir}/${e.name}`),
        cleanup() {
          try { FS.unmount(mountDir); } catch (_) {}
        },
      };
    }

    const paths = [];
    for (const e of entries) {
      const p = `${mountDir}/${e.name}`;
      paths.push(p);
      if (e.bytes) {
        FS.writeFile(p, e.bytes);
      } else if (e.file) {
        await writeFileStreamed(FS, p, e.file);
      }
    }
    return {
      workerfs: false,
      paths,
      cleanup() {
        for (const p of paths) {
          try { FS.unlink(p); } catch (_) {}
        }
      },
    };
  }

  // Mount a directory backed by pre-opened OPFS FileSystemSyncAccessHandles so
  // synchronous C/C++ POSIX reads, writes, truncates, unlinks, and re-opens hit
  // disk directly with 0 bytes of WASM linear memory storage.
  async function mountOpfsPreopened(Module, tmpRunId, fileNames, mountDir = '/opfs') {
    const FS = Module.FS;
    mkdirSafe(FS, mountDir);

    let runDir = null;
    const preopened = new Map();

    if (tmpRunId && global.navigator?.storage?.getDirectory) {
      try {
        const root = await global.navigator.storage.getDirectory();
        const tmpRoot = await root.getDirectoryHandle(TMP_ROOT_NAME, { create: true });
        runDir = await tmpRoot.getDirectoryHandle(tmpRunId, { create: true });
        for (const name of fileNames) {
          const fh = await runDir.getFileHandle(name, { create: true });
          if (typeof fh.createSyncAccessHandle !== 'function') {
            throw new Error('createSyncAccessHandle unavailable');
          }
          const sh = await fh.createSyncAccessHandle();
          sh.truncate(0);
          preopened.set(name, {
            name,
            fileHandle: fh,
            syncHandle: sh,
            size: 0,
            opened: false,
            closed: false,
            kept: false,
          });
        }
      } catch (_) {
        for (const entry of preopened.values()) {
          try { entry.syncHandle.close(); } catch (__) {}
        }
        preopened.clear();
        runDir = null;
      }
    }

    if (preopened.size === 0) {
      // Fallback: mountDir remains a plain MEMFS directory with identical paths
      return {
        backedByOpfs: false,
        dir: mountDir,
        pathOf(name) { return `${mountDir}/${name}`; },
        async takeFile(name, mimeType = 'application/gzip') {
          const p = `${mountDir}/${name}`;
          let data;
          try { data = FS.readFile(p); } catch (_) { return null; }
          try { FS.unlink(p); } catch (_) {}
          if (!data) return null;
          return new File([data], name, { type: mimeType });
        },
        async cleanup() {
          for (const name of fileNames) {
            try { FS.unlink(`${mountDir}/${name}`); } catch (_) {}
          }
          try {
            for (const name of FS.readdir(mountDir)) {
              if (name !== '.' && name !== '..') {
                try { FS.unlink(`${mountDir}/${name}`); } catch (_) {}
              }
            }
          } catch (_) {}
        },
      };
    }

    let scratch = new Uint8Array(4 * 1024 * 1024);
    function getScratch(len) {
      if (scratch.byteLength < len) {
        let cap = scratch.byteLength;
        while (cap < len) cap *= 2;
        scratch = new Uint8Array(cap);
      }
      return scratch;
    }

    function nodeSize(node) {
      if (node.opfsEntry) return node.opfsEntry.size;
      return node.usedBytes || 0;
    }

    const OPFS_FS = {
      mount() {
        return OPFS_FS.createDirNode(null, '/');
      },
      createDirNode(parent, name) {
        const node = FS.createNode(parent, name, DIR_MODE, 0);
        node.node_ops = OPFS_FS.dir_node_ops;
        node.stream_ops = {};
        node.atime = node.mtime = node.ctime = Date.now();
        node.contents = Object.create(null);
        if (parent) parent.contents[name] = node;
        return node;
      },
      createFileNode(parent, name, mode) {
        if (Object.prototype.hasOwnProperty.call(parent.contents, name)) {
          throw new FS.ErrnoError(EEXIST);
        }
        const node = FS.createNode(parent, name, (mode & 4095) | 32768, 0);
        node.node_ops = OPFS_FS.file_node_ops;
        node.stream_ops = OPFS_FS.stream_ops;
        node.atime = node.mtime = node.ctime = Date.now();
        const entry = preopened.get(name);
        if (entry && !entry.closed) {
          entry.syncHandle.truncate(0);
          entry.size = 0;
          entry.opened = true;
          node.opfsEntry = entry;
        } else {
          node.memBuf = new Uint8Array(0);
          node.usedBytes = 0;
        }
        parent.contents[name] = node;
        parent.mtime = parent.ctime = node.mtime;
        return node;
      },
      dir_node_ops: {
        getattr(node) {
          return {
            dev: 1, ino: node.id, mode: node.mode, nlink: 2, uid: 0, gid: 0, rdev: 0,
            size: 4096, atime: new Date(node.atime), mtime: new Date(node.mtime),
            ctime: new Date(node.ctime), blksize: 4096, blocks: 1,
          };
        },
        setattr(node, attr) {
          if (attr.mode != null) node.mode = (attr.mode & 4095) | (node.mode & ~4095);
          if (attr.timestamp != null) node.atime = node.mtime = node.ctime = attr.timestamp;
          if (attr.atime != null) node.atime = attr.atime;
          if (attr.mtime != null) node.mtime = attr.mtime;
          if (attr.ctime != null) node.ctime = attr.ctime;
        },
        lookup(parent, name) {
          if (Object.prototype.hasOwnProperty.call(parent.contents, name)) {
            return parent.contents[name];
          }
          throw new FS.ErrnoError(ENOENT);
        },
        mknod(parent, name, mode) {
          if (FS.isDir(mode)) return OPFS_FS.createDirNode(parent, name);
          return OPFS_FS.createFileNode(parent, name, mode || FILE_MODE);
        },
        unlink(parent, name) {
          if (!Object.prototype.hasOwnProperty.call(parent.contents, name)) {
            throw new FS.ErrnoError(ENOENT);
          }
          const node = parent.contents[name];
          delete parent.contents[name];
          if (node.opfsEntry && !node.opfsEntry.closed) {
            try { node.opfsEntry.syncHandle.truncate(0); } catch (_) {}
            node.opfsEntry.size = 0;
            node.opfsEntry.opened = false;
          } else {
            node.memBuf = null;
            node.usedBytes = 0;
          }
          parent.mtime = parent.ctime = Date.now();
        },
        readdir(node) {
          return ['.', '..', ...Object.keys(node.contents)];
        },
      },
      file_node_ops: {
        getattr(node) {
          const sz = nodeSize(node);
          return {
            dev: 1, ino: node.id, mode: node.mode, nlink: 1, uid: 0, gid: 0, rdev: 0,
            size: sz, atime: new Date(node.atime), mtime: new Date(node.mtime),
            ctime: new Date(node.ctime), blksize: 4096, blocks: Math.ceil(sz / 4096),
          };
        },
        setattr(node, attr) {
          if (attr.mode != null) node.mode = (attr.mode & 4095) | (node.mode & ~4095);
          if (attr.timestamp != null) node.atime = node.mtime = node.ctime = attr.timestamp;
          if (attr.atime != null) node.atime = attr.atime;
          if (attr.mtime != null) node.mtime = attr.mtime;
          if (attr.ctime != null) node.ctime = attr.ctime;
          if (attr.size !== undefined) {
            if (node.opfsEntry) {
              if (node.opfsEntry.closed) throw new FS.ErrnoError(EIO);
              node.opfsEntry.syncHandle.truncate(attr.size);
              node.opfsEntry.size = attr.size;
            } else {
              if (attr.size === 0) {
                node.memBuf = new Uint8Array(0);
              } else if (attr.size > node.memBuf.byteLength) {
                const next = new Uint8Array(attr.size);
                next.set(node.memBuf.subarray(0, node.usedBytes));
                node.memBuf = next;
              }
              node.usedBytes = attr.size;
            }
          }
        },
      },
      stream_ops: {
        open(stream) {
          if (FS.isDir(stream.node.mode)) throw new FS.ErrnoError(EISDIR);
        },
        close(stream) {
          if (stream.node.opfsEntry && !stream.node.opfsEntry.closed) {
            try { stream.node.opfsEntry.syncHandle.flush(); } catch (_) {}
          }
        },
        fsync(stream) {
          if (stream.node.opfsEntry && !stream.node.opfsEntry.closed) {
            stream.node.opfsEntry.syncHandle.flush();
          }
          return 0;
        },
        llseek(stream, offset, whence) {
          let pos = offset;
          if (whence === 1) pos += stream.position;
          else if (whence === 2) pos += nodeSize(stream.node);
          if (pos < 0) throw new FS.ErrnoError(EINVAL);
          return pos;
        },
        read(stream, buffer, offset, length, position) {
          if (length <= 0) return 0;
          const node = stream.node;
          const sz = nodeSize(node);
          if (position >= sz) return 0;
          const toRead = Math.min(length, sz - position);
          if (node.opfsEntry) {
            if (node.opfsEntry.closed) throw new FS.ErrnoError(EIO);
            if (isSharedBuffer(buffer.buffer)) {
              const tmp = getScratch(toRead).subarray(0, toRead);
              const n = node.opfsEntry.syncHandle.read(tmp, { at: position });
              if (n > 0) buffer.set(tmp.subarray(0, n), offset);
              return n;
            }
            const dst = buffer.subarray(offset, offset + toRead);
            return node.opfsEntry.syncHandle.read(dst, { at: position });
          }
          buffer.set(node.memBuf.subarray(position, position + toRead), offset);
          return toRead;
        },
        write(stream, buffer, offset, length, position) {
          if (length <= 0) return 0;
          const node = stream.node;
          node.mtime = node.ctime = Date.now();
          if (node.opfsEntry) {
            if (node.opfsEntry.closed) throw new FS.ErrnoError(EIO);
            let view;
            if (isSharedBuffer(buffer.buffer)) {
              const tmp = getScratch(length).subarray(0, length);
              tmp.set(buffer.subarray(offset, offset + length));
              view = tmp;
            } else {
              view = buffer.subarray(offset, offset + length);
            }
            let written = 0;
            while (written < length) {
              const sub = written === 0 ? view : view.subarray(written);
              const n = node.opfsEntry.syncHandle.write(sub, { at: position + written });
              if (!n) throw new FS.ErrnoError(EIO);
              written += n;
            }
            if (position + written > node.opfsEntry.size) {
              node.opfsEntry.size = position + written;
            }
            return written;
          }
          const end = position + length;
          if (end > node.memBuf.byteLength) {
            let cap = Math.max(65536, node.memBuf.byteLength * 2);
            while (cap < end) cap *= 2;
            const next = new Uint8Array(cap);
            next.set(node.memBuf.subarray(0, node.usedBytes));
            node.memBuf = next;
          }
          node.memBuf.set(buffer.subarray(offset, offset + length), position);
          if (end > node.usedBytes) node.usedBytes = end;
          return length;
        },
      },
    };

    FS.mount(OPFS_FS, {}, mountDir);

    return {
      backedByOpfs: true,
      dir: mountDir,
      pathOf(name) { return `${mountDir}/${name}`; },
      async takeFile(name, mimeType = 'application/gzip') {
        const entry = preopened.get(name);
        if (!entry) return null;
        if (!entry.closed) {
          entry.syncHandle.truncate(entry.size);
          entry.syncHandle.flush();
          entry.syncHandle.close();
          entry.closed = true;
        }
        if (!entry.opened) {
          try { await runDir?.removeEntry(name); } catch (_) {}
          return null;
        }
        entry.kept = true;
        const diskFile = await entry.fileHandle.getFile();
        return diskFile.type === mimeType
          ? diskFile
          : new File([diskFile], name, { type: mimeType, lastModified: diskFile.lastModified });
      },
      async cleanup() {
        try { FS.unmount(mountDir); } catch (_) {}
        for (const [name, entry] of preopened.entries()) {
          if (!entry.closed) {
            try { entry.syncHandle.close(); } catch (_) {}
            entry.closed = true;
          }
          if (!entry.kept && runDir) {
            try { await runDir.removeEntry(name); } catch (_) {}
          }
        }
      },
    };
  }

  global.WorkerIO = {
    isGzipBlob,
    stageInputFiles,
    mountOpfsPreopened,
  };
})(self);
