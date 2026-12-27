/* host-fs.cjs — Zero-copy Emscripten VFS mounts backed directly by Node.js
 * synchronous file descriptors (`node:fs`).
 *
 * Mirrors js/worker-io.js (WORKERFS + OPFS_FS) for Node.js so the exact same
 * prebuilt browser WASM binaries (`kma`, `fastp`, `argjacent`) stream multi-GB
 * FASTQs and out-of-core maps straight from/to host disk with 0 bytes of raw
 * reads held in WASM linear memory—without recompiling any WASM module.
 *
 * SharedArrayBuffer safety: Node's `fs.readSync`/`fs.writeSync` reject views
 * backed by SharedArrayBuffer (used by pthread/wasm64 heaps), so transfers go
 * through a reusable 4 MiB non-shared scratch buffer.
 */
'use strict';

const fs = require('node:fs');
const path = require('node:path');

const DIR_MODE = 16895;   // S_IFDIR | 0777
const FILE_MODE = 33206;  // S_IFREG | 0666
const EEXIST = 20;
const EINVAL = 28;
const EIO = 29;
const EISDIR = 31;
const ENOENT = 44;
const EROFS = 69;

function isSharedBuffer(buf) {
  return typeof SharedArrayBuffer !== 'undefined' && buf instanceof SharedArrayBuffer;
}

function mkdirSafe(FS, dir) {
  const parts = String(dir).split('/').filter(Boolean);
  let cur = '';
  for (const p of parts) {
    cur += '/' + p;
    try { FS.mkdir(cur); } catch (_) { /* exists */ }
  }
}

function makeScratchPool() {
  let scratch = Buffer.allocUnsafe(4 * 1024 * 1024);
  return function getScratch(len) {
    if (scratch.byteLength < len) {
      let cap = scratch.byteLength;
      while (cap < len) cap *= 2;
      scratch = Buffer.allocUnsafe(cap);
    }
    return scratch;
  };
}

/**
 * Mount local read-only host files under `mountDir` in Emscripten FS.
 * entries: [{ name: 'r1.fastq.gz', hostPath: '/abs/path/to/file.fq.gz' }]
 */
function mountHostInputFiles(Module, entries, mountDir = '/mnt/input') {
  const FS = Module.FS;
  mkdirSafe(FS, mountDir);
  const getScratch = makeScratchPool();
  const opened = new Map();

  for (const e of entries) {
    const abs = path.resolve(e.hostPath);
    const st = fs.statSync(abs);
    const fd = fs.openSync(abs, 'r');
    opened.set(e.name, {
      name: e.name,
      hostPath: abs,
      fd,
      size: st.size,
      mtime: st.mtimeMs || Date.now(),
      closed: false,
    });
  }

  const HOST_RO_FS = {
    mount() {
      const root = FS.createNode(null, '/', DIR_MODE, 0);
      root.node_ops = HOST_RO_FS.dir_node_ops;
      root.stream_ops = {};
      root.contents = Object.create(null);
      root.atime = root.mtime = root.ctime = Date.now();
      for (const [name, rec] of opened.entries()) {
        const node = FS.createNode(root, name, FILE_MODE, 0);
        node.node_ops = HOST_RO_FS.file_node_ops;
        node.stream_ops = HOST_RO_FS.stream_ops;
        node.hostRec = rec;
        node.atime = node.mtime = node.ctime = rec.mtime;
        root.contents[name] = node;
      }
      return root;
    },
    dir_node_ops: {
      getattr(node) {
        return {
          dev: 1, ino: node.id, mode: node.mode, nlink: 2, uid: 0, gid: 0, rdev: 0,
          size: 4096, atime: new Date(node.atime), mtime: new Date(node.mtime),
          ctime: new Date(node.ctime), blksize: 4096, blocks: 1,
        };
      },
      lookup(parent, name) {
        if (Object.prototype.hasOwnProperty.call(parent.contents, name)) {
          return parent.contents[name];
        }
        throw new FS.ErrnoError(ENOENT);
      },
      readdir(node) {
        return ['.', '..', ...Object.keys(node.contents)];
      },
      mknod() { throw new FS.ErrnoError(EROFS); },
      unlink() { throw new FS.ErrnoError(EROFS); },
    },
    file_node_ops: {
      getattr(node) {
        const sz = node.hostRec.size;
        return {
          dev: 1, ino: node.id, mode: node.mode, nlink: 1, uid: 0, gid: 0, rdev: 0,
          size: sz, atime: new Date(node.atime), mtime: new Date(node.mtime),
          ctime: new Date(node.ctime), blksize: 4096, blocks: Math.ceil(sz / 4096),
        };
      },
      setattr() { /* no-op for read-only mount */ },
    },
    stream_ops: {
      open(stream) {
        if (FS.isDir(stream.node.mode)) throw new FS.ErrnoError(EISDIR);
      },
      close() {},
      llseek(stream, offset, whence) {
        let pos = offset;
        if (whence === 1) pos += stream.position;
        else if (whence === 2) pos += stream.node.hostRec.size;
        if (pos < 0) throw new FS.ErrnoError(EINVAL);
        return pos;
      },
      read(stream, buffer, offset, length, position) {
        if (length <= 0) return 0;
        const rec = stream.node.hostRec;
        if (rec.closed) throw new FS.ErrnoError(EIO);
        if (position >= rec.size) return 0;
        const toRead = Math.min(length, rec.size - position);
        if (isSharedBuffer(buffer.buffer)) {
          const tmp = getScratch(toRead);
          const n = fs.readSync(rec.fd, tmp, 0, toRead, position);
          if (n > 0) buffer.set(tmp.subarray(0, n), offset);
          return n;
        }
        return fs.readSync(rec.fd, buffer, offset, toRead, position);
      },
      write() { throw new FS.ErrnoError(EROFS); },
    },
  };

  FS.mount(HOST_RO_FS, {}, mountDir);

  return {
    dir: mountDir,
    paths: entries.map(e => `${mountDir}/${e.name}`),
    cleanup() {
      try { FS.unmount(mountDir); } catch (_) {}
      for (const rec of opened.values()) {
        if (!rec.closed) {
          rec.closed = true;
          try { fs.closeSync(rec.fd); } catch (_) {}
        }
      }
    },
  };
}

/**
 * Mount a real read-write host directory under `mountDir` in Emscripten FS.
 * Supports creating, reading, writing, seeking, truncating, and unlinking
 * arbitrarily large temporary files (fastp filtered FASTQs, ARGjacent aw.map).
 */
function mountHostWorkDir(Module, hostDir, mountDir = '/opfs') {
  const FS = Module.FS;
  const absHostDir = path.resolve(hostDir);
  fs.mkdirSync(absHostDir, { recursive: true });
  mkdirSafe(FS, mountDir);
  const getScratch = makeScratchPool();
  const openFds = new Map(); // name -> { fd, hostPath, size, closed }

  function openEntry(name, create = false) {
    const existing = openFds.get(name);
    if (existing && !existing.closed) return existing;
    const hostPath = path.join(absHostDir, name);
    const exists = fs.existsSync(hostPath);
    if (!exists && !create) return null;
    const fd = fs.openSync(hostPath, exists ? 'r+' : 'w+');
    const st = fs.fstatSync(fd);
    const rec = { fd, hostPath, size: st.size, closed: false };
    openFds.set(name, rec);
    return rec;
  }

  function closeEntry(name) {
    const rec = openFds.get(name);
    if (rec && !rec.closed) {
      rec.closed = true;
      try { fs.closeSync(rec.fd); } catch (_) {}
    }
    openFds.delete(name);
  }

  const HOST_RW_FS = {
    mount() {
      return HOST_RW_FS.createDirNode(null, '/');
    },
    createDirNode(parent, name) {
      const node = FS.createNode(parent, name, DIR_MODE, 0);
      node.node_ops = HOST_RW_FS.dir_node_ops;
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
      const rec = openEntry(name, true);
      fs.ftruncateSync(rec.fd, 0);
      rec.size = 0;
      const node = FS.createNode(parent, name, (mode & 4095) | 32768, 0);
      node.node_ops = HOST_RW_FS.file_node_ops;
      node.stream_ops = HOST_RW_FS.stream_ops;
      node.hostName = name;
      node.hostRec = rec;
      node.atime = node.mtime = node.ctime = Date.now();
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
      },
      lookup(parent, name) {
        if (Object.prototype.hasOwnProperty.call(parent.contents, name)) {
          return parent.contents[name];
        }
        // Check if file already exists on host disk
        const rec = openEntry(name, false);
        if (rec) {
          const node = FS.createNode(parent, name, FILE_MODE, 0);
          node.node_ops = HOST_RW_FS.file_node_ops;
          node.stream_ops = HOST_RW_FS.stream_ops;
          node.hostName = name;
          node.hostRec = rec;
          node.atime = node.mtime = node.ctime = Date.now();
          parent.contents[name] = node;
          return node;
        }
        throw new FS.ErrnoError(ENOENT);
      },
      mknod(parent, name, mode) {
        if (FS.isDir(mode)) return HOST_RW_FS.createDirNode(parent, name);
        return HOST_RW_FS.createFileNode(parent, name, mode || FILE_MODE);
      },
      unlink(parent, name) {
        if (!Object.prototype.hasOwnProperty.call(parent.contents, name)) {
          throw new FS.ErrnoError(ENOENT);
        }
        delete parent.contents[name];
        closeEntry(name);
        try { fs.unlinkSync(path.join(absHostDir, name)); } catch (_) {}
        parent.mtime = parent.ctime = Date.now();
      },
      readdir(node) {
        const names = new Set(Object.keys(node.contents));
        try {
          for (const f of fs.readdirSync(absHostDir)) names.add(f);
        } catch (_) {}
        return ['.', '..', ...names];
      },
    },
    file_node_ops: {
      getattr(node) {
        const sz = node.hostRec.size;
        return {
          dev: 1, ino: node.id, mode: node.mode, nlink: 1, uid: 0, gid: 0, rdev: 0,
          size: sz, atime: new Date(node.atime), mtime: new Date(node.mtime),
          ctime: new Date(node.ctime), blksize: 4096, blocks: Math.ceil(sz / 4096),
        };
      },
      setattr(node, attr) {
        if (attr.mode != null) node.mode = (attr.mode & 4095) | (node.mode & ~4095);
        if (attr.timestamp != null) node.atime = node.mtime = node.ctime = attr.timestamp;
        if (attr.size !== undefined) {
          if (node.hostRec.closed) throw new FS.ErrnoError(EIO);
          fs.ftruncateSync(node.hostRec.fd, attr.size);
          node.hostRec.size = attr.size;
        }
      },
    },
    stream_ops: {
      open(stream) {
        if (FS.isDir(stream.node.mode)) throw new FS.ErrnoError(EISDIR);
      },
      close() {},
      fsync(stream) {
        if (stream.node.hostRec && !stream.node.hostRec.closed) {
          try { fs.fsyncSync(stream.node.hostRec.fd); } catch (_) {}
        }
        return 0;
      },
      llseek(stream, offset, whence) {
        let pos = offset;
        if (whence === 1) pos += stream.position;
        else if (whence === 2) pos += stream.node.hostRec.size;
        if (pos < 0) throw new FS.ErrnoError(EINVAL);
        return pos;
      },
      read(stream, buffer, offset, length, position) {
        if (length <= 0) return 0;
        const rec = stream.node.hostRec;
        if (rec.closed) throw new FS.ErrnoError(EIO);
        if (position >= rec.size) return 0;
        const toRead = Math.min(length, rec.size - position);
        if (isSharedBuffer(buffer.buffer)) {
          const tmp = getScratch(toRead);
          const n = fs.readSync(rec.fd, tmp, 0, toRead, position);
          if (n > 0) buffer.set(tmp.subarray(0, n), offset);
          return n;
        }
        return fs.readSync(rec.fd, buffer, offset, toRead, position);
      },
      write(stream, buffer, offset, length, position) {
        if (length <= 0) return 0;
        const rec = stream.node.hostRec;
        if (rec.closed) throw new FS.ErrnoError(EIO);
        stream.node.mtime = stream.node.ctime = Date.now();
        let written = 0;
        if (isSharedBuffer(buffer.buffer)) {
          const tmp = getScratch(length);
          tmp.set(buffer.subarray(offset, offset + length));
          while (written < length) {
            const n = fs.writeSync(rec.fd, tmp, written, length - written, position + written);
            if (!n) throw new FS.ErrnoError(EIO);
            written += n;
          }
        } else {
          while (written < length) {
            const n = fs.writeSync(rec.fd, buffer, offset + written, length - written, position + written);
            if (!n) throw new FS.ErrnoError(EIO);
            written += n;
          }
        }
        if (position + written > rec.size) rec.size = position + written;
        return written;
      },
    },
  };

  FS.mount(HOST_RW_FS, {}, mountDir);

  return {
    dir: mountDir,
    hostDir: absHostDir,
    pathOf(name) { return `${mountDir}/${name}`; },
    hostPathOf(name) { return path.join(absHostDir, name); },
    flushAll() {
      for (const rec of openFds.values()) {
        if (!rec.closed) {
          try { fs.fsyncSync(rec.fd); } catch (_) {}
        }
      }
    },
    cleanup() {
      try { FS.unmount(mountDir); } catch (_) {}
      for (const name of [...openFds.keys()]) closeEntry(name);
    },
  };
}

function isGzipFile(filePath) {
  const fd = fs.openSync(filePath, 'r');
  try {
    const buf = Buffer.alloc(2);
    const n = fs.readSync(fd, buf, 0, 2, 0);
    return n >= 2 && buf[0] === 0x1f && buf[1] === 0x8b;
  } finally {
    fs.closeSync(fd);
  }
}

module.exports = {
  mountHostInputFiles,
  mountHostWorkDir,
  isGzipFile,
};
