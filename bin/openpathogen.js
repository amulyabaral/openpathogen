#!/usr/bin/env node
/* openpathogen CLI — Agent-friendly, deterministic pathogen profiling from
 * sequencing reads via WebAssembly.
 *
 * Hygiene rules:
 *   - All progress/status logs go strictly to stderr.
 *   - stdout contains ONLY the requested machine-readable payload (JSON,
 *     Markdown, or TSV) so AI agents and shell pipelines can parse it cleanly.
 */

import path from 'node:path';
import { parseArgs } from 'node:util';
import {
  PKG_VERSION,
  profileReads,
  depleteHostReads,
  lookupCabbagePhenotype,
  generateWebLink,
  getDatabaseCatalogStatus,
  prefetchDatabases,
  clearCacheDir,
} from '../node/index.js';
import { startMcpServer } from '../node/mcp-server.js';

function printHelp() {
  const txt = `openpathogen v${PKG_VERSION} — local, privacy-preserving AMR, mutation, virulence & context profiling (WASM)

Usage:
  openpathogen run <r1.fastq.gz> [r2.fastq.gz] [options]
  openpathogen run --accession <SRR...|ERR...|DRR...> [options]
  openpathogen deplete <r1.fastq.gz> [r2.fastq.gz] --out-dir <dir> [--gzip]
  openpathogen cabbage [--species "<name>"] [--gene <sym> | --mutation <sym>] [--standard clsi|eucast]
  openpathogen db <status|pull|clear> [resfinder|card|vfdb|pointfinder|cabbage|flank|deacon|all]
  openpathogen link --accession <SRR...> [options]
  openpathogen mcp

Run options:
  -a, --accession <id>       Fetch & profile a public ENA/SRA run (SRR..., ERR..., DRR...)
  -s, --species <name>       Species name for PointFinder mutations & CABBAGE AST rates
  -d, --dbs <list>           Comma-separated: resfinder,card,vfdb,pointfinder,all (default: resfinder,pointfinder)
      --read-type <type>     paired | single | nanopore (auto-detected if omitted)
      --qc / --fastp         Run fastp QC and adapter trimming before alignment
      --deplete-host         Locally strip human reads with Deacon (panhuman-1) before alignment
      --context              Reconstruct ±10 kb flanking DNA + MGE/ORF annotations with ARGjacent (default: on for paired)
      --no-context           Skip ARGjacent flanking context reconstruction
      --no-annotate          Skip 3-layer MGE/ORF flank annotation (keep ARGjacent flanks/GFA only)
      --flank <bp>           ARGjacent flank length in bp (default: 10000)
      --min-id <pct>         Min sequence identity 0–100 (default: 90)
      --min-cov <pct>        Min gene coverage 0–100 (default: 90)
      --standard <std>       CABBAGE breakpoint standard: clsi | eucast (default: clsi)
      --sample <name>        Override sample name in reports
      --threads <n>          Worker thread count
      --engine <mode>        wasm64 | wasm32 (auto-selected by default)
      --keep-intermediates   Save fastp/Deacon filtered .fastq.gz files into --out-dir
  -f, --format <fmt>         stdout format: dossier-json | dossier-md | hamronized-tsv | hamronized-json (default: dossier-json)
  -o, --out-dir <dir>        Write full artifact bundle (dossier JSON/MD, hAMRonization, CABBAGE CSV, PointFinder, ARGjacent)
  -q, --quiet                Suppress stderr progress logs
  -h, --help                 Show this help
  -v, --version              Show version
`;
  process.stdout.write(txt);
}

function makeLogger(quiet) {
  if (quiet) return () => {};
  return (msg, level = 'info') => {
    const prefix = level === 'warn' ? '[warn] ' : level === 'error' ? '[error] ' : '';
    process.stderr.write(`${prefix}${msg}\n`);
  };
}

async function cmdRun(argv) {
  const { values, positionals } = parseArgs({
    args: argv,
    allowPositionals: true,
    options: {
      accession: { type: 'string', short: 'a' },
      species: { type: 'string', short: 's' },
      dbs: { type: 'string', short: 'd' },
      'read-type': { type: 'string' },
      qc: { type: 'boolean', default: false },
      fastp: { type: 'boolean', default: false },
      'deplete-host': { type: 'boolean', default: false },
      host: { type: 'boolean', default: false },
      context: { type: 'boolean' },
      'no-context': { type: 'boolean', default: false },
      'no-annotate': { type: 'boolean', default: false },
      flank: { type: 'string' },
      'min-id': { type: 'string' },
      'min-cov': { type: 'string' },
      standard: { type: 'string', default: 'clsi' },
      sample: { type: 'string' },
      threads: { type: 'string' },
      engine: { type: 'string' },
      'keep-intermediates': { type: 'boolean', default: false },
      format: { type: 'string', short: 'f', default: 'dossier-json' },
      'out-dir': { type: 'string', short: 'o' },
      quiet: { type: 'boolean', short: 'q', default: false },
      help: { type: 'boolean', short: 'h', default: false },
    },
  });
  if (values.help) { printHelp(); return; }

  const r1 = positionals[0] || null;
  const r2 = positionals[1] || null;
  if (!r1 && !values.accession) {
    throw new Error('Provide FASTQ path(s) or --accession <SRR...|ERR...|DRR...>. Run `openpathogen --help` for usage.');
  }

  const runContext = values['no-context'] ? false : (values.context !== undefined ? values.context : true);
  const log = makeLogger(values.quiet);

  const res = await profileReads({
    r1,
    r2,
    accession: values.accession || null,
    readType: values['read-type'] || null,
    species: values.species || '',
    dbs: values.dbs || undefined,
    qc: Boolean(values.qc || values.fastp),
    depleteHost: Boolean(values['deplete-host'] || values.host),
    context: runContext,
    annotateContext: !values['no-annotate'],
    flankBp: values.flank ? Number(values.flank) : 10000,
    minIdentity: values['min-id'] != null ? Number(values['min-id']) : 90,
    minCoverage: values['min-cov'] != null ? Number(values['min-cov']) : 90,
    standard: values.standard || 'clsi',
    keepIntermediates: Boolean(values['keep-intermediates']),
    sampleName: values.sample || null,
    outDir: values['out-dir'] || null,
    threads: values.threads ? Number(values.threads) : null,
    engine: values.engine || null,
    log,
  });

  const fmt = String(values.format || 'dossier-json').toLowerCase();
  if (fmt === 'dossier-json' || fmt === 'json') {
    process.stdout.write(res.json);
  } else if (fmt === 'dossier-md' || fmt === 'md' || fmt === 'markdown') {
    process.stdout.write(res.markdown);
  } else if (fmt === 'hamronized-tsv' || fmt === 'tsv') {
    process.stdout.write(res.hamronizedTsv);
  } else if (fmt === 'hamronized-json') {
    process.stdout.write(res.hamronizedJson);
  } else {
    throw new Error(`Unknown --format "${values.format}". Use: dossier-json, dossier-md, hamronized-tsv, hamronized-json.`);
  }
}

async function cmdDeplete(argv) {
  const { values, positionals } = parseArgs({
    args: argv,
    allowPositionals: true,
    options: {
      'out-dir': { type: 'string', short: 'o', default: '.' },
      sample: { type: 'string' },
      gzip: { type: 'boolean', default: true },
      uncompressed: { type: 'boolean', default: false },
      quiet: { type: 'boolean', short: 'q', default: false },
      help: { type: 'boolean', short: 'h', default: false },
    },
  });
  if (values.help) { printHelp(); return; }
  if (!positionals.length) throw new Error('Provide 1 (single-end) or 2 (paired-end) FASTQ files to deplete.');
  const sampleName = values.sample || path.basename(positionals[0]).replace(/([_.](?:R?[12]))?\.(fastq|fq)(\.gz)?$/i, '');
  const out = await depleteHostReads({
    inputPaths: positionals.map(p => path.resolve(p)),
    outDir: path.resolve(values['out-dir']),
    sampleName,
    compressOutput: !values.uncompressed && values.gzip,
    log: makeLogger(values.quiet),
  });
  const removed = out.stats.readsIn - out.stats.readsOut;
  process.stdout.write(JSON.stringify({
    tool: 'deacon 0.18.0 (deacon-wasm)',
    index: 'panhuman-1 (k=31, w=61)',
    output_files: out.outputPaths,
    reads_in: out.stats.readsIn,
    reads_out: out.stats.readsOut,
    reads_removed: removed,
    removed_pct: out.stats.readsIn ? Number(((100 * removed) / out.stats.readsIn).toFixed(2)) : 0,
    bases_in: out.stats.basesIn,
    bases_out: out.stats.basesOut,
    seconds: Number(out.seconds.toFixed(2)),
  }, null, 2) + '\n');
}

async function cmdCabbage(argv) {
  const { values } = parseArgs({
    args: argv,
    allowPositionals: true,
    options: {
      species: { type: 'string', short: 's' },
      gene: { type: 'string', short: 'g' },
      mutation: { type: 'string', short: 'm' },
      standard: { type: 'string', default: 'clsi' },
      quiet: { type: 'boolean', short: 'q', default: false },
      help: { type: 'boolean', short: 'h', default: false },
    },
  });
  if (values.help) { printHelp(); return; }
  const out = await lookupCabbagePhenotype({
    species: values.species || null,
    gene: values.gene || null,
    mutation: values.mutation || null,
    standard: values.standard || 'clsi',
    log: makeLogger(values.quiet),
  });
  process.stdout.write(JSON.stringify(out, null, 2) + '\n');
}

async function cmdDb(argv) {
  const sub = argv[0] || 'status';
  const rest = argv.slice(1);
  if (sub === 'status' || sub === 'list') {
    process.stdout.write(JSON.stringify(getDatabaseCatalogStatus(), null, 2) + '\n');
    return;
  }
  if (sub === 'pull' || sub === 'fetch' || sub === 'download') {
    const keys = rest.length ? rest.flatMap(x => x.split(',').filter(Boolean)) : ['resfinder', 'cabbage'];
    const fetched = await prefetchDatabases(keys, { log: makeLogger(false) });
    process.stdout.write(JSON.stringify({ status: 'verified_and_ready', databases: fetched }, null, 2) + '\n');
    return;
  }
  if (sub === 'clear') {
    const res = await clearCacheDir();
    process.stdout.write(JSON.stringify(res, null, 2) + '\n');
    return;
  }
  throw new Error(`Unknown db subcommand "${sub}". Use: status, pull, clear.`);
}

async function cmdLink(argv) {
  const { values } = parseArgs({
    args: argv,
    allowPositionals: true,
    options: {
      accession: { type: 'string', short: 'a' },
      species: { type: 'string', short: 's' },
      dbs: { type: 'string', short: 'd' },
      qc: { type: 'boolean' },
      host: { type: 'boolean' },
      context: { type: 'boolean' },
      'min-id': { type: 'string' },
      'min-cov': { type: 'string' },
      autorun: { type: 'boolean', default: false },
    },
  });
  const url = generateWebLink({
    accession: values.accession || null,
    species: values.species || null,
    dbs: values.dbs || null,
    qc: values.qc,
    host: values.host,
    context: values.context,
    minIdentity: values['min-id'] != null ? Number(values['min-id']) : null,
    minCoverage: values['min-cov'] != null ? Number(values['min-cov']) : null,
    autorun: values.autorun,
  });
  process.stdout.write(url + '\n');
}

async function main() {
  const argv = process.argv.slice(2);
  const cmd = argv[0];
  if (!cmd || cmd === '-h' || cmd === '--help' || cmd === 'help') {
    printHelp();
    return;
  }
  if (cmd === '-v' || cmd === '--version') {
    process.stdout.write(`openpathogen ${PKG_VERSION}\n`);
    return;
  }
  if (cmd === 'run') return cmdRun(argv.slice(1));
  if (cmd === 'deplete') return cmdDeplete(argv.slice(1));
  if (cmd === 'cabbage') return cmdCabbage(argv.slice(1));
  if (cmd === 'db') return cmdDb(argv.slice(1));
  if (cmd === 'link') return cmdLink(argv.slice(1));
  if (cmd === 'mcp') return startMcpServer();
  throw new Error(`Unknown command "${cmd}". Run \`openpathogen --help\` for usage.`);
}

main().catch((err) => {
  process.stderr.write(`Error: ${err && err.message ? err.message : String(err)}\n`);
  process.exit(1);
});
