/* mcp-server.js — Local stdio Model Context Protocol (MCP) server for OpenPathogen.
 *
 * Runs 100% locally on the user's machine: FASTQ files are read directly from
 * local disk via WebAssembly and never uploaded to any remote server or LLM.
 *
 * Zero external runtime dependencies: implements JSON-RPC 2.0 MCP over
 * newline-delimited stdio (`initialize`, `ping`, `tools/list`, `tools/call`,
 * `resources/list`, `resources/read`). All diagnostic logs write strictly to
 * stderr so stdout stays a pure JSON-RPC stream.
 */

import crypto from 'node:crypto';
import fs from 'node:fs';
import path from 'node:path';
import readline from 'node:readline';

import {
  PKG_ROOT,
  PKG_VERSION,
  getDatabaseCatalogStatus,
} from './runtime.js';
import {
  profileReads,
  lookupCabbagePhenotype,
  inspectGeneEvidenceFromRun,
  generateWebLink,
} from './pipeline.js';
import { depleteHostReadsNode } from './deacon.js';

const SUPPORTED_VERSIONS = new Set(['2025-06-18', '2025-03-26', '2024-11-05']);
const MAX_CACHED_RUNS = 10;

const TOOLS = [
  {
    name: 'profile_reads',
    description: 'Run deterministic, 100% local WebAssembly pathogen profiling (optional fastp QC, optional Deacon human-read depletion, KMA alignment against ResFinder/CARD/VFDB/PointFinder, read-level evidence audit, CABBAGE empirical AST rates, and optional ARGjacent ±10 kb MGE/plasmid flanking context) on local FASTQ files or a public SRA/ENA accession. Zero raw reads leave the machine. Returns a compact, de-identified AI Dossier JSON and a run_id for follow-up inspect_gene_evidence calls.',
    inputSchema: {
      type: 'object',
      additionalProperties: false,
      properties: {
        r1: { type: 'string', description: 'Local path to FASTQ/FASTQ.GZ file (R1 for paired-end, or sole file for single-end/Nanopore).' },
        r2: { type: 'string', description: 'Optional local path to mate R2 FASTQ/FASTQ.GZ file for paired-end Illumina reads.' },
        accession: { type: 'string', description: 'Public ENA/SRA run accession (e.g. SRR10341524) to fetch locally instead of providing r1/r2.' },
        species: { type: 'string', description: 'Optional organism name (e.g. "Klebsiella pneumoniae", "Staphylococcus aureus", "Escherichia coli") to enable PointFinder chromosomal mutations and CABBAGE empirical resistance rates.' },
        dbs: {
          type: 'array',
          items: { type: 'string', enum: ['resfinder', 'card', 'card_homolog', 'vfdb', 'vfdb_core', 'pointfinder', 'all'] },
          description: 'Databases to screen (default: ["resfinder", "pointfinder"]).',
        },
        read_type: { type: 'string', enum: ['paired', 'single', 'nanopore'], description: 'Sequencing read layout (auto-detected if omitted).' },
        qc: { type: 'boolean', description: 'Run fastp quality control and adapter trimming before alignment (default: false).' },
        deplete_host: { type: 'boolean', description: 'Strip human DNA locally with Deacon (panhuman-1) before alignment—recommended for clinical swabs/tissue (default: false).' },
        context: { type: 'boolean', description: 'Reconstruct ±10 kb certified flanking DNA + 3-layer MGE/plasmid/ORF annotation with ARGjacent on paired-end runs (default: true).' },
        annotate_context: { type: 'boolean', description: 'Run 3-layer MGE/plasmid/integron/ORF annotation on ARGjacent flanks (default: true).' },
        flank_bp: { type: 'integer', minimum: 500, maximum: 20000, description: 'ARGjacent flank length in bp (default: 10000).' },
        min_identity: { type: 'number', minimum: 0, maximum: 100, description: 'Minimum sequence identity % cutoff (default: 90).' },
        min_coverage: { type: 'number', minimum: 0, maximum: 100, description: 'Minimum gene coverage % cutoff (default: 90).' },
        standard: { type: 'string', enum: ['clsi', 'eucast'], description: 'CABBAGE clinical breakpoint standard (default: "clsi").' },
        sample_name: { type: 'string', description: 'Optional sample label for reports.' },
        out_dir: { type: 'string', description: 'Optional local directory to write full artifact files (ai_dossier.json, ai_dossier.md, hamronized_report.tsv/json, cabbage_predictions.csv, pointfinder_*.tsv, argjacent_*).' },
        format: { type: 'string', enum: ['json', 'markdown'], description: 'Response text formatting (default: "json").' },
      },
    },
  },
  {
    name: 'inspect_gene_evidence',
    description: 'Inspect detailed read-level evidence for a specific detected gene or PointFinder mutation from a previous profile_reads run_id: Lander–Waterman coverage gaps, premature stop/frameshift translation status, sister-allele pooling, mixed-base/heteroresistance sites, full CABBAGE rows, and ARGjacent flanking MGE/ORF annotations.',
    inputSchema: {
      type: 'object',
      required: ['run_id', 'gene'],
      additionalProperties: false,
      properties: {
        run_id: { type: 'string', description: 'The run_id returned by a prior profile_reads call in this session.' },
        gene: { type: 'string', description: 'Gene name, template substring, or mutation label (e.g. "mecA", "blaKPC", "gyrA S83L").' },
      },
    },
  },
  {
    name: 'deplete_host_reads',
    description: 'Locally remove human DNA reads from clinical FASTQ(.gz) files using Deacon 0.18.0 and its SHA-256-verified panhuman-1 index (k=31, w=61). Writes host-depleted FASTQ files to out_dir and returns exact removal counts without uploading any reads.',
    inputSchema: {
      type: 'object',
      required: ['r1', 'out_dir'],
      additionalProperties: false,
      properties: {
        r1: { type: 'string', description: 'Local path to FASTQ/FASTQ.GZ (R1 for paired-end or sole file for single-end).' },
        r2: { type: 'string', description: 'Optional local path to mate R2 FASTQ/FASTQ.GZ.' },
        out_dir: { type: 'string', description: 'Local output directory for host-depleted FASTQ files.' },
        sample_name: { type: 'string', description: 'Optional output filename prefix.' },
        gzip: { type: 'boolean', description: 'Gzip-compress output FASTQ files (default: true).' },
      },
    },
  },
  {
    name: 'lookup_cabbage_phenotype',
    description: 'Instant empirical genotype-to-phenotype resistance rate lookup from CABBAGE (Dickens et al., NAR 2026; 170,750 sequenced isolates / 1.7M lab susceptibility tests). Requires no FASTQ reads. Returns lab-tested R/I/S counts, resistance %, sample size n, and species background rates under CLSI 2025 or EUCAST 2025 breakpoints.',
    inputSchema: {
      type: 'object',
      additionalProperties: false,
      properties: {
        species: { type: 'string', description: 'Bacterial species name (e.g. "Staphylococcus aureus", "Escherichia coli", "Klebsiella pneumoniae"). Omit to list all supported CABBAGE species.' },
        gene: { type: 'string', description: 'Acquired AMR gene symbol (e.g. "mecA", "blaCTX-M-15", "vanA", "blaKPC-3").' },
        mutation: { type: 'string', description: 'Chromosomal point mutation symbol (e.g. "gyrA_S83L", "parC_S80I", "rpoB_S450L").' },
        standard: { type: 'string', enum: ['clsi', 'eucast'], description: 'Clinical breakpoint standard (default: "clsi").' },
      },
    },
  },
  {
    name: 'list_databases',
    description: 'List OpenPathogen reference databases (ResFinder, CARD, VFDB, PointFinder, CABBAGE, Deacon panhuman-1, 3-layer flank annotator), their versions, local cache status, supported PointFinder species, and WebAssembly Memory64 readiness.',
    inputSchema: {
      type: 'object',
      additionalProperties: false,
      properties: {},
    },
  },
  {
    name: 'generate_web_link',
    description: 'Generate a one-click https://openpathogen.org/ deep link for interactive browser inspection (coverage plots, read alignments, ARGjacent neighborhood graphs, printable PDF) of any public ENA/SRA run accession.',
    inputSchema: {
      type: 'object',
      required: ['accession'],
      additionalProperties: false,
      properties: {
        accession: { type: 'string', description: 'Public ENA/SRA run accession (SRR..., ERR..., DRR...).' },
        species: { type: 'string', description: 'Optional species prefill.' },
        dbs: {
          type: 'array',
          items: { type: 'string', enum: ['resfinder', 'card', 'vfdb', 'pointfinder', 'all'] },
          description: 'Optional databases to preselect.',
        },
        qc: { type: 'boolean', description: 'Pre-enable fastp QC.' },
        host: { type: 'boolean', description: 'Pre-enable Deacon human read depletion.' },
        context: { type: 'boolean', description: 'Pre-enable ARGjacent flanking context.' },
        min_identity: { type: 'number', minimum: 0, maximum: 100 },
        min_coverage: { type: 'number', minimum: 0, maximum: 100 },
        autorun: { type: 'boolean', description: 'Auto-start analysis immediately after ENA download (default: false).' },
      },
    },
  },
];

const RESOURCES = [
  {
    uri: 'openpathogen://skill',
    name: 'OpenPathogen Agent Skill & Scientific Guardrails',
    description: 'Domain instructions, CLI/MCP usage patterns, and mandatory interpretation guardrails for antimicrobial resistance genomics.',
    mimeType: 'text/markdown',
  },
  {
    uri: 'openpathogen://databases',
    name: 'OpenPathogen Database Catalog & Cache Status',
    description: 'Live JSON summary of pinned reference databases, versions, cache location, and supported PointFinder species.',
    mimeType: 'application/json',
  },
];

export function createMcpHandler({ log = (m) => process.stderr.write(`[openpathogen-mcp] ${m}\n`) } = {}) {
  const runCache = new Map(); // run_id -> runResult

  function rememberRun(runResult) {
    const id = `run_${crypto.randomBytes(6).toString('hex')}`;
    runCache.set(id, runResult);
    while (runCache.size > MAX_CACHED_RUNS) {
      const oldest = runCache.keys().next().value;
      runCache.delete(oldest);
    }
    return id;
  }

  async function callTool(name, args = {}) {
    if (name === 'profile_reads') {
      if (!args.r1 && !args.accession) {
        throw new Error('Provide either `r1` (local FASTQ path) or `accession` (public SRA/ENA accession).');
      }
      const res = await profileReads({
        r1: args.r1 || null,
        r2: args.r2 || null,
        accession: args.accession || null,
        readType: args.read_type || null,
        species: args.species || '',
        dbs: args.dbs || undefined,
        qc: Boolean(args.qc),
        depleteHost: Boolean(args.deplete_host),
        context: args.context !== undefined ? Boolean(args.context) : true,
        annotateContext: args.annotate_context !== undefined ? Boolean(args.annotate_context) : true,
        flankBp: args.flank_bp || 10000,
        minIdentity: args.min_identity ?? 90,
        minCoverage: args.min_coverage ?? 90,
        standard: args.standard || 'clsi',
        sampleName: args.sample_name || null,
        outDir: args.out_dir || null,
        log: (msg) => log(msg),
      });
      const runId = rememberRun(res);
      const payload = {
        run_id: runId,
        written_files: res.writtenFiles,
        dossier: res.dossier,
      };
      const text = args.format === 'markdown'
        ? `run_id: ${runId}\n\n${res.markdown}`
        : JSON.stringify(payload, null, 2);
      return {
        content: [{ type: 'text', text }],
        structuredContent: payload,
      };
    }

    if (name === 'inspect_gene_evidence') {
      const run = runCache.get(args.run_id);
      if (!run) {
        throw new Error(`Unknown or expired run_id "${args.run_id}". Active run_ids in this session: ${[...runCache.keys()].join(', ') || 'none'}.`);
      }
      const detail = inspectGeneEvidenceFromRun(run, args.gene);
      return {
        content: [{ type: 'text', text: JSON.stringify(detail, null, 2) }],
        structuredContent: detail,
      };
    }

    if (name === 'deplete_host_reads') {
      const inputPaths = [path.resolve(args.r1)];
      if (args.r2) inputPaths.push(path.resolve(args.r2));
      const sampleName = args.sample_name || path.basename(args.r1).replace(/([_.](?:R?[12]))?\.(fastq|fq)(\.gz)?$/i, '');
      const out = await depleteHostReadsNode({
        inputPaths,
        outDir: path.resolve(args.out_dir),
        sampleName,
        compressOutput: args.gzip !== false,
        log: (msg) => log(msg),
      });
      const removed = out.stats.readsIn - out.stats.readsOut;
      const summary = {
        tool: 'deacon 0.18.0 (deacon-wasm)',
        index: 'panhuman-1 (k=31, w=61)',
        output_files: out.outputPaths,
        reads_in: out.stats.readsIn,
        reads_out: out.stats.readsOut,
        reads_removed: removed,
        removed_pct: out.stats.readsIn ? Number(((100 * removed) / out.stats.readsIn).toFixed(2)) : 0,
        seconds: Number(out.seconds.toFixed(2)),
      };
      return {
        content: [{ type: 'text', text: JSON.stringify(summary, null, 2) }],
        structuredContent: summary,
      };
    }

    if (name === 'lookup_cabbage_phenotype') {
      const out = await lookupCabbagePhenotype({
        species: args.species || null,
        gene: args.gene || null,
        mutation: args.mutation || null,
        standard: args.standard || 'clsi',
        log: (msg) => log(msg),
      });
      return {
        content: [{ type: 'text', text: JSON.stringify(out, null, 2) }],
        structuredContent: out,
      };
    }

    if (name === 'list_databases') {
      const status = getDatabaseCatalogStatus();
      return {
        content: [{ type: 'text', text: JSON.stringify(status, null, 2) }],
        structuredContent: status,
      };
    }

    if (name === 'generate_web_link') {
      const url = generateWebLink({
        accession: args.accession,
        species: args.species || null,
        dbs: args.dbs || null,
        qc: args.qc,
        host: args.host,
        context: args.context,
        minIdentity: args.min_identity,
        minCoverage: args.min_coverage,
        autorun: Boolean(args.autorun),
      });
      const out = { url };
      return {
        content: [{ type: 'text', text: JSON.stringify(out, null, 2) }],
        structuredContent: out,
      };
    }

    throw new Error(`Unknown tool: ${name}`);
  }

  async function readResource(uri) {
    if (uri === 'openpathogen://skill') {
      const text = fs.readFileSync(path.join(PKG_ROOT, 'SKILL.md'), 'utf8');
      return { contents: [{ uri, mimeType: 'text/markdown', text }] };
    }
    if (uri === 'openpathogen://databases') {
      const text = JSON.stringify(getDatabaseCatalogStatus(), null, 2);
      return { contents: [{ uri, mimeType: 'application/json', text }] };
    }
    throw new Error(`Unknown resource URI: ${uri}`);
  }

  async function handleMessage(req) {
    if (!req || typeof req !== 'object') return null;
    const { id, method, params } = req;
    const isNotification = id === undefined || id === null;

    try {
      if (method === 'initialize') {
        const clientVer = params?.protocolVersion;
        const protocolVersion = SUPPORTED_VERSIONS.has(clientVer) ? clientVer : '2025-03-26';
        return {
          jsonrpc: '2.0',
          id,
          result: {
            protocolVersion,
            capabilities: {
              tools: { listChanged: false },
              resources: { subscribe: false, listChanged: false },
            },
            serverInfo: {
              name: 'openpathogen',
              version: PKG_VERSION,
            },
            instructions: 'OpenPathogen runs antimicrobial resistance, chromosomal point-mutation, virulence, host-depletion, and ±10 kb flanking MGE analysis 100% locally via WebAssembly. Always follow the epistemic_guardrails returned inside every AI Dossier.',
          },
        };
      }
      if (method === 'notifications/initialized' || method === 'notifications/cancelled') {
        return null;
      }
      if (method === 'ping') {
        return { jsonrpc: '2.0', id, result: {} };
      }
      if (method === 'tools/list') {
        return { jsonrpc: '2.0', id, result: { tools: TOOLS } };
      }
      if (method === 'tools/call') {
        try {
          const result = await callTool(params?.name, params?.arguments || {});
          return { jsonrpc: '2.0', id, result };
        } catch (err) {
          return {
            jsonrpc: '2.0',
            id,
            result: {
              isError: true,
              content: [{ type: 'text', text: `Error: ${err && err.message ? err.message : String(err)}` }],
            },
          };
        }
      }
      if (method === 'resources/list') {
        return { jsonrpc: '2.0', id, result: { resources: RESOURCES } };
      }
      if (method === 'resources/read') {
        const result = await readResource(params?.uri);
        return { jsonrpc: '2.0', id, result };
      }

      if (isNotification) return null;
      return {
        jsonrpc: '2.0',
        id,
        error: { code: -32601, message: `Method not found: ${method}` },
      };
    } catch (err) {
      if (isNotification) return null;
      return {
        jsonrpc: '2.0',
        id,
        error: { code: -32603, message: err && err.message ? err.message : String(err) },
      };
    }
  }

  return { handleMessage, callTool };
}

export async function startMcpServer() {
  // Redirect console.log/info strictly to stderr so stdout stays pure JSON-RPC.
  const toStderr = (...args) => process.stderr.write(args.map(a => (typeof a === 'string' ? a : JSON.stringify(a))).join(' ') + '\n');
  console.log = toStderr;
  console.info = toStderr;

  const { handleMessage } = createMcpHandler({
    log: (m) => process.stderr.write(`[openpathogen-mcp] ${m}\n`),
  });

  const rl = readline.createInterface({
    input: process.stdin,
    crlfDelay: Infinity,
  });

  const writeResponse = (resp) => {
    if (!resp) return;
    process.stdout.write(JSON.stringify(resp) + '\n');
  };

  let pending = Promise.resolve();
  rl.on('line', (line) => {
    const trimmed = line.trim();
    if (!trimmed) return;
    // Gracefully skip LSP-style Content-Length headers if a legacy client sends them
    if (/^content-length:/i.test(trimmed)) return;
    let parsed;
    try {
      parsed = JSON.parse(trimmed);
    } catch (err) {
      writeResponse({
        jsonrpc: '2.0',
        id: null,
        error: { code: -32700, message: `Parse error: ${err.message}` },
      });
      return;
    }
    pending = pending.then(async () => {
      const resp = await handleMessage(parsed);
      writeResponse(resp);
    }).catch((err) => {
      process.stderr.write(`[openpathogen-mcp] unhandled error: ${err?.stack || err}\n`);
    });
  });

  await new Promise((resolve) => rl.once('close', resolve));
  await pending;
}
