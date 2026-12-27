/* index.js — Public Node.js SDK for OpenPathogen.
 *
 * Exposes zero-install, locally-executing WebAssembly pathogen profiling,
 * Deacon host depletion, CABBAGE empirical AST lookups, read-level evidence
 * auditing, AI Dossier formatting, and the local MCP server.
 */

export {
  profileReads,
  runKmaNode,
  runFastpNode,
  runArgjacentNode,
  lookupCabbagePhenotype,
  inspectGeneEvidenceFromRun,
  generateWebLink,
  normalizeDbList,
} from './pipeline.js';

export {
  depleteHostReadsNode as depleteHostReads,
  DEACON_THRESHOLDS,
} from './deacon.js';

export {
  PKG_VERSION,
  DATA_CDN_BASE,
  KMA_DATABASES,
  ensureNodeBootstrap,
  hasMemory64,
  getCacheDir,
  getDatabaseCatalogStatus,
  prefetchDatabases,
  clearCacheDir,
  fetchAccessionToCache,
} from './runtime.js';

export {
  DOSSIER_SCHEMA_VERSION,
  buildAiDossier,
  formatAiDossierJson,
  formatAiDossierMarkdown,
  summarizeGeneEvidence,
} from '../js/dossier.js';

export { startMcpServer } from './mcp-server.js';
