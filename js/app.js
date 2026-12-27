import { initWasm, setLogCallback, formatBytes, isDatabaseCached, preloadDatabase } from './wasm-runtime.js';
import { loadPhenotypesDB, parseResFile } from './resfinder-db.js';
import { cacheDBFile, getCachedDBFile, getCachedDBKeys, clearDBCache } from './db.js';
import { renderGeneView } from './gene-view.js';
import { fetchAssetWithProgress } from './assets.js';
import { lookupRun } from './fetch-run.js';
import { loadAssociations, resolveSpecies } from './cabbage.js';
import { describeHit, describeFunction, cardAroUrl } from './genes.js';
import { mountReport, DB_NAMES, fmtRel, fmtFpkm, fmtClr } from './report.js';
import { mapstatOf } from './evidence.js';
import { ENGINE, WASM32_INPUT_WARN_BYTES } from './engine.js';
import {
  runComprehensive, setFastpLog, summariseQc, qcVerdict, fmtPct, hostSummary, COMPREHENSIVE_DBS,
} from './comprehensive.js';
import { HOST_INDEX, isHostIndexCached, loadHostIndex } from './host.js';
import { hamronizeResults, toTsv as hamronizedTsv, toJson as hamronizedJson } from './hamronize.js';
import { formatAiDossierMarkdown, formatAiDossierJson } from './dossier.js';
import { classifyResult, partialPhrase } from './hits.js';
import {
  pointfinderSpecies, loadPointFinderManifest, loadCatalogue, pointfinderDatabase, POINTFINDER_COVERS,
  POINTFINDER_SPECIES_NAMES, pointfinderTsv, pointfinderPositionsTsv, POINT_CALL, listedAt,
} from './pointfinder.js';
import {
  lookupGeneContext, runArgjacentForResults, extractTargetGenesFromResults, ARGJACENT_VERSION,
} from './argjacent.js';
import {
  isFlankAnnotCached, preloadFlankAnnotDb, resetFlankAnnotWorker,
} from './flank-annotator.js';
import { sweepStaleTmpRuns, acquireTmpRun, acquireWakeLock } from './opfs-tmp.js';
import { setLogoRunning } from './logo-anim.js';

// This build, for the hAMRonization analysis_software_version: the ?v= of
// app.js in index.html, bumped with every deploy.
const APP_VERSION = (() => {
  const v = new URL(import.meta.url).searchParams.get('v');
  return v ? `v${v}` : 'dev';
})();

const state = {
  readType: 'paired',
  files: { r1: null, r2: null },
  accession: null,    // active public ENA/SRA accession when loaded via fetch or example
  standard: 'clsi',   // CABBAGE breakpoint standard ('clsi' | 'eucast')
  wasmReady: false,
  running: false,
  loadingReads: false, // a public run or the example is downloading
  species: '',        // the species box; filled in for the example and ENA runs
  speciesAuto: false, // true while that text came from run metadata, not the user
  runFastp: false,    // quality control with fastp before alignment (default: off)
  selectedDbs: new Set(['resfinder', 'pointfinder']),
  dbCached: new Set(), // indexes already in the IndexedDB cache
  removeHost: false,   // remove human reads (Deacon) before the databases (default: off)
  hostCached: false,   // the human index is in the IndexedDB cache
  runContext: true,    // reconstruct certified flanking DNA + GFA with ARGjacent (paired-end, default: on)
  flankCached: false,  // the 3-layer flank annotation DB is in the IndexedDB cache
  keepIntermediates: false, // compress & retain fastp/Deacon .fastq.gz for download (off by default for speed)
  nerdMode: false,    // simplified results by default; Nerd mode shows full report details, tables, QC & logs
};

// The results on screen: files for the ZIP, the report (for species
// changes), and the sample name for the printed report's title.
let current = null;
let runCounter = 0;
let activeGeneView = null;
let currentGeneRef = null; // { sec, template } while viewing a gene in-window
let resultsScrollTop = 0;
let activeTmpRun = null;

function releaseActiveTmpRun() {
  const prev = activeTmpRun;
  activeTmpRun = null;
  if (prev) prev.release().catch(() => {});
}

window.addEventListener('pagehide', () => {
  releaseActiveTmpRun();
});

const term = {
  el: null,
  lines: [],
  push(msg, level) {
    if (!this.el) this.el = document.getElementById('terminal');
    const line = document.createElement('div');
    line.className = 'term-line term-' + (level || 'info');
    line.textContent = msg;
    if (this.el) {
      this.el.appendChild(line);
      this.el.scrollTop = this.el.scrollHeight;
    }
    this.lines.push(msg);
    const resLog = document.getElementById('results-log');
    if (resLog) {
      resLog.appendChild(line.cloneNode(true));
      resLog.scrollTop = resLog.scrollHeight;
    }
  },
  clear() {
    if (!this.el) this.el = document.getElementById('terminal');
    if (this.el) this.el.innerHTML = '';
    this.lines = [];
  },
  // Plain-text transcript of everything logged this run — bundled with the
  // downloads so the exact command and outcome are recoverable.
  text() {
    return this.lines.join('\n') + '\n';
  },
};

// Service worker (sw.js): keeps the app and its engines for offline use and,
// on hosts that do not send COOP/COEP themselves, adds those headers. A page
// the worker did not serve is not cross-origin isolated, so it reloads once.
if ('serviceWorker' in navigator && window.isSecureContext) {
  navigator.serviceWorker.register('sw.js').then(async () => {
    await navigator.serviceWorker.ready;
    if (window.crossOriginIsolated) return;
    let reloaded = false;
    try { reloaded = sessionStorage.getItem('op-sw-reloaded') === '1'; sessionStorage.setItem('op-sw-reloaded', '1'); } catch (_) {}
    if (!reloaded) location.reload();
  }).catch(() => { /* no worker: the page still works online where the host sends the headers */ });
}

document.addEventListener('DOMContentLoaded', async () => {
  initHistory();
  setupWizard();
  setupReadTypeToggle();
  setupUploadSlots();
  setupSliders();
  setupRunOptions();
  setupSpecies();
  // Optional-element wiring is null-safe: a stale cached page (or a cached
  // script against new markup) must never abort the rest of the init.
  document.getElementById('btn-run')?.addEventListener('click', doRun);
  document.getElementById('btn-example')?.addEventListener('click', () => loadExample());
  document.getElementById('btn-fetch-run')?.addEventListener('click', doFetchRun);
  document.getElementById('run-accession')?.addEventListener('keydown', (e) => {
    if (e.key === 'Enter') doFetchRun();
  });
  document.getElementById('res-back')?.addEventListener('click', () => goBack());
  document.getElementById('btn-nerd-mode')?.addEventListener('click', () => setNerdMode(!state.nerdMode));
  document.getElementById('btn-print')?.addEventListener('click', () => window.print());
  document.getElementById('btn-copy-ai')?.addEventListener('click', copyAiDossier);
  document.getElementById('btn-dossier-json')?.addEventListener('click', downloadAiDossierJson);
  document.getElementById('btn-zip')?.addEventListener('click', downloadZip);
  document.getElementById('btn-hamr')?.addEventListener('click', downloadHamronized);
  document.getElementById('btn-clear-cache')?.addEventListener('click', clearCachedData);
  document.addEventListener('keydown', (e) => {
    if (e.key === 'Escape' && currentView === 'gene' && !state.running) goBack();
  });
  setupPrint();
  setupLogsToggle();
  syncNerdModeUi();
  applyReadType();
  applyViewState('wizard', 'reads', 'none');

  const logToTerm = (msg, level) => term.push(msg, level);
  setLogCallback(logToTerm);

  // Deep link parameters: ?run=<accession> (or ?accession=...) plus optional
  // ?species=, ?dbs=resfinder,card,vfdb,pointfinder|all, ?qc=1|0, ?host=1|0,
  // ?context=1|0, ?id=90, ?cov=90, ?std=clsi|eucast, ?autorun=1.
  const deepLink = applyUrlParams();
  urlSyncReady = true;
  syncUrl();
  registerAgentHooks();

  try {
    sweepStaleTmpRuns().catch(() => {});
    await Promise.all([initWasm(), loadPhenotypesDB()]);
    state.wasmReady = true;
    updateRunButton();
  } catch (err) {
    term.push('Init failed: ' + err.message, 'error');
  }

  if (deepLink.runAccession) {
    const input = document.getElementById('run-accession');
    if (input) {
      input.value = deepLink.runAccession;
      await doFetchRun({ speciesOverride: deepLink.speciesOverride });
      pendingAutorun = false;
      if (deepLink.autorun && readsReady() && state.wasmReady && !state.running) {
        pushNav('wizard', 'review', 'fwd');
        doRun();
      } else {
        syncUrl();
      }
    }
  }
});

// ── Logs drawer (docked at the bottom of the Analysis-in-progress card; closed by default) ──

function setLogsOpen(open) {
  const card = document.getElementById('terminal-card');
  const toggle = document.getElementById('terminal-toggle');
  const label = document.getElementById('terminal-toggle-label');
  if (!card || !toggle) return;
  card.classList.toggle('collapsed', !open);
  toggle.setAttribute('aria-expanded', String(open));
  if (label) label.textContent = open ? 'Hide logs' : 'Show logs';
  if (open && term.el) term.el.scrollTop = term.el.scrollHeight;
}

function setupLogsToggle() {
  const card = document.getElementById('terminal-card');
  const toggle = document.getElementById('terminal-toggle');
  if (!card || !toggle) return;
  toggle.addEventListener('click', () => setLogsOpen(card.classList.contains('collapsed')));
}

function collapseLogs() {
  setLogsOpen(false);
}

// ── Run options (fastp + database selection + wizard steps) ──
//
// Logical pipeline sequence inside one fixed-height wizard card:
// Reads → fastp (QC) → Human reads (Deacon) → [Intermediate FASTQ] →
// Databases → Species → Cutoffs → [Genomic context (ARGjacent)] → Review & run.
// Pressing top Forward on any step advances with the current/default settings.
// Every step transition pushes a history entry so mobile swipe-back (and
// browser Back) returns cleanly to the previous selection window.

const STEP_LABELS = {
  reads: 'Reads',
  fastp: 'Quality control',
  'fastp-settings': 'fastp parameters',
  host: 'Human reads',
  intermediates: 'Intermediate files',
  databases: 'Databases',
  species: 'Species',
  thresholds: 'Cutoffs',
  context: 'Genomic context',
  review: 'Review & run',
};

let currentView = 'wizard'; // 'wizard' | 'results' | 'gene'
let currentStep = 'reads';
let navSeq = 0;
let navStack = [{ seq: 0, view: 'wizard', step: 'reads', runId: 0, gene: null }];
let navCursor = 0;

function setNerdMode(on) {
  const next = !!on;
  if (state.nerdMode === next) return;
  state.nerdMode = next;
  syncNerdModeUi();
  current?.report?.setNerdMode?.(next);
  activeGeneView?.setNerdMode?.(next);
}

function syncNerdModeUi() {
  const card = document.getElementById('results-card');
  const btn = document.getElementById('btn-nerd-mode');
  const stateEl = document.getElementById('nerd-state');
  if (card) card.classList.toggle('is-nerd', state.nerdMode);
  if (btn) {
    btn.classList.toggle('is-on', state.nerdMode);
    btn.setAttribute('aria-checked', String(state.nerdMode));
  }
  if (stateEl) stateEl.textContent = state.nerdMode ? 'On' : 'Off';
}

function needsIntermediatesStep() {
  return (state.runFastp && state.readType !== 'nanopore') || state.removeHost;
}

function activeSteps() {
  const steps = ['reads', 'fastp', 'host'];
  if (needsIntermediatesStep()) steps.push('intermediates');
  steps.push('databases', 'species', 'thresholds');
  if (state.readType === 'paired') steps.push('context');
  steps.push('review');
  return steps;
}

function nextStepFrom(step) {
  if (step === 'fastp-settings') return 'host';
  const list = activeSteps();
  const idx = list.indexOf(step);
  return (idx >= 0 && idx < list.length - 1) ? list[idx + 1] : null;
}

function prevStepFrom(step) {
  if (step === 'fastp-settings') return 'fastp';
  const list = activeSteps();
  const idx = list.indexOf(step);
  return idx > 0 ? list[idx - 1] : null;
}

function canAdvanceFrom(step) {
  if (state.running || state.loadingReads) return false;
  if (step === 'reads') return readsReady();
  if (step === 'databases') return state.selectedDbs.size > 0;
  if (step === 'review') return false;
  return true;
}

function clampValidStep(step) {
  if (!readsReady() || state.loadingReads) return 'reads';
  if (step === 'fastp-settings') return state.readType === 'nanopore' ? 'fastp' : 'fastp-settings';
  const steps = activeSteps();
  if (steps.includes(step)) return step;
  if (step === 'intermediates') return 'host';
  if (step === 'context') return 'thresholds';
  return 'reads';
}

function initHistory() {
  navSeq = 0;
  navStack = [{ seq: 0, view: 'wizard', step: 'reads', runId: 0, gene: null }];
  navCursor = 0;
  try {
    history.replaceState({ op: true, seq: 0, view: 'wizard', step: 'reads', runId: 0, gene: null }, '');
  } catch (_) {}

  window.addEventListener('popstate', (e) => {
    const st = e.state;
    if (state.running) {
      applyViewState('wizard', 'review', 'none');
      return;
    }
    let targetView = 'wizard';
    let targetStep = 'reads';
    let targetGene = null;
    let dir = 'back';

    if (st && st.op) {
      const idx = navStack.findIndex(entry => entry.seq === st.seq);
      if (idx >= 0) {
        dir = idx < navCursor ? 'back' : idx > navCursor ? 'fwd' : 'none';
        navCursor = idx;
      }
      targetView = st.view || 'wizard';
      targetStep = st.step || 'reads';
      targetGene = st.gene || null;
    } else {
      navCursor = 0;
    }

    if ((targetView === 'results' || targetView === 'gene') && !current) {
      targetView = 'wizard';
      targetStep = readsReady() ? 'review' : 'reads';
      targetGene = null;
    }
    if (targetView === 'gene') {
      const validRun = st?.runId === current?.runId;
      const validSec = targetGene && current?.results?.[targetGene.sec];
      if (!validRun || !validSec) {
        targetView = 'results';
        targetGene = null;
      }
    }
    if (targetView === 'wizard') {
      const clamped = clampValidStep(targetStep);
      if (clamped !== targetStep) {
        targetStep = clamped;
        try {
          history.replaceState({ op: true, seq: st?.seq ?? 0, view: 'wizard', step: targetStep, runId: 0, gene: null }, '');
        } catch (_) {}
      }
    }
    applyViewState(targetView, targetStep, dir, targetGene);
  });
}

function pushNav(view, step, dir = 'fwd', gene = null) {
  const sameGene = view === 'gene' && currentView === 'gene'
    && currentGeneRef?.sec === gene?.sec && currentGeneRef?.template === gene?.template;
  if (sameGene || (view === currentView && (view === 'results' || (view === 'wizard' && step === currentStep)))) {
    applyViewState(view, step, 'none', gene);
    return;
  }
  const seq = ++navSeq;
  const runId = (view === 'results' || view === 'gene') ? (current?.runId || 0) : 0;
  navStack = navStack.slice(0, navCursor + 1);
  navStack.push({ seq, view, step, runId, gene });
  navCursor = navStack.length - 1;
  try {
    history.pushState({ op: true, seq, view, step, runId, gene }, '', buildSharePath({ view }));
  } catch (_) {}
  applyViewState(view, step, dir, gene);
}

function openGeneRoute(sec, template) {
  if (!current || !current.results?.[sec] || !template) return;
  pushNav('gene', 'review', 'fwd', { sec, template });
}

function goBack() {
  if (state.running || state.loadingReads) return;
  if (navCursor > 0) {
    history.back();
    return;
  }
  if (currentView === 'gene') {
    applyViewState('results', 'review', 'back');
    return;
  }
  if (currentView === 'results') {
    applyViewState('wizard', readsReady() ? 'review' : 'reads', 'back');
    return;
  }
  const prev = prevStepFrom(currentStep);
  if (prev) applyViewState('wizard', prev, 'back');
}

function goForward() {
  if (state.running || state.loadingReads || currentView !== 'wizard') return;
  if (!canAdvanceFrom(currentStep)) return;
  if (currentStep === 'fastp-settings') {
    state.runFastp = true;
    renderChoiceSteps();
  }
  if (currentStep === 'host' && state.removeHost) downloadHostIndex();
  if (currentStep === 'context' && state.runContext && state.readType === 'paired') downloadFlankAnnot();
  const next = nextStepFrom(currentStep);
  if (next) pushNav('wizard', next, 'fwd');
}

function animateResultsView(el, dir) {
  if (!el || dir === 'none') return;
  el.classList.remove('wiz-in-fwd', 'wiz-in-back');
  void el.offsetWidth;
  el.classList.add(dir === 'back' ? 'wiz-in-back' : 'wiz-in-fwd');
}

function mountGeneDetail(sec, template) {
  const detailEl = document.getElementById('gene-detail');
  if (!detailEl || !current) return false;
  const r = current.results?.[sec];
  if (!r) return false;
  activeGeneView?.destroy();
  activeGeneView = null;
  detailEl.innerHTML = '';

  const extras = current.report?.getGeneInfo?.(sec, template) || null;
  let row = null;
  let gene = null;
  let point = null;
  let ctx = null;
  if (r.database === 'pointfinder') {
    row = r.resTable ? parseResFile(r.resTable).rows.find(x => String(x.Template).trim() === template) : null;
    point = pointGene(r.pointfinder, template);
  } else {
    gene = geneOf(r, current.thresholds, template);
    row = gene?.row || (r.resTable ? parseResFile(r.resTable).rows.find(x => x.Template === template) : null);
    ctx = row ? lookupGeneContext(current.context, r.database, row.Template) : null;
  }
  if (!row) return false;

  activeGeneView = renderGeneView(detailEl, {
    row, result: r, gene, point, context: ctx, extras,
    nerdMode: state.nerdMode,
    onRequestNerdTab: (tab) => {
      if (!state.nerdMode) setNerdMode(true);
      activeGeneView?.activateTab?.(tab);
    },
  });
  const titleEl = document.getElementById('res-title');
  if (titleEl) titleEl.textContent = extras?.displayName || row.Template;
  return true;
}

function applyViewState(view, step, dir = 'none', gene = null) {
  const prevView = currentView;
  const ws = document.getElementById('workspace');
  const overviewEl = document.getElementById('results');
  const detailEl = document.getElementById('gene-detail');
  const footEl = document.getElementById('res-foot');
  const backLabelEl = document.getElementById('res-back-label');
  const titleEl = document.getElementById('res-title');

  if (prevView === 'results' && view === 'gene' && overviewEl) {
    resultsScrollTop = overviewEl.scrollTop;
  }

  currentView = view;

  if (view === 'gene' && gene) {
    currentGeneRef = gene;
    ws?.classList.add('show-results');
    if (overviewEl) overviewEl.hidden = true;
    if (detailEl) detailEl.hidden = false;
    if (footEl) footEl.hidden = true;
    if (backLabelEl) backLabelEl.textContent = 'Results';
    const mounted = mountGeneDetail(gene.sec, gene.template);
    if (!mounted) {
      applyViewState('results', 'review', 'none');
      return;
    }
    animateResultsView(detailEl, dir);
    window.scrollTo(0, 0);
    syncUrl();
    return;
  }

  activeGeneView?.destroy();
  activeGeneView = null;
  currentGeneRef = null;
  if (detailEl) {
    detailEl.hidden = true;
    detailEl.innerHTML = '';
  }

  if (view === 'results') {
    ws?.classList.add('show-results');
    if (overviewEl) overviewEl.hidden = false;
    if (footEl) footEl.hidden = false;
    if (backLabelEl) backLabelEl.textContent = 'Inputs';
    if (titleEl) titleEl.textContent = current?.sampleName || 'Results';
    if (prevView === 'gene') animateResultsView(overviewEl, dir);
    if (overviewEl) overviewEl.scrollTop = prevView === 'gene' ? resultsScrollTop : 0;
    window.scrollTo(0, 0);
    syncUrl();
    return;
  }

  ws?.classList.remove('show-results');
  const prevStep = currentStep;
  currentStep = step;

  document.querySelectorAll('.wiz-step').forEach((el) => {
    const active = el.dataset.step === step;
    el.hidden = !active;
    el.classList.remove('wiz-in-fwd', 'wiz-in-back');
    if (active && dir !== 'none' && prevStep !== step) {
      void el.offsetWidth;
      el.classList.add(dir === 'back' ? 'wiz-in-back' : 'wiz-in-fwd');
    }
  });

  const main = document.querySelector(`.wiz-step[data-step="${step}"] .wiz-step-main`);
  if (main) main.scrollTop = 0;

  if (step === 'fastp-settings') refreshFastpPanel();
  if (step === 'species') renderSpeciesUi();
  if (step === 'review') {
    renderReviewSummary();
    updateRunButton();
  }
  renderChoiceSteps();
  renderWizardBar();
  syncUrl();
}

function renderWizardBar() {
  const nameEl = document.getElementById('wiz-step-name');
  const prevBtn = document.getElementById('wiz-prev');
  const nextBtn = document.getElementById('wiz-next');

  if (nameEl) nameEl.textContent = state.running ? 'Analysis in progress' : (STEP_LABELS[currentStep] || '');

  if (prevBtn) {
    prevBtn.disabled = state.running || state.loadingReads || (currentStep === 'reads' && navCursor === 0);
  }
  if (nextBtn) {
    nextBtn.disabled = !canAdvanceFrom(currentStep);
  }
}

function setupWizard() {
  document.getElementById('wiz-prev')?.addEventListener('click', () => goBack());
  document.getElementById('wiz-next')?.addEventListener('click', () => goForward());
  document.getElementById('btn-reads-continue')?.addEventListener('click', () => goForward());
  document.getElementById('btn-db-continue')?.addEventListener('click', () => goForward());
  document.getElementById('btn-species-continue')?.addEventListener('click', () => goForward());
  document.getElementById('btn-species-skip')?.addEventListener('click', () => {
    setSpecies('', false);
    goForward();
  });
  document.getElementById('btn-thresh-continue')?.addEventListener('click', () => goForward());
  document.getElementById('btn-thresh-reset')?.addEventListener('click', () => {
    const id = document.getElementById('slider-id');
    const cov = document.getElementById('slider-cov');
    if (id) { id.value = '90'; document.getElementById('slider-id-val').textContent = '90'; }
    if (cov) { cov.value = '90'; document.getElementById('slider-cov-val').textContent = '90'; }
    updateThreshResetBtn();
    syncUrl();
  });
  document.getElementById('btn-fastp-custom')?.addEventListener('click', () => {
    if (state.running || state.readType === 'nanopore') return;
    state.runFastp = true;
    renderChoiceSteps();
    syncUrl();
    pushNav('wizard', 'fastp-settings', 'fwd');
  });
  document.getElementById('btn-fastp-done')?.addEventListener('click', () => {
    state.runFastp = true;
    renderChoiceSteps();
    syncUrl();
    goForward();
  });
  document.getElementById('btn-fastp-reset')?.addEventListener('click', () => {
    resetFastpDefaults();
    refreshFastpPanel();
    renderChoiceSteps();
  });
  document.querySelectorAll('[data-step-choice]').forEach((btn) => {
    btn.addEventListener('click', () => {
      if (state.running) return;
      const step = btn.dataset.stepChoice;
      const yes = btn.dataset.val === 'yes';
      if (step === 'fastp') {
        state.runFastp = yes;
      } else if (step === 'host') {
        state.removeHost = yes;
        if (yes) downloadHostIndex();
        renderHostUi();
      } else if (step === 'intermediates') {
        state.keepIntermediates = yes;
      } else if (step === 'context') {
        state.runContext = yes;
        if (yes && state.readType === 'paired') downloadFlankAnnot();
        renderContextUi();
      }
      renderChoiceSteps();
      syncUrl();
      const next = nextStepFrom(step);
      if (next) pushNav('wizard', next, 'fwd');
    });
  });
  document.getElementById('review-list')?.addEventListener('click', (e) => {
    if (state.running) return;
    const row = e.target.closest('[data-jump]');
    if (row) pushNav('wizard', row.dataset.jump, 'back');
  });
}

function renderChoiceSteps() {
  const nanopore = state.readType === 'nanopore';
  const setChoice = (step, isYes) => {
    document.querySelectorAll(`[data-step-choice="${step}"]`).forEach((btn) => {
      const on = (btn.dataset.val === 'yes') === isYes;
      btn.classList.toggle('is-selected', on);
      btn.setAttribute('aria-pressed', String(on));
    });
  };
  setChoice('fastp', state.runFastp);
  setChoice('host', state.removeHost);
  setChoice('intermediates', state.keepIntermediates);
  setChoice('context', state.runContext);

  const fpDesc = document.getElementById('fastp-step-desc');
  if (fpDesc) {
    fpDesc.textContent = nanopore
      ? 'Nanopore mode: fastp reports read quality statistics only. No reads are trimmed or dropped.'
      : 'Trims adapters and drops low-quality reads before alignment.';
  }
  const fpYesDesc = document.getElementById('fastp-yes-desc');
  if (fpYesDesc) {
    fpYesDesc.textContent = nanopore ? 'Generate quality report only' : 'Trim adapters and filter reads';
  }
  const fpCustomRow = document.getElementById('fastp-custom-row');
  if (fpCustomRow) fpCustomRow.hidden = nanopore;
  const fpCustomTag = document.getElementById('fastp-custom-tag');
  if (fpCustomTag) fpCustomTag.hidden = !isFastpCustomized();
}

function renderReviewSummary() {
  const list = document.getElementById('review-list');
  if (!list) return;
  const paired = state.readType === 'paired';
  const nanopore = state.readType === 'nanopore';
  const typeLabel = paired ? 'paired' : nanopore ? 'Nanopore' : 'single-end';
  const fileNames = [state.files.r1, paired ? state.files.r2 : null].filter(Boolean);
  const sample = fileNames.length ? sampleNameOf(fileNames.map(f => f.name)) : 'None';
  const readsVal = fileNames.length
    ? `${sample} (${typeLabel}, ${formatBytes(inputBytes())})`
    : 'No reads selected';

  const fastpVal = !state.runFastp ? 'Off'
    : nanopore ? 'fastp (stats only)'
      : isFastpCustomized() ? 'fastp (custom parameters)' : 'fastp (defaults)';

  let hostVal = 'Keep all reads';
  if (state.removeHost) {
    hostVal = hostDownload ? `Remove with Deacon (${dlStatus(hostDownload)})` : 'Remove with Deacon';
  }

  const dbLabels = { resfinder: 'ResFinder', card_homolog: 'CARD', vfdb_core: 'VFDB', pointfinder: 'PointFinder' };
  const chosenDbs = selectedDbs();
  const pfFolder = pointfinderSpecies(state.species);
  const dbParts = chosenDbs.map((k) => {
    if (k === 'pointfinder' && !pfFolder) return 'PointFinder (needs species)';
    const dl = DB_DOWNLOADS.get(k === 'pointfinder' ? pointKey() : k);
    return dl ? `${dbLabels[k]} (${dlStatus(dl)})` : dbLabels[k];
  });
  const dbVal = dbParts.length ? dbParts.join(', ') : 'None selected';
  const dbWarn = !chosenDbs.some(k => k !== 'pointfinder') && !(state.selectedDbs.has('pointfinder') && pfFolder);

  const speciesVal = state.species || 'Not specified';
  const idVal = document.getElementById('slider-id')?.value ?? '90';
  const covVal = document.getElementById('slider-cov')?.value ?? '90';
  const threshVal = `${idVal}% id · ${covVal}% cov`;

  const rows = [
    { step: 'reads', label: 'Reads', value: readsVal },
    { step: 'fastp', label: 'Quality control', value: fastpVal },
    { step: 'host', label: 'Human reads', value: hostVal },
  ];
  if (needsIntermediatesStep()) {
    rows.push({
      step: 'intermediates',
      label: 'Intermediates',
      value: state.keepIntermediates ? 'Save .fastq.gz for download' : 'Discard after alignment',
    });
  }
  rows.push(
    { step: 'databases', label: 'Databases', value: dbVal, warn: dbWarn },
    { step: 'species', label: 'Species', value: speciesVal },
    { step: 'thresholds', label: 'Cutoffs', value: threshVal },
  );
  if (paired) {
    const ctxVal = !state.runContext ? 'Off'
      : flankDownload ? `ARGjacent + annotator (${dlStatus(flankDownload)})` : 'ARGjacent + 3-layer annotator';
    rows.push({ step: 'context', label: 'Genomic context', value: ctxVal });
  }

  list.innerHTML = rows.map(r => (
    `<button class="review-row" type="button" data-jump="${r.step}">`
    + `<span class="review-k">${esc(r.label)}</span>`
    + `<span class="review-v${r.warn ? ' is-warn' : ''}" title="${esc(r.value)}">${esc(r.value)}</span>`
    + `<span class="review-edit">Edit</span>`
    + `</button>`
  )).join('');
}

function selectedDbs() {
  return COMPREHENSIVE_DBS.filter(d => state.selectedDbs.has(d.key)).map(d => d.key);
}

function setupRunOptions() {
  // Sub-toggles gate their own fields: unchecking "Adapter trimming" greys
  // out the sequence inputs, etc.
  for (const id of ['fp-trim', 'fp-quality', 'fp-length']) {
    document.getElementById(id)?.addEventListener('change', () => {
      refreshFastpPanel();
      renderChoiceSteps();
    });
  }
  for (const id of ['fp-adapter-r1', 'fp-adapter-r2', 'fp-phred', 'fp-unqual-pct', 'fp-nlimit', 'fp-minlen', 'fp-maxlen', 'fp-polyg', 'fp-correction']) {
    document.getElementById(id)?.addEventListener('change', renderChoiceSteps);
  }
  setupDbSelect();
  setupHostOption();
  setupContextOption();
  refreshFastpPanel();
  renderChoiceSteps();
}

const FLANK_ANNOT_SIZE = '12.5 MB';
let flankDownload = null; // { pct, promise } while flank_annot databases download

function setupContextOption() {
  renderContextUi();
}

function downloadFlankAnnot() {
  if (flankDownload || state.flankCached) return;
  const gen = cacheGen;
  const entry = { pct: null, promise: null };
  flankDownload = entry;
  term.push(`Downloading flank annotation databases (${FLANK_ANNOT_SIZE}: MGEs, replicons, mobileOG & Swiss-Prot)…`, 'info');
  entry.promise = preloadFlankAnnotDb((got, total) => {
    entry.pct = total ? Math.min(100, Math.round(100 * got / total)) : null;
    renderContextUi();
  })
    .then(async () => {
      if (gen === cacheGen) state.flankCached = await isFlankAnnotCached().catch(() => false);
      term.push('Flank annotation databases cached.', 'ok');
    })
    .catch((err) => {
      term.push(`Could not preload flank annotation databases: ${err.message}`, 'warn');
    })
    .finally(() => {
      flankDownload = null;
      renderContextUi();
    });
  renderContextUi();
}

function renderContextUi() {
  const sizeEl = document.getElementById('context-size');
  const dlWrap = document.getElementById('context-dl');
  const bar = document.getElementById('context-dl-bar');
  const dlText = document.getElementById('context-dl-text');
  if (flankDownload) {
    if (sizeEl) sizeEl.textContent = dlStatus(flankDownload);
    if (dlWrap) dlWrap.hidden = false;
    if (bar) bar.style.width = (flankDownload.pct || 3) + '%';
    if (dlText) dlText.textContent = `Downloading flank annotation DB (${dlStatus(flankDownload)})…`;
  } else {
    if (sizeEl) sizeEl.textContent = FLANK_ANNOT_SIZE + (state.flankCached ? ' · cached' : '');
    if (dlWrap) dlWrap.hidden = true;
    if (bar) bar.style.width = '0';
  }
  if (currentStep === 'review') renderReviewSummary();
}

// ── fastp settings panel ──

function isFastpCustomized() {
  const el = (id) => document.getElementById(id);
  if (!el('fp-trim')) return false;
  return !el('fp-trim').checked
    || !!el('fp-adapter-r1').value.trim()
    || !!el('fp-adapter-r2').value.trim()
    || !el('fp-quality').checked
    || String(el('fp-phred').value) !== '15'
    || String(el('fp-unqual-pct').value) !== '40'
    || String(el('fp-nlimit').value) !== '5'
    || !el('fp-length').checked
    || String(el('fp-minlen').value) !== '15'
    || String(el('fp-maxlen').value) !== '0'
    || el('fp-polyg').value !== 'auto'
    || el('fp-correction').checked;
}

function resetFastpDefaults() {
  const el = (id) => document.getElementById(id);
  if (!el('fp-trim')) return;
  el('fp-trim').checked = true;
  el('fp-adapter-r1').value = '';
  el('fp-adapter-r2').value = '';
  el('fp-quality').checked = true;
  el('fp-phred').value = '15';
  el('fp-unqual-pct').value = '40';
  el('fp-nlimit').value = '5';
  el('fp-length').checked = true;
  el('fp-minlen').value = '15';
  el('fp-maxlen').value = '0';
  el('fp-polyg').value = 'auto';
  el('fp-correction').checked = false;
}

function refreshFastpPanel() {
  if (!document.getElementById('fastp-panel')) return;
  const paired = state.readType === 'paired';
  const gate = (fieldsId, enabled) => {
    document.getElementById(fieldsId)?.querySelectorAll('input,select')
      .forEach(el => { el.disabled = !enabled; });
  };
  gate('fp-adapter-fields', document.getElementById('fp-trim').checked);
  gate('fp-quality-fields', document.getElementById('fp-quality').checked);
  gate('fp-length-fields', document.getElementById('fp-length').checked);
  const r2Field = document.getElementById('fp-field-adapter-r2');
  if (r2Field) r2Field.style.display = paired ? '' : 'none';
  const corrField = document.getElementById('fp-correction-field');
  if (corrField) corrField.style.display = paired ? '' : 'none';
}

// Read the panel into the options object the fastp worker understands.
// Mirrors the defaults documented in index.html; invalid entries get a
// warning and fall back (the worker re-validates defensively).
const IUPAC_ADAPTER_RE = /^[ACGTURYSWKMBDHVN]{5,100}$/;

function collectFastpOptions() {
  const el = (id) => document.getElementById(id);
  const opts = {
    adapterTrim: el('fp-trim').checked,
    qualityFilter: el('fp-quality').checked,
    lengthFilter: el('fp-length').checked,
    polyG: el('fp-polyg').value || 'auto',
    correction: el('fp-correction').checked,
  };
  if (opts.adapterTrim) {
    const seqs = [['fp-adapter-r1', 'adapterR1', 'adapter R1'],
                  ['fp-adapter-r2', 'adapterR2', 'adapter R2']];
    for (const [id, key, label] of seqs) {
      const input = el(id);
      if (input.disabled || !input.value.trim()) continue;
      const seq = input.value.replace(/\s+/g, '').toUpperCase();
      if (IUPAC_ADAPTER_RE.test(seq)) opts[key] = seq;
      else term.push(`Ignoring ${label}: expected 5–100 IUPAC bases (A C G T U R Y S W K M B D H V N); using auto-detection.`, 'warn');
    }
  }
  if (opts.qualityFilter) {
    opts.qualifiedPhred = parseInt(el('fp-phred').value, 10);
    opts.unqualifiedPercent = parseInt(el('fp-unqual-pct').value, 10);
    opts.nBaseLimit = parseInt(el('fp-nlimit').value, 10);
  }
  if (opts.lengthFilter) {
    opts.minLength = parseInt(el('fp-minlen').value, 10);
    opts.maxLength = parseInt(el('fp-maxlen').value, 10);
  }
  return opts;
}

// ── Reads step readiness ──

const SETTINGS_NEED_PAIR = 'Add the other file of the pair, or change the read type.';

function readsReady() {
  return !!state.files.r1 && (state.readType !== 'paired' || !!state.files.r2);
}

function renderSteps() {
  const any = !!(state.files.r1 || (state.readType === 'paired' && state.files.r2));
  const ready = readsReady() && !state.loadingReads;
  const show = (id, on) => { const el = document.getElementById(id); if (el) el.hidden = !on; };
  show('read-type-row', any && !state.loadingReads);
  // The fetch row stays while a download runs: its buttons show the progress.
  show('fetch-row', !any || state.loadingReads);
  show('reads-foot', any && !state.loadingReads);
  const footNote = document.getElementById('reads-foot-note');
  if (footNote) footNote.textContent = (any && !ready && !state.loadingReads) ? SETTINGS_NEED_PAIR : '';
  const contBtn = document.getElementById('btn-reads-continue');
  if (contBtn) contBtn.disabled = !ready;
  if (ready && state.readType === 'paired' && state.runContext) downloadFlankAnnot();
  if (!ready && currentView === 'wizard' && currentStep !== 'reads') {
    applyViewState('wizard', 'reads', 'back');
  } else {
    renderWizardBar();
  }
}

// ── Read type ──
//
// Set automatically from the files (two files: paired; one file: single-end
// or Nanopore by its read lengths) or from ENA metadata; the toggle is there
// to correct it. The note under the toggle says where the setting came from.

const READ_TYPE_HINT = 'Set from your files. Change it if needed.';

function setupReadTypeToggle() {
  document.querySelectorAll('#read-type .seg-btn').forEach(btn => {
    btn.addEventListener('click', () => setReadType(btn.dataset.type, READ_TYPE_HINT));
  });
}

function applyReadType() {
  if (state.readType !== 'paired') state.files.r2 = null;
  document.querySelectorAll('#read-type .seg-btn').forEach(b => {
    const on = b.dataset.type === state.readType;
    b.classList.toggle('active', on);
    b.setAttribute('aria-pressed', String(on));
  });
  renderFiles();
  refreshFastpPanel();
  renderChoiceSteps();
  renderContextUi();
  updateRunButton();
}

function setReadType(type, note) {
  state.readType = type;
  const el = document.getElementById('read-type-note');
  if (el && note) el.textContent = note;
  applyReadType();
}

// ── Uploads: file dialog, drag and drop, pairing ──
//
// One picker for everything: select or drop one file or a pair. Buttons
// marked data-pick="r2" fill that slot only (the "Add R2 file" row).

let pickSlot = null;

function setupUploadSlots() {
  const input = document.getElementById('file-input');
  if (!input) return;
  document.querySelectorAll('[data-pick]').forEach(btn => {
    btn.addEventListener('click', () => {
      pickSlot = btn.dataset.pick || null;
      input.click();
    });
  });
  input.addEventListener('change', () => {
    if (input.files.length) assignFiles([...input.files], pickSlot);
    input.value = '';
  });
  document.querySelectorAll('[data-clear]').forEach(btn => {
    btn.addEventListener('click', () => {
      if (state.running || state.loadingReads) return;
      state.files[btn.dataset.clear] = null;
      if (!state.files.r1 && !state.files.r2) {
        releaseActiveTmpRun();
        forgetRunRecord();
      }
      showUploadNote('');
      setReadType(state.readType, READ_TYPE_HINT);
    });
  });
  document.getElementById('btn-clear-reads')?.addEventListener('click', () => {
    if (state.running || state.loadingReads) return;
    clearReads();
  });
  document.getElementById('btn-swap')?.addEventListener('click', () => {
    if (state.running || state.loadingReads) return;
    const { r1, r2 } = state.files;
    state.files.r1 = r2;
    state.files.r2 = r1;
    renderFiles();
  });
  setupDropZone();
}

// Files can be dropped anywhere on the input page (a drop elsewhere would
// make the browser open the file and leave the app). A drop on the R2 row
// goes to that slot; otherwise names decide.
function setupDropZone() {
  const grid = document.getElementById('upload-grid');
  if (!grid) return;
  let depth = 0;
  const hasFiles = (e) => [...(e.dataTransfer?.types || [])].includes('Files');
  const onForm = () => !state.running && !document.getElementById('workspace').classList.contains('show-results');
  window.addEventListener('dragenter', (e) => {
    if (!hasFiles(e)) return;
    depth++;
    if (onForm()) grid.classList.add('dragging');
  });
  window.addEventListener('dragleave', (e) => {
    if (!hasFiles(e)) return;
    depth = Math.max(0, depth - 1);
    if (!depth) grid.classList.remove('dragging');
  });
  window.addEventListener('dragover', (e) => {
    if (!hasFiles(e)) return;
    e.preventDefault();
    e.dataTransfer.dropEffect = onForm() ? 'copy' : 'none';
  });
  window.addEventListener('drop', (e) => {
    if (!hasFiles(e)) return;
    e.preventDefault();
    depth = 0;
    grid.classList.remove('dragging');
    if (!onForm()) return;
    const slot = e.target.closest?.('[data-slot]')?.dataset.slot;
    assignFiles([...e.dataTransfer.files], slot);
  });
}

// Read number from a FASTQ name: SRR1_1.fastq.gz, s_S1_L001_R2_001.fastq.gz,
// x.R1.fq → 1 or 2; 0 when the name does not say.
function readNumber(name) {
  const m = String(name).match(/[_.\-\s]R?([12])(?:_\d{3})?\.(?:fastq|fq)(?:\.gz)?$/i);
  return m ? Number(m[1]) : 0;
}

const NON_FASTQ_GZ = /\.(tar|vcf|gff3?|gtf|bed|sam|bam|cram|fa|fna|fasta|faa|txt|csv|tsv|json|xml|log|sql|zip|bz2|xz)\.gz$/i;
const FASTQ_NAME = /\.(fastq|fq)(\.gz)?$|\.gz$/i;
const isFastqFile = (name) => FASTQ_NAME.test(name) && !NON_FASTQ_GZ.test(name);

// Put chosen or dropped files into the slots. Two files make a pair (the
// read type switches to paired). A single file named as one half of a pair
// joins or starts a pair, except when dropped on an empty form and its reads
// turn out to be long (>400 bp, i.e. Nanopore runs named *_1.fastq.gz); any
// other single file is single-end or Nanopore, decided by its read lengths.
function assignFiles(list, slotHint) {
  if (state.running) return;
  if (state.loadingReads) { showUploadNote('Reads are still downloading. Add your files once that is done.'); return; }
  const files = list.filter(f => isFastqFile(f.name));
  const notes = [];
  if (files.length < list.length) notes.push(`Skipped ${list.length - files.length} file${list.length - files.length === 1 ? '' : 's'} that ${list.length - files.length === 1 ? 'is' : 'are'} not FASTQ (.fastq, .fq or .gz).`);
  if (!files.length) { showUploadNote(notes.join(' ')); return; }
  if (files.length >= 2) {
    let [a, b] = files;
    const na = readNumber(a.name), nb = readNumber(b.name);
    if (na === 2 || nb === 1) [a, b] = [b, a];
    else if (!na && !nb && a.name.localeCompare(b.name) > 0) [a, b] = [b, a];
    if (files.length > 2) notes.push(`Only two files can be used: ${a.name} and ${b.name}.`);
    state.files.r1 = a;
    state.files.r2 = b;
    setReadType('paired', (na || nb)
      ? 'Paired-end: R1 and R2 were matched by file name.'
      : 'Paired-end: two files. Check that R1 and R2 are the right way round.');
  } else {
    const f = files[0];
    const n = readNumber(f.name);
    const emptyForm = !slotHint && !state.files.r1 && !state.files.r2;
    const pairing = state.readType === 'paired' && (slotHint || n || (state.files.r1 && !state.files.r2));
    if (pairing) {
      const slot = slotHint || (n === 2 ? 'r2' : n === 1 ? 'r1' : (state.files.r1 && !state.files.r2 ? 'r2' : 'r1'));
      state.files[slot] = f;
      renderFiles();
      // ENA serves some Nanopore runs as a single *_1.fastq.gz file; if this
      // was dropped alone on an empty form, check read lengths so long reads
      // switch straight to Nanopore instead of stalling for a missing R2.
      if (emptyForm) detectLongReads(f, { onlyIfLong: true, slot });
    } else {
      state.files.r1 = f;
      state.files.r2 = null;
      setReadType(state.readType === 'nanopore' ? 'nanopore' : 'single', 'Checking read lengths…');
      detectLongReads(f);
    }
  }
  showUploadNote(notes.join(' '));
  // The user's own files: forget the species and metadata of a previous
  // example or ENA fetch so the report does not inherit them.
  forgetRunRecord();
  updateRunButton();
}

// The species and the run line that came with an example or an ENA fetch.
function forgetRunRecord() {
  state.accession = null;
  forgetAutoSpecies();
  const meta = document.getElementById('run-meta');
  if (meta) { meta.hidden = true; meta.textContent = ''; }
  syncUrl();
}

// Back to step 1: no files, and nothing left over from a fetched run.
function clearReads() {
  releaseActiveTmpRun();
  state.files.r1 = null;
  state.files.r2 = null;
  forgetRunRecord();
  showUploadNote('');
  setReadType(state.readType, READ_TYPE_HINT);
}

// Single-end Illumina or Nanopore? Illumina reads are at most 300 bp, so
// the median length of the first reads decides. Only the start of the file
// is read (and decompressed); the user can still change the type.
async function detectLongReads(file, { onlyIfLong = false, slot = 'r1' } = {}) {
  let median = 0;
  try {
    median = await sniffMedianReadLength(file);
  } catch (_) { /* unreadable start: leave the type as it is */ }
  if (onlyIfLong) {
    // Only override if the user hasn't added the second mate or replaced the file.
    const other = slot === 'r1' ? 'r2' : 'r1';
    if (state.files[slot] !== file || state.files[other] || state.readType !== 'paired') return;
    if (median > 400) {
      const len = median >= 1000 ? (median / 1000).toFixed(1) + ' kb' : median + ' bp';
      state.files.r1 = file;
      state.files.r2 = null;
      setReadType('nanopore', `Nanopore: the reads are long (median ${len}).`);
    }
    return;
  }
  if (state.files.r1 !== file || state.readType === 'paired') return; // replaced meanwhile
  if (!median) {
    setReadType(state.readType, READ_TYPE_HINT);
    return;
  }
  const len = median >= 1000 ? (median / 1000).toFixed(1) + ' kb' : median + ' bp';
  if (median > 400) setReadType('nanopore', `Nanopore: the reads are long (median ${len}).`);
  else setReadType('single', `Single-end: short reads (median ${len}).`);
}

async function sniffMedianReadLength(file) {
  let bytes = new Uint8Array(await file.slice(0, 1 << 20).arrayBuffer());
  if (bytes[0] === 0x1f && bytes[1] === 0x8b) {
    const parts = [];
    let size = 0;
    const gz = new window.fflate.Gunzip((chunk) => { parts.push(chunk); size += chunk.length; });
    try { gz.push(bytes, false); } catch (_) { /* a truncated block ends the sample early */ }
    bytes = new Uint8Array(size);
    let at = 0;
    for (const p of parts) { bytes.set(p, at); at += p.length; }
  }
  const lines = new TextDecoder().decode(bytes).split('\n');
  const partial = lines.pop(); // the last line is probably cut off
  const lens = [];
  for (let i = 1; i < lines.length && lens.length < 500; i += 4) {
    if (lines[i - 1].startsWith('@')) lens.push(lines[i].trim().length);
  }
  // One Nanopore read can be longer than the whole sample.
  if (!lens.length) return lines.length === 1 && lines[0].startsWith('@') ? partial.length : 0;
  lens.sort((a, b) => a - b);
  return lens[lens.length >> 1];
}

// Draw the drop zone: the prompt when empty, otherwise one row per file
// (plus a row asking for R2 while a pair is incomplete).
function renderFiles() {
  const { r1, r2 } = state.files;
  const paired = state.readType === 'paired';
  const any = !!(r1 || (paired && r2));
  const set = (sel, fn) => { const el = document.querySelector(sel); if (el) fn(el); };
  set('#dz-empty', el => { el.hidden = any; });
  set('#file-list', el => { el.hidden = !any; });
  set('#file-actions', el => { el.hidden = !any; });
  set('#btn-swap', el => { el.hidden = !(paired && r1 && r2); });
  set('#upload-grid', el => el.classList.toggle('has-files', any));
  for (const slot of ['r1', 'r2']) {
    const file = state.files[slot];
    set(`.file-row[data-slot="${slot}"]`, row => {
      row.hidden = slot === 'r2' ? !paired : false;
      row.classList.toggle('missing', !file);
    });
    set(`[data-name="${slot}"]`, el => {
      el.textContent = file ? file.name : `No ${slot === 'r1' ? 'forward (R1)' : 'reverse (R2)'} file`;
      el.title = file ? file.name : '';
      el.dataset.size = file ? formatBytes(file.size) : '';
    });
    set(`[data-clear="${slot}"]`, el => { el.hidden = !file; });
  }
  for (const slot of ['r1', 'r2']) set(`[data-pick="${slot}"]`, el => { el.hidden = !!state.files[slot]; });
  set('[data-tag="r1"]', el => { el.textContent = paired ? 'R1' : state.readType === 'nanopore' ? 'ONT' : 'SE'; });
  renderSteps();
}

function setFile(slot, file) {
  state.files[slot] = file;
  renderFiles();
}

function showUploadNote(text) {
  const el = document.getElementById('upload-note');
  if (!el) return;
  el.hidden = !text;
  el.textContent = text || '';
}

// ── Species ──
//
// Optional. It adds CABBAGE tested-resistance rates to the report and can
// also be set or changed on the results page. The list of species CABBAGE
// covers loads in the background for the suggestions.

function setupSpecies() {
  const input = document.getElementById('species');
  if (!input) return;
  input.addEventListener('input', () => {
    state.species = input.value.trim();
    state.speciesAuto = false;
    pointfinderSpeciesChanged();
    renderSpeciesUi();
    syncUrl();
  });
  input.addEventListener('keydown', (e) => {
    if (e.key === 'Enter') {
      e.preventDefault();
      goForward();
    }
  });
  input.addEventListener('change', () => current?.report?.setSpecies(state.species));
  const renderSpeciesList = (cabbageSpecies = []) => {
    const list = document.getElementById('species-list');
    if (!list) return;
    const all = [...new Set([...cabbageSpecies, ...POINTFINDER_SPECIES_NAMES])];
    list.innerHTML = all.map(s => `<option value="${esc(s)}"></option>`).join('');
  };
  renderSpeciesList();
  renderSpeciesUi();
  loadAssociations()
    .then((assoc) => renderSpeciesList(assoc.species))
    .catch((err) => term.push('CABBAGE species list unavailable: ' + err.message, 'warn'));
}

function renderSpeciesUi() {
  const note = document.getElementById('species-note');
  const skipBtn = document.getElementById('btn-species-skip');
  if (skipBtn) skipBtn.textContent = state.species ? 'Clear & skip' : 'Skip';
  if (!note) return;
  const pfSelected = state.selectedDbs.has('pointfinder');
  const pfOnly = pfSelected && !selectedDbs().some(k => k !== 'pointfinder');
  const pfFolder = pointfinderSpecies(state.species);
  if (state.species) {
    const autoPrefix = state.speciesAuto ? 'Filled from run metadata. ' : '';
    if (pfSelected && pfFolder) {
      note.textContent = `${autoPrefix}PointFinder resistance mutations enabled; CABBAGE rates will also be checked.`;
    } else if (pfSelected) {
      note.textContent = `${autoPrefix}Not covered by PointFinder (10 covered taxa). CABBAGE rates will still be checked if available.`;
    } else {
      note.textContent = `${autoPrefix}CABBAGE tested resistance rates will be checked if available.`;
    }
  } else if (pfOnly) {
    note.textContent = 'PointFinder is the only selected database and needs a supported species to run.';
  } else {
    note.textContent = 'You can also enter or change the species later on the results page.';
  }
}

function setSpecies(text, auto) {
  state.species = text || '';
  state.speciesAuto = !!(auto && text);
  const input = document.getElementById('species');
  if (input) input.value = state.species;
  pointfinderSpeciesChanged();
  renderSpeciesUi();
  if (currentStep === 'review') renderReviewSummary();
  syncUrl();
}

function forgetAutoSpecies() {
  if (state.speciesAuto) setSpecies('', false);
}

// ENA names ("Staphylococcus aureus subsp. aureus USA300_TCH1516") are
// shortened to the CABBAGE species when one matches.
async function speciesFromOrganism(organism) {
  if (!organism || /^unknown/i.test(organism)) return '';
  try {
    const assoc = await loadAssociations();
    return resolveSpecies(assoc.species, organism) || organism;
  } catch (_) {
    return organism;
  }
}

// ── Sliders ──

function updateThreshResetBtn() {
  const id = document.getElementById('slider-id');
  const cov = document.getElementById('slider-cov');
  const btn = document.getElementById('btn-thresh-reset');
  if (btn && id && cov) btn.hidden = (id.value === '90' && cov.value === '90');
}

function setupSliders() {
  const id = document.getElementById('slider-id');
  const cov = document.getElementById('slider-cov');
  id.addEventListener('input', () => {
    document.getElementById('slider-id-val').textContent = id.value;
    updateThreshResetBtn();
    syncUrl();
  });
  cov.addEventListener('input', () => {
    document.getElementById('slider-cov-val').textContent = cov.value;
    updateThreshResetBtn();
    syncUrl();
  });
  updateThreshResetBtn();
}

function updateRunButton() {
  const btn = document.getElementById('btn-run');
  const hint = document.getElementById('run-hint');
  if (!btn) return;
  const haveReads = readsReady() && !state.loadingReads;
  // PointFinder on its own needs a species it covers.
  const pfOnly = state.selectedDbs.has('pointfinder') && !selectedDbs().some(k => k !== 'pointfinder');
  const haveDb = selectedDbs().some(k => k !== 'pointfinder') || (state.selectedDbs.has('pointfinder') && !!pointfinderSpecies(state.species));
  const ready = state.wasmReady && !state.running && haveDb && haveReads;
  btn.disabled = !ready;
  btn.title = haveDb ? '' : 'Select at least one database.';
  if (hint) {
    if (ready && inputTooLargeForEngine()) {
      // Not a limit: the run may still fit, but say why it might fail.
      hint.hidden = false;
      hint.textContent = `These reads (${formatBytes(inputBytes())}) may run out of memory in this browser. Chrome or Firefox on a computer handles them.`;
    } else if (ready || state.running || !state.wasmReady || !haveReads) {
      hint.hidden = true;
    } else if (pfOnly) {
      hint.hidden = false;
      hint.textContent = 'PointFinder needs a supported species (edit Species or add another database).';
    } else {
      hint.hidden = false;
      hint.textContent = 'Select at least one database.';
    }
  }
}

function inputBytes() {
  const { r1, r2 } = state.files;
  return (r1?.size || 0) + (state.readType === 'paired' ? (r2?.size || 0) : 0);
}

function inputTooLargeForEngine() {
  return ENGINE === 'wasm32' && inputBytes() > WASM32_INPUT_WARN_BYTES;
}

// ── Example data ──
//
// S. aureus USA300_TCH1516 — the community-associated MRSA (ST8) reference
// strain, PVL-positive. Illumina MiSeq run SRR10341524 (~48 MB, ENA study
// PRJNA579343), fetched from ENA on demand and cached in IndexedDB, so
// nothing is served from this site.
const EXAMPLE = {
  accession: 'SRR10341524',
  organism: 'S. aureus USA300_TCH1516',
  species: 'Staphylococcus aureus',
  study: 'PRJNA579343',
  note: '48 MB MiSeq run, downloaded from ENA and cached in your browser',
  files: [
    {
      slot: 'r1', name: 'SRR10341524_1.fastq.gz', bytes: 22326358,
      url: 'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR103/024/SRR10341524/SRR10341524_1.fastq.gz',
    },
    {
      slot: 'r2', name: 'SRR10341524_2.fastq.gz', bytes: 26024204,
      url: 'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR103/024/SRR10341524/SRR10341524_2.fastq.gz',
    },
  ],
};

async function loadExample() {
  const btn = document.getElementById('btn-example');
  if (btn.disabled || state.loadingReads) return;
  btn.disabled = true;
  state.loadingReads = true;
  const original = btn.textContent;
  // Same thin bar as the database rows, tracking both FASTQs as one download.
  const prog = document.getElementById('example-prog');
  const bar = prog?.querySelector('i');
  const totalBytes = EXAMPLE.files.reduce((n, f) => n + f.bytes, 0);
  let doneBytes = 0;
  let loaded = false;
  const setPct = (pct) => {
    btn.textContent = `Example ↓ ${pct}%`;
    if (bar) bar.style.width = Math.max(pct, 3) + '%';
  };
  try {
    setReadType('paired', 'Paired-end: the example is an Illumina MiSeq run.');
    term.push(`Example isolate: ${EXAMPLE.organism} · ENA/SRA ${EXAMPLE.accession}`, 'info');
    term.push(EXAMPLE.note, 'info');
    term.push('USA300_TCH1516: community-associated MRSA reference strain (ST8), PVL-positive.', 'info');

    for (const spec of EXAMPLE.files) {
      const cacheKey = 'example:' + spec.name;
      let data = await getCachedDBFile(cacheKey);
      if (data && data.byteLength) {
        term.push(`${spec.name} (cached, ${formatBytes(data.byteLength)})`, 'info');
        btn.textContent = 'Example (cached)';
      } else {
        term.push(`Downloading ${spec.name} from ENA…`, 'progress');
        if (prog) prog.hidden = false;
        setPct(Math.round(100 * doneBytes / totalBytes));
        data = await fetchAssetWithProgress(spec.url, spec.bytes, (got) => {
          setPct(Math.min(100, Math.round(100 * (doneBytes + Math.min(got, spec.bytes)) / totalBytes)));
        });
        term.push(`${spec.name} (${formatBytes(data.byteLength)})`, 'ok');
        try { await cacheDBFile(cacheKey, data); } catch (_) {
          term.push('Could not cache the FASTQ in the browser; the next load will download it again.', 'warn');
        }
      }
      doneBytes += spec.bytes;
      const file = new File([data], spec.name, { type: 'application/gzip' });
      setFile(spec.slot, file);
    }
    state.accession = EXAMPLE.accession;
    setSpecies(EXAMPLE.species, true);
    showUploadNote('');
    loaded = true;
    syncUrl();
    term.push('Ready. Step through the options or press Next to use defaults.', 'ok');
  } catch (err) {
    term.push('Failed to load example: ' + err.message, 'error');
    term.push('ENA could not be reached from this browser. Try again later, or choose your own FASTQ files.', 'info');
    clearReads(); // half a pair is no use: back to the empty step, ready to try again
    showUploadNote('Could not load example from ENA: ' + err.message);
  } finally {
    btn.textContent = original;
    btn.disabled = false;
    if (prog) prog.hidden = true;
    if (bar) bar.style.width = '0';
    state.loadingReads = false;
    renderFiles();
    updateRunButton();
    if (loaded && readsReady() && currentView === 'wizard' && currentStep === 'reads') {
      pushNav('wizard', 'fastp', 'fwd');
    }
  }
}

// ── Databases ──
//
// Three checkboxes. Selection drives downloading: ResFinder (the default) is
// fetched as soon as the page is ready, other indexes download the first
// time they're selected, and everything stays in the IndexedDB cache. Each
// row shows the index size, its download progress, or that it is cached.

const DB_META = {
  resfinder: { short: 'ResFinder', size: '12 MB' },
  card_homolog: { short: 'CARD', size: '24 MB' },
  vfdb_core: { short: 'VFDB', size: '78 MB' },
  pointfinder: { short: 'PointFinder', size: '' }, // per species: pointfinderSize()
};

// PointFinder has one index per species (pointfinder.js). Its row follows
// the species box: it asks for a species, says when PointFinder has none for
// it, or shows that species' download. Download and cache state are kept
// per species, under 'pointfinder:<folder>'.
let pointManifest = null;
const pointKey = () => { const f = pointfinderSpecies(state.species); return f ? 'pointfinder:' + f : null; };
function pointfinderSize(folder) {
  const sp = pointManifest?.species?.find(s => s.folder === folder);
  return sp ? `${(sp.bytes / 1048576).toFixed(1)} MB` : '';
}
function pointfinderSpeciesChanged() {
  renderDbUi();
  updateRunButton();
  if (state.selectedDbs.has('pointfinder')) downloadDb('pointfinder');
}

const DB_DOWNLOADS = new Map(); // db key → { pct, promise } while in flight
let cacheGen = 0; // bumped on clearCachedData so in-flight downloads don't re-mark cached

function setupDbSelect() {
  const boxes = document.querySelectorAll('#db-list input[type="checkbox"]');
  if (!boxes.length) return;
  boxes.forEach((cb) => {
    cb.checked = state.selectedDbs.has(cb.value);
    cb.addEventListener('change', () => toggleDb(cb.value, cb.checked));
  });

  renderDbUi();
  // Check cached keys first (metadata-only, zero blob RAM) before deciding
  // whether ResFinder needs downloading, so cached reloads don't re-hash 12 MB.
  (async () => {
    const keys = await getCachedDBKeys().catch(() => null);
    for (const db of COMPREHENSIVE_DBS) {
      if (db.key === 'pointfinder') continue; // per species, when one is given
      try { if (await isDatabaseCached(db.key, keys)) state.dbCached.add(db.key); } catch (_) { /* cache check is best-effort */ }
    }
    try { if (await isFlankAnnotCached(keys)) state.flankCached = true; } catch (_) { /* cache check is best-effort */ }
    renderDbUi();
    renderContextUi();
    if (state.selectedDbs.has('resfinder')) downloadDb('resfinder');
  })();
  loadPointFinderManifest()
    .then((m) => { pointManifest = m; renderDbUi(); })
    .catch((err) => term.push('PointFinder files unavailable: ' + err.message, 'warn'));
}

function toggleDb(key, on) {
  if (on) {
    state.selectedDbs.add(key);
    downloadDb(key); // no-op when already cached or in flight
  } else {
    state.selectedDbs.delete(key);
  }
  renderDbUi();
  updateRunButton();
  syncUrl();
}

// Download an index unless it's cached or already downloading. Errors are
// logged but never block: the run itself re-fetches on demand if needed.
// Zenodo serves the files without content-length, so byte-percentage is
// usually unavailable — progress then falls back to file i/n counts.
function downloadDb(key) {
  if (key === 'pointfinder') { downloadPointFinder(); return; }
  if (DB_DOWNLOADS.has(key) || state.dbCached.has(key)) return;
  const meta = DB_META[key];
  const gen = cacheGen;
  const entry = { pct: null, file: null, promise: null };
  DB_DOWNLOADS.set(key, entry);
  term.push(`Downloading ${meta.short} index (${meta.size})…`, 'info');
  entry.promise = preloadDatabase(key,
    (got, total) => {
      entry.pct = total ? Math.min(100, Math.round(100 * got / total)) : null;
      renderDbUi();
    },
    (i, n) => {
      entry.file = n > 1 ? `${i + 1}/${n}` : null;
      renderDbUi();
    })
    .then(() => {
      if (gen === cacheGen) state.dbCached.add(key);
      term.push(`${meta.short} index cached.`, 'ok');
    })
    .catch((err) => {
      term.push(`Could not download the ${meta.short} index: ${err.message}`, 'error');
    })
    .finally(() => {
      DB_DOWNLOADS.delete(key);
      renderDbUi();
    });
  renderDbUi();
}

// The species' PointFinder index and catalogue, cached like the others.
async function downloadPointFinder() {
  const folder = pointfinderSpecies(state.species);
  const key = pointKey();
  if (!folder || DB_DOWNLOADS.has(key) || state.dbCached.has(key)) return;
  const gen = cacheGen;
  const entry = { pct: null, file: null, promise: null };
  DB_DOWNLOADS.set(key, entry);
  renderDbUi();
  entry.promise = (async () => {
    const manifest = pointManifest || (pointManifest = await loadPointFinderManifest());
    const db = pointfinderDatabase(folder, manifest);
    if (await isDatabaseCached(db).catch(() => false)) {
      await loadCatalogue(folder);
      return;
    }
    term.push(`Downloading the PointFinder references for ${db.displayName.replace(/^PointFinder [^ ]* /, '')} (${pointfinderSize(folder)})…`, 'info');
    await preloadDatabase(db,
      (got, total) => { entry.pct = total ? Math.min(100, Math.round(100 * got / total)) : null; renderDbUi(); },
      (i, n) => { entry.file = n > 1 ? `${i + 1}/${n}` : null; renderDbUi(); });
    await loadCatalogue(folder);
    term.push('PointFinder references cached.', 'ok');
  })()
    .then(() => { if (gen === cacheGen) state.dbCached.add(key); })
    .catch((err) => { term.push(`Could not download the PointFinder references: ${err.message}`, 'error'); })
    .finally(() => { DB_DOWNLOADS.delete(key); renderDbUi(); });
}

const dlStatus = (dl) => dl.pct != null ? `↓ ${dl.pct}%` : dl.file != null ? `↓ ${dl.file}` : '↓ …';

// Repaint each database row's size / progress / cached state.
function renderDbUi() {
  document.querySelectorAll('#db-list .db-check').forEach((row) => {
    if (row.dataset.db === 'pointfinder') { renderPointFinderRow(row); return; }
    const key = row.dataset.db;
    const dl = DB_DOWNLOADS.get(key);
    const sizeEl = row.querySelector('.db-size');
    const bar = row.querySelector('.db-prog > i');
    row.classList.toggle('downloading', !!dl);
    if (dl) {
      if (sizeEl) sizeEl.textContent = dlStatus(dl);
      if (bar) bar.style.width = (dl.pct || 3) + '%';
    } else {
      if (sizeEl) sizeEl.textContent = DB_META[key].size + (state.dbCached.has(key) ? ' · cached' : '');
      if (bar) bar.style.width = '0';
    }
  });
  const anyDb = state.selectedDbs.size > 0;
  const dbWarn = document.getElementById('db-warn');
  const dbCont = document.getElementById('btn-db-continue');
  if (dbWarn) dbWarn.hidden = anyDb;
  if (dbCont) dbCont.disabled = !anyDb;
  renderWizardBar();
  if (currentStep === 'review') renderReviewSummary();
}

function renderPointFinderRow(row) {
  const folder = pointfinderSpecies(state.species);
  const key = pointKey();
  const dl = key ? DB_DOWNLOADS.get(key) : null;
  const sizeEl = row.querySelector('.db-size');
  const bar = row.querySelector('.db-prog > i');
  row.classList.toggle('downloading', !!dl);
  row.classList.toggle('db-waiting', !folder);
  row.title = folder ? '' : `PointFinder has references for ${POINTFINDER_COVERS}. Enter one of them as the species.`;
  if (sizeEl) {
    sizeEl.textContent = dl ? dlStatus(dl)
      : !state.species ? 'needs the species'
        : !folder ? 'not for this species'
          : pointfinderSize(folder) + (state.dbCached.has(key) ? ' · cached' : '');
  }
  if (bar) bar.style.width = dl ? (dl.pct || 3) + '%' : '0';
}

// ── Human reads ──
//
// One checkbox, off by default. Ticking it downloads the Deacon human index
// (239 MB) once, shown like a database row (size, progress, cached); a run
// started meanwhile waits for the download.

let hostDownload = null; // { pct, promise } while the index downloads

function setupHostOption() {
  isHostIndexCached()
    .then((cached) => { state.hostCached = cached; renderHostUi(); })
    .catch(() => { /* cache check is best-effort */ });
  renderHostUi();
}

function downloadHostIndex() {
  if (hostDownload || state.hostCached) return;
  const gen = cacheGen;
  const entry = { pct: null, promise: null };
  hostDownload = entry;
  term.push(`Downloading the human index for Deacon (${HOST_INDEX.size})…`, 'info');
  entry.promise = loadHostIndex((got, total) => {
    entry.pct = total ? Math.min(100, Math.round(100 * got / total)) : null;
    renderHostUi();
  }, (msg, level) => term.push(msg, level))
    .then(async () => {
      if (gen === cacheGen) state.hostCached = await isHostIndexCached().catch(() => false);
      term.push('Human index ready.', 'ok');
    })
    .catch((err) => {
      term.push(`Could not download the human index: ${err.message}`, 'error');
    })
    .finally(() => {
      hostDownload = null;
      renderHostUi();
    });
  renderHostUi();
}

function renderHostUi() {
  const sizeEl = document.getElementById('host-size');
  const dlWrap = document.getElementById('host-dl');
  const bar = document.getElementById('host-dl-bar');
  const dlText = document.getElementById('host-dl-text');
  if (hostDownload) {
    if (sizeEl) sizeEl.textContent = dlStatus(hostDownload);
    if (dlWrap) dlWrap.hidden = false;
    if (bar) bar.style.width = (hostDownload.pct || 3) + '%';
    if (dlText) dlText.textContent = `Downloading human index (${dlStatus(hostDownload)})…`;
  } else {
    if (sizeEl) sizeEl.textContent = HOST_INDEX.size + (state.hostCached ? ' · cached' : '');
    if (dlWrap) dlWrap.hidden = true;
    if (bar) bar.style.width = '0';
  }
  if (currentStep === 'review') renderReviewSummary();
}

// ── Clear cached data ──
//
// Wipes the IndexedDB cache: database indexes, the human index, CABBAGE
// snapshots, the example isolate and any fetched public runs. Uploaded files
// are never persisted, so there is nothing else to remove. Data already
// loaded into memory this session keeps working until the page is reloaded.
async function clearCachedData() {
  if (state.running) return;
  const btn = document.getElementById('btn-clear-cache');
  if (!btn || btn.disabled) return;
  btn.disabled = true;
  cacheGen++;
  try {
    const n = await clearDBCache();
    state.dbCached.clear();
    state.hostCached = false;
    state.flankCached = false;
    resetFlankAnnotWorker();
    renderDbUi();
    renderHostUi();
    renderContextUi();
    term.push(`Cleared ${n} cached item${n === 1 ? '' : 's'} from this browser: database indexes, the human index, CABBAGE snapshots and any example or fetched-run reads.`, 'ok');
    term.push('Selected databases download again the next time they are used. Nothing was uploaded; the cache was only on this device.', 'info');
  } catch (err) {
    term.push('Could not clear the cache: ' + err.message, 'error');
  } finally {
    btn.disabled = false;
  }
}

// ── Fetch a public run from ENA ──
//
// Any SRR/ERR/DRR run accession. ENA is queried first for run metadata
// (organism, platform, layout, file sizes); the read type and species are
// set from that metadata and the run is described to the user before the
// FASTQs download. The R1/R2 pair is matched by file name (_1, _2); a file
// of unpaired reads ENA lists beside the pair is skipped (fetch-run.js).
// Files are capped at 1 GB each. Downloaded runs are cached in IndexedDB,
// so fetching the same run again is instant.

const PLATFORM_LABELS = {
  ILLUMINA: 'Illumina',
  OXFORD_NANOPORE: 'Oxford Nanopore',
  ION_TORRENT: 'Ion Torrent',
  PACIFIC_BIOSCIENCES: 'PacBio',
  LS454: '454',
};

async function doFetchRun({ speciesOverride = null } = {}) {
  if (state.running || state.loadingReads) return;
  const input = document.getElementById('run-accession');
  const btn = document.getElementById('btn-fetch-run');
  const metaEl = document.getElementById('run-meta');
  const acc = input.value.trim();
  if (!acc) {
    term.push('Enter a run accession, for example SRR10341524.', 'warn');
    input.focus();
    return;
  }
  if (btn.disabled) return;
  btn.disabled = true;
  state.loadingReads = true;
  const original = btn.textContent;
  let loaded = false;
  metaEl.hidden = true;
  try {
    term.push(`Looking up run ${acc} at ENA…`, 'info');
    const run = await lookupRun(acc);
    const platform = PLATFORM_LABELS[run.platform] || run.platform || 'unknown platform';
    const kind = run.readType === 'nanopore'
      ? platform
      : `${run.layout === 'paired' ? 'paired-end' : 'single-end'} ${platform}`;
    metaEl.hidden = false;
    metaEl.innerHTML = `<b>${esc(run.organism)}</b> · ${esc([kind, run.instrument].filter(Boolean).join(', '))} · ${formatBytes(run.totalBytes)}`;
    term.push(`Detected: ${[run.organism, kind, run.instrument].filter(Boolean).join(' · ')} (${formatBytes(run.totalBytes)})`, 'ok');

    state.accession = run.accession;
    setReadType(run.readType, `${kind[0].toUpperCase() + kind.slice(1)}, from the ENA run record.`);
    if (speciesOverride) {
      setSpecies(speciesOverride, false);
    } else {
      setSpecies(await speciesFromOrganism(run.organism), true);
    }
    syncUrl();
    showUploadNote('');
    if (run.listedLayout === 'paired' && run.layout !== 'paired' && run.readType !== 'nanopore') {
      term.push('ENA lists this run as paired-end, but its files are not an R1/R2 pair (_1 and _2), so it runs as single-end.', 'warn');
    }
    if (run.skipped.length) {
      term.push(`ENA also lists ${run.skipped.map(f => f.name).join(' and ')} (reads without a mate); not used.`, 'info');
    }
    term.push(`Downloading ${run.files.length} FASTQ file${run.files.length === 1 ? '' : 's'} from ENA…`, 'info');
    for (const spec of run.files) {
      const slot = spec.slot;
      const cacheKey = 'run:' + spec.name;
      let data = await getCachedDBFile(cacheKey);
      if (data && data.byteLength) {
        term.push(`${spec.name} (cached, ${formatBytes(data.byteLength)})`, 'info');
      } else {
        data = await fetchAssetWithProgress(spec.url, spec.bytes, (got, total) => {
          const pct = total ? Math.min(100, Math.round(100 * got / total)) : 0;
          btn.textContent = `${spec.name}  ${formatBytes(got)} / ${formatBytes(total)}  (${pct}%)`;
        });
        term.push(`${spec.name} (${formatBytes(data.byteLength)})`, 'ok');
        try { await cacheDBFile(cacheKey, data); } catch (_) {
          term.push('Could not cache this file in the browser; fetching it again will download it again.', 'warn');
        }
      }
      setFile(slot, new File([data], spec.name, { type: 'application/gzip' }));
    }
    loaded = true;
    term.push('Files ready. Step through the options or press Next to use defaults.', 'ok');
  } catch (err) {
    term.push('Could not fetch run: ' + err.message, 'error');
    clearReads(); // half a pair is no use: back to the empty step, ready to try again
    showUploadNote('Could not fetch run: ' + err.message);
  } finally {
    btn.textContent = original;
    btn.disabled = false;
    state.loadingReads = false;
    renderFiles();
    updateRunButton();
    if (loaded && readsReady() && currentView === 'wizard' && currentStep === 'reads') {
      pushNav('wizard', 'fastp', 'fwd');
    }
  }
}

// ── Run ──

async function doRun() {
  if (state.running || !state.wasmReady || !state.files.r1) return;
  state.running = true;
  collapseLogs();
  updateRunButton();
  setRunning(true);
  term.clear();
  activeGeneView?.destroy();
  activeGeneView = null;
  currentGeneRef = null;
  document.getElementById('results').innerHTML = '';
  const detailEl = document.getElementById('gene-detail');
  if (detailEl) { detailEl.innerHTML = ''; detailEl.hidden = true; }
  const hint = document.getElementById('run-hint');
  if (hint) hint.classList.remove('is-error');
  let runError = null;

  const files = [state.files.r1];
  if (state.readType === 'paired' && state.files.r2) files.push(state.files.r2);

  releaseActiveTmpRun();
  let wakeLock = null;

  try {
    [activeTmpRun, wakeLock] = await Promise.all([acquireTmpRun(), acquireWakeLock()]);
    const statusText = document.querySelector('#run-status .run-status-text');
    let stepPrefix = '';
    const onStep = (i, n, text) => {
      stepPrefix = `Step ${i} of ${n}: `;
      if (statusText) statusText.textContent = stepPrefix + text;
      term.push(`[${i}/${n}] ${text}`, 'progress');
    };
    setFastpLog((t) => term.push(t, 'info'));
    const runQc = state.runFastp;
    const fastpOptions = runQc ? collectFastpOptions() : undefined;
    // Identity over the aligned part and coverage of the gene, applied to
    // KMA's output in the browser (thresholds.js).
    const thresholds = {
      identity: parseInt(document.getElementById('slider-id').value) / 100,
      coverage: parseInt(document.getElementById('slider-cov').value) / 100,
    };
    // A database selected moments ago may still be downloading; wait for it
    // instead of fetching the same index a second time in parallel.
    const removeHost = state.removeHost;
    const pending = selectedDbs().map(k => DB_DOWNLOADS.get(k === 'pointfinder' ? pointKey() : k)).filter(Boolean);
    if (removeHost && hostDownload) pending.push(hostDownload);
    if (pending.length) {
      if (statusText) statusText.textContent = 'Waiting for the database download to finish…';
      term.push('Waiting for the index download to finish…', 'info');
      await Promise.all(pending.map(p => p.promise));
    }
    const inputNames = files.map(f => f.name);
    const runContext = state.readType === 'paired' && state.runContext;
    const keepIntermediates = needsIntermediatesStep() && state.keepIntermediates;
    const result = await runComprehensive(files, state.readType, {
      onStep, runQc, removeHost, runContext, keepIntermediates, dbKeys: selectedDbs(), thresholds, fastpOptions, species: state.species,
      sampleName: sampleNameOf(inputNames),
      tmpRunId: activeTmpRun?.id || null,
      log: (msg, level) => term.push(msg, level),
      // Progress within a step shows in the status line only, not the log.
      onProgress: (text) => { if (statusText) statusText.textContent = stepPrefix + text; },
    });
    if (!keepIntermediates) {
      // Uncompressed OPFS working files have served their purpose; reclaim
      // temporary storage immediately and ensure on-demand ARGjacent falls
      // back to the user's live input Files rather than deleted OPFS handles.
      releaseActiveTmpRun();
      result.analysisFiles = files;
    }
    renderComprehensive(result, {
      runQc, removeHost, runContext, keepIntermediates, thresholds, readType: state.readType, inputNames,
      pointRun: { selected: selectedDbs().includes('pointfinder'), species: state.species },
    });
    pushNav('results', 'review', 'fwd');
  } catch (err) {
    runError = err.message || 'Analysis failed.';
    term.push('Error: ' + runError, 'error');
  } finally {
    try { await wakeLock?.release(); } catch (_) {}
    state.running = false;
    setRunning(false);
    updateRunButton();
    if (runError) {
      const errHint = document.getElementById('run-hint');
      if (errHint) {
        errHint.hidden = false;
        errHint.classList.add('is-error');
        errHint.textContent = 'Error: ' + runError;
      }
    }
  }
}

// Sample name from the input files (the analysis itself may have run on
// fastp's filtered_1/2 files): SRR1_1.fastq.gz → SRR1.
function sampleNameOf(names) {
  const n = names[0] || 'sample';
  const m = n.match(/[_.](?:R?[12])(?:_\d{3})?(?=\.(?:fastq|fq)(?:\.gz)?$)/i);
  return (m ? n.slice(0, m.index) : n.replace(/\.(fastq|fq)(\.gz)?$/i, '')) || n;
}

// Results page: the report first, then one collapsible gene table per
// database, the fastp card and the Deacon card. The toolbar prints the page,
// downloads the hAMRonized TSV, or downloads the raw output as a ZIP.
function renderComprehensive({ qc, qcHtml, qcReads, host, context, analysisFiles, results }, { runQc, removeHost, runContext, thresholds, readType, inputNames, pointRun }) {
  const area = document.getElementById('results');
  const metrics = summariseQc(qc);
  const verdict = qcVerdict(metrics);
  const sampleName = sampleNameOf(inputNames);
  const hostRan = !!host?.stats;

  let html = '<div id="report"></div><div class="evidence">';

  // ── One gene table per database: called genes, then partial ones. Hits
  //    below the thresholds, and the sister alleles a gene's reads were
  //    pooled from, stay in the ZIP (hits.js). ──
  results.forEach((r, i) => {
    if (r.database === 'pointfinder') { html += renderPointSection(r, i); return; }
    const ok = r.exitCode === 0;
    const { called, partial, below, merged } = classifyResult(r, thresholds);
    const name = DB_NAMES[r.database] || r.dbLabel || r.database;
    const meta = !ok ? 'failed'
      : `${called.length} gene${called.length === 1 ? '' : 's'}${partial.length ? `, ${partial.length} partial` : ''}`;
    const hidden = below + merged;
    const belowNote = hidden
      ? `<p class="opt-note">${hidden} more hit${hidden === 1 ? '' : 's'} ${hidden === 1 ? 'is' : 'are'} in the ZIP (${esc(r.database)}.res) and not shown: below the thresholds${merged ? ', or sister alleles of a gene above that some of its reads went to' : ''}.</p>`
      : '';
    html += `
    <details class="ev comp-section" data-section="${i}"${ok ? '' : ' open'}>
      <summary><span class="ev-name">Gene table · ${esc(name)}</span><span class="ev-meta${ok ? '' : ' ev-failed'}">${meta}</span></summary>
      <div class="ev-body">
        ${!ok ? '<p class="empty">This step failed. Open the Run log below for details.</p>'
          : (called.length || partial.length) ? renderResTable(called, partial, r, context) + belowNote
          : '<p class="empty">No genes detected.</p>' + belowNote}
      </div>
    </details>`;
  });

  // ── fastp card (only when fastp was part of the run) ──
  if (runQc) {
    const pairedReads = (qcReads || []).length > 1;
    const readBtns = (qcReads || [])
      .map((f, i) => `<button class="qc-dl-btn" type="button" data-qc-dl="read-${i}">${pairedReads ? `Clean R${i + 1}` : 'Clean reads'} ↓ ${formatBytes(f.size)}</button>`)
      .join('');
    html += `
    <details class="ev ev-qc">
      <summary><span class="ev-name">Quality control · fastp</span><span class="ev-meta qc-${esc(verdict.tone)}">${metrics ? `${fmtPct(metrics.retained)} of reads kept` : 'did not run'}</span></summary>
      <div class="ev-body">
        ${metrics ? `
        <div class="qc-grid">
          <div class="qc-cell"><span class="qc-val">${fmtCount(metrics.rawReads)}</span><span class="qc-key">reads in</span></div>
          <div class="qc-cell"><span class="qc-val">${fmtPct(metrics.retained)}</span><span class="qc-key">retained after trimming</span></div>
          <div class="qc-cell"><span class="qc-val">${fmtPct(metrics.q30After ?? 0)}</span><span class="qc-key">Q30 (after)</span></div>
          <div class="qc-cell"><span class="qc-val">${fmtPct(metrics.gcBefore ?? 0)}</span><span class="qc-key">GC content</span></div>
          ${metrics.duplication != null ? `<div class="qc-cell"><span class="qc-val">${fmtPct(metrics.duplication)}</span><span class="qc-key">duplication</span></div>` : ''}
        </div>
        <p class="qc-verdict qc-${verdict.tone}">${esc(verdict.text)}</p>` : `
        <p class="qc-verdict qc-warn">${esc(verdict.text)}</p>`}
        ${(qc || qcHtml) ? `
        <div class="qc-dl">
          <span class="qc-dl-label">fastp output</span>
          ${qcHtml ? '<button class="qc-dl-btn" type="button" data-qc-dl="view">View HTML report ↗</button><button class="qc-dl-btn" type="button" data-qc-dl="html">report.html ↓</button>' : ''}
          ${qc ? '<button class="qc-dl-btn" type="button" data-qc-dl="json">report.json ↓</button>' : ''}
          ${readBtns}
        </div>
        <p class="opt-note">${(qcReads || []).length
          ? (hostRan
            ? 'Clean reads are the trimmed FASTQs, before human reads were removed.'
            : 'Clean reads are the trimmed FASTQs the databases were run against, covering the whole sample.')
          : (readType === 'nanopore'
            ? 'Nanopore mode: fastp reported quality statistics only; reads were not trimmed or filtered.'
            : 'Trimmed reads were passed uncompressed to alignment and discarded afterwards for speed (choose Yes at "Keep intermediate FASTQ files?" to save them as .fastq.gz).')} report.json records the exact fastp command and every filtering statistic.</p>` : ''}
      </div>
    </details>`;
  }

  // ── Human read removal card (only when it was part of the run) ──
  if (removeHost) {
    const s = host?.stats;
    const removed = s ? s.readsIn - s.readsOut : 0;
    const frac = s?.readsIn ? removed / s.readsIn : 0;
    const readBtns = (host?.reads || [])
      .map((f, i, all) => `<button class="qc-dl-btn" type="button" data-host-dl="read-${i}">${all.length > 1 ? `R${i + 1}` : 'Reads'} without human reads ↓ ${formatBytes(f.size)}</button>`)
      .join('');
    html += `
    <details class="ev ev-qc ev-host">
      <summary><span class="ev-name">Human reads · Deacon</span><span class="ev-meta${s ? '' : ' ev-failed'}">${s ? `${fmtPct(frac)} of reads removed` : 'failed'}</span></summary>
      <div class="ev-body">
        ${s ? `
        <div class="qc-grid">
          <div class="qc-cell"><span class="qc-val">${fmtCount(s.readsIn)}</span><span class="qc-key">reads in</span></div>
          <div class="qc-cell"><span class="qc-val">${fmtCount(removed)}</span><span class="qc-key">human reads removed</span></div>
          <div class="qc-cell"><span class="qc-val">${fmtPct(frac)}</span><span class="qc-key">of reads human</span></div>
          <div class="qc-cell"><span class="qc-val">${fmtCount(s.readsOut)}</span><span class="qc-key">reads analyzed</span></div>
        </div>
        <div class="qc-dl">
          <span class="qc-dl-label">Deacon output</span>
          ${readBtns}
          <button class="qc-dl-btn" type="button" data-host-dl="summary">deacon_summary.json ↓</button>
        </div>
        <p class="opt-note">A read counts as human when at least 2 of its minimizers, and 1% of them, are in the human pangenome index. Paired reads are judged and removed together. The databases were run on the remaining reads.${(host?.reads || []).length ? '' : ' Filtered FASTQ files were passed uncompressed to alignment and discarded afterwards for speed (choose Yes at "Keep intermediate FASTQ files?" to save them as .fastq.gz).'}</p>` : `
        <p class="qc-verdict qc-warn">Human read removal failed (${esc(host?.error || 'unknown error')}). The databases were run on all reads.</p>`}
      </div>
    </details>`;
  }
  if (readType === 'paired') {
    const canOfferOnDemand = !context && extractTargetGenesFromResults(results, thresholds).targets.length > 0;
    if (runContext || context || canOfferOnDemand) {
      html += `<div id="argj-card-slot">${renderArgjacentCard(context, canOfferOnDemand)}</div>`;
    }
  }
  html += `
    <details class="ev ev-log">
      <summary><span class="ev-name">Run log</span><span class="ev-meta">${term.lines.length} line${term.lines.length === 1 ? '' : 's'}</span></summary>
      <div class="ev-body"><div class="terminal" id="results-log" role="log"></div></div>
    </details>`;
  html += '</div>';

  // ── ZIP contents: raw output (the clean reads, which can be hundreds of
  //    MB, stay out; they download from the fastp card) ──
  const dlFiles = {};
  if (qc) {
    dlFiles['fastp_report.json'] = { data: new TextEncoder().encode(JSON.stringify(qc, null, 2)), binary: true };
  }
  if (qcHtml) {
    dlFiles['fastp_report.html'] = { data: new TextEncoder().encode(qcHtml), binary: true };
  }
  const deaconSummary = hostSummary(host);
  if (deaconSummary) {
    dlFiles['deacon_summary.json'] = { data: JSON.stringify(deaconSummary, null, 2) + '\n', binary: false };
  }
  attachContextToDownloads(dlFiles, context);
  for (const r of results) {
    for (const [ext, info] of Object.entries(r.files || {})) {
      dlFiles[`${r.database}${ext}`] = info;
    }
    if (r.pointfinder) {
      dlFiles['pointfinder_results.tsv'] = { data: pointfinderTsv(r.pointfinder), binary: false };
      dlFiles['pointfinder_positions.tsv'] = { data: pointfinderPositionsTsv(r.pointfinder), binary: false };
    }
  }
  // Every called gene in the hAMRonization format, for combining with other
  // tools' results (hamronize summarize).
  const hamronized = hamronizeResults(results, { sample: sampleName, version: APP_VERSION, thresholds });
  const hamronizedTsvText = hamronizedTsv(hamronized);
  dlFiles['hamronized_report.tsv'] = { data: hamronizedTsvText, binary: false };
  dlFiles['hamronized_report.json'] = { data: hamronizedJson(hamronized), binary: false };

  area.innerHTML = html;
  const resLog = area.querySelector('#results-log');
  if (resLog && term.el) {
    for (const child of term.el.childNodes) resLog.appendChild(child.cloneNode(true));
  }
  resultsScrollTop = 0;
  current = { runId: ++runCounter, dlFiles, sampleName, report: null, hamronizedTsv: hamronizedTsvText, context: context || null, analysisFiles, results, thresholds };

  bindArgjacentCard(area);

  // Deacon card: the reads without human reads, and the run summary.
  area.querySelector('.ev-host .qc-dl')?.addEventListener('click', (e) => {
    const kind = e.target.closest('[data-host-dl]')?.dataset.hostDl;
    if (kind === 'summary' && deaconSummary) {
      download(new Blob([dlFiles['deacon_summary.json'].data], { type: 'application/json' }), 'deacon_summary.json');
    } else if (kind?.startsWith('read-')) {
      const f = (host?.reads || [])[Number(kind.slice(5))];
      if (f) download(f, f.name);
    }
  });

  // Per-artifact fastp downloads on the QC card. The HTML report is
  // self-contained (inline CSS/JS + data), so it can be viewed in a new
  // tab or saved and shared as-is.
  const qcDl = area.querySelector('.ev-qc:not(.ev-host) .qc-dl');
  if (qcDl) {
    qcDl.addEventListener('click', (e) => {
      const btn = e.target.closest('[data-qc-dl]');
      if (!btn) return;
      const kind = btn.dataset.qcDl;
      if (kind === 'view' && qcHtml) {
        openHtmlReport(qcHtml);
      } else if (kind === 'html' && qcHtml) {
        download(new Blob([qcHtml], { type: 'text/html' }), 'fastp_report.html');
      } else if (kind === 'json' && qc) {
        download(new Blob([JSON.stringify(qc, null, 2)], { type: 'application/json' }), 'fastp_report.json');
      } else if (kind.startsWith('read-')) {
        const f = (qcReads || [])[Number(kind.slice(5))];
        if (f) download(f, f.name);
      }
    });
  }

  // ── The report ──
  const openHit = (section, template) => openGeneRoute(section, template);
  current.report = mountReport(area.querySelector('#report'), {
    results, readType, inputNames, sampleName, thresholds,
    qc: runQc ? { tone: verdict.tone, text: verdict.text } : null,
    qcRaw: runQc ? qc : null,
    qcSummary: runQc ? metrics : null,
    host: removeHost ? { stats: host?.stats || null, error: host?.error || null, seconds: host?.seconds ?? null } : null,
    context: context || null,
    species: state.species,
    standard: state.standard,
    nerdMode: state.nerdMode,
    pointRun,
    version: APP_VERSION,
    getReproducibleUrl: () => (state.accession ? buildShareUrl({ autorun: true }) : null),
    onSpeciesChange: (text) => setSpecies(text, false),
    onStandardChange: (std) => { state.standard = std || 'clsi'; syncUrl(); },
    onAbundanceChange: (tableAbundance) => refreshTableAbundance(area, tableAbundance),
    onCsv: (name, text) => {
      if (text == null) delete dlFiles[name];
      else dlFiles[name] = { data: new TextEncoder().encode(text), binary: true };
    },
    onCabbageLoaded: () => {
      if (currentView === 'gene' && currentGeneRef) {
        const prevTab = activeGeneView?.getActiveTab?.();
        mountGeneDetail(currentGeneRef.sec, currentGeneRef.template);
        if (prevTab && prevTab !== 'overview') activeGeneView?.activateTab?.(prevTab);
      }
    },
    openHit,
    log: (msg, level) => term.push(msg, level),
  });

  // Table bindings, scoped to each database section.
  results.forEach((r, i) => {
    const section = area.querySelector(`[data-section="${i}"]`);
    if (!section) return;
    bindSort(section);
    bindColumnResize(section);
    if (r.database === 'pointfinder') bindTemplateViewer(section, i, r);
    else bindGeneViewer(section, i, r);
  });

  // Keep each table to its top 5 rows until the user asks for more. Sorting
  // implies interest in the full table, so a header click reveals everything.
  const TABLE_PREVIEW = 5;
  area.querySelectorAll('.comp-section').forEach(section => {
    const trs = [...section.querySelectorAll('tbody tr')];
    if (trs.length <= TABLE_PREVIEW) return;
    const extra = trs.slice(TABLE_PREVIEW);
    extra.forEach(tr => tr.classList.add('row-limited'));
    const cols = section.querySelectorAll('th').length;
    const moreRow = document.createElement('tr');
    moreRow.className = 'show-more-row';
    moreRow.innerHTML = `<td colspan="${cols}"><button class="show-more-btn" type="button">Show all ${trs.length} genes</button></td>`;
    section.querySelector('tbody').appendChild(moreRow);
    const reveal = () => {
      extra.forEach(tr => tr.classList.remove('row-limited'));
      moreRow.remove();
    };
    moreRow.querySelector('button').addEventListener('click', reveal);
    section.querySelectorAll('th').forEach(th => th.addEventListener('click', reveal));
  });
}

function downloadZip() {
  if (!current) return;
  const enc = new TextEncoder();
  const zip = {};
  for (const [fname, info] of Object.entries(current.dlFiles)) {
    zip[fname] = info.binary
      ? (info.data instanceof Uint8Array ? info.data : new Uint8Array(info.data))
      : enc.encode(info.data);
  }
  const dossier = current.report?.getDossier?.();
  if (dossier) {
    zip['ai_dossier.json'] = enc.encode(formatAiDossierJson(dossier));
    zip['ai_dossier.md'] = enc.encode(formatAiDossierMarkdown(dossier));
  }
  zip['openpathogen_run.log'] = enc.encode(term.text());
  download(new Blob([window.fflate.zipSync(zip)], { type: 'application/zip' }), 'openpathogen_results.zip');
}

async function copyAiDossier() {
  const dossier = current?.report?.getDossier?.();
  if (!dossier) return;
  const md = formatAiDossierMarkdown(dossier);
  const btn = document.getElementById('btn-copy-ai');
  let copied = false;
  try {
    if (navigator.clipboard?.writeText) {
      await navigator.clipboard.writeText(md);
      copied = true;
    }
  } catch (_) { /* fall back below */ }
  if (!copied) {
    const ta = document.createElement('textarea');
    ta.value = md;
    ta.setAttribute('readonly', '');
    ta.style.position = 'fixed';
    ta.style.opacity = '0';
    document.body.appendChild(ta);
    ta.select();
    try { copied = document.execCommand('copy'); } catch (_) {}
    ta.remove();
  }
  if (btn) {
    const orig = btn.innerHTML;
    btn.textContent = copied ? 'Copied for AI ✓' : 'Downloaded .md';
    clearTimeout(btn._copyTimer);
    btn._copyTimer = setTimeout(() => { btn.innerHTML = orig; }, 2200);
  }
  if (!copied) {
    download(new Blob([md], { type: 'text/markdown;charset=utf-8' }), `${current.sampleName}_ai_dossier.md`);
  }
}

function downloadAiDossierJson() {
  const dossier = current?.report?.getDossier?.();
  if (!dossier) return;
  download(
    new Blob([formatAiDossierJson(dossier)], { type: 'application/json;charset=utf-8' }),
    `${current.sampleName}_ai_dossier.json`,
  );
}

// Parse URL query parameters for shareable & AI-generated deep links, and keep
// the browser URL bar updated live via history.replaceState as selections change
// so any public ENA/SRA run (or pipeline preset) can be copied straight from the
// address bar and repeated identically.
const DB_ALIASES = {
  resfinder: 'resfinder',
  card: 'card_homolog',
  card_homolog: 'card_homolog',
  vfdb: 'vfdb_core',
  vfdb_core: 'vfdb_core',
  pointfinder: 'pointfinder',
};

const DB_SHORT = {
  resfinder: 'resfinder',
  card_homolog: 'card',
  vfdb_core: 'vfdb',
  pointfinder: 'pointfinder',
};

const INITIAL_ENGINE_PARAM = (() => {
  try {
    const e = new URLSearchParams(location.search).get('engine');
    return e === 'wasm32' || e === 'wasm64' ? e : null;
  } catch (_) {
    return null;
  }
})();

let urlSyncReady = false;
let pendingAutorun = false;

function buildShareParams({ view = currentView, autorun = null } = {}) {
  const params = new URLSearchParams();
  if (INITIAL_ENGINE_PARAM) params.set('engine', INITIAL_ENGINE_PARAM);
  if (state.accession) params.set('run', state.accession);
  if (state.species) params.set('species', state.species);

  const dbs = selectedDbs();
  const isDefaultDbs = dbs.length === 2 && dbs.includes('resfinder') && dbs.includes('pointfinder');
  if (dbs.length && !isDefaultDbs) {
    params.set('dbs', dbs.length === 4 ? 'all' : dbs.map(k => DB_SHORT[k] || k).join(','));
  }

  if (state.runFastp) params.set('qc', '1');
  if (state.removeHost) params.set('host', '1');
  if (!state.runContext && state.readType === 'paired') params.set('context', '0');

  const idVal = parseInt(document.getElementById('slider-id')?.value || '90', 10);
  const covVal = parseInt(document.getElementById('slider-cov')?.value || '90', 10);
  if (Number.isFinite(idVal) && idVal !== 90) params.set('id', String(idVal));
  if (Number.isFinite(covVal) && covVal !== 90) params.set('cov', String(covVal));
  if (state.standard && state.standard !== 'clsi') params.set('std', state.standard);

  const wantAuto = autorun !== null ? autorun : (pendingAutorun || view === 'results' || view === 'gene');
  if (state.accession && wantAuto) params.set('autorun', '1');
  return params;
}

function buildSharePath(opts = {}) {
  const qs = buildShareParams(opts).toString();
  return location.pathname + (qs ? '?' + qs : '') + (location.hash || '');
}

function buildShareUrl(opts = {}) {
  return location.origin + buildSharePath(opts);
}

function syncUrl(opts = {}) {
  if (!urlSyncReady) return;
  try {
    const next = buildSharePath(opts);
    const cur = location.pathname + location.search + (location.hash || '');
    if (next !== cur) {
      history.replaceState(history.state, '', next);
    }
  } catch (_) { /* ignore on restricted origins (e.g. file://) */ }
}

function parseBoolParam(v) {
  if (v == null) return null;
  const s = String(v).trim().toLowerCase();
  if (s === '1' || s === 'true' || s === 'yes' || s === 'on') return true;
  if (s === '0' || s === 'false' || s === 'no' || s === 'off') return false;
  return null;
}

function applyUrlParams() {
  const params = new URLSearchParams(location.search);
  const rawAcc = (params.get('run') || params.get('accession') || '').trim();
  const runAccession = /^[ESD]RR\d+$/i.test(rawAcc) ? rawAcc.toUpperCase() : null;
  if (runAccession) state.accession = runAccession;
  const speciesOverride = (params.get('species') || '').trim() || null;

  const dbsParam = (params.get('dbs') || '').trim();
  if (dbsParam) {
    const tokens = dbsParam.toLowerCase().split(/[\s,]+/).filter(Boolean);
    const next = new Set();
    if (tokens.includes('all')) {
      for (const k of ['resfinder', 'card_homolog', 'vfdb_core', 'pointfinder']) next.add(k);
    } else {
      for (const t of tokens) if (DB_ALIASES[t]) next.add(DB_ALIASES[t]);
    }
    if (next.size) {
      state.selectedDbs = next;
      document.querySelectorAll('#db-list input[type="checkbox"]').forEach((cb) => {
        cb.checked = next.has(cb.value);
      });
      for (const k of next) downloadDb(k);
    }
  }

  const qcFlag = parseBoolParam(params.get('qc') ?? params.get('fastp'));
  if (qcFlag !== null) state.runFastp = qcFlag;
  const hostFlag = parseBoolParam(params.get('host') ?? params.get('deplete'));
  if (hostFlag !== null) {
    state.removeHost = hostFlag;
    if (hostFlag) downloadHostIndex();
  }
  const ctxFlag = parseBoolParam(params.get('context') ?? params.get('argjacent'));
  if (ctxFlag !== null) state.runContext = ctxFlag;

  const idNum = Number(params.get('id'));
  if (params.has('id') && Number.isFinite(idNum)) {
    const v = Math.max(0, Math.min(100, Math.round(idNum)));
    const el = document.getElementById('slider-id');
    const lbl = document.getElementById('slider-id-val');
    if (el) el.value = String(v);
    if (lbl) lbl.textContent = String(v);
  }
  const covNum = Number(params.get('cov'));
  if (params.has('cov') && Number.isFinite(covNum)) {
    const v = Math.max(0, Math.min(100, Math.round(covNum)));
    const el = document.getElementById('slider-cov');
    const lbl = document.getElementById('slider-cov-val');
    if (el) el.value = String(v);
    if (lbl) lbl.textContent = String(v);
  }
  const stdParam = (params.get('std') || params.get('standard') || '').trim().toLowerCase();
  if (stdParam === 'clsi' || stdParam === 'eucast') state.standard = stdParam;

  if (speciesOverride) setSpecies(speciesOverride, false);
  renderChoiceSteps();
  updateThreshResetBtn?.();

  const autorun = parseBoolParam(params.get('autorun')) === true;
  if (runAccession && autorun) pendingAutorun = true;

  return {
    runAccession,
    speciesOverride,
    autorun,
  };
}

// Programmatic & browser-agent surface (`window.openpathogen` + WebMCP when
// `navigator.modelContext` is exposed by the host browser).
function registerAgentHooks() {
  const api = {
    version: APP_VERSION,
    getStatus: () => ({
      wasmReady: state.wasmReady,
      running: state.running,
      loadingReads: state.loadingReads,
      hasResults: Boolean(current?.report),
      accession: state.accession || null,
      sampleName: current?.sampleName || null,
      species: state.species || null,
      selectedDbs: [...state.selectedDbs],
      shareUrl: buildShareUrl(),
    }),
    getShareUrl: () => buildShareUrl(),
    getDossier: () => current?.report?.getDossier?.() || null,
    getDossierMarkdown: () => {
      const d = current?.report?.getDossier?.();
      return d ? formatAiDossierMarkdown(d) : null;
    },
    getHamronizedTsv: () => current?.hamronizedTsv || null,
    async loadAndRunAccession(accession, { species = null, autorun = true } = {}) {
      const input = document.getElementById('run-accession');
      if (!input) throw new Error('Run accession input not found.');
      input.value = String(accession || '').trim();
      await doFetchRun({ speciesOverride: species });
      if (autorun && readsReady() && state.wasmReady && !state.running) {
        pushNav('wizard', 'review', 'fwd');
        await doRun();
      }
      return current?.report?.getDossier?.() || null;
    },
  };
  window.openpathogen = api;

  try {
    const mc = navigator.modelContext;
    if (mc && typeof mc.registerTool === 'function') {
      mc.registerTool({
        name: 'openpathogen_get_dossier',
        description: 'Return the de-identified, evidence-audited AI Dossier JSON for the active OpenPathogen browser run.',
        inputSchema: { type: 'object', properties: { format: { type: 'string', enum: ['json', 'markdown'] } } },
        execute: async ({ format = 'json' } = {}) => {
          const d = api.getDossier();
          if (!d) return { error: 'No completed analysis in the current tab.' };
          return format === 'markdown' ? { markdown: formatAiDossierMarkdown(d) } : d;
        },
      });
      mc.registerTool({
        name: 'openpathogen_profile_accession',
        description: 'Fetch a public ENA/SRA run accession locally in the browser, run OpenPathogen AMR/virulence profiling, and return the AI Dossier JSON.',
        inputSchema: {
          type: 'object',
          required: ['accession'],
          properties: {
            accession: { type: 'string', description: 'Public ENA/SRA run accession (SRR..., ERR..., DRR...)' },
            species: { type: 'string', description: 'Optional species override for PointFinder & CABBAGE' },
          },
        },
        execute: async ({ accession, species } = {}) => api.loadAndRunAccession(accession, { species: species || null, autorun: true }),
      });
    }
  } catch (_) { /* WebMCP optional */ }
}

// The hAMRonized TSV on its own, named for the sample, so the files of
// several runs can go straight into `hamronize summarize`.
function downloadHamronized() {
  if (!current) return;
  download(new Blob([current.hamronizedTsv], { type: 'text/tab-separated-values' }), `${current.sampleName}_hamronized.tsv`);
}

// Printing (the toolbar button or the browser's own Print) lays out the
// results page as a report: collapsed sections open, every table row shows,
// and the document title becomes the default PDF file name.
function setupPrint() {
  let restore = null;
  window.addEventListener('beforeprint', () => {
    if (!current || !document.getElementById('workspace').classList.contains('show-results')) return;
    const closed = state.nerdMode && currentView === 'results'
      ? [...document.querySelectorAll('#results .evidence details:not([open])')]
      : [];
    closed.forEach(d => { d.open = true; });
    const title = document.title;
    document.title = `openpathogen report - ${current.sampleName}`;
    restore = () => {
      closed.forEach(d => { d.open = false; });
      document.title = title;
    };
  });
  window.addEventListener('afterprint', () => {
    restore?.();
    restore = null;
  });
}

// Exact counts with thousands separators (515,164), never rounded to "515k".
function fmtCount(n) {
  return n == null ? '—' : Number(n).toLocaleString('en-US');
}

// Show the fluid openpathogen mark in the status bar, navbar, and favicon
// while a run is active. The analysis itself runs in Web Workers, so the
// animation stays smooth while KMA/fastp/Deacon/ARGjacent crunch.
function setRunning(on) {
  const card = document.getElementById('run');
  const btn = document.getElementById('btn-run');
  const reviewView = document.getElementById('review-view');
  const status = document.getElementById('run-status');
  const exampleBtn = document.getElementById('btn-example');
  if (exampleBtn) exampleBtn.disabled = on;
  const fetchBtn = document.getElementById('btn-fetch-run');
  if (fetchBtn) fetchBtn.disabled = on;
  if (card) card.classList.toggle('is-running', on);
  if (reviewView) reviewView.hidden = on;
  if (status) status.hidden = !on;
  if (!on) collapseLogs();
  if (btn) btn.textContent = on ? 'Running' : 'Run';
  setLogoRunning(on);
  renderWizardBar();
}

// ── Gene tables ──

// The gene (hits.js) a template of a result belongs to, as the template
// that names it or one whose reads were pooled into it.
function geneOf(result, thresholds, template) {
  const { called, partial } = classifyResult(result, thresholds);
  const genes = [...called, ...partial];
  return genes.find(g => g.template === template) || genes.find(g => g.members.some(m => m.template === template)) || null;
}

// Open the per-gene viewer inside the results window when a row is clicked,
// or when its gene button is activated from the keyboard.
function bindGeneViewer(area, sectionIndex, result) {
  if (!result.resTable) return;
  area.querySelectorAll('tr[data-template]').forEach(tr => {
    tr.addEventListener('click', (e) => {
      if (e.target.closest('a')) return; // links (CARD ARO) open on their own
      // Don't hijack a text selection drag.
      if (window.getSelection && String(window.getSelection()).length) return;
      openGeneRoute(sectionIndex, tr.dataset.template);
    });
  });
}

function attachContextToDownloads(dlFiles, context) {
  for (const k of [
    'argjacent_summary.tsv', 'argjacent_contexts.tsv', 'argjacent_flanks.fa',
    'argjacent_pairs.tsv', 'argjacent_flanks.json', 'argjacent.gfa',
    'argjacent_annotations.gff3', 'argjacent_annotations.tsv',
  ]) {
    delete dlFiles[k];
  }
  if (!context || context.skipped || context.error) return;
  if (context.summaryTsv) dlFiles['argjacent_summary.tsv'] = { data: context.summaryTsv, binary: false };
  if (context.contextsTsv) dlFiles['argjacent_contexts.tsv'] = { data: context.contextsTsv, binary: false };
  if (context.flanksFa) dlFiles['argjacent_flanks.fa'] = { data: context.flanksFa, binary: false };
  if (context.pairsTsv) dlFiles['argjacent_pairs.tsv'] = { data: context.pairsTsv, binary: false };
  if (context.flanksJson) dlFiles['argjacent_flanks.json'] = { data: context.flanksJson, binary: false };
  if (context.gfaText) dlFiles['argjacent.gfa'] = { data: context.gfaText, binary: false };
  if (context.annotations?.gff3Text) dlFiles['argjacent_annotations.gff3'] = { data: context.annotations.gff3Text, binary: false };
  if (context.annotations?.tsvText) dlFiles['argjacent_annotations.tsv'] = { data: context.annotations.tsvText, binary: false };
}

function renderArgjacentCard(context, offerOnDemand = false) {
  if (!context && offerOnDemand) {
    return `
    <details class="ev ev-qc ev-argj" open>
      <summary><span class="ev-name">Genomic context · ARGjacent ${esc(ARGJACENT_VERSION)}</span><span class="ev-meta">not run</span></summary>
      <div class="ev-body">
        <p class="opt-note">Reconstruct certified ±10 kb flanking DNA around the called genes directly from these paired-end reads, annotate all neighboring genes, and tag mobile genetic elements and plasmid replicons.</p>
        <div class="qc-dl">
          <button class="btn" type="button" data-argj-run>Reconstruct genomic context (ARGjacent)</button>
        </div>
      </div>
    </details>`;
  }
  if (!context) return '';
  if (context.error) {
    return `
    <details class="ev ev-qc ev-argj" open>
      <summary><span class="ev-name">Genomic context · ARGjacent ${esc(ARGJACENT_VERSION)}</span><span class="ev-meta ev-failed">failed</span></summary>
      <div class="ev-body"><p class="qc-verdict qc-warn">Genomic context reconstruction failed (${esc(context.error)}). Gene calls are unaffected.</p></div>
    </details>`;
  }
  if (context.skipped) {
    return `
    <details class="ev ev-qc ev-argj">
      <summary><span class="ev-name">Genomic context · ARGjacent ${esc(ARGJACENT_VERSION)}</span><span class="ev-meta">no called genes</span></summary>
      <div class="ev-body"><p class="opt-note">No called resistance or virulence genes were detected to reconstruct flanking context around.</p></div>
    </details>`;
  }
  const nGenes = context.targets?.length || 0;
  const ast = context.annotations?.stats || null;
  const metaBits = [
    `${fmtCount(context.nContexts || 0)} context${context.nContexts === 1 ? '' : 's'}`,
    `${fmtCount(context.nCertain1kb || 0)} ≥1 kb certified`,
  ];
  if (ast && ast.features > 0) metaBits.push(`${fmtCount(ast.features)} annotated feature${ast.features === 1 ? '' : 's'}`);
  const meta = metaBits.join(' · ');
  return `
    <details class="ev ev-qc ev-argj">
      <summary><span class="ev-name">Genomic context · ARGjacent ${esc(ARGJACENT_VERSION)}</span><span class="ev-meta">${esc(meta)}</span></summary>
      <div class="ev-body">
        <div class="qc-grid">
          <div class="qc-cell"><span class="qc-val">${fmtCount(nGenes)}</span><span class="qc-key">genes extended</span></div>
          <div class="qc-cell"><span class="qc-val">${fmtCount(context.nContexts || 0)}</span><span class="qc-key">flanking contexts</span></div>
          <div class="qc-cell"><span class="qc-val">${fmtCount(context.nCertain1kb || 0)}</span><span class="qc-key">certified ≥1 kb</span></div>
          <div class="qc-cell"><span class="qc-val">${fmtCount(context.nPairs || 0)}</span><span class="qc-key">two-sided pairs</span></div>
          ${ast ? `<div class="qc-cell"><span class="qc-val">${fmtCount(ast.orfs || 0)}</span><span class="qc-key">flanking ORFs</span></div>` : ''}
          ${ast ? `<div class="qc-cell"><span class="qc-val">${fmtCount(ast.mgeHits || 0)}</span><span class="qc-key">MGE / plasmid hits</span></div>` : ''}
        </div>
        <div class="qc-dl">
          <span class="qc-dl-label">ARGjacent output</span>
          ${context.annotations?.tsvText ? '<button class="qc-dl-btn" type="button" data-argj-dl="annot_tsv">annotations.tsv ↓</button>' : ''}
          ${context.annotations?.gff3Text ? '<button class="qc-dl-btn" type="button" data-argj-dl="gff3">annotations.gff3 ↓</button>' : ''}
          <button class="qc-dl-btn" type="button" data-argj-dl="summary">summary.tsv ↓</button>
          <button class="qc-dl-btn" type="button" data-argj-dl="flanks">flanks.fa ↓</button>
          <button class="qc-dl-btn" type="button" data-argj-dl="contexts">contexts.tsv ↓</button>
          <button class="qc-dl-btn" type="button" data-argj-dl="pairs">pairs.tsv ↓</button>
          <button class="qc-dl-btn" type="button" data-argj-dl="json">flanks.json ↓</button>
          <button class="qc-dl-btn" type="button" data-argj-dl="gfa">argjacent.gfa ↓</button>
        </div>
        <p class="opt-note">Click any detected gene above and open its <b>Context</b> tab to view the certified flanking stretch, annotated neighboring genes, and mobile-element tags.</p>
      </div>
    </details>`;
}

function bindArgjacentCard(area) {
  const slot = area.querySelector('#argj-card-slot');
  if (!slot) return;
  slot.addEventListener('click', async (e) => {
    const dlBtn = e.target.closest('[data-argj-dl]');
    if (dlBtn && current?.context) {
      const c = current.context;
      const map = {
        gfa: [c.gfaText, `${current.sampleName}_argjacent.gfa`, 'text/plain'],
        gff3: [c.annotations?.gff3Text, `${current.sampleName}_argjacent_annotations.gff3`, 'text/plain'],
        annot_tsv: [c.annotations?.tsvText, `${current.sampleName}_argjacent_annotations.tsv`, 'text/tab-separated-values'],
        summary: [c.summaryTsv, `${current.sampleName}_argjacent_summary.tsv`, 'text/tab-separated-values'],
        contexts: [c.contextsTsv, `${current.sampleName}_argjacent_contexts.tsv`, 'text/tab-separated-values'],
        pairs: [c.pairsTsv, `${current.sampleName}_argjacent_pairs.tsv`, 'text/tab-separated-values'],
        flanks: [c.flanksFa, `${current.sampleName}_argjacent_flanks.fa`, 'text/plain'],
        json: [c.flanksJson, `${current.sampleName}_argjacent_flanks.json`, 'application/json'],
      };
      const item = map[dlBtn.dataset.argjDl];
      if (item && item[0] != null) download(new Blob([item[0]], { type: item[2] }), item[1]);
      return;
    }
    const runBtn = e.target.closest('[data-argj-run]');
    if (runBtn && current && !state.running) {
      const files = current.analysisFiles?.length === 2 ? current.analysisFiles : [state.files.r1, state.files.r2];
      if (!files[0] || !files[1]) return;
      runBtn.disabled = true;
      runBtn.innerHTML = '<span class="spinner"></span>Running ARGjacent…';
      setLogoRunning(true);
      let wakeLock = null;
      const createdTmp = !activeTmpRun;
      try {
        if (!activeTmpRun) activeTmpRun = await acquireTmpRun();
        wakeLock = await acquireWakeLock();
        const ctx = await runArgjacentForResults(files, current.results, current.thresholds, {
          sampleName: current.sampleName,
          tmpRunId: activeTmpRun?.id || null,
          onProgress: (txt) => { runBtn.innerHTML = `<span class="spinner"></span>${esc(txt)}`; },
          log: (msg, level) => term.push(msg, level),
        });
        current.context = ctx;
        state.runContext = true;
        renderChoiceSteps();
        syncUrl();
        attachContextToDownloads(current.dlFiles, ctx);
        current.report?.setContext?.(ctx);
        refreshTableContextBadges(area, ctx);
        slot.innerHTML = renderArgjacentCard(ctx, false);
      } catch (err) {
        const failed = { error: err.message };
        current.context = failed;
        current.report?.setContext?.(failed);
        slot.innerHTML = renderArgjacentCard(failed, false);
        term.push('ARGjacent error: ' + err.message, 'error');
      } finally {
        setLogoRunning(false);
        if (createdTmp) releaseActiveTmpRun();
        try { await wakeLock?.release(); } catch (_) {}
      }
    }
  });
}

// PointFinder's rows open the gene viewer inside the results window.
function bindTemplateViewer(area, sectionIndex, result) {
  if (!result.resTable) return;
  area.querySelectorAll('tr[data-template]').forEach(tr => {
    tr.addEventListener('click', (e) => {
      if (e.target.closest('a')) return;
      if (window.getSelection && String(window.getSelection()).length) return;
      openGeneRoute(sectionIndex, tr.dataset.template);
    });
  });
}

// A PointFinder gene for the viewer: its listed positions, how many were
// read, the mutations on it (on any copy, for an rRNA gene), and every
// curated position call on it (shown in Nerd mode's Positions tab).
function pointGene(ev, template) {
  const g = ev?.genes.find(x => x.template === template);
  if (!g) return null;
  const on = (m) => (g.rna ? m.locus === g.locus : m.template === template);
  const mutations = [...ev.found, ...ev.needs, ...ev.minority, ...ev.caution, ...ev.otherChanges].filter(on);
  const calls = (ev.calls || []).filter(c => (g.rna ? c.row.locus === g.locus : c.row.template === template));
  return { rows: g.rows, determined: g.determined, rna: g.rna, mutations, calls };
}

// The PointFinder table: one row per gene of the species, with how many of
// its curated positions the reads cover and the mutations found, genes with
// mutations first. Each mutation's antibiotics are its tooltip.
function renderPointSection(r, i) {
  const ev = r.pointfinder;
  const ok = r.exitCode === 0 && !!ev;
  const name = `PointFinder ${r.pointfinderVersion || ''}`.trim() + (ev ? ` · ${ev.label}` : '');
  const n = ev ? ev.found.length : 0;
  const meta = !ok ? 'failed'
    : `${n} mutation${n === 1 ? '' : 's'}${ev.minority.length ? `, ${ev.minority.length} in some reads` : ''}${ev.otherChanges.length ? `, ${ev.otherChanges.length} not in the table` : ''}${ev.caution.length ? `, ${ev.caution.length} to use with caution` : ''}`;
  let body;
  if (!ok) {
    body = `<p class="empty">This step failed${r.pointfinderError ? ` (${esc(r.pointfinderError)})` : ''}. Open the Run log below for details.</p>`;
  } else {
    const byGene = new Map();
    for (const m of [...ev.found, ...ev.needs, ...ev.minority, ...ev.caution, ...ev.otherChanges]) {
      if (!byGene.has(m.template)) byGene.set(m.template, []);
      byGene.get(m.template).push(m);
    }
    const rank = (g) => (g.found ? 0 : byGene.has(g.template) ? 1 : g.read ? 2 : 3);
    const genes = [...ev.genes].sort((a, b) => rank(a) - rank(b) || a.gene.localeCompare(b.gene));
    let rows = '';
    for (const g of genes) {
      const muts = (byGene.get(g.template) || []).map(m => {
        const label = m.protein || m.name;
        const tag = m.status === 'minority' ? ` (${Math.round(100 * m.share)}% of reads)`
          : m.status === 'needs' ? ' (alone)' : m.status === 'caution' ? ' (use with caution)'
            : m.status === 'other' ? ' (not in the table)' : '';
        const title = `${m.name}${m.codon ? ` (${m.codon})` : ''}: ${m.status === 'other' ? 'at a codon listed for ' : ''}${m.antibiotics.join(', ').toLowerCase() || 'no antibiotic listed'}`
          + ` · ${m.depth}× depth${m.share != null ? `, ${Math.round(100 * m.share)}% of reads` : ''}`
          + (m.status === 'needs' ? `. PointFinder counts it only with ${m.requires}.` : '')
          + (m.status === 'caution' ? '. PointFinder lists it as under development, and AMRFinderPlus does not curate it.' : '')
          + (m.status === 'other' ? `. PointFinder lists ${listedAt(m)} at this codon, not this change.` : '');
        return `<span class="pf-mut${m.status === 'found' ? '' : ' pf-mut-' + m.status}" title="${esc(title)}">${esc(label + tag)}</span>`;
      }).join(', ');
      const plain = (byGene.get(g.template) || []).map(m => m.protein || m.name).join(', ');
      const notFound = g.read ? '' : ' <span class="rep-tag rep-tag-muted" title="Under 80% of the gene is identical to the reads, or no reads reach it: its positions are not read">not found</span>';
      rows += `<tr data-template="${esc(g.template)}"${g.read ? '' : ' class="row-partial"'}>`
        + `<td data-k="gene" data-v="${esc(g.gene)}"><button type="button" class="gv-link" title="${esc(g.template)}">${esc(g.gene)}</button>${notFound}</td>`
        + `<td data-k="id" data-v="${g.identity ?? ''}">${fmtNum(g.identity, 1, '%')}</td>`
        + `<td data-k="cov" data-v="${g.coverage ?? ''}">${fmtNum(g.coverage, 1, '%')}</td>`
        + `<td data-k="depth" data-v="${g.depth ?? ''}">${fmtNum(g.depth, 1, '×')}</td>`
        + `<td data-k="pos" data-v="${g.rows ? g.determined / g.rows : ''}">${g.rows ? `${g.determined} of ${g.rows}` : ''}</td>`
        + `<td data-k="mut" data-v="${esc(plain)}" class="fn">${muts || '<span class="muted">none</span>'}</td></tr>`;
    }
    const cols = [
      { key: 'gene', label: 'Gene', width: 150 },
      { key: 'id', label: 'Identity', width: 90, title: 'Identical bases over the whole reference (KMA Template_Identity), the measure of PointFinder’s 80% gene filter' },
      { key: 'cov', label: 'Coverage', width: 96, title: 'Part of the reference the reads cover (KMA Template_Coverage)' },
      { key: 'depth', label: 'Depth', width: 80 },
      { key: 'pos', label: 'Positions read', width: 116, title: 'Curated positions of the gene with enough reads to tell the base' },
      { key: 'mut', label: 'Mutations' },
    ];
    const head = cols.map(c => `<th data-key="${c.key}" aria-sort="none"${c.title ? ` title="${esc(c.title)}"` : ''}><button type="button" class="th-sort">${esc(c.label)}<span class="arr" aria-hidden="true">↕</span></button></th>`).join('');
    const sm = ev.speciesMatch;
    const speciesNote = sm.total && sm.matched < sm.total / 2
      ? `<p class="qc-verdict qc-warn">Only ${sm.matched} of the ${sm.total} ${esc(ev.label)} genes PointFinder holds are in the reads. Check that the species is right, or that the sample holds enough of it; mutations are only read on genes that are there.</p>`
      : '';
    body = speciesNote
      + `<div class="table-wrap"><table class="res-table"><colgroup>${cols.map(c => (c.width ? `<col style="width:${c.width}px">` : '<col>')).join('')}</colgroup><thead><tr>${head}</tr></thead><tbody>${rows}</tbody></table></div>`
      + `<p class="opt-note">${ev.read} of the ${ev.screened} positions in PointFinder’s ${esc(ev.label)} table could be read: a position counts as read with at least ${ev.nanopore ? POINT_CALL.minDepth.nanopore : POINT_CALL.minDepth.illumina} reads, most of them agreeing. A mutation in some of the reads is listed with its share. The ZIP has the mutations (pointfinder_results.tsv) and every position as read, with the reason when it could not be (pointfinder_positions.tsv).</p>`;
  }
  return `
    <details class="ev comp-section ev-point" data-section="${i}"${ok ? '' : ' open'}>
      <summary><span class="ev-name">Point mutations · ${esc(name)}</span><span class="ev-meta${ok ? '' : ' ev-failed'}">${meta}</span></summary>
      <div class="ev-body">${body}</div>
    </details>`;
}

const fmtNum = (v, digits, suffix) => {
  const x = parseFloat(v);
  return Number.isFinite(x) ? x.toFixed(digits) + suffix : '';
};

// Gene | what it does | identity | coverage | depth. Called genes first,
// then partial ones. Identity is over the aligned part of the gene (KMA's
// Query_Identity), coverage over its full length; for a gene whose reads KMA
// divided between sister alleles, both are of the pooled reads against the
// closest allele (hits.js). A called gene with a warning from its reads is
// marked "check alignment". The raw template name is the gene button's
// tooltip and the gene viewer's subtitle.
function contextBadgeForTemplate(context, db, template) {
  const gCtx = lookupGeneContext(context, db, template);
  const cls = gCtx?.classification;
  if (!cls?.badge) return '';
  const toneCls = cls.tone && cls.tone !== 'muted' ? ` rep-tag-ctx-${esc(cls.tone)}` : ' rep-tag-muted';
  const tip = cls.evidence?.length ? `${cls.call} (${cls.evidence.join(', ')})` : cls.call;
  return ` <span class="rep-tag gv-ctx-badge${toneCls}" title="${esc(tip)}">${esc(cls.badge)}</span>`;
}

function refreshTableContextBadges(area, context) {
  if (!current?.results) return;
  current.results.forEach((r, i) => {
    if (!r || r.database === 'pointfinder') return;
    const sec = area.querySelector(`[data-section="${i}"]`);
    if (!sec) return;
    sec.querySelectorAll('tr[data-template]').forEach((tr) => {
      const cell = tr.querySelector('td[data-k="gene"]');
      if (!cell) return;
      cell.querySelectorAll('.gv-ctx-badge').forEach(el => el.remove());
      if (tr.classList.contains('row-partial')) return;
      const html = contextBadgeForTemplate(context, r.database, tr.dataset.template);
      if (html) cell.insertAdjacentHTML('beforeend', html);
    });
  });
}

const AB_REASON_TIPS = {
  intrinsic: 'Intrinsic to species (excluded from acquired resistance abundance)',
  otherCard: 'No drug class in ResFinder (excluded from acquired resistance abundance)',
  partial: 'Partial hit (excluded from compositional abundance)',
};

function refreshTableAbundance(area, tableAbundance) {
  if (!current?.results || !tableAbundance) return;
  current.results.forEach((r, i) => {
    if (!r || r.database === 'pointfinder') return;
    const sec = area.querySelector(`[data-section="${i}"]`);
    if (!sec) return;
    sec.querySelectorAll('tr[data-template]').forEach((tr) => {
      const entry = tableAbundance.get(`${i}\0${tr.dataset.template}`);
      const ab = entry?.ab || null;
      const reasonTip = entry?.reason ? (AB_REASON_TIPS[entry.reason] || '') : '';
      const tdRel = tr.querySelector('td[data-k="rel"]');
      if (tdRel) {
        if (ab?.rel != null) {
          tdRel.dataset.v = String(ab.rel);
          tdRel.textContent = fmtRel(ab.rel);
          tdRel.title = '';
        } else {
          tdRel.dataset.v = '';
          tdRel.textContent = '—';
          tdRel.title = reasonTip;
        }
      }
      const tdClr = tr.querySelector('td[data-k="clr"]');
      if (tdClr) {
        if (ab?.clr != null && !ab.clrSingleton) {
          tdClr.dataset.v = String(ab.clr);
          tdClr.textContent = fmtClr(ab.clr);
          tdClr.title = '';
        } else {
          tdClr.dataset.v = '';
          tdClr.textContent = '—';
          tdClr.title = ab?.clrSingleton
            ? `CLR requires at least 2 detected ${entry.pool === 'vf' ? 'virulence factors' : 'resistance genes'}`
            : reasonTip;
        }
      }
    });
  });
}

function renderResTable(called, partial, result, context = null) {
  const db = result.database;
  const ms = mapstatOf(result);
  const hitFpkm = (h) => {
    if (!(ms.totalFragments > 0)) return null;
    const len = parseFloat(h.row?.Template_length) || h.evidence?.n || 0;
    if (!(len > 0)) return null;
    const members = h.members?.length ? h.members.map(x => x.template) : [h.row.Template];
    let frags = 0;
    for (const t of members) {
      const mr = ms.rows.get(String(t).trim());
      if (mr) frags += Number(mr.fragmentCountAln ?? mr.fragmentCount) || 0;
    }
    return (frags * 1e9) / (len * ms.totalFragments);
  };
  const fpkmMap = new Map([...called, ...partial].map(h => [h, hitFpkm(h)]));
  const showFpkm = [...fpkmMap.values()].some(v => v != null && Number.isFinite(v));
  const poolLabel = db === 'vfdb_core' ? 'detected virulence factors' : 'acquired resistance genes';

  const cols = [
    { key: 'gene', label: 'Gene', width: 146 },
    { key: 'fn', label: db === 'vfdb_core' ? 'Virulence factor' : 'Class & antibiotics' },
    { key: 'id', label: 'Id', width: 60, title: 'Identical bases over the aligned part of the gene (KMA Query_Identity)' },
    { key: 'cov', label: 'Cov', width: 62, title: 'Aligned part of the gene over its full length (KMA Template_Coverage)' },
    { key: 'depth', label: 'Depth', width: 62 },
    { key: 'rel', label: 'Rel. %', width: 64, title: `Gene-length-adjusted relative abundance (% of ${poolLabel}, TPM-equivalent)` },
    ...(showFpkm ? [{ key: 'fpkm', label: 'FPKM', width: 62, title: 'Fragments per kilobase per million input fragments' }] : []),
    { key: 'clr', label: 'CLR', width: 58, title: `Centered log-ratio: ln(depth / geometric mean of ${poolLabel})` },
  ];
  let html = '<div class="table-wrap"><table class="res-table"><colgroup>';
  for (const c of cols) html += c.width ? `<col style="width:${c.width}px">` : '<col>';
  html += '</colgroup><thead><tr>';
  for (const c of cols) {
    html += `<th data-key="${c.key}" aria-sort="none"${c.title ? ` title="${esc(c.title)}"` : ''}><button type="button" class="th-sort">${esc(c.label)}<span class="arr" aria-hidden="true">↕</span></button></th>`;
  }
  html += '</tr></thead><tbody>';

  for (const h of [...called, ...partial]) {
    const { row, status } = h;
    const hit = describeHit(row.Template, db, row);
    let fn = esc(describeFunction(hit));
    if (db === 'card_homolog') {
      if (!fn) fn = '<span class="muted">No drug class in ResFinder</span>';
      const url = cardAroUrl(hit.aro);
      if (url) fn += ` · <a href="${url}" target="_blank" rel="noopener">ARO:${esc(hit.aro)}</a>`;
    }
    const warnings = status === 'called' ? (h.warnings || []) : [];
    const phrase = partialPhrase(h);
    const partialTitle = h.by === 'alignment'
      ? `Only part of the gene aligns well: ${Math.round(100 * (h.check?.goodFraction || 0))}% at ${(100 * (h.check?.goodIdentity || 0)).toFixed(1)}% identity${phrase ? `; ${phrase}` : ''}.`
      : h.by === 'stop' || h.by === 'frameshift' ? `The whole gene is there, but ${phrase}. ${h.warnings?.[0] || ''}`
        : `Found at the identity threshold, but covering less of the gene than the coverage threshold asks${phrase ? `: ${phrase}` : ''}.`;
    const tag = h.by === 'stop' ? 'stop codon' : h.by === 'frameshift' ? 'frameshift' : 'partial';
    const pooledFrom = h.pooled && h.members?.length > 1 ? ` (with the reads of ${h.members.slice(1).map(m => m.template).join(', ')})` : '';
    const ctxMark = status === 'called' ? contextBadgeForTemplate(context, db, row.Template) : '';
    const marks = (status === 'partial'
      ? ` <span class="rep-tag rep-tag-muted" title="${esc(partialTitle)}">${tag}</span>` : '')
      + ctxMark
      + (warnings.length ? ` <span class="rep-tag rep-tag-warn" title="${esc(warnings.join(' '))} Open the gene to see its reads.">check alignment</span>` : '');
    const n = h.numbers || {};
    const fpkmVal = fpkmMap.get(h);
    const cells = {
      gene: [hit.name, `<button type="button" class="gv-link" title="${esc(row.Template + pooledFrom)}">${esc(hit.name)}</button>${marks}`],
      fn: [describeFunction(hit), fn],
      id: [n.identity, fmtNum(n.identity, 1, '%')],
      cov: [n.coverage, fmtNum(n.coverage, 1, '%')],
      depth: [n.depth, fmtNum(n.depth, 1, '×')],
      rel: [null, '—'],
      fpkm: [fpkmVal, fpkmVal != null ? fmtFpkm(fpkmVal) : '—'],
      clr: [null, '—'],
    };
    html += `<tr data-template="${esc(row.Template || '')}"${status === 'partial' ? ' class="row-partial"' : ''}>`;
    for (const c of cols) {
      const [v, inner] = cells[c.key];
      html += `<td data-k="${c.key}" data-v="${esc(v ?? '')}"${c.key === 'fn' ? ' class="fn"' : ''}>${inner}</td>`;
    }
    html += '</tr>';
  }
  return html + '</tbody></table></div>';
}

function bindSort(area) {
  const table = area.querySelector('.res-table');
  if (!table) return;
  const tbody = table.querySelector('tbody');
  let sortKey = null, sortDir = 1;
  table.querySelectorAll('th').forEach(th => {
    th.querySelector('.th-sort')?.addEventListener('click', () => {
      const key = th.dataset.key;
      sortDir = (sortKey === key) ? -sortDir : 1;
      sortKey = key;
      table.querySelectorAll('th').forEach(h => {
        const on = h === th;
        h.classList.toggle('sort', on);
        h.setAttribute('aria-sort', on ? (sortDir > 0 ? 'ascending' : 'descending') : 'none');
        const arr = h.querySelector('.arr');
        if (arr) arr.textContent = on ? (sortDir > 0 ? '↑' : '↓') : '↕';
      });
      const rows = [...tbody.querySelectorAll('tr[data-template]')];
      rows.sort((a, b) => {
        const av = a.querySelector(`td[data-k="${key}"]`)?.dataset.v || '';
        const bv = b.querySelector(`td[data-k="${key}"]`)?.dataset.v || '';
        const an = parseFloat(av), bn = parseFloat(bv);
        const numeric = !isNaN(an) && !isNaN(bn) && av.trim() !== '' && bv.trim() !== '';
        const cmp = numeric ? (an - bn) : av.localeCompare(bv);
        return cmp * sortDir;
      });
      rows.forEach(r => tbody.appendChild(r));
    });
  });
}

function bindColumnResize(area) {
  const table = area.querySelector('.res-table');
  if (!table) return;
  const colgroup = table.querySelector('colgroup');
  if (!colgroup) return;
  const cols = [...colgroup.querySelectorAll('col')];

  table.querySelectorAll('th').forEach((th, i) => {
    if (i >= cols.length) return;
    const handle = document.createElement('div');
    handle.className = 'resize-handle';
    th.appendChild(handle);

    let startX, startWidth;
    handle.addEventListener('mousedown', (e) => {
      e.preventDefault();
      e.stopPropagation();
      startX = e.pageX;
      startWidth = th.offsetWidth;
      handle.classList.add('active');

      const onMove = (e) => {
        const diff = e.pageX - startX;
        const newWidth = Math.max(40, startWidth + diff);
        cols[i].style.width = newWidth + 'px';
      };
      const onUp = () => {
        handle.classList.remove('active');
        document.removeEventListener('mousemove', onMove);
        document.removeEventListener('mouseup', onUp);
      };
      document.addEventListener('mousemove', onMove);
      document.addEventListener('mouseup', onUp);
    });
    // A click on the handle must not sort the column.
    handle.addEventListener('click', (e) => e.stopPropagation());
  });
}

// Opens an HTML report (fastp's) in a new tab. Through the service worker it
// gets a URL of its own, served with a policy that lets its inline scripts
// and plotting library run (sw.js); without a worker, a blob URL.
async function openHtmlReport(html) {
  // fastp's report loads Plotly from opengene.org over plain http (blocked
  // on an https page) with cdn.plot.ly as a fallback; both are swapped for
  // the vendored copy, so the report needs nothing beyond this origin.
  html = html.replace(/https?:\/\/(?:opengene\.org|cdn\.plot\.ly)\/plotly-1\.2\.0\.min\.js/g,
    new URL('js/vendor/plotly-1.2.0.min.js', document.baseURI).href);
  const sw = navigator.serviceWorker?.controller;
  if (sw) {
    const id = Date.now().toString(36) + Math.random().toString(36).slice(2, 8);
    const stored = await new Promise((resolve) => {
      const ch = new MessageChannel();
      const timer = setTimeout(() => resolve(false), 3000);
      ch.port1.onmessage = (e) => { clearTimeout(timer); resolve(e.data?.ok === true); };
      try { sw.postMessage({ type: 'store-report', id, html }, [ch.port2]); } catch (_) { clearTimeout(timer); resolve(false); }
    });
    if (stored) {
      window.open(`reports/${id}.html`, '_blank', 'noopener');
      return;
    }
  }
  const url = URL.createObjectURL(new Blob([html], { type: 'text/html' }));
  window.open(url, '_blank', 'noopener');
  setTimeout(() => URL.revokeObjectURL(url), 60_000);
}

function download(blob, name) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 10_000);
}

function esc(s) {
  return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}
