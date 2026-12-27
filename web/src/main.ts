import './styles.css';
import { COPY, type Lang } from './i18n';
import {
  icc3pl,
  INEP_MT_INTERCEPT,
  INEP_MT_SLOPE,
  scoreSingleEap,
  type DatasetMeta,
  type ItemMeta,
} from './irt/engine';
import type { WorkerRequest, WorkerResponse } from './irt/worker';
import {
  escapeHtml,
  renderGroupedBarChart,
  renderScatterChart,
  renderSignedErrorChart,
  type BarGroup,
} from './charts';

interface ModelMetrics {
  mae: number;
  mae_sd?: number;
  bias?: number;
  top1_mae: number;
  top1_mae_sd?: number;
}

interface ExpData {
  exp12: {
    n_seeds: number;
    srs: Record<string, Record<string, ModelMetrics>>;
    biased_poisoned: Record<string, { genuine_bias_pts: number } & Record<string, ModelMetrics>>;
  };
  exp17: {
    target_years: number[];
    areas: string[];
    n_seeds: number;
    avg_speedup_m3_vs_m2: number;
    eval: Record<
      string,
      Record<
        string,
        Record<
          string,
          {
            genuine_bias_pts: number;
            w_bias_mean: number;
            models: Record<string, ModelMetrics>;
          }
        >
      >
    >;
    structural_2021: Record<
      string,
      Record<
        string,
        {
          genuine_bias_pts: number;
          w_bias_mean: number;
          models: Record<string, ModelMetrics>;
        }
      >
    >;
  };
}

const BASE = import.meta.env.BASE_URL;

// App state
const state = {
  lang: detectInitialLang(),
  meta: null as DatasetMeta | null,
  exp: null as ExpData | null,
  // Starters ICC
  iccA: 1.4,
  iccBEnem: 620,
  iccC: 0.2,
  // Starters coherence (44 items sorted by official b)
  sortedItems: [] as ItemMeta[],
  hits: new Uint8Array(44),
  // Live IRT Lab
  datasetLoaded: false,
  datasetLoading: false,
  labRunning: false,
  labProgressText: '',
  labProgressPct: 0,
  labNCal: 2500,
  labBias: 1.0,
  labPoison: 0.15,
  labSeed: 42,
  labResult: null as Extract<WorkerResponse, { type: 'result' }> | null,
  // Exp 12 controls
  exp12Regime: 'biased_poisoned' as 'biased_poisoned' | 'srs',
  exp12Metric: 'mae' as 'mae' | 'top1_mae',
  // Exp 17 controls
  exp17Year: 'all' as string,
  exp17Area: 'all' as string,
  exp17Metric: 'mae' as 'mae' | 'top1_mae',
  exp17StructArea: 'MT' as 'MT' | 'LC',
  swReady: false,
};

let irtWorker: Worker | null = null;

function detectInitialLang(): Lang {
  const params = new URLSearchParams(window.location.search);
  const q = params.get('lang');
  if (q === 'pt-BR' || q === 'pt') return 'pt-BR';
  if (q === 'en') return 'en';
  const saved = localStorage.getItem('enemona-lang');
  if (saved === 'pt-BR' || saved === 'en') return saved;
  return navigator.language.toLowerCase().startsWith('pt') ? 'pt-BR' : 'en';
}

function setLang(lang: Lang): void {
  state.lang = lang;
  localStorage.setItem('enemona-lang', lang);
  document.documentElement.lang = lang;
  renderAll();
}

function applyCoherencePreset(kind: 'coherent' | 'incoherent' | 'mixed'): void {
  const n = state.sortedItems.length;
  state.hits = new Uint8Array(n);
  if (kind === 'coherent') {
    for (let i = 0; i < 22 && i < n; i++) state.hits[i] = 1;
  } else if (kind === 'incoherent') {
    for (let i = Math.max(0, n - 22); i < n; i++) state.hits[i] = 1;
  } else {
    for (let i = 0; i < n; i += 2) state.hits[i] = 1;
  }
}

async function init(): Promise<void> {
  document.documentElement.lang = state.lang;
  registerServiceWorker();

  const [metaRes, expRes] = await Promise.all([
    fetch(`${BASE}data/enem_2021_mt_meta.json`),
    fetch(`${BASE}data/experiments.json`),
  ]);
  state.meta = (await metaRes.json()) as DatasetMeta;
  state.exp = (await expRes.json()) as ExpData;

  state.sortedItems = [...state.meta.items].sort((x, y) => x.b - y.b);
  applyCoherencePreset('coherent');

  renderAll();
}

function registerServiceWorker(): void {
  if ('serviceWorker' in navigator && import.meta.env.PROD) {
    navigator.serviceWorker
      .register(`${BASE}sw.js`)
      .then(() => {
        state.swReady = true;
        const badge = document.getElementById('pwa-badge');
        if (badge) badge.textContent = COPY[state.lang].footer.offlineReady;
      })
      .catch(() => {});
  }
}

function ensureWorker(): Worker {
  if (!irtWorker) {
    irtWorker = new Worker(new URL('./irt/worker.ts', import.meta.url), { type: 'module' });
    irtWorker.onmessage = (ev: MessageEvent<WorkerResponse>) => {
      const msg = ev.data;
      if (msg.type === 'loaded') {
        state.datasetLoading = false;
        state.datasetLoaded = true;
        renderLabSection();
      } else if (msg.type === 'progress') {
        const half = msg.phase === 'naive' ? 0 : 50;
        state.labProgressPct = Math.round(half + (msg.iter / msg.total) * 50);
        state.labProgressText = `${msg.phase === 'naive' ? 'Naive MML' : 'Robust MML'} · iter ${msg.iter}/${msg.total}`;
        updateLabProgressDom();
      } else if (msg.type === 'result') {
        state.labRunning = false;
        state.labProgressPct = 100;
        state.labResult = msg;
        renderLabSection();
      } else if (msg.type === 'error') {
        state.datasetLoading = false;
        state.labRunning = false;
        state.labProgressText = `Error: ${msg.message}`;
        renderLabSection();
      }
    };
  }
  return irtWorker;
}

async function load25kDataset(): Promise<void> {
  if (!state.meta || state.datasetLoading || state.datasetLoaded) return;
  state.datasetLoading = true;
  renderLabSection();
  const res = await fetch(`${BASE}data/enem_2021_mt_25k.bin`);
  const buffer = await res.arrayBuffer();
  const worker = ensureWorker();
  const req: WorkerRequest = { type: 'load', buffer, meta: state.meta };
  worker.postMessage(req, [buffer]);
}

function runLabCalibration(): void {
  if (!state.datasetLoaded || state.labRunning) return;
  state.labRunning = true;
  state.labProgressPct = 2;
  state.labProgressText = 'Starting EM…';
  renderLabSection();
  const worker = ensureWorker();
  const req: WorkerRequest = {
    type: 'run',
    nCal: state.labNCal,
    biasStrength: state.labBias,
    poisonFrac: state.labPoison,
    seed: state.labSeed,
  };
  worker.postMessage(req);
}

function updateLabProgressDom(): void {
  const fill = document.getElementById('lab-progress-fill');
  const txt = document.getElementById('lab-progress-text');
  if (fill) fill.style.width = `${state.labProgressPct}%`;
  if (txt) txt.textContent = state.labProgressText;
}

function renderAll(): void {
  const t = COPY[state.lang];
  document.title = t.metaTitle;
  const root = document.getElementById('app');
  if (!root) return;

  root.innerHTML = `
    <header class="topbar">
      <div class="topbar-inner">
        <a class="brand" href="#">enemona</a>
        <nav class="nav-links" aria-label="Primary">
          <a href="#starters">${t.nav.starters}</a>
          <a href="#lab">${t.nav.lab}</a>
          <a href="#exp12">${t.nav.exp12}</a>
          <a href="#exp17">${t.nav.exp17}</a>
        </nav>
        <div class="lang-switch" role="group" aria-label="Language">
          <button id="lang-en" class="${state.lang === 'en' ? 'active' : ''}">EN</button>
          <button id="lang-pt" class="${state.lang === 'pt-BR' ? 'active' : ''}">PT-BR</button>
        </div>
      </div>
    </header>

    <main>
      <section id="hero">
        <p class="kicker">${t.hero.kicker}</p>
        <h1>${t.hero.title}</h1>
        <p class="lead">${t.hero.subtitle}</p>
        <p class="scope-note">${t.hero.scopeNote}</p>
        <div class="stats-strip">
          <div class="stat-item">
            <div class="stat-value">32.3 pts</div>
            <div class="stat-label">${t.hero.stat1Label}</div>
            <div class="stat-sub">${t.hero.stat1Sub}</div>
          </div>
          <div class="stat-item">
            <div class="stat-value">21.6 pts</div>
            <div class="stat-label">${t.hero.stat2Label}</div>
            <div class="stat-sub">${t.hero.stat2Sub}</div>
          </div>
          <div class="stat-item">
            <div class="stat-value">2.01×</div>
            <div class="stat-label">${t.hero.stat3Label}</div>
            <div class="stat-sub">${t.hero.stat3Sub}</div>
          </div>
        </div>
      </section>

      <section id="starters"></section>
      <section id="lab"></section>
      <section id="exp12"></section>
      <section id="exp17"></section>
    </main>

    <footer>
      <span>${t.footer.text}</span>
      <span id="pwa-badge">${state.swReady ? t.footer.offlineReady : ''}</span>
    </footer>
  `;

  document.getElementById('lang-en')?.addEventListener('click', () => setLang('en'));
  document.getElementById('lang-pt')?.addEventListener('click', () => setLang('pt-BR'));

  renderStartersSection();
  renderLabSection();
  renderExp12Section();
  renderExp17Section();
}

/* ---------------- Section 1: IRT for Starters ---------------- */

function renderStartersSection(): void {
  const el = document.getElementById('starters');
  if (!el) return;
  const t = COPY[state.lang].starters;

  el.innerHTML = `
    <h2>${t.title}</h2>
    <p class="lead">${t.lead}</p>
    <p>${t.p1}</p>
    <p>${t.p2}</p>

    <h3>${t.iccTitle}</h3>
    <p>${t.iccDesc}</p>
    <div class="slider-grid">
      <div class="slider-control">
        <label><span>${t.paramA}</span><span class="mono" id="icc-a-val">${state.iccA.toFixed(2)}</span></label>
        <input id="icc-a" type="range" min="0.4" max="3.0" step="0.05" value="${state.iccA}" />
        <span class="hint">${t.paramAHint}</span>
      </div>
      <div class="slider-control">
        <label><span>${t.paramB}</span><span class="mono" id="icc-b-val">${state.iccBEnem} pts</span></label>
        <input id="icc-b" type="range" min="350" max="900" step="10" value="${state.iccBEnem}" />
        <span class="hint">${t.paramBHint}</span>
      </div>
      <div class="slider-control">
        <label><span>${t.paramC}</span><span class="mono" id="icc-c-val">${(state.iccC * 100).toFixed(0)}%</span></label>
        <input id="icc-c" type="range" min="0.0" max="0.35" step="0.01" value="${state.iccC}" />
        <span class="hint">${t.paramCHint}</span>
      </div>
    </div>
    <div class="chart-frame" id="icc-chart"></div>

    <h3>${t.coherenceTitle}</h3>
    <p>${t.coherenceDesc}</p>
    <div class="controls-row">
      <button class="btn secondary" id="preset-coherent">${t.presetCoherent}</button>
      <button class="btn secondary" id="preset-incoherent">${t.presetIncoherent}</button>
      <button class="btn secondary" id="preset-mixed">${t.presetMixed}</button>
    </div>
    <div id="coherence-widget"></div>

    <div class="callout attention">
      <div class="callout-title">${t.takeawayTitle}</div>
      <p>${t.takeawayBody}</p>
    </div>
  `;

  document.getElementById('icc-a')?.addEventListener('input', (e) => {
    state.iccA = Number((e.target as HTMLInputElement).value);
    const lbl = document.getElementById('icc-a-val');
    if (lbl) lbl.textContent = state.iccA.toFixed(2);
    renderIccSvg();
  });
  document.getElementById('icc-b')?.addEventListener('input', (e) => {
    state.iccBEnem = Number((e.target as HTMLInputElement).value);
    const lbl = document.getElementById('icc-b-val');
    if (lbl) lbl.textContent = `${state.iccBEnem} pts`;
    renderIccSvg();
  });
  document.getElementById('icc-c')?.addEventListener('input', (e) => {
    state.iccC = Number((e.target as HTMLInputElement).value);
    const lbl = document.getElementById('icc-c-val');
    if (lbl) lbl.textContent = `${(state.iccC * 100).toFixed(0)}%`;
    renderIccSvg();
  });

  document.getElementById('preset-coherent')?.addEventListener('click', () => {
    applyCoherencePreset('coherent');
    renderCoherenceWidget();
  });
  document.getElementById('preset-incoherent')?.addEventListener('click', () => {
    applyCoherencePreset('incoherent');
    renderCoherenceWidget();
  });
  document.getElementById('preset-mixed')?.addEventListener('click', () => {
    applyCoherencePreset('mixed');
    renderCoherenceWidget();
  });

  renderIccSvg();
  renderCoherenceWidget();
}

function renderIccSvg(): void {
  const container = document.getElementById('icc-chart');
  if (!container) return;
  const t = COPY[state.lang].starters;

  const width = 720;
  const height = 240;
  const pad = { top: 18, right: 20, bottom: 42, left: 50 };
  const plotW = width - pad.left - pad.right;
  const plotH = height - pad.top - pad.bottom;

  const minScore = 250;
  const maxScore = 1000;
  const xScale = (sc: number) => pad.left + ((sc - minScore) / (maxScore - minScore)) * plotW;
  const yScale = (p: number) => pad.top + plotH - p * plotH;

  const bTheta = (state.iccBEnem - INEP_MT_INTERCEPT) / INEP_MT_SLOPE;
  const pts: string[] = [];
  for (let sc = minScore; sc <= maxScore; sc += 5) {
    const th = (sc - INEP_MT_INTERCEPT) / INEP_MT_SLOPE;
    const p = icc3pl(th, state.iccA, bTheta, state.iccC);
    pts.push(`${sc === minScore ? 'M' : 'L'}${xScale(sc).toFixed(1)},${yScale(p).toFixed(1)}`);
  }

  const inflP = (1 + state.iccC) / 2;
  const inflX = xScale(state.iccBEnem);
  const inflY = yScale(inflP);
  const cY = yScale(state.iccC);

  const yTicks = [0, 0.25, 0.5, 0.75, 1.0];
  const xTicks = [300, 400, 500, 600, 700, 800, 900, 1000];

  container.innerHTML = `
    <svg class="chart-svg" viewBox="0 0 ${width} ${height}">
      ${yTicks
        .map(
          (v) => `
        <line x1="${pad.left}" y1="${yScale(v)}" x2="${width - pad.right}" y2="${yScale(v)}" stroke="${v === 0 ? '#9ca3af' : '#f3f4f6'}" />
        <text x="${pad.left - 8}" y="${yScale(v) + 4}" text-anchor="end" font-size="10.5" font-family="ui-monospace, monospace" fill="#6b7280">${Math.round(v * 100)}%</text>
      `
        )
        .join('')}
      ${xTicks
        .map(
          (v) => `
        <line x1="${xScale(v)}" y1="${pad.top}" x2="${xScale(v)}" y2="${pad.top + plotH}" stroke="#f3f4f6" />
        <text x="${xScale(v)}" y="${pad.top + plotH + 16}" text-anchor="middle" font-size="10.5" font-family="ui-monospace, monospace" fill="#6b7280">${v}</text>
      `
        )
        .join('')}
      <line x1="${pad.left}" y1="${cY}" x2="${width - pad.right}" y2="${cY}" stroke="#9ca3af" stroke-dasharray="4 3" />
      <line x1="${inflX}" y1="${inflY}" x2="${inflX}" y2="${pad.top + plotH}" stroke="#d1d5db" stroke-dasharray="3 3" />
      <path d="${pts.join(' ')}" fill="none" stroke="#111827" stroke-width="2.4" />
      <circle cx="${inflX}" cy="${inflY}" r="5" fill="#1d4ed8" />
      <text x="${Math.min(width - 130, inflX + 10)}" y="${inflY - 8}" font-size="11" font-family="ui-monospace, monospace" fill="#1d4ed8">${t.inflectionLabel}: ${state.iccBEnem} pts (${Math.round(inflP * 100)}%)</text>
      <text x="${pad.left + plotW / 2}" y="${height - 4}" text-anchor="middle" font-size="11" fill="#6b7280">${t.axisTheta}</text>
      <text x="14" y="${pad.top + plotH / 2}" text-anchor="middle" font-size="11" fill="#6b7280" transform="rotate(-90 14 ${pad.top + plotH / 2})">${t.axisProb}</text>
    </svg>
  `;
}

function renderCoherenceWidget(): void {
  const el = document.getElementById('coherence-widget');
  if (!el || state.sortedItems.length === 0) return;
  const t = COPY[state.lang].starters;

  const a = state.sortedItems.map((it) => it.a);
  const b = state.sortedItems.map((it) => it.b);
  const c = state.sortedItems.map((it) => it.c);
  const res = scoreSingleEap(state.hits, a, b, c, INEP_MT_SLOPE, INEP_MT_INTERCEPT);
  let nHits = 0;
  for (let i = 0; i < state.hits.length; i++) nHits += state.hits[i];

  el.innerHTML = `
    <div class="score-readout">
      <div>
        <span class="label">${t.hitsLabel}</span>
        <span class="big">${nHits} / ${state.sortedItems.length}</span>
      </div>
      <div>
        <span class="label">${t.scoreLabel}</span>
        <span class="big">${res.score.toFixed(1)} pts</span>
      </div>
      <div>
        <span class="label">${t.seLabel}</span>
        <span class="big" style="font-size:1.1rem;color:#6b7280">± ${res.seScore.toFixed(1)}</span>
      </div>
    </div>
    <div class="item-grid-header">
      <span>← ${t.easyTag} (b = ${state.sortedItems[0].b.toFixed(2)})</span>
      <span>${t.hardTag} (b = ${state.sortedItems[state.sortedItems.length - 1].b.toFixed(2)}) →</span>
    </div>
    <div class="item-grid">
      ${state.sortedItems
        .map((it, idx) => {
          const hit = state.hits[idx] === 1;
          const bPts = Math.round(INEP_MT_SLOPE * it.b + INEP_MT_INTERCEPT);
          return `<button class="item-cell ${hit ? 'hit' : ''}" data-idx="${idx}" title="Item #${it.pos} · b=${it.b.toFixed(2)} (~${bPts} pts) · a=${it.a.toFixed(2)} · c=${it.c.toFixed(2)}">${idx + 1}</button>`;
        })
        .join('')}
    </div>
    <p class="status-line">${t.gridHint}</p>
  `;

  el.querySelectorAll<HTMLButtonElement>('.item-cell').forEach((btn) => {
    btn.addEventListener('click', () => {
      const idx = Number(btn.dataset.idx);
      state.hits[idx] = state.hits[idx] ? 0 : 1;
      renderCoherenceWidget();
    });
  });
}

/* ---------------- Section 2: Live In-Browser IRT Lab ---------------- */

function renderLabSection(): void {
  const el = document.getElementById('lab');
  if (!el) return;
  const t = COPY[state.lang].lab;

  const res = state.labResult;

  el.innerHTML = `
    <h2>${t.title}</h2>
    <p class="lead">${t.lead}</p>

    <div class="controls-row">
      ${
        !state.datasetLoaded
          ? `<button class="btn" id="lab-load-btn" ${state.datasetLoading ? 'disabled' : ''}>${state.datasetLoading ? t.loadingBtn : t.loadBtn}</button>`
          : `<span class="status-line" style="margin:0;color:#15803d">● ${t.loadedStatus}</span>`
      }
    </div>

    ${
      state.datasetLoaded
        ? `
      <div class="controls-row">
        <button class="btn secondary" id="lab-preset-srs">${t.presetSrs}</button>
        <button class="btn secondary" id="lab-preset-en">${t.presetExamNight}</button>
        <button class="btn secondary" id="lab-preset-sev">${t.presetSevere}</button>
      </div>

      <div class="slider-grid">
        <div class="slider-control">
          <label><span>${t.nCalLabel}</span><span class="mono" id="lab-n-val">${state.labNCal.toLocaleString()}</span></label>
          <input id="lab-n" type="range" min="1000" max="5000" step="500" value="${state.labNCal}" />
        </div>
        <div class="slider-control">
          <label><span>${t.biasLabel}</span><span class="mono" id="lab-bias-val">${Math.round(state.labBias * 100)}%</span></label>
          <input id="lab-bias" type="range" min="0" max="1.2" step="0.1" value="${state.labBias}" />
        </div>
        <div class="slider-control">
          <label><span>${t.poisonLabel}</span><span class="mono" id="lab-poison-val">${Math.round(state.labPoison * 100)}%</span></label>
          <input id="lab-poison" type="range" min="0" max="0.25" step="0.05" value="${state.labPoison}" />
        </div>
      </div>

      <div class="controls-row">
        <button class="btn" id="lab-run-btn" ${state.labRunning ? 'disabled' : ''}>${state.labRunning ? t.runningBtn : t.runBtn}</button>
        <span class="status-line" id="lab-progress-text" style="margin:0">${state.labRunning ? state.labProgressText : ''}</span>
      </div>
      ${
        state.labRunning
          ? `<div class="progress-bar"><div class="progress-fill" id="lab-progress-fill" style="width:${state.labProgressPct}%"></div></div>`
          : ''
      }
    `
        : ''
    }

    ${
      res
        ? `
      <p class="status-line">
        ${t.calSummary}: <strong>${res.calGenuineMean.toFixed(1)} pts</strong> (vs. pop ${res.popMean.toFixed(1)} pts, shift ${(res.calGenuineMean - res.popMean) >= 0 ? '+' : ''}${(res.calGenuineMean - res.popMean).toFixed(1)} pts) · N_cal=${res.nCal.toLocaleString()} (${res.nPoison} poison) · N_test=${res.nTest.toLocaleString()}
      </p>

      <div class="metrics-compare">
        <div class="metric-card">
          <h4><span>${t.naiveLabel}</span><span class="status-line" style="margin:0">${Math.round(res.naive.elapsedMs)} ms</span></h4>
          <div class="metric-kv">
            <span class="k">${t.allMae}</span><span class="v ${res.naive.eval.mae > 60 ? 'bad' : ''}">${res.naive.eval.mae.toFixed(1)} pts</span>
            <span class="k">${t.top1Mae}</span><span class="v ${res.naive.eval.top1Mae > 60 ? 'bad' : ''}">${res.naive.eval.top1Mae.toFixed(1)} pts</span>
            <span class="k">${t.meanBias}</span><span class="v">${res.naive.eval.bias >= 0 ? '+' : ''}${res.naive.eval.bias.toFixed(1)} pts</span>
            <span class="k">${t.bCorr}</span><span class="v">${res.naive.eval.itemBCorr.toFixed(3)}</span>
          </div>
        </div>
        <div class="metric-card highlight">
          <h4><span>${t.robustLabel}</span><span class="status-line" style="margin:0">${Math.round(res.robust.elapsedMs)} ms</span></h4>
          <div class="metric-kv">
            <span class="k">${t.allMae}</span><span class="v ${res.robust.eval.mae < res.naive.eval.mae ? 'good' : ''}">${res.robust.eval.mae.toFixed(1)} pts</span>
            <span class="k">${t.top1Mae}</span><span class="v ${res.robust.eval.top1Mae < res.naive.eval.top1Mae ? 'good' : ''}">${res.robust.eval.top1Mae.toFixed(1)} pts</span>
            <span class="k">${t.meanBias}</span><span class="v">${res.robust.eval.bias >= 0 ? '+' : ''}${res.robust.eval.bias.toFixed(1)} pts</span>
            <span class="k">${t.bCorr}</span><span class="v">${res.robust.eval.itemBCorr.toFixed(3)}</span>
          </div>
        </div>
      </div>

      <div class="dual-charts">
        <div class="chart-frame">
          <div class="chart-title">${t.scatterTitle}</div>
          <div id="lab-scatter"></div>
        </div>
        <div class="chart-frame">
          <div class="chart-title">${t.decileTitle}</div>
          <div id="lab-deciles"></div>
        </div>
      </div>
    `
        : ''
    }

    <div class="callout">
      <div class="callout-title">${t.attentionTitle}</div>
      <p>${t.attentionBody}</p>
    </div>
  `;

  document.getElementById('lab-load-btn')?.addEventListener('click', () => void load25kDataset());
  document.getElementById('lab-run-btn')?.addEventListener('click', () => runLabCalibration());

  document.getElementById('lab-preset-srs')?.addEventListener('click', () => {
    state.labBias = 0;
    state.labPoison = 0;
    renderLabSection();
  });
  document.getElementById('lab-preset-en')?.addEventListener('click', () => {
    state.labBias = 1.0;
    state.labPoison = 0.15;
    renderLabSection();
  });
  document.getElementById('lab-preset-sev')?.addEventListener('click', () => {
    state.labBias = 1.2;
    state.labPoison = 0.2;
    renderLabSection();
  });

  document.getElementById('lab-n')?.addEventListener('input', (e) => {
    state.labNCal = Number((e.target as HTMLInputElement).value);
    const v = document.getElementById('lab-n-val');
    if (v) v.textContent = state.labNCal.toLocaleString();
  });
  document.getElementById('lab-bias')?.addEventListener('input', (e) => {
    state.labBias = Number((e.target as HTMLInputElement).value);
    const v = document.getElementById('lab-bias-val');
    if (v) v.textContent = `${Math.round(state.labBias * 100)}%`;
  });
  document.getElementById('lab-poison')?.addEventListener('input', (e) => {
    state.labPoison = Number((e.target as HTMLInputElement).value);
    const v = document.getElementById('lab-poison-val');
    if (v) v.textContent = `${Math.round(state.labPoison * 100)}%`;
  });

  if (res && state.meta) {
    const scatterEl = document.getElementById('lab-scatter');
    if (scatterEl) {
      renderScatterChart(
        scatterEl,
        [
          {
            name: t.naiveLabel,
            color: '#9ca3af',
            points: state.meta.items.map((it, j) => ({
              x: it.b,
              y: res.naive.b[j],
              tip: `Naive · Item #${it.pos} · true b=${it.b.toFixed(2)}, est=${res.naive.b[j].toFixed(2)}`,
            })),
          },
          {
            name: t.robustLabel,
            color: '#111827',
            points: state.meta.items.map((it, j) => ({
              x: it.b,
              y: res.robust.b[j],
              tip: `Robust · Item #${it.pos} · true b=${it.b.toFixed(2)}, est=${res.robust.b[j].toFixed(2)}`,
            })),
          },
        ],
        { xLabel: t.scatterX, yLabel: t.scatterY, diagonal: true }
      );
    }

    const decileEl = document.getElementById('lab-deciles');
    if (decileEl) {
      renderSignedErrorChart(
        decileEl,
        [
          {
            name: t.naiveLabel,
            color: '#9ca3af',
            points: res.naive.eval.deciles.map((d) => ({
              x: d.meanTrue,
              y: d.meanSignedError,
              tip: `Naive ${d.binLabel} (${Math.round(d.meanTrue)} pts): ${d.meanSignedError >= 0 ? '+' : ''}${d.meanSignedError.toFixed(1)} pts`,
            })),
          },
          {
            name: t.robustLabel,
            color: '#1d4ed8',
            points: res.robust.eval.deciles.map((d) => ({
              x: d.meanTrue,
              y: d.meanSignedError,
              tip: `Robust ${d.binLabel} (${Math.round(d.meanTrue)} pts): ${d.meanSignedError >= 0 ? '+' : ''}${d.meanSignedError.toFixed(1)} pts`,
            })),
          },
        ],
        { xLabel: t.decileX, yLabel: t.decileY }
      );
    }
  }
}

/* ---------------- Section 3: Experiment 12 ---------------- */

function renderExp12Section(): void {
  const el = document.getElementById('exp12');
  if (!el || !state.exp) return;
  const t = COPY[state.lang].exp12;

  el.innerHTML = `
    <h2>${t.title}</h2>
    <p class="subtitle">${t.subtitle}</p>
    <p class="lead">${t.lead}</p>

    <div class="controls-row">
      <div class="segmented" role="group">
        <button id="e12-reg-bp" class="${state.exp12Regime === 'biased_poisoned' ? 'active' : ''}">${t.regimeExamNight}</button>
        <button id="e12-reg-srs" class="${state.exp12Regime === 'srs' ? 'active' : ''}">${t.regimeSrs}</button>
      </div>
      <div class="segmented" role="group">
        <button id="e12-met-all" class="${state.exp12Metric === 'mae' ? 'active' : ''}">${t.metricAll}</button>
        <button id="e12-met-top" class="${state.exp12Metric === 'top1_mae' ? 'active' : ''}">${t.metricTop1}</button>
      </div>
    </div>

    <div class="chart-frame" id="exp12-chart"></div>

    <div class="callout">
      <div class="callout-title">${t.learningTitle}</div>
      <p>${t.learningBody}</p>
    </div>

    <div class="callout attention">
      <div class="callout-title">${t.caveatTitle}</div>
      <p>${t.caveatBody}</p>
    </div>
  `;

  document.getElementById('e12-reg-bp')?.addEventListener('click', () => {
    state.exp12Regime = 'biased_poisoned';
    renderExp12Section();
  });
  document.getElementById('e12-reg-srs')?.addEventListener('click', () => {
    state.exp12Regime = 'srs';
    renderExp12Section();
  });
  document.getElementById('e12-met-all')?.addEventListener('click', () => {
    state.exp12Metric = 'mae';
    renderExp12Section();
  });
  document.getElementById('e12-met-top')?.addEventListener('click', () => {
    state.exp12Metric = 'top1_mae';
    renderExp12Section();
  });

  const chartEl = document.getElementById('exp12-chart');
  if (!chartEl) return;

  const areas = ['MT', 'CN', 'CH', 'LC'];
  const isBp = state.exp12Regime === 'biased_poisoned';
  const metricKey = state.exp12Metric;
  const sdKey = metricKey === 'mae' ? 'mae_sd' : 'top1_mae_sd';

  const modelKeys = isBp
    ? (['bonet_2015', 'm0_linear_2020', 'enemona_2026_2020prior', 'enemona_2026_3ed'] as const)
    : (['bonet_2015', 'bonet_2015_pop2020', 'enemona_2026_2020prior', 'enemona_2026_3ed'] as const);

  const colors: Record<string, string> = {
    bonet_2015: '#d1d5db',
    bonet_2015_pop2020: '#9ca3af',
    m0_linear_2020: '#9ca3af',
    enemona_2026_2020prior: '#1d4ed8',
    enemona_2026_3ed: '#111827',
  };

  const groups: BarGroup[] = areas.map((area) => {
    const src = isBp ? state.exp!.exp12.biased_poisoned[area] : state.exp!.exp12.srs[area];
    const sublabel = isBp
      ? `+${Math.round(state.exp!.exp12.biased_poisoned[area].genuine_bias_pts)} pt bias`
      : 'SRS';
    return {
      label: area,
      sublabel,
      values: modelKeys.map((mk) => {
        const m = (src as Record<string, ModelMetrics>)[mk];
        return {
          key: mk,
          name: t.models[mk],
          value: m[metricKey],
          sd: m[sdKey],
          color: colors[mk],
        };
      }),
    };
  });

  renderGroupedBarChart(chartEl, groups, { yLabel: t.yAxisMae, height: 300 });
}

/* ---------------- Section 4: Experiment 17 ---------------- */

function renderExp17Section(): void {
  const el = document.getElementById('exp17');
  if (!el || !state.exp) return;
  const t = COPY[state.lang].exp17;
  const e17 = state.exp.exp17;

  el.innerHTML = `
    <h2>${t.title}</h2>
    <p class="subtitle">${t.subtitle}</p>
    <p class="lead">${t.lead}</p>

    <div class="controls-row">
      <select class="select-inline" id="e17-year" aria-label="Year">
        <option value="all" ${state.exp17Year === 'all' ? 'selected' : ''}>${t.yearAll}</option>
        ${e17.target_years.map((y) => `<option value="${y}" ${state.exp17Year === String(y) ? 'selected' : ''}>ENEM ${y}</option>`).join('')}
      </select>
      <select class="select-inline" id="e17-area" aria-label="Area">
        <option value="all" ${state.exp17Area === 'all' ? 'selected' : ''}>${t.areaAll}</option>
        ${e17.areas.map((a) => `<option value="${a}" ${state.exp17Area === a ? 'selected' : ''}>${a}</option>`).join('')}
      </select>
      <div class="segmented" role="group">
        <button id="e17-met-all" class="${state.exp17Metric === 'mae' ? 'active' : ''}">${t.metricAll}</button>
        <button id="e17-met-top" class="${state.exp17Metric === 'top1_mae' ? 'active' : ''}">${t.metricTop1}</button>
      </div>
    </div>

    <div class="chart-frame" id="exp17-chart"></div>
    <p class="status-line">${t.wBiasCaption} · ${t.speedupCaption}</p>

    <div class="callout">
      <div class="callout-title">${t.learningTitle}</div>
      <p>${t.learningBody}</p>
    </div>

    <h3>${t.structuralTitle}</h3>
    <p>${t.structuralDesc}</p>
    <div class="controls-row">
      <div class="segmented" role="group">
        <button id="e17-st-mt" class="${state.exp17StructArea === 'MT' ? 'active' : ''}">2021 MT</button>
        <button id="e17-st-lc" class="${state.exp17StructArea === 'LC' ? 'active' : ''}">2021 LC</button>
      </div>
    </div>
    <div class="data-table-wrap" id="exp17-structural"></div>

    <div class="callout attention">
      <div class="callout-title">${t.limitTitle}</div>
      <p>${t.limitBody}</p>
    </div>
  `;

  document.getElementById('e17-year')?.addEventListener('change', (e) => {
    state.exp17Year = (e.target as HTMLSelectElement).value;
    renderExp17Section();
  });
  document.getElementById('e17-area')?.addEventListener('change', (e) => {
    state.exp17Area = (e.target as HTMLSelectElement).value;
    renderExp17Section();
  });
  document.getElementById('e17-met-all')?.addEventListener('click', () => {
    state.exp17Metric = 'mae';
    renderExp17Section();
  });
  document.getElementById('e17-met-top')?.addEventListener('click', () => {
    state.exp17Metric = 'top1_mae';
    renderExp17Section();
  });
  document.getElementById('e17-st-mt')?.addEventListener('click', () => {
    state.exp17StructArea = 'MT';
    renderExp17Section();
  });
  document.getElementById('e17-st-lc')?.addEventListener('click', () => {
    state.exp17StructArea = 'LC';
    renderExp17Section();
  });

  // Aggregate Exp 17 chart across selected year(s) and area(s)
  const chartEl = document.getElementById('exp17-chart');
  if (chartEl) {
    const years = state.exp17Year === 'all' ? e17.target_years.map(String) : [state.exp17Year];
    const areas = state.exp17Area === 'all' ? e17.areas : [state.exp17Area];
    const scales = ['0x', '0.5x', '1x', '2x'] as const;
    const modelOrder = ['bonet_2015', 'm2_old', 'm3_lean_adaptive', 'm3_oracle'] as const;
    const colors: Record<string, string> = {
      bonet_2015: '#d1d5db',
      m2_old: '#9ca3af',
      m3_lean_adaptive: '#111827',
      m3_oracle: '#1d4ed8',
    };

    const groups: BarGroup[] = scales.map((sc) => {
      let wBiasSum = 0;
      let count = 0;
      const sums: Record<string, number> = {
        bonet_2015: 0,
        m2_old: 0,
        m3_lean_adaptive: 0,
        m3_oracle: 0,
      };
      for (const y of years) {
        for (const a of areas) {
          const cell = e17.eval[y]?.[a]?.[sc];
          if (!cell) continue;
          wBiasSum += cell.w_bias_mean;
          count++;
          for (const mk of modelOrder) {
            sums[mk] += cell.models[mk][state.exp17Metric];
          }
        }
      }
      const wMean = wBiasSum / Math.max(1, count);
      return {
        label: t.scales[sc],
        sublabel: `w_bias = ${wMean.toFixed(2)}`,
        values: modelOrder.map((mk) => ({
          key: mk,
          name: t.models[mk],
          value: sums[mk] / Math.max(1, count),
          color: colors[mk],
        })),
      };
    });

    renderGroupedBarChart(chartEl, groups, {
      yLabel: COPY[state.lang].exp12.yAxisMae,
      height: 300,
    });
  }

  // Structural table
  const structEl = document.getElementById('exp17-structural');
  if (structEl) {
    const regimes = e17.structural_2021[state.exp17StructArea] ?? {};
    const rows = Object.entries(regimes)
      .map(([name, cell]) => {
        const m2 = cell.models.m2_old;
        const m3 = cell.models.m3_lean_adaptive;
        const isPublicAlert = name.toLowerCase().includes('public');
        return `
          <tr class="${isPublicAlert ? 'row-alert' : ''}">
            <td>${escapeHtml(name)}</td>
            <td class="num">${cell.genuine_bias_pts >= 0 ? '+' : ''}${cell.genuine_bias_pts.toFixed(1)}</td>
            <td class="num">${cell.w_bias_mean.toFixed(2)}</td>
            <td class="num">${m2.mae.toFixed(1)} / ${m2.top1_mae.toFixed(1)}</td>
            <td class="num ${isPublicAlert ? 'bad' : ''}"><strong>${m3.mae.toFixed(1)} / ${m3.top1_mae.toFixed(1)}</strong></td>
          </tr>
        `;
      })
      .join('');

    structEl.innerHTML = `
      <table class="data-table">
        <thead>
          <tr>
            <th>${t.colRegime}</th>
            <th class="num">${t.colBias}</th>
            <th class="num">${t.colWBias}</th>
            <th class="num">${t.colM2}</th>
            <th class="num">${t.colM3}</th>
          </tr>
        </thead>
        <tbody>${rows}</tbody>
      </table>
    `;
  }
}

void init();
