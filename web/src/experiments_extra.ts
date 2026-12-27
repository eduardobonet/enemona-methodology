import { escapeHtml, renderGroupedBarChart, type BarGroup } from './charts';
import { gloss } from './glossary';
import type { Lang } from './i18n';

// eslint-disable-next-line @typescript-eslint/no-explicit-any
type AnyExp = Record<string, any>;

const L = (lang: Lang, pt: string, en: string) => (lang === 'pt-BR' ? pt : en);

export interface ExtraExpUiState {
  exp02Area: string;
  exp08Regime: string;
  exp10Tab: 'ablation' | 'adaptive';
  exp14Area: 'MT' | 'LC';
  exp15Scale: '0x' | '0.5x' | '1x' | '2x';
  exp16Year: '2018' | '2019' | '2020' | '2021';
}

export function renderExtraExperiments(
  exp: AnyExp,
  lang: Lang,
  ui: ExtraExpUiState,
  onChange: () => void
): void {
  renderExp01(exp.exp01, lang);
  renderExp02(exp.exp02, lang, ui, onChange);
  renderExp03(exp.exp03, lang);
  renderExp04(exp.exp04, lang);
  renderExp05(exp.exp05, lang);
  renderExp06(exp.exp06, lang);
  renderExp07(exp.exp07, lang);
  renderExp08(exp.exp08, lang, ui, onChange);
  renderExp09(exp.exp09, lang);
  renderExp10(exp.exp10, lang, ui, onChange);
  renderExp11(exp.exp11, lang);
  renderExp13(exp.exp13, lang);
  renderExp14(exp.exp14, lang, ui, onChange);
  renderExp15(exp.exp15, lang, ui, onChange);
  renderExp16(exp.exp16, lang, ui, onChange);
  renderExp18(exp.exp18, lang);
}

function renderExp01(data: AnyExp[], lang: Lang): void {
  const el = document.getElementById('exp01');
  if (!el || !data) return;
  const areas = ['MT', 'CN', 'CH', 'LC'];
  const sizes = [10000, 50000, 100000];
  const colors = ['#d1d5db', '#6b7280', '#111827'];

  el.innerHTML = `
    <h2>${L(lang, 'Experimento 01 — Calibração 3PL Básica em Python (ENEM 2017)', 'Experiment 01 — Baseline 3PL Calibration in Python (ENEM 2017)')}</h2>
    <p class="subtitle">ENEM 2017 · 4 áreas (MT, CN, CH, LC) · Amostra aleatória N ∈ {10k, 50k, 100k}</p>
    <p class="lead">${L(
      lang,
      `Verifica se um motor ${gloss('mml', 'Bock–Aitkin 3PL MML-EM')} vetorizado em Python calibra 100 mil respostas em segundos com precisão comparável ao pacote R mirt.`,
      `Verifies whether a vectorized Python ${gloss('mml', 'Bock–Aitkin 3PL MML-EM')} engine calibrates 100k responses in seconds with accuracy matching R’s mirt.`
    )}</p>
    <div class="chart-frame" id="exp01-chart"></div>
    <div class="callout">
      <div class="callout-title">${L(lang, 'Principal aprendizado', 'Key learning')}</div>
      <p>${L(
        lang,
        `100 mil estudantes calibram em 4,6–7,0 segundos com ${gloss('mae', 'MAE')} geral de 12,9–14,1 pts (MT 14,1; LC mediana 5,00 pts). Passar de 10k para 100k muda pouco o erro porque o gargalo já é a assimetria da distribuição real das notas.`,
        `100k students fit in 4.6–7.0 seconds with 12.9–14.1 pt ${gloss('mae', 'MAE')} (MT 14.1; LC median 5.00 pts). Scaling from 10k to 100k barely reduces error because the bottleneck is already the right-skewness of true ENEM scores.`
      )}</p>
    </div>
  `;

  const groups: BarGroup[] = areas.map((area) => ({
    label: area,
    values: sizes.map((n, idx) => {
      const row = data.find((r) => r.area === area && r.n_train === n);
      return {
        key: String(n),
        name: `N = ${n / 1000}k`,
        value: row ? row.mae : 0,
        color: colors[idx],
      };
    }),
  }));
  renderGroupedBarChart(document.getElementById('exp01-chart')!, groups, {
    yLabel: L(lang, 'Erro médio — MAE (pts)', 'Mean Absolute Error — MAE (pts)'),
    height: 250,
  });
}

function renderExp02(data: AnyExp, lang: Lang, ui: ExtraExpUiState, onChange: () => void): void {
  const el = document.getElementById('exp02');
  if (!el || !data) return;
  const areas = ['MT', 'CN', 'CH', 'LC'];
  const cur = data[ui.exp02Area];

  el.innerHTML = `
    <h2>${L(lang, 'Experimento 02 — Correção de Caudas: Skew-Normal Livre vs. Mapeamento Quantílico', 'Experiment 02 — Tail Correction: Free Skew-Normal vs. Quantile Mapping')}</h2>
    <p class="subtitle">ENEM 2017 · 4 áreas · N = 50.000 (amostra aleatória)</p>
    <p class="lead">${L(
      lang,
      `Testa se estimar uma curva ${gloss('skew_normal', 'Skew-Normal')} livre dentro da calibração elimina o erro nas notas mais altas sem precisar das notas oficiais.`,
      `Tests whether estimating a free ${gloss('skew_normal', 'Skew-Normal')} density inside calibration eliminates upper-tail error without official scores.`
    )}</p>
    <div class="controls-row">
      <div class="segmented">
        ${areas.map((a) => `<button data-e02-area="${a}" class="${ui.exp02Area === a ? 'active' : ''}">${a}</button>`).join('')}
      </div>
    </div>
    <div class="chart-frame" id="exp02-chart"></div>
    <div class="callout attention">
      <div class="callout-title">${L(lang, 'Hipótese rejeitada', 'Hypothesis rejected')}</div>
      <p>${L(
        lang,
        'Estimar a assimetria livremente durante a calibração falhou porque os dados não permitem separar a forma da curva dos parâmetros das questões (em MT, a assimetria convergiu com o sinal invertido: −2,29). O mapeamento quantílico reduz o erro no Top-1% (21,5 → 6,5 pts em MT), mas exige conhecer a distribuição oficial das notas.',
        'Estimating skewness freely during calibration failed because responses alone cannot separate curve shape from item parameters (on MT, skewness converged with the wrong sign: −2.29). Quantile mapping cuts Top-1% error (21.5 → 6.5 pts on MT), but requires the official score distribution.'
      )}</p>
    </div>
  `;

  el.querySelectorAll<HTMLButtonElement>('[data-e02-area]').forEach((b) =>
    b.addEventListener('click', () => {
      ui.exp02Area = b.dataset.e02Area!;
      onChange();
    })
  );

  // Human-readable names (no M2/M3/M4 collision with later pipeline versions)
  const labels: Record<string, string> = {
    M0_normal_eap: L(lang, 'Normal padrão', 'Standard Normal'),
    M2_joint_skewnorm_mml: L(lang, 'Skew-Normal livre', 'Free Skew-Normal'),
    M3_fixed_shape_skewnorm_mml: L(lang, 'Skew-Normal fixa', 'Fixed Skew-Normal'),
    M4_normal_eap_quantile_map: L(lang, 'Mapeam. quantílico', 'Quantile Map'),
  };
  const groups: BarGroup[] = Object.keys(cur).map((k) => ({
    label: labels[k] ?? k,
    values: [
      { key: 'mae', name: L(lang, 'Erro Geral (MAE)', 'ALL MAE'), value: cur[k].mae, color: '#111827' },
      { key: 'top1', name: L(lang, 'Erro no Topo (Top-1%)', 'Top-1% MAE'), value: cur[k].top1_mae, color: '#1d4ed8' },
    ],
  }));
  renderGroupedBarChart(document.getElementById('exp02-chart')!, groups, {
    yLabel: L(lang, 'Erro médio — MAE (pts)', 'MAE (pts)'),
    height: 250,
  });
}

function renderExp03(data: AnyExp, lang: Lang): void {
  const el = document.getElementById('exp03');
  if (!el || !data) return;
  const rows = ['MT', 'CN', 'CH', 'LC']
    .map(
      (a) => `
    <tr>
      <td class="exp-id">${a}</td>
      <td class="num">${data[a].slope.toFixed(3)}</td>
      <td class="num">${data[a].intercept.toFixed(3)}</td>
      <td class="num good"><strong>${data[a].mae.toFixed(4)} pts</strong></td>
      <td class="num">${data[a].max_ae.toFixed(4)} pts</td>
      <td class="num">${data[a].b_r.toFixed(3)}</td>
    </tr>`
    )
    .join('');

  el.innerHTML = `
    <h2>${L(lang, 'Experimento 03 — Engenharia Reversa Exata do Motor de Notas do INEP', 'Experiment 03 — Exact Reverse-Engineering of INEP’s Scoring Engine')}</h2>
    <p class="subtitle">ENEM 2014–2020 · Auditoria em 50.000 estudantes oficiais de 2020 por área</p>
    <p class="lead">${L(
      lang,
      `Descobre a grade de integração e as constantes lineares fixas de 2009 usadas pelo motor ${gloss('eap', 'EAP')} oficial do INEP.`,
      `Recovers the exact integration grid and fixed 2009 linear constants used by INEP’s official ${gloss('eap', 'EAP')} scoring engine.`
    )}</p>
    <div class="data-table-wrap">
      <table class="data-table">
        <thead>
          <tr>
            <th>${L(lang, 'Área', 'Area')}</th>
            <th class="num">${L(lang, 'Inclinação (2009)', 'Slope (2009)')}</th>
            <th class="num">${L(lang, 'Intercepto (2009)', 'Intercept (2009)')}</th>
            <th class="num">MAE</th>
            <th class="num">${L(lang, 'Erro Máx.', 'Max Err')}</th>
            <th class="num">${L(lang, 'Corr. de b', 'b corr (r)')}</th>
          </tr>
        </thead>
        <tbody>${rows}</tbody>
      </table>
    </div>
    <div class="callout">
      <div class="callout-title">${L(lang, 'Descoberta chave', 'Key discovery')}</div>
      <p>${L(
        lang,
        'O motor de produção do INEP usa constante logística D = 1,0 (não 1,7) e uma grade uniforme de 40 pontos em [−4, 4] com priori Normal padrão. Com as constantes de 2009 acima, reproduzimos as notas oficiais com 0,0250 pts de erro médio (exatamente o arredondamento de 1 casa decimal).',
        'INEP’s production engine uses logistic constant D = 1.0 (not 1.7) and a 40-node uniform grid on [−4, 4] with a standard Normal prior. With the 2009 constants above, official scores are reproduced to 0.0250 pt MAE (pure 1-decimal rounding).'
      )}</p>
    </div>
  `;
}

function renderExp04(data: AnyExp, lang: Lang): void {
  const el = document.getElementById('exp04');
  if (!el || !data) return;
  el.innerHTML = `
    <h2>${L(lang, 'Experimento 04 — Primeira Mistura EM de Contaminação sob Viés + Veneno', 'Experiment 04 — Initial Contamination-Mixture EM under Bias + Poison')}</h2>
    <p class="subtitle">ENEM 2020 · 4 áreas · Viés severo + 15% de gabaritos falsos/spam</p>
    <p class="lead">${L(
      lang,
      `Introduz a ${gloss('mixem', 'Mistura EM')} de 3 componentes (estudantes genuínos + spam aleatório + falsos perfeitos) com alinhamento ao banco de questões.`,
      `Introduces the 3-component ${gloss('mixem', 'Contamination-Mixture EM')} (genuine students + random spam + fake perfects) with item-bank alignment.`
    )}</p>
    <div class="chart-frame" id="exp04-chart"></div>
    <div class="callout">
      <div class="callout-title">${L(lang, 'Principal aprendizado', 'Key learning')}</div>
      <p>${L(
        lang,
        'No topo (Top-1%), a Mistura EM reduziu drasticamente o erro (ex.: MT 32,0 → 6,2 pts; correlação da discriminação a subiu de 0,615 → 0,785), mas o alinhamento linear simples ainda deixou erro alto nas notas baixas (resolvido nos Exps 06–07).',
        'At the top (Top-1%), Mixture EM sharply cut error (e.g., MT 32.0 → 6.2 pts; discrimination correlation rose from 0.615 → 0.785), while simple linear alignment still left lower-tail error (solved in Exps 06–07).'
      )}</p>
    </div>
  `;

  const groups: BarGroup[] = ['MT', 'CN', 'CH', 'LC'].map((a) => ({
    label: a,
    values: [
      { key: 'm0_top1', name: L(lang, 'Ingênuo (Top-1%)', 'Naive (Top-1%)'), value: data[a].m0_top1, color: '#d1d5db' },
      { key: 'm3_top1', name: L(lang, 'Mistura EM (Top-1%)', 'MixEM (Top-1%)'), value: data[a].m3_top1, color: '#111827' },
    ],
  }));
  renderGroupedBarChart(document.getElementById('exp04-chart')!, groups, {
    yLabel: L(lang, 'MAE no Top-1% (pts)', 'Top-1% MAE (pts)'),
    height: 250,
  });
}

function renderExp05(data: AnyExp[], lang: Lang): void {
  const el = document.getElementById('exp05');
  if (!el || !data) return;
  el.innerHTML = `
    <h2>${L(lang, 'Experimento 05 — Teste de Estresse de Viés Extremo (+250 / +295 pts)', 'Experiment 05 — Extreme Bias Stress Test (+250 / +295 pts)')}</h2>
    <p class="subtitle">ENEM 2020 MT · Escada de viés de 0 pts até +295 pts acima da média nacional + 15% veneno</p>
    <p class="lead">${L(
      lang,
      `Mede até onde a calibração aguenta quando a amostra tem média até +295 pontos acima do país — confirmando o ganho de ${gloss('fisher', 'informação nos itens difíceis')}.`,
      `Measures how far calibration holds when the sample mean sits up to +295 points above the national average — confirming ${gloss('fisher', 'hard-item Fisher information gain')}.`
    )}</p>
    <div class="chart-frame" id="exp05-chart"></div>
  `;

  const groups: BarGroup[] = data.map((r) => ({
    label: r.shift <= 5 ? L(lang, 'Sem viés', 'Unbiased') : `+${Math.round(r.shift)} pts`,
    values: [
      { key: 'm0_top', name: L(lang, 'Ingênuo (900+)', 'Naive (900+)'), value: r.m0_top1, color: '#d1d5db' },
      { key: 'm4_top', name: L(lang, 'Alinh. Superior (900+)', 'Upper-Aligned (900+)'), value: r.m4_top1, color: '#111827' },
      { key: 'm4_all', name: L(lang, 'Alinh. Superior (Geral)', 'Upper-Aligned (ALL)'), value: r.m4_mae, color: '#1d4ed8' },
    ],
  }));
  renderGroupedBarChart(document.getElementById('exp05-chart')!, groups, {
    yLabel: 'MAE (pts)',
    height: 250,
  });
}

const SCENARIO_LABELS: Record<string, { 'pt-BR': string; en: string }> = {
  P0_clean_plus200: { 'pt-BR': 'Limpo +200', en: 'Clean +200' },
  P1_fake_perfects_20pct: { 'pt-BR': 'Falsos 20%', en: 'Fake Perf. 20%' },
  P2_bot_spam_25pct: { 'pt-BR': 'Bots 25%', en: 'Bots 25%' },
  P3_wrong_booklet_20pct: { 'pt-BR': 'Cad. Errado', en: 'Wrong Book' },
  P4_viral_clone_20pct: { 'pt-BR': 'Clones 20%', en: 'Clones 20%' },
  P5_wishful_flippers_20pct: { 'pt-BR': 'Otimistas', en: 'Wishful' },
};

function renderExp06(data: AnyExp[], lang: Lang): void {
  const el = document.getElementById('exp06');
  if (!el || !data) return;
  el.innerHTML = `
    <h2>${L(lang, 'Experimento 06 — Ataques Adversariais e o Colapso Abaixo de 650 Pontos', 'Experiment 06 — Adversarial Attacks & the Below-650 Collapse')}</h2>
    <p class="subtitle">ENEM 2020 MT · 9 cenários de ataque · Alinhamento Linear Superior (M1)</p>
    <p class="lead">${L(
      lang,
      'Submete o alinhamento linear por quantis superiores (M1) a ataques de falsos perfeitos, bots aleatórios, cadernos errados e clones virais de cursinho.',
      'Stress-tests upper-quantile linear alignment (M1) against fake perfects, random bots, wrong booklets, and viral cloned keys.'
    )}</p>
    <div class="chart-frame" id="exp06-chart"></div>
    <div class="callout attention">
      <div class="callout-title">${L(lang, 'Falha crítica descoberta', 'Critical failure uncovered')}</div>
      <p>${L(
        lang,
        'O alinhamento linear (M1) protegeu a faixa 900–975 (erro ~8–15 pts), mas revelou um colapso de −40 a −104 pts na faixa 500–700 porque a falta de estudantes de nota baixa estica artificialmente a escala dos itens fáceis.',
        'Linear alignment (M1) protected the 900–975 band (MAE ~8–15 pts), but exposed a −40 to −104 pt collapse in the 500–700 band caused by left-truncation stretching of easy items.'
      )}</p>
    </div>
  `;

  const groups: BarGroup[] = data.slice(0, 6).map((r) => ({
    label: SCENARIO_LABELS[r.key]?.[lang] ?? r.key,
    values: [
      { key: 'm1_500', name: L(lang, 'Linear M1 (500–700)', 'Linear M1 (500–700)'), value: r.m1_500_700, color: '#b91c1c' },
      { key: 'm1_900', name: L(lang, 'Linear M1 (900–975)', 'Linear M1 (900–975)'), value: r.m1_900_975, color: '#111827' },
    ],
  }));
  renderGroupedBarChart(document.getElementById('exp06-chart')!, groups, {
    yLabel: 'MAE (pts)',
    height: 250,
  });
}

function renderExp07(data: AnyExp[], lang: Lang): void {
  const el = document.getElementById('exp07');
  if (!el || !data) return;
  el.innerHTML = `
    <h2>${L(lang, 'Experimento 07 — Desempeno Suave por Partes (M2)', 'Experiment 07 — Smooth Piecewise Item-Bank Unwarping (M2)')}</h2>
    <p class="subtitle">ENEM 2020 MT · Mesmos ataques do Exp 06 · Ingênuo (M0) vs. Linear (M1) vs. Desempeno Suave (M2)</p>
    <p class="lead">${L(
      lang,
      `Substitui o alinhamento linear pelo ${gloss('unwarp', 'desempeno suave por partes (C∞)')}, usando duas inclinações ancoradas nos quantis históricos de dificuldade.`,
      `Replaces linear alignment with ${gloss('unwarp', 'smooth piecewise unwarping (C∞)')}, using two slopes anchored to historical difficulty quantiles.`
    )}</p>
    <div class="chart-frame" id="exp07-chart"></div>
    <div class="callout">
      <div class="callout-title">${L(lang, 'Principal aprendizado', 'Key learning')}</div>
      <p>${L(
        lang,
        'O desempeno suave (M2) eliminou o colapso abaixo de 650 (ex.: Limpo +200 caiu de 84,0 → 15,7 pts; 20% falsos perfeitos caiu de 106,8 → 16,9 pts) mantendo o topo preciso.',
        'Smooth piecewise unwarping (M2) eliminated the below-650 collapse (e.g., Clean +200 dropped from 84.0 → 15.7 pts; 20% fake perfects dropped from 106.8 → 16.9 pts) while keeping the top end sharp.'
      )}</p>
    </div>
  `;

  const groups: BarGroup[] = data.slice(0, 6).map((r) => ({
    label: SCENARIO_LABELS[r.key]?.[lang] ?? r.key,
    values: [
      { key: 'm0', name: L(lang, 'Ingênuo (M0)', 'Naive (M0)'), value: r.m0_all, color: '#d1d5db' },
      { key: 'm1', name: L(lang, 'Linear (M1)', 'Linear (M1)'), value: r.m1_all, color: '#9ca3af' },
      { key: 'm2', name: L(lang, 'Desempeno (M2)', 'Unwarped (M2)'), value: r.m2_all, color: '#111827' },
    ],
  }));
  renderGroupedBarChart(document.getElementById('exp07-chart')!, groups, {
    yLabel: L(lang, 'MAE Geral (pts)', 'ALL MAE (pts)'),
    height: 250,
  });
}

function renderExp08(data: AnyExp, lang: Lang, ui: ExtraExpUiState, onChange: () => void): void {
  const el = document.getElementById('exp08');
  if (!el || !data) return;
  const regKeys = Object.keys(data);
  const regLabels: Record<string, { 'pt-BR': string; en: string }> = {
    S1_plus200_15pct: { 'pt-BR': '+200 pts · 15% veneno', en: '+200 pts · 15% poison' },
    S2_plus250_15pct: { 'pt-BR': '+250 pts · 15% veneno', en: '+250 pts · 15% poison' },
    S3_plus250_30pct_kitchen: { 'pt-BR': '+250 pts · 30% ataque misto', en: '+250 pts · 30% mixed attack' },
  };
  const cur = data[ui.exp08Regime] ?? data[regKeys[0]];

  el.innerHTML = `
    <h2>${L(lang, 'Experimento 08 — Curva de Tamanho Amostral (1.000 → 10.000 estudantes)', 'Experiment 08 — Sample-Size Scaling Curve (1,000 → 10,000 students)')}</h2>
    <p class="subtitle">ENEM 2020 MT · 10 repetições por tamanho de amostra</p>
    <p class="lead">${L(
      lang,
      'Avalia o quão rápido o erro cai conforme chegam mais gabaritos na noite da prova.',
      'Evaluates how quickly score error drops as more answer sheets arrive on exam night.'
    )}</p>
    <div class="controls-row">
      <div class="segmented">
        ${regKeys.map((k) => `<button data-e08-reg="${k}" class="${ui.exp08Regime === k ? 'active' : ''}">${regLabels[k]?.[lang] ?? k}</button>`).join('')}
      </div>
    </div>
    <div class="chart-frame" id="exp08-chart"></div>
  `;

  el.querySelectorAll<HTMLButtonElement>('[data-e08-reg]').forEach((b) =>
    b.addEventListener('click', () => {
      ui.exp08Regime = b.dataset.e08Reg!;
      onChange();
    })
  );

  const groups: BarGroup[] = cur.points.map((p: AnyExp) => ({
    label: `N = ${p.n / 1000}k`,
    sublabel: `IC95 b ±${p.ci95_b_hard}`,
    values: [
      { key: 'm0', name: L(lang, 'Ingênuo M0 (Geral)', 'Naive M0 (ALL)'), value: p.m0_all, color: '#d1d5db' },
      { key: 'm2', name: L(lang, 'M2 (Geral)', 'M2 (ALL)'), value: p.m2_all, sd: p.m2_all_sd, color: '#111827' },
      { key: 'm2_900', name: 'M2 (900+)', value: p.m2_900, color: '#1d4ed8' },
    ],
  }));
  renderGroupedBarChart(document.getElementById('exp08-chart')!, groups, {
    yLabel: 'MAE (pts)',
    height: 250,
  });
}

function renderExp09(data: AnyExp, lang: Lang): void {
  const el = document.getElementById('exp09');
  if (!el || !data) return;
  el.innerHTML = `
    <h2>${L(lang, 'Experimento 09 — Primeira Replicação Fora do Tempo (ENEM 2021)', 'Experiment 09 — First Out-of-Time Replication (ENEM 2021)')}</h2>
    <p class="subtitle">ENEM 2021 · 4 áreas · Zero ajuste prévio em 2021</p>
    <p class="lead">${L(
      lang,
      `Primeira rodada ${gloss('causal', 'fora do tempo')} no ENEM 2021: confirmou que as constantes de 2009 seguem exatas (0,0250 MAE) e revelou itens anulados que não tinham "X" no gabarito oficial de CN e LC.`,
      `First ${gloss('causal', 'out-of-time')} run on ENEM 2021: confirmed year-invariant 2009 constants (0.0250 MAE) and uncovered abandoned items in CN/LC that lacked an "X" marker in the answer key.`
    )}</p>
    <div class="chart-frame" id="exp09-chart"></div>
  `;

  const groups: BarGroup[] = ['MT', 'CN', 'CH', 'LC'].map((a) => ({
    label: a,
    sublabel: `+${Math.round(data[a].shift)} pts`,
    values: [
      { key: 'm0', name: L(lang, 'Ingênuo (M0)', 'Naive (M0)'), value: data[a].m0_all ?? 0, color: '#d1d5db' },
      { key: 'm2b', name: L(lang, 'M2 Cego', 'M2 Blind'), value: data[a].m2_blind_all ?? 0, color: '#111827' },
      { key: 'm2o', name: L(lang, 'M2 Oráculo', 'M2 Oracle'), value: data[a].m2_oracle_all ?? 0, color: '#1d4ed8' },
    ],
  }));
  renderGroupedBarChart(document.getElementById('exp09-chart')!, groups, {
    yLabel: L(lang, 'MAE Geral (pts)', 'ALL MAE (pts)'),
    height: 250,
  });
}

const EXP10_ABL_LABELS: Record<string, { 'pt-BR': string; en: string }> = {
  S0_SRS: { 'pt-BR': 'Sem viés', en: 'Unbiased' },
  P0_Clean_Bias: { 'pt-BR': 'Limpo +180', en: 'Clean +180' },
  P1_Mixed_15: { 'pt-BR': 'Misto 15%', en: 'Mixed 15%' },
  P2_FakePerf_15: { 'pt-BR': 'Falsos 15%', en: 'Fake 15%' },
  P3_Spam_20: { 'pt-BR': 'Spam 20%', en: 'Spam 20%' },
  P4_WrongBook_15: { 'pt-BR': 'Cad. Errado', en: 'Wrong Book' },
  P8_ViralClone_10: { 'pt-BR': 'Clones 10%', en: 'Clones 10%' },
};

const EXP10_ADV_LABELS: Record<string, { 'pt-BR': string; en: string }> = {
  A1_Varied_Trolls_35_41: { 'pt-BR': 'Trolls 35–41', en: 'Trolls 35–41' },
  A2_Tweaked_Clones_2_4bit: { 'pt-BR': 'Clones 2–4b', en: 'Clones 2–4b' },
  A3_Partial_Abandon_Last15: { 'pt-BR': 'Abandono', en: 'Abandon 15q' },
  A4_Real_Amarela_In_Azul_15: { 'pt-BR': 'Cad. Amarelo', en: 'Yellow Book' },
  A5_Wrong_Provisional_Key_2: { 'pt-BR': 'Gab. Errado', en: 'Wrong Key' },
};

function renderExp10(data: AnyExp, lang: Lang, ui: ExtraExpUiState, onChange: () => void): void {
  const el = document.getElementById('exp10');
  if (!el || !data) return;
  el.innerHTML = `
    <h2>${L(lang, 'Experimento 10 — Validação Endurecida 2021: Ablação e Ataques Adaptativos', 'Experiment 10 — Hardened 2021 Validation: Ablation & Adaptive Attacks')}</h2>
    <p class="subtitle">ENEM 2021 MT · 10.000 calibração / 20.000 teste · Priori oficial de 2020</p>
    <p class="lead">${L(
      lang,
      `Separa o ganho do ${gloss('unwarp', 'desempeno C∞')} vs. ${gloss('mixem', 'Mistura EM')} em 7 cenários, e testa 5 ataques adaptativos realistas (trolls com 35–41 acertos, clones com 2–4 respostas alteradas, abandono das últimas 15 questões e caderno Amarelo misturado no Azul).`,
      `Separates ${gloss('unwarp', 'C∞ unwarping')} vs. ${gloss('mixem', 'MixEM')} across 7 scenarios, and tests 5 realistic adaptive attacks (35–41 hit trolls, 2–4 bit tweaked clones, partial abandoners, and real Yellow-booklet sheets mixed into Blue).`
    )}</p>
    <div class="controls-row">
      <div class="segmented">
        <button id="e10-tab-abl" class="${ui.exp10Tab === 'ablation' ? 'active' : ''}">${L(lang, 'Cenários Principais', 'Core Scenarios')}</button>
        <button id="e10-tab-adv" class="${ui.exp10Tab === 'adaptive' ? 'active' : ''}">${L(lang, 'Ataques Adaptativos', 'Adaptive Attacks')}</button>
      </div>
    </div>
    <div class="chart-frame" id="exp10-chart"></div>
  `;

  document.getElementById('e10-tab-abl')?.addEventListener('click', () => {
    ui.exp10Tab = 'ablation';
    onChange();
  });
  document.getElementById('e10-tab-adv')?.addEventListener('click', () => {
    ui.exp10Tab = 'adaptive';
    onChange();
  });

  if (ui.exp10Tab === 'ablation') {
    const groups: BarGroup[] = data.ablation.map((r: AnyExp) => ({
      label: EXP10_ABL_LABELS[r.key]?.[lang] ?? r.key,
      values: [
        { key: 'm0l', name: L(lang, 'M0 Linear', 'M0 Linear'), value: r.m0_lin, color: '#d1d5db' },
        { key: 'm0u', name: L(lang, 'M0 Desempeno', 'M0 Unwarped'), value: r.m0_unw, color: '#9ca3af' },
        { key: 'm2b', name: L(lang, 'M2 Cego', 'M2 Blind'), value: r.m2_blind, color: '#111827' },
        { key: 'm2o', name: L(lang, 'M2 Oráculo', 'M2 Oracle'), value: r.m2_oracle, color: '#1d4ed8' },
      ],
    }));
    renderGroupedBarChart(document.getElementById('exp10-chart')!, groups, { yLabel: 'MAE Geral (pts)', height: 260 });
  } else {
    const groups: BarGroup[] = data.adaptive.map((r: AnyExp) => ({
      label: EXP10_ADV_LABELS[r.key]?.[lang] ?? r.key,
      values: [
        { key: 'm0u', name: L(lang, 'M0 Desempeno', 'M0 Unwarped'), value: r.m0_unw, color: '#d1d5db' },
        { key: 'm2b', name: L(lang, 'M2 Cego (Geral)', 'M2 Blind (ALL)'), value: r.m2_blind, color: '#111827' },
        { key: 'm2t', name: 'M2 (Top-1%)', value: r.m2_top1, color: '#1d4ed8' },
      ],
    }));
    renderGroupedBarChart(document.getElementById('exp10-chart')!, groups, { yLabel: 'MAE (pts)', height: 260 });
  }
}

function renderExp11(data: AnyExp, lang: Lang): void {
  const el = document.getElementById('exp11');
  if (!el || !data) return;
  el.innerHTML = `
    <h2>${L(lang, 'Experimento 11 — Bancos Históricos de 3 Edições e Recuperação Pré-2020', 'Experiment 11 — 3-Edition Historical Banks & Pre-2020 Recovery')}</h2>
    <p class="subtitle">ENEM 2021 (Noite da Prova) · 5 repetições · Priori de 1 ano vs. Banco de 3 edições</p>
    <p class="lead">${L(
      lang,
      `Mostra como combinar 3 edições históricas (recuperando parâmetros de 2014–2017 via inversão do ${gloss('eap', 'EAP')}) suaviza choques de um único ano atípico.`,
      `Shows how pooling 3 historical editions (recovering 2014–2017 item parameters via ${gloss('eap', 'EAP')} score inversion) smooths out single-year outliers.`
    )}</p>
    <div class="chart-frame" id="exp11-chart"></div>
  `;

  const groups: BarGroup[] = ['MT', 'CN', 'CH', 'LC'].map((a) => ({
    label: a,
    values: [
      { key: 's20', name: L(lang, 'Só ano anterior (2020)', 'Prior year only (2020)'), value: data[a].single_2020, color: '#9ca3af' },
      { key: 'b3', name: L(lang, 'Banco de 3 edições', '3-Edition Bank'), value: data[a].bank_3ed, color: '#111827' },
      { key: 'orc', name: L(lang, 'Oráculo 2021', 'Oracle 2021'), value: data[a].oracle, color: '#1d4ed8' },
    ],
  }));
  renderGroupedBarChart(document.getElementById('exp11-chart')!, groups, { yLabel: 'MAE Geral (pts)', height: 250 });
}

function renderExp13(data: AnyExp, lang: Lang): void {
  const el = document.getElementById('exp13');
  if (!el || !data) return;
  const rows = ['MT', 'CN', 'CH', 'LC']
    .map(
      (a) => `
    <tr>
      <td class="exp-id">${a}</td>
      <td class="num">${data.flips[a].n_flips.toLocaleString()}</td>
      <td class="num good"><strong>${data.flips[a].inversions}</strong></td>
      <td class="num">${data.flips[a].pass_pct.toFixed(2)}%</td>
      <td class="num">+${data.flips[a].median_delta.toFixed(1)} pts</td>
    </tr>`
    )
    .join('');

  el.innerHTML = `
    <h2>${L(lang, 'Experimento 13 — Auditoria de Monotonicidade Estrita (4,77M de Folhas)', 'Experiment 13 — Strict Dominance Monotonicity Audit (4.77M Rows)')}</h2>
    <p class="subtitle">ENEM 2020 & 2021 · Teste exaustivo de justiça: +1 acerto nunca reduz a nota</p>
    <p class="lead">${L(
      lang,
      `Verifica exaustivamente a ${gloss('monotonicity', 'monotonicidade estrita (k = 1)')}: acertar uma questão adicional mantendo todas as outras iguais SEMPRE aumenta a nota.`,
      `Exhaustively verifies ${gloss('monotonicity', 'strict dominance monotonicity (k = 1)')}: getting one extra question right (all else equal) ALWAYS increases the score.`
    )}</p>
    <div class="data-table-wrap">
      <table class="data-table">
        <thead>
          <tr>
            <th>${L(lang, 'Área', 'Area')}</th>
            <th class="num">${L(lang, 'Trocas (+1 acerto) testadas', 'Single-item flips tested')}</th>
            <th class="num">${L(lang, 'Inversões (< 0)', 'Inversions (< 0)')}</th>
            <th class="num">${L(lang, 'Aprovação estrita', 'Strict pass')}</th>
            <th class="num">${L(lang, 'Ganho mediano', 'Median gain')}</th>
          </tr>
        </thead>
        <tbody>${rows}</tbody>
      </table>
    </div>
  `;
}

const EXP14_LABELS: Record<string, { 'pt-BR': string; en: string }> = {
  gamma_0x: { 'pt-BR': 'Sem viés', en: 'Unbiased' },
  'gamma_0.5x': { 'pt-BR': '0,5× Viés', en: '0.5× Bias' },
  baseline_1x: { 'pt-BR': '1× Noite', en: '1× Night' },
  gamma_2x: { 'pt-BR': '2× Extremo', en: '2× Extreme' },
  gamma_neg1x: { 'pt-BR': '−1× Invert.', en: '−1× Invert.' },
  struct_middle_only: { 'pt-BR': 'Só Médio', en: 'Middle Only' },
  struct_bimodal: { 'pt-BR': 'Bimodal', en: 'Bimodal' },
  struct_private_only: { 'pt-BR': 'Privadas', en: 'Private' },
  struct_public_only: { 'pt-BR': 'Públicas', en: 'Public' },
};

function renderExp14(data: AnyExp, lang: Lang, ui: ExtraExpUiState, onChange: () => void): void {
  const el = document.getElementById('exp14');
  if (!el || !data) return;
  const rows = data[ui.exp14Area] ?? [];

  el.innerHTML = `
    <h2>${L(lang, 'Experimento 14 — Sensibilidade às Premissas de Seleção e Contaminação', 'Experiment 14 — Selection & Contamination Assumption Sensitivity')}</h2>
    <p class="subtitle">ENEM 2021 (MT, LC) · 9 regimes principais (sem viés, 0,5×–2×, invertido −1× e cortes estruturais)</p>
    <p class="lead">${L(
      lang,
      'Mapeia onde o M2 permanece estável e onde quebra quando a amostra real viola a premissa de bolha de notas altas.',
      'Maps where M2 stays stable and where it degrades when the real sample violates the high-score-bubble assumption.'
    )}</p>
    <div class="controls-row">
      <div class="segmented">
        <button id="e14-mt" class="${ui.exp14Area === 'MT' ? 'active' : ''}">2021 MT</button>
        <button id="e14-lc" class="${ui.exp14Area === 'LC' ? 'active' : ''}">2021 LC</button>
      </div>
    </div>
    <div class="chart-frame" id="exp14-chart"></div>
  `;

  document.getElementById('e14-mt')?.addEventListener('click', () => {
    ui.exp14Area = 'MT';
    onChange();
  });
  document.getElementById('e14-lc')?.addEventListener('click', () => {
    ui.exp14Area = 'LC';
    onChange();
  });

  const groups: BarGroup[] = rows.map((r: AnyExp) => ({
    label: EXP14_LABELS[r.key]?.[lang] ?? r.label,
    sublabel: `r(b)=${r.b_r.toFixed(2)}`,
    values: [
      { key: 'm0', name: L(lang, 'M0 Linear', 'M0 Linear'), value: r.m0_lin, color: '#d1d5db' },
      { key: 'm2b', name: L(lang, 'M2 Cego', 'M2 Blind'), value: r.m2_blind, color: '#111827' },
      { key: 'm2o', name: L(lang, 'M2 Oráculo', 'M2 Oracle'), value: r.m2_oracle, color: '#1d4ed8' },
    ],
  }));
  renderGroupedBarChart(document.getElementById('exp14-chart')!, groups, { yLabel: 'MAE Geral (pts)', height: 270 });
}

function renderExp15(data: AnyExp, lang: Lang, ui: ExtraExpUiState, onChange: () => void): void {
  const el = document.getElementById('exp15');
  if (!el || !data) return;
  const scales: ('0x' | '0.5x' | '1x' | '2x')[] = ['0x', '0.5x', '1x', '2x'];
  const scaleLabels: Record<string, string> = {
    '0x': L(lang, '0× Sem viés', '0× Unbiased'),
    '0.5x': L(lang, '0,5× Moderado', '0.5× Mild'),
    '1x': L(lang, '1× Noite da Prova', '1× Exam Night'),
    '2x': L(lang, '2× Extremo', '2× Extreme'),
  };
  const techs = [
    { key: 'MixEM', label: L(lang, 'Mistura EM (filtro de veneno)', 'Contamination-Mixture EM') },
    { key: 'Unwarp', label: L(lang, 'Desempeno suave por partes (C∞)', 'Smooth piecewise unwarping (C∞)') },
    { key: 'c_prior', label: L(lang, 'Priori Beta de chute (c)', 'Informative Beta guessing prior (c)') },
    { key: 'Dedup', label: L(lang, 'Remoção de duplicatas / clones', 'Exact & near-duplicate capping') },
    { key: 'Split-lz', label: L(lang, 'Corte por metades (Split-lz)', 'Split-half person-fit (Split-lz)') },
  ];

  const rowsHtml = techs
    .map((tech) => {
      const vals = ['MT', 'CN', 'CH', 'LC'].map((a) => data[a][ui.exp15Scale][tech.key] as number);
      const avg = vals.reduce((s, v) => s + v, 0) / vals.length;
      const isAlert = tech.key === 'Split-lz';
      return `
        <tr class="${isAlert ? 'row-alert' : ''}">
          <td><strong>${escapeHtml(tech.label)}</strong></td>
          ${vals.map((v) => `<td class="num">${v >= 0 ? '+' : ''}${v.toFixed(1)}</td>`).join('')}
          <td class="num"><strong>${avg >= 0 ? '+' : ''}${avg.toFixed(1)} pts</strong></td>
        </tr>`;
    })
    .join('');

  el.innerHTML = `
    <h2>${L(lang, 'Experimento 15 — Quanto Cada Técnica Realmente Ajuda (Ablação CV 5-Fold)', 'Experiment 15 — How Much Each Technique Actually Helps (5-Fold CV Ablation)')}</h2>
    <p class="subtitle">ENEM 2021 · 4 áreas × 4 intensidades × 5 divisões · Ganho em pontos de MAE (positivo = técnica ajuda)</p>
    <p class="lead">${L(
      lang,
      `Mede por ${gloss('ablation', 'ablação leave-one-out')} o impacto isolado de remover cada uma das 5 técnicas de robustez do M2.`,
      `Uses ${gloss('ablation', 'leave-one-out ablation')} to measure the isolated impact of removing each of M2’s 5 robustness techniques.`
    )}</p>
    <div class="controls-row">
      <div class="segmented">
        ${scales.map((s) => `<button data-e15-sc="${s}" class="${ui.exp15Scale === s ? 'active' : ''}">${scaleLabels[s]}</button>`).join('')}
      </div>
    </div>
    <div class="data-table-wrap">
      <table class="data-table">
        <thead>
          <tr>
            <th>${L(lang, 'Técnica', 'Technique')}</th>
            <th class="num">MT</th>
            <th class="num">CN</th>
            <th class="num">CH</th>
            <th class="num">LC</th>
            <th class="num">${L(lang, 'Média 4 áreas', '4-Area Avg')}</th>
          </tr>
        </thead>
        <tbody>${rowsHtml}</tbody>
      </table>
    </div>
    <div class="callout">
      <div class="callout-title">${L(lang, 'O que cortar do pipeline', 'What to prune from the pipeline')}</div>
      <p>${L(
        lang,
        `A ${gloss('mixem', 'Mistura EM')} e o ${gloss('unwarp', 'desempeno C∞')} entregam mais de 90% do ganho real; o ${gloss('split_lz', 'Split-lz')} contribui ~0,0 em 0×–1× e atrapalha em 2× uma vez que a Mistura EM está ativa — motivando sua aposentadoria no M3 (2,01× mais rápido).`,
        `${gloss('mixem', 'MixEM')} and ${gloss('unwarp', 'C∞ unwarping')} deliver >90% of the real gain; ${gloss('split_lz', 'Split-lz')} adds ~0.0 at 0×–1× and hurts at 2× once MixEM is active — motivating its retirement in M3 (2.01× faster).`
      )}</p>
    </div>
  `;

  el.querySelectorAll<HTMLButtonElement>('[data-e15-sc]').forEach((b) =>
    b.addEventListener('click', () => {
      ui.exp15Scale = b.dataset.e15Sc as ExtraExpUiState['exp15Scale'];
      onChange();
    })
  );
}

function renderExp16(data: AnyExp, lang: Lang, ui: ExtraExpUiState, onChange: () => void): void {
  const el = document.getElementById('exp16');
  if (!el || !data) return;
  const years: ('2018' | '2019' | '2020' | '2021')[] = ['2018', '2019', '2020', '2021'];
  const cur = data[ui.exp16Year];

  el.innerHTML = `
    <h2>${L(lang, 'Experimento 16 — Validação Causal Multiano (ENEM 2018–2021)', 'Experiment 16 — Multi-Year Causal Validation (ENEM 2018–2021)')}</h2>
    <p class="subtitle">16 provas fora do tempo (2018–2021 × 4 áreas) · Janela de 3 edições estritamente anteriores</p>
    <p class="lead">${L(
      lang,
      `Avalia o M2 de forma ${gloss('causal', 'estritamente causal')} ao longo de 4 anos consecutivos com microdados recém-ingeridos de 2018 e 2019.`,
      `Evaluates M2 in a ${gloss('causal', 'strictly causal')} setup across 4 consecutive years using newly ingested 2018 and 2019 microdata.`
    )}</p>
    <div class="controls-row">
      <div class="segmented">
        ${years.map((y) => `<button data-e16-y="${y}" class="${ui.exp16Year === y ? 'active' : ''}">ENEM ${y}</button>`).join('')}
      </div>
    </div>
    <div class="chart-frame" id="exp16-chart"></div>
    <div class="callout attention">
      <div class="callout-title">${L(lang, 'Choque de montagem em 2018', '2018 exam-assembly shock')}</div>
      <p>${L(
        lang,
        `Selecione ENEM 2018 acima: embora o M2 vença o modelo de 2015 em 16/16 provas na Noite da Prova, o ${gloss('assembly_shock', 'choque de montagem')} de 2018 eleva o erro ${gloss('blind_oracle', 'cego')} para 50,7–63,8 pts (vs. 9,7–31,5 pts no Oráculo).`,
        `Select ENEM 2018 above: while M2 beats the 2015 baseline on 16/16 Exam-Night tests, 2018’s ${gloss('assembly_shock', 'exam-assembly shock')} pushes ${gloss('blind_oracle', 'blind')} MAE to 50.7–63.8 pts (vs. 9.7–31.5 pts Oracle).`
      )}</p>
    </div>
  `;

  el.querySelectorAll<HTMLButtonElement>('[data-e16-y]').forEach((b) =>
    b.addEventListener('click', () => {
      ui.exp16Year = b.dataset.e16Y as ExtraExpUiState['exp16Year'];
      onChange();
    })
  );

  const groups: BarGroup[] = ['MT', 'CN', 'CH', 'LC'].map((a) => ({
    label: a,
    values: [
      { key: 'b15', name: L(lang, 'Bonet (2015)', 'Bonet (2015)'), value: cur[a].bonet, color: '#d1d5db' },
      { key: 'm2w', name: L(lang, 'M2 Cego (3 anos)', 'M2 Blind (3-Yr)'), value: cur[a].m2_win3, color: '#111827' },
      { key: 'm2o', name: L(lang, 'M2 Oráculo', 'M2 Oracle'), value: cur[a].m2_oracle, color: '#1d4ed8' },
    ],
  }));
  renderGroupedBarChart(document.getElementById('exp16-chart')!, groups, {
    yLabel: L(lang, 'MAE Noite da Prova (pts)', 'Exam-Night MAE (pts)'),
    height: 250,
  });
}

function renderExp18(data: AnyExp, lang: Lang): void {
  const el = document.getElementById('exp18');
  if (!el || !data) return;
  const scales = ['0x', '0.5x', '1x', '2x'];
  const scaleLabels: Record<string, string> = {
    '0x': L(lang, '0× Sem viés', '0× Unbiased'),
    '0.5x': L(lang, '0,5× Moderado', '0.5× Mild'),
    '1x': L(lang, '1× Noite', '1× Night'),
    '2x': L(lang, '2× Extremo', '2× Extreme'),
  };

  el.innerHTML = `
    <h2>${L(lang, 'Experimento 18 — Mitigação da Subestimação no Topo (M3 Skew)', 'Experiment 18 — Upper-Tail Underprediction Mitigation (M3 Skew)')}</h2>
    <p class="subtitle">ENEM 2018–2021 (16 provas) · Mistura EM de 2 componentes + priori Skew-Normal ativada sob excesso de notas altas</p>
    <p class="lead">${L(
      lang,
      `Ataca a subestimação residual no Top-1% removendo o filtro de "gabaritos perfeitos" da ${gloss('mixem', 'Mistura EM')} (que descartava acidentalmente gabaritos reais de 44/44 como fraude) e ativando uma priori ${gloss('skew_normal', 'Skew-Normal')} apenas quando há excesso de notas muito altas.`,
      `Targets residual Top-1% underprediction by removing the "perfect sheet" component from ${gloss('mixem', 'MixEM')} (which accidentally flagged genuine 44/44 prodigies as bots) and gating a ${gloss('skew_normal', 'Skew-Normal')} prior when high scores dominate.`
    )}</p>
    <div class="chart-frame" id="exp18-chart"></div>
    <div class="callout">
      <div class="callout-title">${L(lang, 'Principal aprendizado', 'Key learning')}</div>
      <p>${L(
        lang,
        'Restaurou 100% de preservação dos estudantes reais que gabaritaram a prova (44/44, contra 34,6%–58,2% antes), cortou o erro Top-1% do Oráculo 1× de 17,0 → 13,1 pts (MT 850+: 21,5 → 15,0) e deixou amostras sem viés (0×) e quebras estruturais intactas.',
        'Restored 100% preservation of genuine 44/44 perfect sheets (up from 34.6%–58.2%), cut 1× Oracle Top-1% MAE from 17.0 → 13.1 pts (MT 850+: 21.5 → 15.0), and left unbiased (0×) and structural-break regimes untouched.'
      )}</p>
    </div>
  `;

  const groups: BarGroup[] = scales.map((sc) => ({
    label: scaleLabels[sc],
    values: [
      { key: 'bo', name: L(lang, 'M3 Base (Oráculo Top-1%)', 'M3 Base (Oracle Top-1%)'), value: data.grid_4yr[sc].base_oracle_top1, color: '#9ca3af' },
      { key: 'so', name: L(lang, 'M3 Skew (Oráculo Top-1%)', 'M3 Skew (Oracle Top-1%)'), value: data.grid_4yr[sc].skew_oracle_top1, color: '#1d4ed8' },
      { key: 'bb', name: L(lang, 'M3 Base (Cego Top-1%)', 'M3 Base (Blind Top-1%)'), value: data.grid_4yr[sc].base_blind_top1, color: '#d1d5db' },
      { key: 'sb', name: L(lang, 'M3 Skew (Cego Top-1%)', 'M3 Skew (Blind Top-1%)'), value: data.grid_4yr[sc].skew_blind_top1, color: '#111827' },
    ],
  }));
  renderGroupedBarChart(document.getElementById('exp18-chart')!, groups, {
    yLabel: L(lang, 'MAE Top-1% (média 4 anos, pts)', 'Top-1% MAE (4-yr avg, pts)'),
    height: 260,
  });
}
