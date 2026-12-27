import { escapeHtml } from './charts';
import type { Lang } from './i18n';

export interface GlossaryEntry {
  id: string;
  term: { 'pt-BR': string; en: string };
  short: { 'pt-BR': string; en: string };
  desc: { 'pt-BR': string; en: string };
}

export const GLOSSARY: GlossaryEntry[] = [
  {
    id: 'tri',
    term: { 'pt-BR': 'TRI / IRT (Teoria de Resposta ao Item)', en: 'IRT / TRI (Item Response Theory)' },
    short: { 'pt-BR': 'TRI', en: 'IRT' },
    desc: {
      'pt-BR': 'Modelo estatístico usado no ENEM que calcula a nota a partir do padrão completo de acertos e erros, considerando a dificuldade e o poder de discriminação de cada questão.',
      en: 'Statistical framework used by ENEM that scores students from their full pattern of hits and misses, accounting for each item’s difficulty and discrimination.',
    },
  },
  {
    id: '3pl',
    term: { 'pt-BR': 'Modelo 3PL (Logístico de 3 Parâmetros)', en: '3PL (3-Parameter Logistic Model)' },
    short: { 'pt-BR': '3PL', en: '3PL' },
    desc: {
      'pt-BR': 'Descreve cada questão por três números: discriminação (a), dificuldade (b) e chance de acerto ao acaso no chute (c).',
      en: 'Describes each question with three numbers: discrimination (a), difficulty (b), and guessing probability (c).',
    },
  },
  {
    id: 'em',
    term: { 'pt-BR': 'EM (Expectation–Maximization)', en: 'EM (Expectation–Maximization)' },
    short: { 'pt-BR': 'EM', en: 'EM' },
    desc: {
      'pt-BR': 'Algoritmo iterativo que alterna entre estimar a proficiência provável de cada estudante (passo E) e recalcular os parâmetros a, b, c das questões (passo M) até convergir.',
      en: 'Iterative algorithm alternating between estimating each student’s likely proficiency (E-step) and updating item parameters a, b, c (M-step) until convergence.',
    },
  },
  {
    id: 'mml',
    term: { 'pt-BR': 'MML-EM (Máxima Verossimilhança Marginal)', en: 'MML-EM (Marginal Maximum Likelihood)' },
    short: { 'pt-BR': 'MML-EM', en: 'MML-EM' },
    desc: {
      'pt-BR': 'Método padrão de calibração da TRI (Bock–Aitkin): integra a proficiência desconhecida θ sobre uma distribuição populacional (em geral Normal padrão) usando o algoritmo EM.',
      en: 'Standard IRT calibration method (Bock–Aitkin): integrates out unknown proficiency θ over a population distribution (typically standard Normal) using the EM algorithm.',
    },
  },
  {
    id: 'eap',
    term: { 'pt-BR': 'EAP (Expected A Posteriori)', en: 'EAP (Expected A Posteriori)' },
    short: { 'pt-BR': 'EAP', en: 'EAP' },
    desc: {
      'pt-BR': 'Método Bayesiano de pontuação usado pelo INEP: calcula a média ponderada da proficiência θ sobre uma grade fixa de 40 pontos em [−4, 4] e converte para a escala do ENEM.',
      en: 'Bayesian scoring method used by INEP: computes the posterior mean of proficiency θ over a fixed 40-point grid on [−4, 4] and maps it linearly to the ENEM scale.',
    },
  },
  {
    id: 'mae',
    term: { 'pt-BR': 'MAE (Erro Absoluto Médio)', en: 'MAE (Mean Absolute Error)' },
    short: { 'pt-BR': 'MAE', en: 'MAE' },
    desc: {
      'pt-BR': 'Distância média, em pontos do ENEM, entre a nota estimada pelo modelo e a nota oficial do INEP. Quanto menor, mais precisa a estimativa.',
      en: 'Average absolute distance, in ENEM points, between the model’s predicted score and INEP’s official score. Lower is better.',
    },
  },
  {
    id: 'srs',
    term: { 'pt-BR': 'SRS (Amostra Aleatória Simples)', en: 'SRS (Simple Random Sample)' },
    short: { 'pt-BR': 'SRS', en: 'SRS' },
    desc: {
      'pt-BR': 'Amostra sorteada de forma uniforme entre todos os participantes do Brasil, sem viés de seleção para notas altas e sem gabaritos falsos.',
      en: 'Uniform random sample drawn from the full national exam population, with no high-score selection bias and no fake answer sheets.',
    },
  },
  {
    id: 'blind_oracle',
    term: { 'pt-BR': 'Cego (Blind) vs. Oráculo (Oracle)', en: 'Blind vs. Oracle' },
    short: { 'pt-BR': 'Cego / Oráculo', en: 'Blind / Oracle' },
    desc: {
      'pt-BR': 'Cego usa apenas provas de anos anteriores (cenário real da noite da prova). Oráculo é um limite teórico que "espia" a distribuição oficial de dificuldade da prova do ano atual para isolar o erro de calibração do erro de mudança entre anos.',
      en: 'Blind uses only prior exam editions (real exam-night setting). Oracle is a theoretical lower bound that peeks at the target year’s true difficulty distribution to separate calibration error from cross-year difficulty drift.',
    },
  },
  {
    id: 'mixem',
    term: { 'pt-BR': 'Mistura EM (Contamination-Mixture EM)', en: 'Contamination-Mixture EM (MixEM)' },
    short: { 'pt-BR': 'Mistura EM', en: 'MixEM' },
    desc: {
      'pt-BR': 'Extensão do algoritmo EM que modela cada folha de respostas como uma mistura de estudantes genuínos + spam aleatório + falsos perfeitos, reduzindo automaticamente o peso de gabaritos suspeitos.',
      en: 'Extension of EM modeling each answer sheet as a mixture of genuine students + random spam + fake perfects, smoothly downweighting aberrant sheets.',
    },
  },
  {
    id: 'unwarp',
    term: { 'pt-BR': 'Desempeno Suave por Partes (C∞ Unwarp)', en: 'Smooth Piecewise Unwarping (C∞)' },
    short: { 'pt-BR': 'Desempeno C∞', en: 'Piecewise Unwarp' },
    desc: {
      'pt-BR': 'Transformação matemática suave de duas inclinações (ancorada nos quantis históricos de dificuldade) que desfaz o esticamento artificial das questões fáceis causado pela falta de notas baixas na amostra.',
      en: 'Smooth two-slope transformation (anchored to historical difficulty quantiles) that undoes artificial stretching of easy items caused by missing low-scoring students.',
    },
  },
  {
    id: 'beta_prior',
    term: { 'pt-BR': 'Priori Beta no Chute (c)', en: 'Informative Beta Prior on Guessing (c)' },
    short: { 'pt-BR': 'Priori Beta em c', en: 'Beta Prior on c' },
    desc: {
      'pt-BR': 'Restrição Bayesiana baseada em edições passadas que mantém o parâmetro de chute c próximo de ~17–20%, impedindo que a dificuldade b e o chute c explodam quando há poucos estudantes de nota baixa.',
      en: 'Bayesian constraint fitted to past exams keeping guessing c near ~17–20%, preventing b and c from blowing up via collinearity when low-ability students are scarce.',
    },
  },
  {
    id: 'split_lz',
    term: { 'pt-BR': 'Índice lz e Corte por Metades (Split-lz)', en: 'Person-Fit lz & Split-Half Check (Split-lz)' },
    short: { 'pt-BR': 'Split-lz', en: 'Split-lz' },
    desc: {
      'pt-BR': 'Estatística de Drasgow (1985) que mede quão incoerente é o padrão de respostas de um candidato (na prova inteira e em cada metade). Testada no M2 e aposentada no M3 após a ablação do Exp 15 mostrar ganho nulo com Mistura EM ativa.',
      en: 'Drasgow (1985) standardized person-fit index checking response coherence on the full exam and each half. Tested in M2 and retired in M3 after Exp 15 showed ~0 gain once MixEM is active.',
    },
  },
  {
    id: 'skew_normal',
    term: { 'pt-BR': 'Distribuição Skew-Normal (α)', en: 'Skew-Normal Distribution (α)' },
    short: { 'pt-BR': 'Skew-Normal', en: 'Skew-Normal' },
    desc: {
      'pt-BR': 'Generalização da curva Normal com um parâmetro de assimetria α. No ENEM, as notas reais são assimétricas à direita (cauda superior mais longa).',
      en: 'Generalization of the Normal curve with a skewness parameter α. Real ENEM score distributions are right-skewed (longer upper tail).',
    },
  },
  {
    id: 'fisher',
    term: { 'pt-BR': 'Informação de Fisher e Colinearidade b–c', en: 'Fisher Information & b–c Collinearity' },
    short: { 'pt-BR': 'Colinearidade b–c', en: 'b–c Collinearity' },
    desc: {
      'pt-BR': 'Mede quanto os dados conseguem fixar cada parâmetro. Sem estudantes abaixo da dificuldade b de uma questão fácil, o modelo não distingue "questão fácil" de "chute alto", inflando o erro de b e c.',
      en: 'Measures how tightly the data pins down each parameter. Without students below an easy item’s difficulty b, the model cannot separate "easy item" from "high guessing", inflating SE(b) and SE(c).',
    },
  },
  {
    id: 'ablation',
    term: { 'pt-BR': 'Ablação Leave-One-Out e CV 5-Fold', en: 'Leave-One-Out Ablation & 5-Fold CV' },
    short: { 'pt-BR': 'Ablação / CV 5-fold', en: 'Ablation / 5-Fold CV' },
    desc: {
      'pt-BR': 'Teste sistemático em que se remove um componente do método por vez, repetindo em 5 divisões independentes dos dados (validação cruzada), para medir o que realmente gera ganho.',
      en: 'Systematic test removing one pipeline component at a time across 5 disjoint data splits (cross-validation) to measure which components genuinely improve accuracy.',
    },
  },
  {
    id: 'causal',
    term: { 'pt-BR': 'Validação Estritamente Causal / Fora do Tempo', en: 'Strictly Causal / Out-of-Time Validation' },
    short: { 'pt-BR': 'Fora do tempo', en: 'Out-of-time' },
    desc: {
      'pt-BR': 'Garante zero vazamento de dados do futuro: para prever o ENEM de um ano (ex.: 2021), o modelo só pode usar informações publicadas em anos estritamente anteriores (ex.: até 2020).',
      en: 'Guarantees zero future leakage: when predicting a target year (e.g., 2021), the model may only use historical data from strictly earlier years (e.g., up to 2020).',
    },
  },
  {
    id: 'monotonicity',
    term: { 'pt-BR': 'Monotonicidade Estrita de Dominância (k = 1)', en: 'Strict Dominance Monotonicity (k = 1)' },
    short: { 'pt-BR': 'Monotonicidade', en: 'Monotonicity' },
    desc: {
      'pt-BR': 'Propriedade de justiça obrigatória: se dois estudantes têm o mesmo gabarito exceto por 1 acerto a mais para o estudante A, a nota de A nunca pode ser menor que a de B.',
      en: 'Essential fairness property: if two students have identical answer sheets except student A gets 1 extra item right, A’s score can never be lower than B’s.',
    },
  },
  {
    id: 'assembly_shock',
    term: { 'pt-BR': 'Choque de Montagem da Prova', en: 'Exam-Assembly Shock' },
    short: { 'pt-BR': 'Choque de montagem', en: 'Assembly shock' },
    desc: {
      'pt-BR': 'Quando o INEP monta uma prova cuja dificuldade mediana salta bruscamente em relação aos anos anteriores (como em 2018), impondo um erro inevitável a qualquer estimador que só vê respostas sem notas oficiais.',
      en: 'When INEP assembles an edition whose median item difficulty jumps sharply relative to prior years (as in 2018), imposing an irreducible floor on any responses-only estimator.',
    },
  },
];

const BY_ID = new Map(GLOSSARY.map((g) => [g.id, g]));

/** Wrap a technical term in an interactive popover trigger. */
export function gloss(id: string, display: string): string {
  return `<span class="gloss-term" tabindex="0" data-gloss="${id}">${display}</span>`;
}

export function renderGlossarySection(container: HTMLElement, lang: Lang): void {
  const title = lang === 'pt-BR' ? 'Glossário' : 'Glossary';
  const lead =
    lang === 'pt-BR'
      ? 'Passe o mouse (ou toque) sobre qualquer termo sublinhado no texto para ver sua definição instantaneamente, ou consulte a lista completa abaixo.'
      : 'Hover (or tap) any underlined term in the text to see its definition in place, or browse the full list below.';

  const items = GLOSSARY.map(
    (g) => `
      <div class="gloss-row" id="gloss-${g.id}">
        <dt>${escapeHtml(g.term[lang])}</dt>
        <dd>${escapeHtml(g.desc[lang])}</dd>
      </div>
    `
  ).join('');

  container.innerHTML = `
    <h2>${title}</h2>
    <p class="lead">${lead}</p>
    <dl class="gloss-list">${items}</dl>
  `;
}

let popoverEl: HTMLElement | null = null;
let boundRoot: HTMLElement | null = null;
let currentLang: Lang = 'pt-BR';

export function bindGlossaryPopovers(root: HTMLElement, lang: Lang): void {
  currentLang = lang;
  if (!popoverEl) {
    popoverEl = document.createElement('div');
    popoverEl.className = 'gloss-popover';
    popoverEl.setAttribute('role', 'tooltip');
    document.body.appendChild(popoverEl);
  }
  if (boundRoot === root) return;
  boundRoot = root;

  const show = (target: HTMLElement) => {
    if (!popoverEl) return;
    const id = target.dataset.gloss;
    if (!id) return;
    const entry = BY_ID.get(id);
    if (!entry) return;

    popoverEl.innerHTML = `<strong>${escapeHtml(entry.term[currentLang])}</strong><span>${escapeHtml(entry.desc[currentLang])}</span>`;
    popoverEl.classList.add('visible');

    const rect = target.getBoundingClientRect();
    const popW = Math.min(320, window.innerWidth - 24);
    popoverEl.style.maxWidth = `${popW}px`;
    const popRect = popoverEl.getBoundingClientRect();

    let left = rect.left + rect.width / 2 - popRect.width / 2;
    left = Math.max(12, Math.min(window.innerWidth - popRect.width - 12, left));
    let top = rect.top - popRect.height - 10;
    if (top < 12) top = rect.bottom + 10;

    popoverEl.style.left = `${left}px`;
    popoverEl.style.top = `${top}px`;
  };

  const hide = () => {
    popoverEl?.classList.remove('visible');
  };

  root.addEventListener('mouseover', (e) => {
    const t = (e.target as HTMLElement | null)?.closest<HTMLElement>('.gloss-term');
    if (t) show(t);
  });
  root.addEventListener('mouseout', (e) => {
    const t = (e.target as HTMLElement | null)?.closest<HTMLElement>('.gloss-term');
    if (t) hide();
  });
  root.addEventListener('focusin', (e) => {
    const t = (e.target as HTMLElement | null)?.closest<HTMLElement>('.gloss-term');
    if (t) show(t);
  });
  root.addEventListener('focusout', (e) => {
    const t = (e.target as HTMLElement | null)?.closest<HTMLElement>('.gloss-term');
    if (t) hide();
  });
  root.addEventListener('click', (e) => {
    const t = (e.target as HTMLElement | null)?.closest<HTMLElement>('.gloss-term');
    if (t) show(t);
    else hide();
  });
  window.addEventListener('scroll', hide, { passive: true });
}
