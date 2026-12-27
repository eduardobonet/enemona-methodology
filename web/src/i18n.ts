export type Lang = 'en' | 'pt-BR';

export interface Translations {
  metaTitle: string;
  nav: {
    starters: string;
    lab: string;
    exp12: string;
    exp17: string;
  };
  hero: {
    kicker: string;
    title: string;
    subtitle: string;
    scopeNote: string;
    stat1Label: string;
    stat1Sub: string;
    stat2Label: string;
    stat2Sub: string;
    stat3Label: string;
    stat3Sub: string;
  };
  starters: {
    title: string;
    lead: string;
    p1: string;
    p2: string;
    iccTitle: string;
    iccDesc: string;
    paramA: string;
    paramAHint: string;
    paramB: string;
    paramBHint: string;
    paramC: string;
    paramCHint: string;
    axisTheta: string;
    axisProb: string;
    inflectionLabel: string;
    coherenceTitle: string;
    coherenceDesc: string;
    presetCoherent: string;
    presetIncoherent: string;
    presetMixed: string;
    hitsLabel: string;
    scoreLabel: string;
    seLabel: string;
    gridHint: string;
    easyTag: string;
    hardTag: string;
    takeawayTitle: string;
    takeawayBody: string;
  };
  lab: {
    title: string;
    lead: string;
    loadBtn: string;
    loadingBtn: string;
    loadedStatus: string;
    runBtn: string;
    runningBtn: string;
    presetSrs: string;
    presetExamNight: string;
    presetSevere: string;
    nCalLabel: string;
    biasLabel: string;
    poisonLabel: string;
    calSummary: string;
    naiveLabel: string;
    robustLabel: string;
    allMae: string;
    top1Mae: string;
    meanBias: string;
    bCorr: string;
    scatterTitle: string;
    scatterX: string;
    scatterY: string;
    decileTitle: string;
    decileX: string;
    decileY: string;
    attentionTitle: string;
    attentionBody: string;
  };
  exp12: {
    title: string;
    subtitle: string;
    lead: string;
    regimeExamNight: string;
    regimeSrs: string;
    metricAll: string;
    metricTop1: string;
    yAxisMae: string;
    models: {
      bonet_2015: string;
      bonet_2015_pop2020: string;
      m0_linear_2020: string;
      enemona_2026_2020prior: string;
      enemona_2026_3ed: string;
    };
    learningTitle: string;
    learningBody: string;
    caveatTitle: string;
    caveatBody: string;
  };
  exp17: {
    title: string;
    subtitle: string;
    lead: string;
    yearAll: string;
    areaAll: string;
    metricAll: string;
    metricTop1: string;
    models: {
      bonet_2015: string;
      m2_old: string;
      m3_lean_adaptive: string;
      m3_oracle: string;
    };
    scales: {
      '0x': string;
      '0.5x': string;
      '1x': string;
      '2x': string;
    };
    wBiasCaption: string;
    speedupCaption: string;
    learningTitle: string;
    learningBody: string;
    structuralTitle: string;
    structuralDesc: string;
    colRegime: string;
    colBias: string;
    colWBias: string;
    colM2: string;
    colM3: string;
    limitTitle: string;
    limitBody: string;
  };
  footer: {
    text: string;
    offlineReady: string;
  };
}

export const COPY: Record<Lang, Translations> = {
  en: {
    metaTitle: 'Enemona — IRT Methodology Explorer',
    nav: {
      starters: 'IRT for Starters',
      lab: 'Live IRT Lab',
      exp12: 'Exp 12',
      exp17: 'Exp 17',
    },
    hero: {
      kicker: 'ENEM IRT / TRI Methodology',
      title: 'Recovering ENEM item parameters from biased, poisoned exam-night responses',
      subtitle:
        'Immediately after the ENEM exam, official scores and item parameters do not exist. Collaborative score calculators only see self-selected, high-scoring, partially fake answer sheets.',
      scopeNote:
        'Interactive methodology preview — starting with an IRT primer, an in-browser calibration lab (25,000 real ENEM 2021 students), and 2 core experiments (Exp 12 & Exp 17).',
      stat1Label: 'Exam-Night MAE (16 exams)',
      stat1Sub: '135.2 → 32.3 pts vs. Bonet (2015)',
      stat2Label: 'Clean SRS MAE (0× bias)',
      stat2Sub: '28.8 → 21.6 pts (Lean Adaptive M3)',
      stat3Label: 'EM Runtime Speedup',
      stat3Sub: '2.01× faster than M2 (Split-lz retired)',
    },
    starters: {
      title: 'IRT for Starters',
      lead: 'Why two students with the exact same number of correct answers receive different ENEM scores.',
      p1: 'In classical tests, every question is worth 1 point. In ENEM, scoring uses Item Response Theory (3-Parameter Logistic model, 3PL). Each question is described by three numbers: how sharply it separates stronger from weaker students (a), how difficult it is (b), and the chance of getting it right by guessing (c).',
      p2: 'The exam looks at your full pattern of hits and misses. Missing easy questions while getting very hard ones right looks mathematically like lucky guessing — so the model estimates a lower proficiency (θ) than a student with the same hit count who got the easy and medium questions right.',
      iccTitle: '1. The 3PL Item Characteristic Curve',
      iccDesc: 'Drag the three parameters to see how a single question behaves across the ENEM scale (D = 1.0, INEP 2009 Math scale).',
      paramA: 'Discrimination (a)',
      paramAHint: 'Slope at inflection',
      paramB: 'Difficulty (b)',
      paramBHint: 'Score where P = (1+c)/2',
      paramC: 'Guessing (c)',
      paramCHint: 'Lower asymptote',
      axisTheta: 'Student proficiency (ENEM scale)',
      axisProb: 'P(correct)',
      inflectionLabel: 'Inflection',
      coherenceTitle: '2. Same 22/44 hits, different ENEM scores',
      coherenceDesc:
        'Below are the 44 active items from ENEM 2021 Mathematics (official INEP parameters), sorted from easiest to hardest. Toggle individual items or use the presets — your score is computed live with INEP’s exact 40-node EAP engine.',
      presetCoherent: 'Coherent (22 easiest)',
      presetIncoherent: 'Incoherent (22 hardest)',
      presetMixed: 'Alternating (22 hits)',
      hitsLabel: 'Correct answers',
      scoreLabel: 'Exact INEP EAP Score',
      seLabel: 'Posterior SE',
      gridHint: 'Click any item to flip correct (dark) / incorrect (light). Ordered by official difficulty b.',
      easyTag: 'Easiest',
      hardTag: 'Hardest',
      takeawayTitle: 'Why exam-night calibration breaks',
      takeawayBody:
        'INEP calibrates (a, b, c) on pre-tested national samples anchored to 2009. On exam night, self-input sites only see a high-scoring bubble (+100 to +190 pts) mixed with fake or wrong-booklet sheets. Standard IRT assumes the sample is average — shifting everyone’s estimated score down by ~100–190 points.',
    },
    lab: {
      title: 'Live In-Browser IRT Lab (25,000 Real ENEM 2021 Students)',
      lead: 'Download a 195 KB binary sample of 25,000 real ENEM 2021 Mathematics students and run Bock–Aitkin 3PL MML-EM directly in your browser (Web Worker).',
      loadBtn: 'Download 25k ENEM 2021 dataset (195 KB)',
      loadingBtn: 'Loading 25k dataset…',
      loadedStatus: 'Loaded 25,000 real ENEM 2021 MT students (44 active items, cached offline).',
      runBtn: 'Run 3PL calibration',
      runningBtn: 'Running EM in worker…',
      presetSrs: 'Clean SRS (0×)',
      presetExamNight: 'Exam Night (+180 pt, 15% poison)',
      presetSevere: 'Extreme (+195 pt, 20% poison)',
      nCalLabel: 'Calibration N',
      biasLabel: 'High-score selection bias',
      poisonLabel: 'Poisoned sheets (spam + fake perfect)',
      calSummary: 'Calibration sample genuine mean',
      naiveLabel: 'Naive MML (Bonet 2015)',
      robustLabel: 'Anchored Robust MML (2020 Bank)',
      allMae: 'Held-out ALL MAE',
      top1Mae: 'Top-1% MAE',
      meanBias: 'Mean signed bias',
      bCorr: 'Item b corr (r)',
      scatterTitle: 'Recovered vs. Official Item Difficulty (b)',
      scatterX: 'Official INEP difficulty b (2021 MT)',
      scatterY: 'Estimated difficulty b',
      decileTitle: 'Signed Score Error Across Held-Out Deciles (5,000 students)',
      decileX: 'Official ENEM 2021 MT score decile mean',
      decileY: 'Predicted − Official (pts)',
      attentionTitle: 'What to watch in the graphs',
      attentionBody:
        'Under Exam-Night bias, Naive MML recovers the relative ordering of items (high r) but shifts every difficulty b downward — collapsing predicted student scores by ~150–190 pts across all deciles. Anchoring to the causal 2020 item bank + contamination-mixture EM restores the scale without using any 2021 scores.',
    },
    exp12: {
      title: 'Experiment 12 — 11 Years Later: Bonet (2015) vs. Enemona (2026)',
      subtitle: 'Out-of-time ENEM 2021 · 4 areas · M = 10 seeds · N = 10,000 cal / 20,000 test',
      lead: 'Head-to-head comparison separating the gain from prior-year anchoring alone (M0 + 2020 Linear) vs. the full robust pipeline, across both Realistic Exam Night and Clean SRS.',
      regimeExamNight: 'Exam Night (+Bias & 15% Poison)',
      regimeSrs: 'Clean Unbiased SRS',
      metricAll: 'ALL MAE (pts)',
      metricTop1: 'Top-1% MAE (pts)',
      yAxisMae: 'Mean Absolute Error (ENEM pts, lower is better)',
      models: {
        bonet_2015: 'Bonet (2015)',
        bonet_2015_pop2020: 'Bonet + 2020 Pop',
        m0_linear_2020: 'M0 + 2020 Lin.',
        enemona_2026_2020prior: 'Enemona (2020 Prior)',
        enemona_2026_3ed: 'Enemona (3-Ed Bank)',
      },
      learningTitle: 'Key learning',
      learningBody:
        'On Exam Night, Enemona cuts MAE by 5.2×–7.8× (2020 Prior) and 4.5×–11.0× (3-Ed Bank) across all four areas. Naive MML collapses by 99–191 pts because fixing θ ~ N(0,1) centers the high-scoring exam-night bubble at 505.',
      caveatTitle: 'Honest trade-off (Clean SRS)',
      caveatBody:
        'Switch to Clean SRS + Top-1% MAE: on MT, the 3-Ed Bank regresses against Bonet (2015) (58.2 vs. 47.0 pts) because importing harder 2015/2017 MT editions pulls top-end predictions upward, and aggressive trimming taxes clean upper tails. This motivated Adaptive M3 in Experiment 17.',
    },
    exp17: {
      title: 'Experiment 17 — Lean Adaptive M3 Across 4 Consecutive Years (2018–2021)',
      subtitle: '16 strictly causal out-of-time exams · 4 scales (0×, 0.5×, 1×, 2×) · M = 3 seeds',
      lead: 'Removes redundant Split-lz refitting and LC piecewise unwarping (2.01× faster EM), and introduces a responses-only 3-moment selection-bias detector (w_bias ∈ [0, 1]) that blends population-anchored EAP on clean samples with item-bank anchoring under bias.',
      yearAll: '4-Year Avg (2018–2021)',
      areaAll: 'All 4 Areas',
      metricAll: 'ALL MAE (pts)',
      metricTop1: 'Top-1% MAE (pts)',
      models: {
        bonet_2015: 'Bonet (2015)',
        m2_old: 'Old M2',
        m3_lean_adaptive: 'Lean Adaptive M3',
        m3_oracle: 'M3 Oracle (lower bound)',
      },
      scales: {
        '0x': '0× Clean SRS',
        '0.5x': '0.5× Mild',
        '1x': '1× Exam Night',
        '2x': '2× Extreme',
      },
      wBiasCaption: 'Avg responses-only bias weight w_bias',
      speedupCaption: '2.01× faster EM than Old M2',
      learningTitle: 'Key learning',
      learningBody:
        'Across 16 causal exams, Lean Adaptive M3 rescues Clean SRS (0×) from 28.8 → 21.6 ALL MAE and 21.0 → 14.7 Top-1% MAE (w_bias = 0.12), while matching or beating Old M2 on Exam Night (1×: 32.3 ALL / 20.9 Top-1%, w_bias = 1.00) at half the runtime.',
      structuralTitle: 'Structural Assumption-Break Stress Test (2021 MT & LC)',
      structuralDesc: 'What happens when the sample distribution breaks the high-score-bubble assumption entirely?',
      colRegime: 'Regime',
      colBias: 'Gen. Bias',
      colWBias: 'w_bias',
      colM2: 'Old M2 (ALL / Top-1%)',
      colM3: 'M3 (ALL / Top-1%)',
      limitTitle: 'Unsolved limit that needs attention',
      limitBody:
        'Look at "Public Schools Only" (-28.4 pts on MT, -21.5 pts on LC): M3 detects w_bias = 0.02–0.11 because a mild downward shift is indistinguishable from national SRS using responses alone — causing MT Top-1% MAE to jump from 29.6 (M2) to 85.7 (M3). Similarly, 2018’s exam-assembly shock keeps blind Exam-Night MAE at 53.5–68.5 pts. Solving these requires school/participation covariates (R4/R5).',
    },
    footer: {
      text: 'Enemona Methodology · Proprietary Research Preview · Built with exact INEP 2009 EAP quadrature',
      offlineReady: 'Offline PWA ready',
    },
  },
  'pt-BR': {
    metaTitle: 'Enemona — Explorador da Metodologia TRI',
    nav: {
      starters: 'TRI para Iniciantes',
      lab: 'Lab TRI ao Vivo',
      exp12: 'Exp 12',
      exp17: 'Exp 17',
    },
    hero: {
      kicker: 'Metodologia TRI / IRT para o ENEM',
      title: 'Recuperando parâmetros dos itens do ENEM a partir de gabaritos enviesados e envenenados',
      subtitle:
        'Na noite da prova do ENEM, não existem notas oficiais nem parâmetros dos itens. Simuladores colaborativos recebem apenas uma amostra autosselecionada de notas altas, misturada com gabaritos falsos ou trocados.',
      scopeNote:
        'Prévia interativa da metodologia — começando com um guia de TRI para iniciantes, um laboratório de calibração no navegador (25.000 estudantes reais do ENEM 2021) e 2 experimentos centrais (Exp 12 e Exp 17).',
      stat1Label: 'MAE na Noite da Prova (16 provas)',
      stat1Sub: '135,2 → 32,3 pts vs. Bonet (2015)',
      stat2Label: 'MAE em Amostra Limpa (0× viés)',
      stat2Sub: '28,8 → 21,6 pts (Lean Adaptive M3)',
      stat3Label: 'Ganho de Velocidade no EM',
      stat3Sub: '2,01× mais rápido que o M2 (sem Split-lz)',
    },
    starters: {
      title: 'TRI para Iniciantes',
      lead: 'Por que duas pessoas com exatamente o mesmo número de acertos tiram notas diferentes no ENEM.',
      p1: 'Em provas tradicionais, cada questão vale 1 ponto. No ENEM, a nota usa a Teoria de Resposta ao Item (modelo logístico de 3 parâmetros, 3PL). Cada questão tem três números: quanto ela separa quem domina o conteúdo de quem não domina (a), sua dificuldade (b) e a chance de acerto ao acaso no chute (c).',
      p2: 'A prova avalia a coerência do seu padrão completo de acertos e erros. Errar questões fáceis e acertar questões muito difíceis parece matematicamente com chute — por isso o modelo estima uma proficiência (θ) menor do que a de quem teve o mesmo total de acertos, mas acertou as fáceis e médias.',
      iccTitle: '1. A Curva Característica do Item (CCI 3PL)',
      iccDesc: 'Mova os três parâmetros para ver como uma questão se comporta na escala do ENEM (D = 1,0, escala INEP 2009 de Matemática).',
      paramA: 'Discriminação (a)',
      paramAHint: 'Inclinação da curva',
      paramB: 'Dificuldade (b)',
      paramBHint: 'Nota onde P = (1+c)/2',
      paramC: 'Acerto ao acaso (c)',
      paramCHint: 'Assíntota inferior (chute)',
      axisTheta: 'Proficiência do estudante (escala ENEM)',
      axisProb: 'P(acerto)',
      inflectionLabel: 'Inflexão',
      coherenceTitle: '2. Mesmos 22/44 acertos, notas diferentes no ENEM',
      coherenceDesc:
        'Abaixo estão os 44 itens ativos de Matemática do ENEM 2021 (parâmetros oficiais do INEP), ordenados do mais fácil ao mais difícil. Clique nos itens ou use os perfis prontos — a nota é calculada ao vivo com o motor EAP exato de 40 nós do INEP.',
      presetCoherent: 'Coerente (22 mais fáceis)',
      presetIncoherent: 'Incoerente (22 mais difíceis)',
      presetMixed: 'Alternado (22 acertos)',
      hitsLabel: 'Acertos',
      scoreLabel: 'Nota EAP Exata (INEP)',
      seLabel: 'Erro-padrão (EP)',
      gridHint: 'Clique em qualquer questão para alternar acerto (escuro) / erro (claro). Ordenado pela dificuldade oficial b.',
      easyTag: 'Mais fácil',
      hardTag: 'Mais difícil',
      takeawayTitle: 'Por que a calibração na noite da prova falha',
      takeawayBody:
        'O INEP calibra (a, b, c) em pré-testes nacionais ancorados em 2009. Na noite da prova, simuladores só veem uma bolha de notas altas (+100 a +190 pts) misturada com gabaritos falsos ou cadernos trocados. A TRI padrão assume que a amostra representa a média do país — derrubando todas as notas estimadas em ~100–190 pontos.',
    },
    lab: {
      title: 'Laboratório TRI ao Vivo no Navegador (25.000 Estudantes Reais do ENEM 2021)',
      lead: 'Baixe um arquivo binário de 195 KB com 25.000 estudantes reais de Matemática do ENEM 2021 e execute o algoritmo Bock–Aitkin 3PL MML-EM diretamente no seu navegador (Web Worker).',
      loadBtn: 'Baixar amostra de 25k do ENEM 2021 (195 KB)',
      loadingBtn: 'Carregando base de 25k…',
      loadedStatus: '25.000 estudantes reais do ENEM 2021 MT carregados (44 itens ativos, em cache offline).',
      runBtn: 'Rodar calibração 3PL',
      runningBtn: 'Executando EM no worker…',
      presetSrs: 'Amostra Limpa SRS (0×)',
      presetExamNight: 'Noite da Prova (+180 pts, 15% veneno)',
      presetSevere: 'Extremo (+195 pts, 20% veneno)',
      nCalLabel: 'N de calibração',
      biasLabel: 'Viés de seleção (notas altas)',
      poisonLabel: 'Gabaritos envenenados (spam + falsos perfeitos)',
      calSummary: 'Média real dos genuínos na amostra',
      naiveLabel: 'MML Ingênuo (Bonet 2015)',
      robustLabel: 'MML Robusto Ancorado (Banco 2020)',
      allMae: 'MAE Geral (teste)',
      top1Mae: 'MAE Top-1%',
      meanBias: 'Viés médio',
      bCorr: 'Corr. de b (r)',
      scatterTitle: 'Dificuldade Recuperada vs. Oficial do INEP (b)',
      scatterX: 'Dificuldade oficial INEP b (2021 MT)',
      scatterY: 'Dificuldade estimada b',
      decileTitle: 'Erro Assinado por Decil de Nota (5.000 estudantes de teste)',
      decileX: 'Média oficial do decil (ENEM 2021 MT)',
      decileY: 'Previsto − Oficial (pts)',
      attentionTitle: 'O que observar nos gráficos',
      attentionBody:
        'Sob viés da Noite da Prova, o MML ingênuo até recupera a ordem relativa dos itens (r alto), mas desloca todas as dificuldades b para baixo — derrubando as notas previstas em ~150–190 pts em todos os decis. Ancorar no banco causal de 2020 + EM de mistura de contaminação restaura a escala sem usar nenhuma nota de 2021.',
    },
    exp12: {
      title: 'Experimento 12 — 11 Anos Depois: Bonet (2015) vs. Enemona (2026)',
      subtitle: 'ENEM 2021 fora do tempo · 4 áreas · M = 10 sementes · N = 10.000 cal / 20.000 teste',
      lead: 'Comparação direta separando o ganho de apenas ancorar no ano anterior (M0 + Linear 2020) versus o pipeline robusto completo, tanto na Noite da Prova quanto em Amostra Limpa (SRS).',
      regimeExamNight: 'Noite da Prova (+Viés e 15% Veneno)',
      regimeSrs: 'Amostra Limpa Sem Viés (SRS)',
      metricAll: 'MAE Geral (pts)',
      metricTop1: 'MAE Top-1% (pts)',
      yAxisMae: 'Erro Absoluto Médio (pts ENEM, menor é melhor)',
      models: {
        bonet_2015: 'Bonet (2015)',
        bonet_2015_pop2020: 'Bonet + Pop 2020',
        m0_linear_2020: 'M0 + Linear 2020',
        enemona_2026_2020prior: 'Enemona (Priori 2020)',
        enemona_2026_3ed: 'Enemona (Banco 3-Ed)',
      },
      learningTitle: 'Principal aprendizado',
      learningBody:
        'Na Noite da Prova, o Enemona reduz o MAE em 5,2×–7,8× (Priori 2020) e 4,5×–11,0× (Banco 3-Ed) nas quatro áreas. O MML ingênuo colapsa entre 99 e 191 pts porque fixar θ ~ N(0,1) centraliza a bolha de notas altas em 505.',
      caveatTitle: 'Trade-off honesto (Amostra Limpa SRS)',
      caveatBody:
        'Troque para Amostra Limpa + MAE Top-1%: em MT, o Banco 3-Ed piora em relação ao Bonet (2015) (58,2 vs. 47,0 pts) porque importar edições mais difíceis de 2015/2017 puxa o topo para cima, e o corte agressivo cobra uma taxa na cauda superior limpa. Isso motivou o M3 Adaptativo no Experimento 17.',
    },
    exp17: {
      title: 'Experimento 17 — M3 Enxuto e Adaptativo em 4 Anos Consecutivos (2018–2021)',
      subtitle: '16 provas estritamente causais fora do tempo · 4 escalas (0×, 0,5×, 1×, 2×) · M = 3 sementes',
      lead: 'Remove o reajuste redundante Split-lz e o desempeno por partes em LC (EM 2,01× mais rápido) e introduz um detector contínuo de viés baseado apenas em respostas (w_bias ∈ [0, 1]), misturando EAP populacional em amostras limpas com ancoragem no banco de itens sob viés.',
      yearAll: 'Média 4 Anos (2018–2021)',
      areaAll: 'Todas as 4 Áreas',
      metricAll: 'MAE Geral (pts)',
      metricTop1: 'MAE Top-1% (pts)',
      models: {
        bonet_2015: 'Bonet (2015)',
        m2_old: 'M2 Anterior',
        m3_lean_adaptive: 'M3 Adaptativo Enxuto',
        m3_oracle: 'M3 Oráculo (limite inferior)',
      },
      scales: {
        '0x': '0× SRS Limpo',
        '0.5x': '0,5× Moderado',
        '1x': '1× Noite da Prova',
        '2x': '2× Extremo',
      },
      wBiasCaption: 'Peso médio de viés (só respostas) w_bias',
      speedupCaption: 'EM 2,01× mais rápido que o M2',
      learningTitle: 'Principal aprendizado',
      learningBody:
        'Nas 16 provas causais, o M3 Adaptativo resgata o SRS Limpo (0×) de 28,8 → 21,6 no MAE Geral e de 21,0 → 14,7 no Top-1% (w_bias = 0,12), enquanto iguala ou supera o M2 na Noite da Prova (1×: 32,3 Geral / 20,9 Top-1%, w_bias = 1,00) na metade do tempo.',
      structuralTitle: 'Teste de Quebra Estrutural de Premissas (2021 MT e LC)',
      structuralDesc: 'O que acontece quando a amostra quebra completamente a premissa de bolha de notas altas?',
      colRegime: 'Regime',
      colBias: 'Viés Real',
      colWBias: 'w_bias',
      colM2: 'M2 (Geral / Top-1%)',
      colM3: 'M3 (Geral / Top-1%)',
      limitTitle: 'Limite ainda não resolvido (requer atenção)',
      limitBody:
        'Observe "Public Schools Only" (-28,4 pts em MT, -21,5 pts em LC): o M3 estima w_bias = 0,02–0,11 porque um leve deslocamento para baixo é indistinguível de uma amostra nacional usando apenas respostas — fazendo o Top-1% de MT saltar de 29,6 (M2) para 85,7 (M3). Além disso, o choque de montagem da prova de 2018 mantém o MAE cego em 53,5–68,5 pts. Resolver isso exige covariáveis de escola/participação (R4/R5).',
    },
    footer: {
      text: 'Enemona Methodology · Prévia de Pesquisa Proprietária · Motor EAP exato INEP 2009',
      offlineReady: 'PWA offline pronto',
    },
  },
};
