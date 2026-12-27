export type Lang = 'pt-BR' | 'en';

export interface ExperimentOverviewRow {
  id: string;
  dataset: string;
  hypothesis: string;
  result: string;
  sectionAnchor?: string;
  highlight?: 'alert' | 'milestone';
}

export interface ReferenceItem {
  id: string;
  citation: string;
  note: string;
  url?: string;
  linkLabel?: string;
}

export interface Translations {
  metaTitle: string;
  indexTitle: string;
  nav: {
    overview: string;
    starters: string;
    lab: string;
    journey: string;
    exp12: string;
    exp17: string;
    glossary: string;
    references: string;
  };
  hero: {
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
    p1Html: string;
    p2Html: string;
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
    takeawayBodyHtml: string;
  };
  lab: {
    title: string;
    leadHtml: string;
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
    attentionBodyHtml: string;
  };
  journey: {
    title: string;
    lead: string;
    colExp: string;
    colDataset: string;
    colHypothesis: string;
    colResult: string;
    deepDiveLabel: string;
    rows: ExperimentOverviewRow[];
  };
  exp12: {
    title: string;
    subtitle: string;
    leadHtml: string;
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
    leadHtml: string;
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
    limitBodyHtml: string;
  };
  references: {
    title: string;
    lead: string;
    items: ReferenceItem[];
  };
  footer: {
    text: string;
    offlineReady: string;
  };
}

export const COPY: Record<Lang, Translations> = {
  'pt-BR': {
    metaTitle: 'Enemona — Explorador da Metodologia TRI',
    indexTitle: 'Índice',
    nav: {
      overview: 'Visão Geral',
      starters: 'TRI para Iniciantes',
      lab: 'Lab TRI ao Vivo',
      journey: 'Chegando ao Enemona',
      exp12: 'Exp 12 · 2015 vs 2026',
      exp17: 'Exp 17 · M3 Adaptativo',
      glossary: 'Glossário',
      references: 'Referências',
    },
    hero: {
      title: 'Recuperando parâmetros dos itens do ENEM a partir de gabaritos enviesados e envenenados',
      subtitle:
        'Na noite da prova do ENEM, não existem notas oficiais nem parâmetros dos itens. Simuladores colaborativos recebem apenas uma amostra autosselecionada de notas altas, misturada com gabaritos falsos ou cadernos trocados.',
      scopeNote:
        'Prévia interativa da metodologia — com guia de TRI para iniciantes, laboratório de calibração no navegador (25.000 estudantes reais do ENEM 2021), mapa completo dos 18 experimentos e glossário interativo (passe o mouse sobre termos sublinhados).',
      stat1Label: 'Erro médio na Noite da Prova (<span class="gloss-term" tabindex="0" data-gloss="mae">MAE</span>)',
      stat1Sub: '135,2 → 32,3 pts vs. modelo base de 2015 (16 provas)',
      stat2Label: 'Erro em amostra sem viés (<span class="gloss-term" tabindex="0" data-gloss="srs">SRS</span>)',
      stat2Sub: '28,8 → 21,6 pts no motor atual (M3)',
      stat3Label: 'Velocidade de calibração (<span class="gloss-term" tabindex="0" data-gloss="em">EM</span>)',
      stat3Sub: '2,01× mais rápido que a versão anterior (M2)',
    },
    starters: {
      title: 'TRI para Iniciantes',
      lead: 'Por que duas pessoas com exatamente o mesmo número de acertos tiram notas diferentes no ENEM.',
      p1Html:
        'Em provas tradicionais, cada questão vale 1 ponto. No ENEM, a nota usa a <span class="gloss-term" tabindex="0" data-gloss="tri">Teoria de Resposta ao Item (TRI)</span> no <span class="gloss-term" tabindex="0" data-gloss="3pl">modelo logístico de 3 parâmetros (3PL)</span> <a class="cite" href="#ref-inep2012">[INEP, 2012]</a> <a class="cite" href="#ref-andrade2000">[Andrade et al., 2000]</a>. Cada questão é descrita por três números: discriminação (<em>a</em>), dificuldade (<em>b</em>) e probabilidade de acerto ao acaso no chute (<em>c</em>).',
      p2Html:
        'A prova avalia a coerência do seu padrão completo de acertos e erros via pontuação <span class="gloss-term" tabindex="0" data-gloss="eap">EAP</span> (<em>Expected A Posteriori</em>). Errar questões fáceis e acertar questões muito difíceis parece matematicamente com chute — por isso o modelo estima uma proficiência (θ) menor do que a de quem teve o mesmo total de acertos, mas acertou as fáceis e médias.',
      iccTitle: '1. A Curva Característica do Item (CCI 3PL)',
      iccDesc:
        'Mova os três parâmetros para ver como uma questão se comporta na escala do ENEM (D = 1,0, escala INEP 2009 de Matemática).',
      paramA: 'Discriminação (a)',
      paramAHint: 'Inclinação na inflexão',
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
      gridHint:
        'Clique em qualquer questão para alternar acerto (escuro) / erro (claro). Ordenado pela dificuldade oficial b.',
      easyTag: 'Mais fácil',
      hardTag: 'Mais difícil',
      takeawayTitle: 'Por que a calibração na noite da prova falha',
      takeawayBodyHtml:
        'O INEP calibra (a, b, c) em pré-testes nacionais ancorados em 2009 <a class="cite" href="#ref-inep2012">[INEP, 2012]</a>. Na noite da prova, simuladores só veem uma bolha de notas altas (+100 a +190 pts) misturada com gabaritos falsos <a class="cite" href="#ref-bonet2015">[Bonet, 2015]</a>. A TRI padrão assume que a amostra representa a média nacional, deslocando as notas para baixo em ~100–190 pontos, enquanto a falta de estudantes de nota baixa explode o erro de b e c por <span class="gloss-term" tabindex="0" data-gloss="fisher">colinearidade b–c</span> <a class="cite" href="#ref-thissen1982">[Thissen &amp; Wainer, 1982]</a> <a class="cite" href="#ref-jiang2026">[Jiang et al., 2026]</a>.',
    },
    lab: {
      title: 'Lab TRI ao Vivo no Navegador (25.000 Estudantes Reais do ENEM 2021)',
      leadHtml:
        'Amostra real de 25.000 estudantes de Matemática (MT) do ENEM 2021 (195 KB, carregada automaticamente) rodando o algoritmo de calibração <span class="gloss-term" tabindex="0" data-gloss="mml">Bock–Aitkin 3PL MML-EM</span> <a class="cite" href="#ref-bock1981">[Bock &amp; Aitkin, 1981]</a> direto no seu navegador.',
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
      attentionBodyHtml:
        'Sob viés da Noite da Prova, a calibração ingênua até recupera a ordem relativa dos itens (r alto), mas desloca todas as dificuldades b para baixo — derrubando as notas previstas em ~150–190 pts em todos os decis. Ancorar no banco de questões de 2020 + <span class="gloss-term" tabindex="0" data-gloss="beta_prior">priori Beta em c</span> <a class="cite" href="#ref-thissen1982">[Thissen &amp; Wainer, 1982]</a> + <span class="gloss-term" tabindex="0" data-gloss="mixem">Mistura EM</span> restaura a escala sem usar nenhuma nota de 2021.',
    },
    journey: {
      title: 'Chegando ao Enemona',
      lead: 'A evolução completa em 18 experimentos (ENEM 2014–2021): cada hipótese testada, o que funcionou e o que falhou no caminho até o motor atual. Clique em qualquer experimento para ir direto à sua seção.',
      colExp: 'Exp',
      colDataset: 'Base',
      colHypothesis: 'Hipótese / Inovação',
      colResult: 'Resultado Principal',
      deepDiveLabel: 'Ver seção ↓',
      rows: [
        {
          id: '01',
          dataset: '2017 (4 áreas)',
          hypothesis: 'Bock–Aitkin 3PL MML-EM puro em Python/BLAS consegue calibrar 100k respostas em segundos com precisão comparável ao mirt.',
          result: '100k ajustados em 4,6–7s; MAE Geral em MT 13,4–14,1 pts (Mediana LC 5,00 pts).',
        },
        {
          id: '02',
          dataset: '2017 MT',
          hypothesis: 'Estimar uma densidade latente Skew-Normal livre dentro do MML elimina o erro nas caudas sem precisar das notas oficiais.',
          result: 'Rejeitada: Skew-Normal livre foi não identificável (α̂ = −2,29). Mapeamento quantílico reduziu Top-1% de 21,5 → 6,5 pts, mas exige notas oficiais.',
          highlight: 'alert',
        },
        {
          id: '03',
          dataset: '2014–2020',
          hypothesis: 'É possível reproduzir exatamente o motor EAP de produção do INEP e verificar se a escala de 2009 é invariante.',
          result: 'Reprodução exata em 2020: D = 1,0, grade uniforme de 40 nós em [−4, 4] e constantes fixas de 2009 → MAE de 0,0250 pts.',
          highlight: 'milestone',
        },
        {
          id: '04',
          dataset: '2020 (4 áreas)',
          hypothesis: 'Um EM de Mistura de Contaminação (3 componentes) separa gabaritos genuínos de spam aleatório e falsos perfeitos sob viés.',
          result: 'Mistura EM rejeitou spam e falsos perfeitos com limpeza; expôs o colapso do MML ingênuo sob envenenamento.',
        },
        {
          id: '05',
          dataset: '2020 MT',
          hypothesis: 'Sob viés extremo (+250/+295 pts), itens difíceis ganham informação de Fisher enquanto itens fáceis colapsam.',
          result: 'Confirmou ganho de precisão nos itens difíceis e expôs o limite do alinhamento linear simples.',
        },
        {
          id: '06',
          dataset: '2020 MT',
          hypothesis: 'Alinhamento linear por quantis superiores (M1) resiste a 9 ataques adversariais (P0–P8) na noite da prova.',
          result: 'Defendeu o topo (750–975), mas revelou colapso de −40 a −104 pts abaixo de 650 por esticamento dos itens fáceis.',
          highlight: 'alert',
        },
        {
          id: '07',
          dataset: '2020 MT',
          hypothesis: 'Desempeno suave C∞ por partes ancorado no banco de itens (M2) corrige o colapso abaixo de 650 sem distorcer o topo.',
          result: 'Resgatou <650 em 2020 MT (ex.: +200 pts limpo 84,0 → 15,7; 20% falsos perfeitos 106,8 → 16,9; 30% ataque misto 35,1 → 21,7).',
          highlight: 'milestone',
        },
        {
          id: '08',
          dataset: '2020 MT',
          hypothesis: 'Avaliar a curva de erro de N = 1k até 10k para definir o tamanho mínimo viável na noite da prova.',
          result: 'Queda rápida de variância entre 1k → 2k; auditoria posterior corrigiu sobreposição de pool finito no Exp 10.',
        },
        {
          id: '09',
          dataset: '2021 (4 áreas)',
          hypothesis: 'Primeira replicação fora do tempo no ENEM 2021 com zero ajuste.',
          result: 'Confirmou constantes de 2009 invariantes (0,0250 MAE); expôs bug de itens IN_ITEM_ABAN == 1 sem "X" no gabarito em CN/LC.',
        },
        {
          id: '10',
          dataset: '2021 (4 áreas)',
          hypothesis: 'Validação endurecida: ablação em 4 etapas, 5 ataques adaptativos e auditoria honesta de cobertura de IC 95%.',
          result: 'Validação sem vazamento confirmou robustez sob 20% veneno, expôs vulnerabilidade a clones próximos (A2) e calibrou cobertura de IC.',
        },
        {
          id: '11',
          dataset: '2020 & 2021',
          hypothesis: 'Bancos históricos de 3 edições (com recuperação de parâmetros pré-2020 via inversão do EAP) reduzem erro de anos atípicos.',
          result: 'Recuperação pré-2020 atingiu RMSE 0,032–0,037 pts; banco de 3 edições venceu 4/4 áreas em 2020 (28,3 → 20,4) e reduziu erro em 2021 CN/CH/LC.',
        },
        {
          id: '12',
          dataset: '2021 (4 áreas)',
          hypothesis: 'Comparação direta de 11 anos (Bonet 2015 vs. Enemona 2026) separando efeito de ancoragem linear vs. algoritmo robusto.',
          result: 'Redução consistente de 5,2×–7,8× (Priori 2020) e 4,5×–11,0× (Banco 3-Ed) na Noite da Prova; expôs trade-off honesto no Top-1% em MT SRS.',
          sectionAnchor: '#exp12',
          highlight: 'milestone',
        },
        {
          id: '13',
          dataset: '2020 & 2021',
          hypothesis: 'Garantir monotonicidade estrita de dominância (k = 1) em 4,77 milhões de folhas reais (acertar mais nunca pode reduzir a nota).',
          result: 'Auditoria exaustiva confirmou monotonicidade estrita do motor INEP e da camada de pontuação M2.',
        },
        {
          id: '14',
          dataset: '2021 (MT, LC)',
          hypothesis: 'Testar sensibilidade quando as premissas de seleção/veneno estão ausentes (0×), invertidas (−1×) ou quebradas.',
          result: 'Invariante de 0,5× a 2×+, mas degrada sob seleção invertida de notas baixas (MT b_r = 0,159) e cobra taxa em SRS limpo (0×).',
        },
        {
          id: '15',
          dataset: '2021 (4 áreas)',
          hypothesis: 'Ablação leave-one-out via CV 5-fold para medir quais das 5 técnicas de robustez realmente contribuem.',
          result: 'MixEM e Unwarp fazem >90% do ganho; Split-lz adiciona ~0,0 em 0×–1× e atrapalha em 2× (−0,9 Oráculo).',
        },
        {
          id: '16',
          dataset: '2018–2021 (16 provas)',
          hypothesis: 'Generalização estritamente causal em 4 anos consecutivos com microdados recém-ingeridos de 2018 e 2019.',
          result: 'Venceu Bonet 2015 em 16/16 provas na Noite da Prova (27,0–33,6 vs. 104,8–183,1), mas expôs choque de montagem em 2018 (50,7–63,8 pts).',
        },
        {
          id: '17',
          dataset: '2018–2021 (16 provas)',
          hypothesis: 'M3 Enxuto e Adaptativo: remover Split-lz e unwarp em LC, e usar detector de viés só-respostas (w_bias) para resgatar SRS 0×.',
          result: 'EM 2,01× mais rápido; resgatou 0× SRS (28,8 → 21,6 Geral / 21,0 → 14,7 Top-1%) mantendo 1× (32,3 / 20,9). Falha em Public Schools Only.',
          sectionAnchor: '#exp17',
          highlight: 'milestone',
        },
        {
          id: '18',
          dataset: '2018–2021 (16 provas)',
          hypothesis: 'Mitigar subestimação na cauda superior com MixEM de 2 componentes + priori Skew-Normal(α) ativada por z_p.',
          result: 'Restaurou 100% de sobrevivência dos 44/44 genuínos e cortou Oráculo 1× Top-1% de 17,0 → 13,1 (MT 850+: 21,5 → 15,0).',
        },
      ],
    },
    exp12: {
      title: 'Experimento 12 — 11 Anos Depois: Bonet (2015) vs. Enemona (2026)',
      subtitle: 'ENEM 2021 fora do tempo · 4 áreas (MT, CN, CH, LC) · 10 repetições · 10.000 cal / 20.000 teste',
      leadHtml:
        'Comparação direta contra o modelo base de 2015 <a class="cite" href="#ref-bonet2015">[Bonet, 2015]</a>, separando o ganho de apenas ancorar no ano anterior (M0 + Linear 2020) versus o pipeline robusto completo, na Noite da Prova e em <span class="gloss-term" tabindex="0" data-gloss="srs">Amostra Limpa (SRS)</span>.',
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
      subtitle: '16 provas estritamente causais (2018–2021 × 4 áreas) · 4 intensidades de viés · 3 repetições',
      leadHtml:
        'Remove o corte redundante <span class="gloss-term" tabindex="0" data-gloss="split_lz">Split-lz</span> <a class="cite" href="#ref-drasgow1985">[Drasgow et al., 1985]</a> e o <span class="gloss-term" tabindex="0" data-gloss="unwarp">desempeno por partes</span> em Linguagens (LC), deixando a calibração <span class="gloss-term" tabindex="0" data-gloss="em">EM</span> 2,01× mais rápida, e introduz um detector automático de viés (peso de viés ∈ [0, 1]) que alterna suavemente entre pontuação populacional e ancoragem no banco de itens.',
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
      colWBias: 'Peso de viés',
      colM2: 'M2 (Geral / Top-1%)',
      colM3: 'M3 (Geral / Top-1%)',
      limitTitle: 'Limite ainda não resolvido (requer atenção)',
      limitBodyHtml:
        'Observe "Apenas Escolas Públicas" (−28,4 pts em MT, −21,5 pts em LC): o M3 estima peso de viés próximo de zero (0,02–0,11) porque um leve deslocamento para baixo é indistinguível de uma amostra nacional usando apenas respostas — fazendo o erro Top-1% de MT saltar de 29,6 (M2) para 85,7 (M3). Além disso, o <span class="gloss-term" tabindex="0" data-gloss="assembly_shock">choque de montagem</span> de 2018 mantém o erro <span class="gloss-term" tabindex="0" data-gloss="blind_oracle">cego</span> em 53,5–68,5 pts. Resolver isso exige covariáveis de escola e taxa de participação <a class="cite" href="#ref-asparouhov2005">[Asparouhov &amp; Muthén, 2005]</a> <a class="cite" href="#ref-holman2005">[Holman &amp; Glas, 2005]</a>.',
    },
    references: {
      title: 'Referências & Fundamentação',
      lead: 'Fontes primárias, notas técnicas oficiais e artigos psicométricos que fundamentam a modelagem e os limites teóricos deste trabalho.',
      items: [
        {
          id: 'ref-bonet2015',
          citation: 'Bonet, E. F. E. (2015). Quero Minha Nota: Estimando a nota do ENEM através de um algoritmo colaborativo. TCC, UFSC / Tuneduc.',
          note: 'Linha de base original (ENEM 2012/2013, mirt em 100k respostas): R² = 0,956–0,983, MAE 10,9–14,1 pts em SRS; expõe o viés da noite da prova e o formato colaborativo.',
        },
        {
          id: 'ref-inep2012',
          citation: 'INEP (2011/2012). Nota Técnica — Procedimento de cálculo das notas do Enem / Teoria de Resposta ao Item (TRI).',
          note: 'Especificação oficial do ENEM: modelo 3PL, pontuação EAP com quadratura de 40 pontos e escala de referência ancorada nos concluintes de escola pública de 2009 (μ = 500, σ = 100).',
          url: 'https://download.inep.gov.br/educacao_basica/enem/nota_tecnica/2012/nota_tecnica_TRI.pdf',
          linkLabel: 'PDF INEP',
        },
        {
          id: 'ref-bock1981',
          citation: 'Bock, R. D., & Aitkin, M. (1981). Marginal maximum likelihood estimation of item parameters: Application of an EM algorithm. Psychometrika, 46(4), 443–459.',
          note: 'Algoritmo padrão MML-EM (Bock–Aitkin) usado tanto no motor Python quanto no Web Worker JavaScript deste site.',
          url: 'https://doi.org/10.1007/BF02293801',
          linkLabel: 'DOI',
        },
        {
          id: 'ref-thissen1982',
          citation: 'Thissen, D., & Wainer, H. (1982). Some standard errors in item response theory. Psychometrika, 47(4), 397–412.',
          note: 'Prova analítica de que a escassez de estudantes de baixa proficiência explode SE(b) e SE(c) no 3PL por colinearidade entre b e c — justificando a priori Beta informativa em c.',
          url: 'https://doi.org/10.1007/BF02293705',
          linkLabel: 'DOI',
        },
        {
          id: 'ref-drasgow1985',
          citation: 'Drasgow, F., Levine, M. V., & Williams, E. A. (1985). Appropriateness measurement with polychotomous item response models and standardized indices. BJMSP, 38(1), 67–86.',
          note: 'Base do índice de ajuste pessoal padronizado lz (e verificação por metades) testado no M2 e aposentado no M3 após a ablação do Exp 15.',
          url: 'https://doi.org/10.1111/j.2044-8317.1985.tb00817.x',
          linkLabel: 'DOI',
        },
        {
          id: 'ref-andrade2000',
          citation: 'Andrade, D. F., Tavares, H. R., & Valle, R. C. (2000). Teoria da Resposta ao Item: conceitos e aplicações. Associação Brasileira de Estatística (ABE).',
          note: 'Manual brasileiro de referência para TRI 3PL, equalização e metodologia aplicada ao ENEM.',
        },
        {
          id: 'ref-jaloto2024',
          citation: 'Jaloto, A. (INEP), & Primi, R. (2024). Enem de próxima geração com menos itens e alta confiabilidade usando CAT. Estudos em Avaliação Educacional, 35, e10142.',
          note: 'Estudo de psicometrista do INEP documentando calibração 3PL multiano do ENEM (2009–2019) e limites de precisão por área.',
          url: 'https://doi.org/10.18222/eae.v35.10142',
          linkLabel: 'DOI',
        },
        {
          id: 'ref-brant2026',
          citation: 'Brant, T., Kühn, J., & Pang, J. (2026). Estimating Exam Item Difficulty with LLMs: A Benchmark on Brazil’s ENEM Corpus. arXiv:2602.06631.',
          note: 'Mostra que LLMs baseados apenas em texto atingem correlação ρ ≤ 0,37 com a dificuldade oficial b do ENEM — confirmando que calibração empírica por respostas segue insubstituível.',
          url: 'https://arxiv.org/abs/2602.06631',
          linkLabel: 'arXiv',
        },
        {
          id: 'ref-jiang2026',
          citation: 'Jiang, H., Kwon, S., Luo, J., Xiao, Z., & Zhang, S. (2026). Can We Trust Item Response Theory for AI Evaluation? arXiv:2607.15190.',
          note: 'Teste de estresse em 18.000 condições confirmando degradação severa de estimadores TRI com priori gaussiana sob populações assimétricas ou restritas.',
          url: 'https://arxiv.org/abs/2607.15190',
          linkLabel: 'arXiv',
        },
        {
          id: 'ref-holman2005',
          citation: 'Holman, R., & Glas, C. A. W. (2005). Modelling non-ignorable missing-data mechanisms with item response theory models. BJMSP, 58(1), 1–17.',
          note: 'Modelos conjuntos de seleção MNAR dentro de MML quando a participação depende da própria proficiência latente θ.',
          url: 'https://doi.org/10.1348/000711005X47168',
          linkLabel: 'DOI',
        },
        {
          id: 'ref-asparouhov2005',
          citation: 'Asparouhov, T., & Muthén, B. (2005). Multivariate statistical modeling with survey data. Proceedings of the Federal Committee on Statistical Methodology.',
          note: 'Fundamentação para MML ponderado por pesos amostrais e covariáveis de escola (próxima etapa de pesquisa para resolver o limite de Apenas Escolas Públicas).',
        },
      ],
    },
    footer: {
      text: 'Enemona Methodology · Prévia de Pesquisa Proprietária · Motor EAP exato INEP 2009',
      offlineReady: 'PWA offline pronto',
    },
  },
  en: {
    metaTitle: 'Enemona — IRT Methodology Explorer',
    indexTitle: 'Contents',
    nav: {
      overview: 'Overview',
      starters: 'IRT for Starters',
      lab: 'Live IRT Lab',
      journey: 'Getting to Enemona',
      exp12: 'Exp 12 · 2015 vs 2026',
      exp17: 'Exp 17 · Adaptive M3',
      glossary: 'Glossary',
      references: 'References',
    },
    hero: {
      title: 'Recovering ENEM item parameters from biased, poisoned exam-night responses',
      subtitle:
        'Immediately after the ENEM exam, official scores and item parameters do not exist. Collaborative score calculators only see self-selected, high-scoring, partially fake answer sheets.',
      scopeNote:
        'Interactive methodology preview — with an IRT primer, an in-browser calibration lab (25,000 real ENEM 2021 Math students), all 18 experiments, and an interactive glossary (hover any underlined term).',
      stat1Label: 'Exam-Night avg error (<span class="gloss-term" tabindex="0" data-gloss="mae">MAE</span>)',
      stat1Sub: '135.2 → 32.3 pts vs. 2015 baseline (16 exams)',
      stat2Label: 'Unbiased sample error (<span class="gloss-term" tabindex="0" data-gloss="srs">SRS</span>)',
      stat2Sub: '28.8 → 21.6 pts in current engine (M3)',
      stat3Label: 'Calibration speed (<span class="gloss-term" tabindex="0" data-gloss="em">EM</span>)',
      stat3Sub: '2.01× faster than previous version (M2)',
    },
    starters: {
      title: 'IRT for Starters',
      lead: 'Why two students with the exact same number of correct answers receive different ENEM scores.',
      p1Html:
        'In classical tests, every question is worth 1 point. In ENEM, scoring uses <span class="gloss-term" tabindex="0" data-gloss="tri">Item Response Theory (IRT)</span> under the <span class="gloss-term" tabindex="0" data-gloss="3pl">3-Parameter Logistic model (3PL)</span> <a class="cite" href="#ref-inep2012">[INEP, 2012]</a> <a class="cite" href="#ref-andrade2000">[Andrade et al., 2000]</a>. Each question is described by three numbers: discrimination (<em>a</em>), difficulty (<em>b</em>), and guessing probability (<em>c</em>).',
      p2Html:
        'The exam evaluates the coherence of your entire pattern of hits and misses via <span class="gloss-term" tabindex="0" data-gloss="eap">EAP</span> (<em>Expected A Posteriori</em>) scoring. Missing easy questions while getting very hard ones right looks mathematically like lucky guessing — so the model estimates a lower proficiency (θ) than a student with the same hit count who got the easy and medium questions right.',
      iccTitle: '1. The 3PL Item Characteristic Curve',
      iccDesc:
        'Drag the three parameters to see how a single question behaves across the ENEM scale (D = 1.0, INEP 2009 Math scale).',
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
      gridHint:
        'Click any item to flip correct (dark) / incorrect (light). Ordered by official difficulty b.',
      easyTag: 'Easiest',
      hardTag: 'Hardest',
      takeawayTitle: 'Why exam-night calibration breaks',
      takeawayBodyHtml:
        'INEP calibrates (a, b, c) on pre-tested national samples anchored to 2009 <a class="cite" href="#ref-inep2012">[INEP, 2012]</a>. On exam night, self-input sites only see a high-scoring bubble (+100 to +190 pts) mixed with fake sheets <a class="cite" href="#ref-bonet2015">[Bonet, 2015]</a>. Standard IRT assumes the sample represents the national average, shifting scores down by ~100–190 pts, while missing low-ability examinees blow up item error via <span class="gloss-term" tabindex="0" data-gloss="fisher">b–c collinearity</span> <a class="cite" href="#ref-thissen1982">[Thissen &amp; Wainer, 1982]</a> <a class="cite" href="#ref-jiang2026">[Jiang et al., 2026]</a>.',
    },
    lab: {
      title: 'Live In-Browser IRT Lab (25,000 Real ENEM 2021 Students)',
      leadHtml:
        'Real sample of 25,000 ENEM 2021 Mathematics (MT) students (195 KB, auto-loaded) running <span class="gloss-term" tabindex="0" data-gloss="mml">Bock–Aitkin 3PL MML-EM</span> calibration <a class="cite" href="#ref-bock1981">[Bock &amp; Aitkin, 1981]</a> directly in your browser.',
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
      attentionBodyHtml:
        'Under Exam-Night bias, Naive MML recovers the relative ordering of items (high r) but shifts every difficulty b downward — collapsing predicted student scores by ~150–190 pts across all deciles. Anchoring to the 2020 item bank + <span class="gloss-term" tabindex="0" data-gloss="beta_prior">Beta prior on c</span> <a class="cite" href="#ref-thissen1982">[Thissen &amp; Wainer, 1982]</a> + <span class="gloss-term" tabindex="0" data-gloss="mixem">Contamination-Mixture EM</span> restores the scale without using any 2021 scores.',
    },
    journey: {
      title: 'Getting to Enemona',
      lead: 'The full 18-experiment arc (ENEM 2014–2021): every hypothesis tested, what worked, and what failed on the road to the current engine. Click any experiment to jump directly to its section.',
      colExp: 'Exp',
      colDataset: 'Dataset',
      colHypothesis: 'Hypothesis / Innovation',
      colResult: 'Key Result',
      deepDiveLabel: 'Jump to section ↓',
      rows: [
        {
          id: '01',
          dataset: '2017 (4 areas)',
          hypothesis: 'Pure-Python BLAS Bock–Aitkin 3PL MML-EM can calibrate 100k responses in seconds with accuracy matching mirt.',
          result: '100k fits in 4.6–7s; 2017 MT ALL MAE 13.4–14.1 pts (LC Median AE 5.00 pts).',
        },
        {
          id: '02',
          dataset: '2017 MT',
          hypothesis: 'Estimating a free Skew-Normal latent density inside MML eliminates tail error without official scores.',
          result: 'Rejected: free Skew-Normal MML was non-identifiable (α̂ = −2.29). Post-hoc quantile mapping cut Top-1% 21.5 → 6.5 pts, but requires official scores.',
          highlight: 'alert',
        },
        {
          id: '03',
          dataset: '2014–2020',
          hypothesis: 'Reverse-engineer INEP’s exact production EAP scoring engine and verify 2009 scale invariance.',
          result: 'Exact match on 2020: D = 1.0, 40-node [−4, 4] grid + fixed 2009 constants → 0.0250 pt MAE.',
          highlight: 'milestone',
        },
        {
          id: '04',
          dataset: '2020 (4 areas)',
          hypothesis: 'A 3-component Contamination-Mixture 3PL EM separates genuine sheets from random spam and fake perfects under bias.',
          result: 'Mixture EM cleanly downweighted spam & fake perfects; exposed naive MML collapse under poisoning.',
        },
        {
          id: '05',
          dataset: '2020 MT',
          hypothesis: 'Under extreme +250/+295 pt bias, hard items gain Fisher information while easy items collapse.',
          result: 'Confirmed hard-item precision gain and demonstrated the limits of linear alignment.',
        },
        {
          id: '06',
          dataset: '2020 MT',
          hypothesis: 'Upper-quantile linear alignment (M1) defends against 9 adversarial attacks (P0–P8) on exam night.',
          result: 'Defended 750–975, but exposed a −40 to −104 pt extrapolation collapse below 650 from easy-item stretching.',
          highlight: 'alert',
        },
        {
          id: '07',
          dataset: '2020 MT',
          hypothesis: 'Smooth C∞ piecewise item-bank unwarping (M2) fixes the <650 collapse without distorting the upper tail.',
          result: 'Rescued <650 on 2020 MT (e.g., Clean +200: 84.0 → 15.7; 20% fake perfects: 106.8 → 16.9; 30% kitchen-sink: 35.1 → 21.7).',
          highlight: 'milestone',
        },
        {
          id: '08',
          dataset: '2020 MT',
          hypothesis: 'Measure small-N scaling from N = 1k to 10k to find the minimum viable exam-night sample.',
          result: 'Rapid variance drop from 1k → 2k; later audit fixed finite-pool overlap in Exp 10.',
        },
        {
          id: '09',
          dataset: '2021 (4 areas)',
          hypothesis: 'First out-of-time replication on ENEM 2021 with zero tuning.',
          result: 'Confirmed year-invariant 2009 constants (0.0250 MAE); exposed non-"X" IN_ITEM_ABAN == 1 bug in CN/LC.',
        },
        {
          id: '10',
          dataset: '2021 (4 areas)',
          hypothesis: 'Hardened out-of-time validation: 4-way ablations, 5 adaptive attacks, and honest 95% CI coverage audit.',
          result: 'Leak-free verification confirmed robustness under 20% poison, exposed near-clone vulnerability (A2), and audited CI coverage.',
        },
        {
          id: '11',
          dataset: '2020 & 2021',
          hypothesis: 'Gapped 3-edition historical banks (with pre-2020 EAP score-inversion recovery) smooth single-year outliers.',
          result: 'Pre-2020 recovery hit 0.032–0.037 pt RMSE; 3-edition bank swept 4/4 areas on 2020 (28.3 → 20.4) and cut 2021 CN/CH/LC error.',
        },
        {
          id: '12',
          dataset: '2021 (4 areas)',
          hypothesis: '11-year head-to-head (Bonet 2015 vs. Enemona 2026) separating linear anchoring from the full robust pipeline.',
          result: 'Consistent 5.2×–7.8× (2020 Prior) and 4.5×–11.0× (3-Ed Bank) Exam-Night MAE reduction; exposed honest MT SRS Top-1% trade-off.',
          sectionAnchor: '#exp12',
          highlight: 'milestone',
        },
        {
          id: '13',
          dataset: '2020 & 2021',
          hypothesis: 'Verify strict k = 1 dominance monotonicity across 4.77M real ENEM rows (more hits can never lower score).',
          result: 'Exhaustive pair audit confirmed strict monotonicity of INEP’s 3PL EAP engine and M2 scoring.',
        },
        {
          id: '14',
          dataset: '2021 (MT, LC)',
          hypothesis: 'Test sensitivity when selection/poison assumptions are absent (0×), inverted (−1×), or structurally broken.',
          result: 'Nearly invariant across 0.5×–2×+, but degrades under inverted low-scorer selection (MT b_r = 0.159) and pays an SRS insurance premium.',
        },
        {
          id: '15',
          dataset: '2021 (4 areas)',
          hypothesis: '5-fold disjoint CV leave-one-out ablation to isolate which of the 5 robustness techniques actually matter.',
          result: 'MixEM and Unwarp drive >90% of gains; Split-lz adds ~0.0 at 0×–1× and hurts at 2× (−0.9 Oracle).',
        },
        {
          id: '16',
          dataset: '2018–2021 (16 exams)',
          hypothesis: 'Strictly causal multi-year generalization across 4 consecutive years using newly ingested 2018 & 2019 microdata.',
          result: 'Beat Bonet 2015 on 16/16 Exam-Night tests (27.0–33.6 vs. 104.8–183.1), while exposing 2018 assembly shock (50.7–63.8 pts).',
        },
        {
          id: '17',
          dataset: '2018–2021 (16 exams)',
          hypothesis: 'Lean Adaptive M3: drop Split-lz & LC unwarping, and blend population/bank EAP via a responses-only bias detector (w_bias).',
          result: '2.01× faster EM; rescued 0× SRS (28.8 → 21.6 ALL / 21.0 → 14.7 Top-1%) while matching 1× (32.3 / 20.9). Fails on Public Schools Only.',
          sectionAnchor: '#exp17',
          highlight: 'milestone',
        },
        {
          id: '18',
          dataset: '2018–2021 (16 exams)',
          hypothesis: 'Mitigate upper-tail underprediction with 2-component MixEM + z_p-gated standardized Skew-Normal(α) prior.',
          result: 'Restored 100% genuine 44/44 survival and cut 1× Oracle Top-1% from 17.0 → 13.1 (MT 850+: 21.5 → 15.0).',
        },
      ],
    },
    exp12: {
      title: 'Experiment 12 — 11 Years Later: Bonet (2015) vs. Enemona (2026)',
      subtitle: 'Out-of-time ENEM 2021 · 4 areas (Math MT, Nat. Sci. CN, Humanities CH, Languages LC) · 10 repeats',
      leadHtml:
        'Head-to-head comparison against the 2015 baseline <a class="cite" href="#ref-bonet2015">[Bonet, 2015]</a>, separating the gain from prior-year anchoring alone (M0 + 2020 Linear) vs. the full robust pipeline across both Realistic Exam Night and <span class="gloss-term" tabindex="0" data-gloss="srs">Clean SRS</span>.',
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
      subtitle: '16 strictly causal out-of-time exams (2018–2021 × 4 areas) · 4 bias scales · 3 repeats',
      leadHtml:
        'Removes redundant <span class="gloss-term" tabindex="0" data-gloss="split_lz">Split-lz</span> refitting <a class="cite" href="#ref-drasgow1985">[Drasgow et al., 1985]</a> and <span class="gloss-term" tabindex="0" data-gloss="unwarp">piecewise unwarping</span> on Languages (LC) for a 2.01× faster <span class="gloss-term" tabindex="0" data-gloss="em">EM</span>, and adds a responses-only bias detector (bias weight ∈ [0, 1]) blending population EAP on clean samples with item-bank anchoring under bias.',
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
      colWBias: 'Bias weight',
      colM2: 'Old M2 (ALL / Top-1%)',
      colM3: 'M3 (ALL / Top-1%)',
      limitTitle: 'Unsolved limit that needs attention',
      limitBodyHtml:
        'Look at "Public Schools Only" (−28.4 pts on MT, −21.5 pts on LC): M3 estimates a near-zero bias weight (0.02–0.11) because a mild downward shift is indistinguishable from national SRS using responses alone — causing MT Top-1% MAE to jump from 29.6 (M2) to 85.7 (M3). Similarly, 2018’s <span class="gloss-term" tabindex="0" data-gloss="assembly_shock">exam-assembly shock</span> keeps <span class="gloss-term" tabindex="0" data-gloss="blind_oracle">blind</span> Exam-Night MAE at 53.5–68.5 pts. Solving these requires school and participation-rate covariates <a class="cite" href="#ref-asparouhov2005">[Asparouhov &amp; Muthén, 2005]</a> <a class="cite" href="#ref-holman2005">[Holman &amp; Glas, 2005]</a>.',
    },
    references: {
      title: 'References & Grounding',
      lead: 'Primary sources, official technical notes, and psychometric papers grounding the methodology and theoretical limits reported here.',
      items: [
        {
          id: 'ref-bonet2015',
          citation: 'Bonet, E. F. E. (2015). Quero Minha Nota: Estimando a nota do ENEM através de um algoritmo colaborativo. BSc Thesis, UFSC / Tuneduc.',
          note: 'Original baseline (ENEM 2012/2013, R mirt on 100k unbiased responses): R² = 0.956–0.983, MAE 10.9–14.1 pts on SRS; defines the collaborative exam-night problem.',
        },
        {
          id: 'ref-inep2012',
          citation: 'INEP (2011/2012). Nota Técnica — Procedimento de cálculo das notas do Enem / Teoria de Resposta ao Item (TRI).',
          note: 'Official ENEM specification: 3PL model, 40-point EAP quadrature, and reference scale anchored to 2009 public-school graduating seniors (μ = 500, σ = 100).',
          url: 'https://download.inep.gov.br/educacao_basica/enem/nota_tecnica/2012/nota_tecnica_TRI.pdf',
          linkLabel: 'INEP PDF',
        },
        {
          id: 'ref-bock1981',
          citation: 'Bock, R. D., & Aitkin, M. (1981). Marginal maximum likelihood estimation of item parameters: Application of an EM algorithm. Psychometrika, 46(4), 443–459.',
          note: 'Standard MML-EM algorithm used in both the Python library and the browser Web Worker on this page.',
          url: 'https://doi.org/10.1007/BF02293801',
          linkLabel: 'DOI',
        },
        {
          id: 'ref-thissen1982',
          citation: 'Thissen, D., & Wainer, H. (1982). Some standard errors in item response theory. Psychometrika, 47(4), 397–412.',
          note: 'Exact Fisher information analysis proving that sparse low-ability support inflates SE(b) and SE(c) via b–c collinearity — motivating the informative Beta prior on c.',
          url: 'https://doi.org/10.1007/BF02293705',
          linkLabel: 'DOI',
        },
        {
          id: 'ref-drasgow1985',
          citation: 'Drasgow, F., Levine, M. V., & Williams, E. A. (1985). Appropriateness measurement with polychotomous item response models and standardized indices. BJMSP, 38(1), 67–86.',
          note: 'Basis of standardized person-fit lz (and split-half checks) tested in M2 and retired in M3 after Exp 15’s ablation.',
          url: 'https://doi.org/10.1111/j.2044-8317.1985.tb00817.x',
          linkLabel: 'DOI',
        },
        {
          id: 'ref-andrade2000',
          citation: 'Andrade, D. F., Tavares, H. R., & Valle, R. C. (2000). Teoria da Resposta ao Item: conceitos e aplicações. Brazilian Statistical Association (ABE).',
          note: 'Foundational Brazilian 3PL / BILOG-MG / ENEM psychometric reference.',
        },
        {
          id: 'ref-jaloto2024',
          citation: 'Jaloto, A. (INEP), & Primi, R. (2024). Enem de próxima geração com menos itens e alta confiabilidade usando CAT. Estudos em Avaliação Educacional, 35, e10142.',
          note: 'INEP psychometrician study documenting multi-year ENEM 3PL calibration (2009–2019) and per-area reliability bounds.',
          url: 'https://doi.org/10.18222/eae.v35.10142',
          linkLabel: 'DOI',
        },
        {
          id: 'ref-brant2026',
          citation: 'Brant, T., Kühn, J., & Pang, J. (2026). Estimating Exam Item Difficulty with LLMs: A Benchmark on Brazil’s ENEM Corpus. arXiv:2602.06631.',
          note: 'Shows text-only LLMs reach only ρ ≤ 0.37 rank correlation against official ENEM difficulty b — confirming empirical response calibration remains irreplaceable.',
          url: 'https://arxiv.org/abs/2602.06631',
          linkLabel: 'arXiv',
        },
        {
          id: 'ref-jiang2026',
          citation: 'Jiang, H., Kwon, S., Luo, J., Xiao, Z., & Zhang, S. (2026). Can We Trust Item Response Theory for AI Evaluation? arXiv:2607.15190.',
          note: '18,000-condition IRT stress test confirming standard Gaussian-prior estimators degrade severely under skewed or restricted examinee pools.',
          url: 'https://arxiv.org/abs/2607.15190',
          linkLabel: 'arXiv',
        },
        {
          id: 'ref-holman2005',
          citation: 'Holman, R., & Glas, C. A. W. (2005). Modelling non-ignorable missing-data mechanisms with item response theory models. BJMSP, 58(1), 1–17.',
          note: 'Joint MNAR selection models inside MML when participation depends directly on latent ability θ.',
          url: 'https://doi.org/10.1348/000711005X47168',
          linkLabel: 'DOI',
        },
        {
          id: 'ref-asparouhov2005',
          citation: 'Asparouhov, T., & Muthén, B. (2005). Multivariate statistical modeling with survey data. Proceedings of the Federal Committee on Statistical Methodology.',
          note: 'Survey/IPW weighted MML and covariate-anchored latent regression (next research step for solving the Public Schools Only limit).',
        },
      ],
    },
    footer: {
      text: 'Enemona Methodology · Proprietary Research Preview · Built with exact INEP 2009 EAP quadrature',
      offlineReady: 'Offline PWA ready',
    },
  },
};
