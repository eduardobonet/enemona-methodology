# Recuperação de Parâmetros da TRI (3PL) do ENEM a partir de Gabaritos Autoenviados, Enviesados e Envenenados

> **Language:** [Read in English (EN)](technical_report.md) | **Versão em Português (PT-BR)** — inclui um **Guia Descomplicado (Nível Ensino Médio)** logo após o Resumo Executivo.

**Projeto:** Enem Aberto — Engenharia Reversa de Código Aberto da TRI do ENEM
**Escopo:** Estudo empírico em **cinco edições do ENEM (`2014`, `2015`, `2017`, `2020`, `2021`)**, com o **ENEM 2021** mantido rigorosamente fora da amostra de desenvolvimento (*out-of-time*, sem nenhum ajuste de hiperparâmetros em 2021).
**Como ler este relatório:**
- Se você é **estudante do Ensino Médio, professor ou curioso** e quer entender a TRI e o nosso método **sem fórmulas**, leia o **Resumo Executivo** e vá direto para o **[Guia Descomplicado (Versão para o Ensino Médio)](#guia-descomplicado-a-tri-e-o-nosso-método-explicados-para-quem-faz-o-enem)**.
- Se você busca os **resultados quantitativos, tabelas completas e fundamentos matemáticos** (nível graduação em Estatística, Psicometria ou Ciência de Dados), continue pelas **Seções 1 a 6** e pelo **Apêndice Técnico (`A.1–A.10`)**.

---

## Resumo Executivo

Todo mês de novembro, milhões de estudantes brasileiros fazem o **ENEM** (*Exame Nacional do Ensino Médio*), corrigido pelo modelo **Logístico de 3 Parâmetros (3PL)** da **Teoria de Resposta ao Item (TRI / IRT)**. Como o INEP (*Instituto Nacional de Estudos e Pesquisas Educacionais*) só publica os microdados oficiais e os parâmetros das questões (`NU_PARAM_A/B/C`) de 6 a 18 meses após a prova, qualquer calculadora de nota no domingo à noite enfrenta um problema estatístico severo:

1. **Zero notas oficiais** existem no ano da prova.
2. **Viés de autosseleção extremo**: Estudantes que digitam o gabarito em um estimador online tiram, em média, **+100 a +250 pontos acima da média nacional** (especialmente em Matemática, `MT`), deixando a cauda inferior quase vazia.
3. **Envenenamento ativo de dados**: Formulários anônimos recebem gabaritos falsos perfeitos (`44/44`), cliques aleatórios (*spam*/bots), trocas de cor de caderno, cópias virais de gabaritos de cursinho (exatas e levemente alteradas) e marcações otimistas.

> **Aviso Importante — "Escala Cega" vs. "Escala Oráculo" (e o Atraso de 2 Anos do INEP):**
> - **A Escala Oráculo NÃO é um cenário realista nem utilizável na prática.** Ela "trapaceia" fornecendo ao alinhador os 4 quantis oficiais verdadeiros de dificuldade do próprio ano-alvo (`Q08, Q40, Q50, Q85`), que não existem na noite da prova e só são publicados 1 a 2 anos depois. Ela aparece neste relatório **exclusivamente como diagnóstico de laboratório** para separar a qualidade interna do `M2` (recuperação dos itens e defesa contra veneno) das mudanças imprevisíveis na montagem da prova de um ano para o outro.
> - **A Escala Cega é o ÚNICO benchmark realista para a noite da prova** — com uma ressalva operacional importante sobre o **atraso de 2 anos**: como o INEP frequentemente divulga os microdados com 12 a 24 meses de atraso, na noite do ENEM do ano $t$ muitas vezes **ainda não temos** os parâmetros oficiais de $t-1$, sendo necessário ancorar em **$t-2$ e anteriores** (um banco histórico defasado). O Experimento 10 ancora `2021` em `2020` (defasagem de 1 ano) apenas porque `2020` foi a primeira edição em que o INEP publicou `NU_PARAM_A/B/C`. Em produção real para edições de `2022+`, combinar várias edições defasadas ($t-2, t-3, \dots$) dispensa depender de $t-1$ e ajuda a suavizar anos atípicos como `2020 MT`.

### Principais Descobertas (Validadas Fora do Tempo no ENEM 2021)

- **Motor Oficial de Pontuação do INEP Confirmado Entre Anos**: Usando os parâmetros oficiais 3PL do INEP, uma **grade de quadratura de 40 pontos igualmente espaçados com extremos inclusos em $[-4, 4]$** ($D = 1{,}0$, priori EAP $\mathcal{N}(0, 1)$) e as **constantes lineares fixas de 2009**, reproduzimos as notas oficiais do ENEM com **`0,0250 pt` de MAE (`0,0503` de erro máximo) em 2021** e **`0,0250–0,0251 pt` de MAE (`0,0511` máximo) em 2020** (puro ruído de arredondamento de 1 casa decimal) nas **quatro áreas (`MT`, `CN`, `CH`, `LC`)**, desde que os itens oficialmente abandonados (`IN_ITEM_ABAN == 1`, incluindo itens de 2021 em `CN`/`LC` cujo `TX_GABARITO` ainda mostra uma letra `A–E`) sejam excluídos.
- **O que o `M2` Resolve (Recuperação Relativa dos Itens e Defesa Contra Envenenamento)**: Nosso pipeline endurecido **M2** — combinando corte de duplicatas exatas e por vizinhança de Hamming, priori informativa de chute ancorada no ano anterior $\text{Beta}(40\bar{c}, 40(1-\bar{c}))$, **EM de Mistura de Contaminação 3PL de 3 componentes**, filtro **Drasgow $l_z$ por metades observadas** e **desempeno suave $C^\infty$ por partes** — supera amplamente a MML 3PL ingênua (`M0`) sob viés extremo e envenenamento. No **ENEM 2021 MT** ($N = 10.000$, viés de `+183 pts`, escala Oráculo):
  - **Ablação Justa em 4 Etapas** (`M0 + Desempeno` → `M0 + Dedup + Priori + Desempeno` → `M2 Completo`):
    - Mistura de 15% de veneno (`P1`): MAE ALL (Oráculo) cai de **`48,6` → `48,3` → `25,5`** (`-22,8 pts` vindos puramente da Mistura EM + $l_z$), com a correlação da discriminação $r(a)$ subindo de **`-0,216` para `+0,357`**.
    - 15% de falsos perfeitos (`P2`): **`75,1` → `31,0` (dedup + priori) → `22,1` (`M2 Completo`)**.
    - 20% de spam aleatório (`P3`): **`51,8` → `50,1` → `20,1` (`M2 Completo`)** (`-30,0 pts` da Mistura EM + $l_z$).
    - 15% de caderno errado sintético (`P4`): **`48,5` → `46,5` → `20,6` (`M2 Completo`)**.
    - 10% de clones virais exatos (`P8`): **`40,5` → `23,6` (dedup + priori) → `23,4` (`M2 Completo`)**.
    - 10% de **clones de cursinho alterados em 2–4 questões (`A2`)**: a deduplicação exata descarta `0` linhas (`a_r = 0,022`), enquanto nossa **deduplicação por bola de Hamming (`max_hamming = 4`, isentando piso `<= 0,15` e teto `>= 0,90`)** remove `846` clones (`0,01%` de falsos positivos em amostra limpa SRS; `1,03%` sob viés severo limpo) e restaura **`b_r: 0,809 → 0,871`, `a_r: 0,022 → 0,399`, MAE ALL Oráculo `24,4 → 20,2` (`850+: 44,5 → 32,4`)**.
  - **Todas as 4 Áreas em 2021 (`S2` Viés Severo + 15% Veneno, $N = 10.000$)**: Usando os parâmetros oficiais exatos de 2020 (`NU_PARAM_B/C`) como referência cega, o `M2` atinge MAE ALL Oráculo de **`22,0` (`MT`)**, **`18,9` (`CN`)**, **`9,8` (`CH`)** e **`14,1` (`LC`)** — e MAE ALL Cego de **`17,9` (`CN`)**, **`16,7` (`CH`)** e **`16,5` (`LC`)** (contra `40,5–47,1` do `M0 + Desempeno`), enquanto `MT` Cego fica em **`41,7`** devido à contração de `-34,7%` na dispersão de dificuldade de `MT` entre 2020 e 2021.
- **O que Permanece Fundamentalmente Insolúvel Sem Âncoras Externas (Limites Honestos)**:
  1. **Deriva Irredutível de Montagem da Prova Entre Anos**: Entre 2020 e 2021, a mediana oficial de dificuldade do INEP deslocou-se em **`+37,8 pts` em `CN`**, **`-30,9 pts` em `LC`**, **`-15,9 pts` em `CH`** e **`-11,4 pts` em `MT`** — e a dispersão ($Q_{85} - Q_{15}$) de `MT` encolheu **`-34,7%`**. Sem itens-âncora do ano corrente, esse deslocamento transfere-se integralmente para as estimativas cegas (`36–46 pts` de MAE ALL Cego em `2021 MT`; `49,3 pts` no Top-1% Cego de `2021 CN`).
  2. **Variância Amostral NÃO É Incerteza Total**: Reamostragem com reposição ($M = 20, t_{19} = 2{,}093$, sementes determinísticas) mostra que intervalos de 95% baseados apenas em variância amostral cobrem a nota oficial verdadeira (`NU_NOTA`) em apenas **`13,8%–40,9%`** dos casos (Cego) e **`32,9%–67,5%`** (Oráculo) — e o `NU_PARAM_B` em apenas **`25,0%–62,4%`** (Cego) — pois viés sistemático e deriva entre anos dominam a partir de $N \ge 2.000$. Somar um orçamento de deriva anual ($\sigma_{\text{drift}} = 25$ pts / $0{,}20$ logits) eleva a cobertura Cega das **notas** para **`68,9%–91,3%`** e do **`b`** para **`75,9%–89,1%`** (ainda abaixo de 95% num ano atípico de contração de dispersão).
  3. **Limitações Reais e Ataques Não Resolvidos**: Filtros puramente estatísticos não protegem contra **abandonadores parciais (`A3`, Oráculo ALL `80,2`)**, **permutação real de caderno *Amarela*→*Azul* (`A4`, Oráculo ALL `74,0`)**, **trolls variados de `35–41/44` (`A1`, `b_r = 0,785`)**, **amostragem bimodal em U (`P6`)** ou **2 erros no gabarito extraoficial (`A5`, `b_r = 0,664`)**; geram um custo de `+1 a +10 pts` em dados limpos/moderados de `CH` e `CN`; subestimam `MT 850+` em `-26 a -37 pts` mesmo na escala Oráculo; e sacrificam alunos legítimos com `44/44` (`0%` de sobrevivência na deduplicação sob enxurrada de 15% de falsos perfeitos). Em produção, o `M2` **precisa ser combinado com controles simples de interface (UI)**.

---

## Guia Descomplicado: A TRI e o Nosso Método Explicados para Quem Faz o ENEM

> *Esta seção traduz todo o projeto para uma linguagem direta de Ensino Médio — sem grego e sem álgebra pesada. Se quiser ir direto às equações e tabelas, pule para a [Seção 1](#1-definição-do-problema-e-condições-de-operação).*

### 1. Por que duas pessoas com 30 acertos tiram notas diferentes? (O que é a TRI)

Na escola, a conta é simples: se uma prova tem 45 questões e você acerta 30, tirou $30 / 45$. **O ENEM não funciona assim.** Ele usa um método chamado **Teoria de Resposta ao Item (TRI)**.

Pense na prova do ENEM como uma **escada de 45 degraus**, do degrau mais baixinho (a questão mais fácil) até o degrau lá no alto (a questão mais difícil):

- **Estudante Ana** acerta quase todos os degraus baixos e médios, e começa a errar só nos degraus bem altos. Total: **30 acertos**. O sistema olha para isso e pensa: *"A Ana realmente domina o conteúdo até o degrau 30!"* — ela ganha uma **nota mais alta**.
- **Estudante Bruno** erra vários degraus baixinhos (questões fáceis que quase todo mundo acertou) e, por coincidência, acerta 5 questões dificílimas lá no topo. Total: **30 acertos**. O sistema olha para isso e pensa: *"É muito improvável alguém não saber somar fração e resolver integral; o Bruno provavelmente chutou e deu sorte!"* — ele ganha uma **nota bem menor**.

Para fazer essa conta, o INEP guarda **3 números secretos** para cada questão da prova (daí o nome **modelo de 3 parâmetros**, ou **3PL**):

| Número secreto | Apelido simples | O que significa na prática? |
| :--- | :--- | :--- |
| **Dificuldade (`b`)** | *A altura do degrau* | Quão difícil a questão é. Acertar uma questão fácil garante que você não "despenca"; acertar uma difícil só soma bastante se você também acertou as fáceis. |
| **Discriminação (`a`)** | *A nitidez do filtro* | Mede se a questão realmente separa quem sabe de quem não sabe. Se até alunos nota 900 erram uma questão mal redigida e alunos nota 500 acertam, ela tem discriminação baixa e quase não muda a nota de ninguém. |
| **Chute (`c`)** | *A chance do "uni-duni-tê"* | Como o ENEM tem 5 alternativas (A, B, C, D, E), mesmo chutando tudo você acerta cerca de 1 em cada 5 questões (~15% a 20%). Esse número diz ao computador qual parte dos acertos é só sorte. |

Com esses 3 números para cada questão, o computador calcula qual nível de habilidade explica melhor o seu padrão de certos e errados e transforma esse nível na nota final (entre ~300 e ~980 pontos).

---

### 2. O mistério do domingo à noite: por que os simuladores de nota erram tanto?

No domingo à noite, logo depois que você sai da sala do ENEM, **o INEP ainda não divulgou os 3 números secretos (`a, b, c`) de nenhuma questão** — eles só saem meses depois (às vezes mais de um ano depois). Tudo o que um site estimador de nota tem na mão são os **gabaritos que os próprios estudantes digitam no site**.

A ideia parece simples: *"É só olhar em quais questões a galera mais errou e mais acertou para descobrir o `a`, `b` e `c`, certo?"* **Errado!** Dois problemas gigantes atrapalham essa conta:

#### Problema 1: A "bolha" de quem preenche o simulador (Viés de Seleção)
Quem tem paciência e ansiedade para chegar em casa no domingo às 20h, abrir um site e digitar 45 respostas? Em geral, **os estudantes que mais estudaram o ano inteiro** — quem está mirando Medicina, Engenharia ou cursos muito concorridos!

Na prova de Matemática, essa "bolha" tira em média **180 a 250 pontos acima da média real do Brasil**. Se o computador não souber disso, ele comete um erro engraçado: como quase todo mundo na bolha acertou as questões fáceis e médias, o computador acha que a prova inteira foi "fácil demais" e que a média do Brasil inteiro é 720 pontos! Resultado: a régua fica completamente deslocada, e quem tirou abaixo de 650 chega a receber estimativas **40 a 100 pontos erradas**.

#### Problema 2: Gabaritos falsos, trocados e copiados (Envenenamento de Dados)
Como qualquer pessoa na internet pode preencher o formulário anonimamente, a base de dados do domingo à noite vem cheia de "ruído" e sabotagem:
- **Os curiosos do 44/44 (*falsos perfeitos*)**: Gente que marca todas as questões como corretas só para descobrir "quanto vale gabaritar Matemática".
- **Spam e bots**: Gente clicando aleatoriamente (ou marcando letra A em tudo) só para passar da tela.
- **Caderno errado ou linha pulada**: O aluno fez o **caderno Amarelo**, mas na pressa marcou **caderno Azul** no site — ou pulou a questão 152 e deslocou todas as respostas seguintes em uma linha!
- **Clones virais de cursinho**: Um professor posta um gabarito no Instagram/WhatsApp e 1.000 estudantes colam exatamente a mesma sequência (ou mudam só 2 ou 3 respostas) no simulador.
- **O "otimista"**: O aluno que não lembra o que marcou em 4 questões difíceis e resolve marcar como "acerto" para ver uma nota mais animadora.

---

### 3. Como o nosso método (`M2`) resolve esse quebra-cabeça?

Para recuperar os pesos das questões mesmo dentro dessa bolha cheia de gabaritos sabotados, construímos um sistema em **5 passos** (chamado de pipeline **`M2`**):

| Passo do `M2` | Analogia do dia a dia | O que ele faz nos bastidores |
| :--- | :--- | :--- |
| **1. Anti-clones (Exato e "Quase Igual")** | *Barrar voto repetido na urna* | Se 500 envios têm exatamente o mesmo gabarito (ou diferem em apenas 2 a 4 questões), o sistema limita aquele grupo a no máximo 5 ou 6 cópias. **Cuidado importante:** quem realmente acertou quase tudo (41–44) ou quase nada (0–6) é isentado da regra de "quase igual", para não apagar estudantes reais nos extremos! |
| **2. Detector de perfis suspeitos** | *Separar aluno real de chute aleatório e teste falso* | Para cada gabarito enviado, o modelo calcula a probabilidade de ele pertencer a três grupos: **(1) estudante real**, **(2) cliques aleatórios** ou **(3) teste falso de gabarito quase perfeito**. Quanto mais suspeito o gabarito, menor o peso dele no cálculo das questões. |
| **3. Teste das duas metades** | *Conferir se a pessoa pulou linha no meio da prova* | O sistema analisa separadamente a **1ª metade** e a **2ª metade** da prova de cada pessoa. Se a 1ª metade faz todo sentido e a 2ª metade vira caos completo, é sinal clássico de linha pulada no cartão-resposta — e esse envio é filtrado. |
| **4. Memória do chute + Desentortar a régua** | *Usar o histórico oficial de ENEMs anteriores como régua de apoio* | Como faltam alunos de nota baixa na amostra, usamos o nível médio histórico de chute de edições oficiais anteriores (~16%–19%) — lembrando que, na prática, como o INEP demora 1 a 2 anos para liberar os microdados, usamos os anos já publicados (muitas vezes de **2 anos antes ou mais**). Depois, aplicamos uma curva suave (**desempeno em duas inclinações**) que "desestica" a parte das questões fáceis para ela voltar ao formato típico do ENEM, sem bagunçar as questões difíceis. |
| **5. A calculadora exata do INEP** | *Usar a mesma balança oficial* | Com os pesos recuperados, rodamos exatamente a mesma fórmula oficial que o INEP usa desde 2009 — que testamos nas provas reais de 2020 e 2021 e bate com a nota oficial até na primeira casa decimal (erro de `0,025` ponto!). |

---

### 4. O que funcionou — e onde a matemática tem limites honestos!

Testamos tudo isso **às cegas no ENEM 2021** (sem deixar o sistema espiar nada de 2021 durante o desenvolvimento). As conclusões são super transparentes:

1. **Contra ataques comuns, o ganho é enorme**: Mesmo com a amostra `+183 pontos` acima da média nacional e `15%–20%` de gabaritos falsos (falsos perfeitos, bots, clones virais), o `M2` reduz o erro pela metade ou até um terço em comparação com a TRI tradicional (`M0`), recuperando muito melhor a ordem de dificuldade das questões nas 4 áreas — inclusive **Inglês e Espanhol** em Linguagens, mesmo quando apenas 1 em cada 10 pessoas do simulador fez Espanhol! *(Nota: nas tabelas técnicas abaixo, você verá duas colunas — **Escala Cega**, que é o resultado real possível no domingo à noite, e **Escala Oráculo**, que **não é realista** e serve apenas como teste de laboratório "espiando" a régua oficial do ano para isolar o desempenho do algoritmo.)*
2. **Não precisa de 100 mil pessoas**: Entre **2.000 e 5.000 gabaritos** já são suficientes. Curiosamente, juntar 10.000 gabaritos *muito enviesados* não melhora — e até piora um pouquinho — porque o excesso de dados na bolha vence as âncoras suaves do modelo.
3. **O limite que NENHUMA matemática quebra sozinha (a prova muda de ano para ano!)**: Em 2021, o INEP montou uma prova de **Ciências da Natureza `+38 pontos` mais difícil** do que a de 2020, uma prova de **Linguagens `-31 pontos` mais fácil**, e uma prova de **Matemática com questões muito mais "juntinhas" em dificuldade** (`-35%` menos espalhadas). Como ninguém tem a nota oficial na noite da prova, é matematicamente impossível saber se a prova daquele ano veio mais difícil ou se os alunos da bolha foram piores. Por isso, **um simulador honesto no domingo à noite precisa mostrar uma faixa realista (algo como ±50 pontos em Matemática), e nunca prometer "precisão de ±10 pontos"!**
4. **Estatística sozinha não substitui um bom site**: Nosso teste descobriu quatro jeitos fáceis de enganar qualquer algoritmo estatístico: (a) trolls que inventam notas plausíveis entre 35 e 41 acertos, (b) quem preenche só até a questão 30 e deixa as últimas 15 em branco, (c) quem realmente confunde a cor do caderno (Amarelo no Azul) e (d) quando o próprio gabarito extraoficial do cursinho erra 2 questões no domingo à noite. Por isso, um estimador de verdade precisa unir o **`M2` + travas simples na tela**:
   - Pedir a **frase impressa na capa da prova** para garantir que o aluno escolheu a cor certa do caderno.
   - Oferecer um modo **"Simulador E Se?"** depois do envio (assim o aluno testa cenários sem mandar gabaritos falsos!).
   - Separar **"deixei em branco"** de **"errei"** e exigir o formulário completo para entrar na calibração.
   - Disparar alerta automático se alguma questão tiver correlação negativa (sinal quase certo de erro no gabarito extraoficial do cursinho!).

---

## 1. Definição do Problema e Condições de Operação

### 1.1 Como o ENEM Calcula as Notas (TRI 3PL)

No modelo **Logístico de 3 Parâmetros (3PL)**, cada item $j$ possui três parâmetros latentes:

- **Dificuldade ($b_j$)**: o nível de proficiência $\theta$ no qual um estudante tem probabilidade $(1 + c_j)/2$ de acertar o item. Quanto maior $b_j$, mais difícil a questão.
- **Discriminação ($a_j > 0$)**: a inclinação da curva característica em torno de $b_j$. Quanto maior $a_j$, melhor o item separa estudantes de alta e baixa proficiência.
- **Acerto ao acaso / chute ($c_j \in [0, 0{,}5]$)**: a assíntota inferior, ou probabilidade de um estudante de proficiência muito baixa acertar entre 5 alternativas (tipicamente $0{,}14\text{–}0{,}22$).

A probabilidade de o estudante $i$ com habilidade latente $\theta_i$ acertar o item $j$ é:

$$P(u_{ij} = 1 \mid \theta_i, a_j, b_j, c_j) = c_j + (1 - c_j) \frac{1}{1 + \exp\big(-D a_j (\theta_i - b_j)\big)}$$

onde $D = 1{,}0$ na métrica logística publicada pelo INEP (ou $D = 1{,}7$ na convenção ogiva normal, com $a_{\text{log}} = 1{,}7\, a_{\text{norm}}$).

Diferentemente da pontuação por número de acertos, a TRI avalia a **coerência do padrão de respostas** via estimador **Esperança *a Posteriori* (EAP)** $\hat{\theta}_i$, transformado linearmente para a escala de referência do ENEM 2009:

$$\text{Nota}_i = \alpha_{\text{área}} \cdot \hat{\theta}_i + \beta_{\text{área}}$$

### 1.2 Por que a Calibração na Noite da Prova é Difícil

Na noite da prova, dispomos **apenas** da matriz binária de respostas autoenviadas $U \in \{0, 1\}^{N \times J}$ — sem notas oficiais `NU_NOTA` e sem parâmetros de itens-âncora. Três patologias atuam simultaneamente:

1. **Indeterminação de Escala**: Multiplicar todas as habilidades por $\sigma$ e deslocá-las por $\mu$, transformando $b_j' = \sigma b_j + \mu$ e $a_j' = a_j / \sigma$, produz a **exata mesma verossimilhança** para qualquer padrão de respostas. Softwares padrão de TRI fixam $\theta \sim \mathcal{N}(0, 1)$ na *amostra de calibração*. Se a amostra real é $\theta \sim \mathcal{N}(+1{,}5,\; 0{,}7^2)$ (`+180–250 pts` acima da média nacional), a MML padrão centraliza erroneamente a escala nesses estudantes de elite.
2. **Distorção Não Linear de Cauda**: Estudantes autosselecionados de alto desempenho formam uma distribuição **truncada à esquerda** (assimétrica, não gaussiana). Impor $\theta \sim \mathcal{N}(0, 1)$ sobre uma amostra truncada à esquerda estica excessivamente os itens fáceis ($b_j < Q_{40}$) para valores negativos e comprime os médios/difíceis — levando alinhamentos lineares a errar de `-40` a `-100` pontos abaixo de 650.
3. **Envenenamento Adversarial e Acidental**: Formulários anônimos recebem (a) **falsos perfeitos** ("quanto vale 45/45?"), (b) **cliques aleatórios / bots**, (c) **trocas de caderno / deslocamento de linha**, (d) **clones virais de gabaritos de cursinho** (exatos ou alterados em 2–4 bits), (e) **edições otimistas**, (f) **abandono parcial do formulário** e (g) **erros no gabarito extraoficial de domingo**.

### 1.3 Línguas Estrangeiras em *Linguagens e Códigos* (`LC`)

`LC` possui **50 posições** em `TX_RESPOSTAS_LC` e `TX_GABARITO_LC`:
- Posições `1–5`: **Inglês** (`TP_LINGUA == 0`)
- Posições `6–10`: **Espanhol** (`TP_LINGUA == 1`)
- Posições `11–50`: **40 itens comuns** (Português, Literatura, Artes, Educação Física, TICs)

Cada participante responde 45 itens; as 5 posições da língua não escolhida recebem `99999` e são tratadas como **ausentes por desenho** (`observed_mask = False`). Os grupos de Inglês e Espanhol **não** têm a mesma distribuição de notas — e a participação de Espanhol cai drasticamente no topo da distribuição (registrado no [Experimento 10](../experiments/10_hardened_2021_validation/metrics.json)):

| Edição ENEM | Fatia Inglês | Média ± DP Inglês | Fatia Espanhol | Média ± DP Espanhol | Diferença EN − ES | Fatia ES em $\ge P_{98}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **2020** (`CO_PROVA=577`) | `50,93%` (`337.715`) | `543,4 ± 72,2` | `49,07%` (`325.388`) | `502,0 ± 71,4` | `+41,45 pts` | **`14,39%`** ($\ge 657{,}4$) |
| **2021** (`CO_PROVA=889`) | `57,15%` (`321.763`) | `524,6 ± 75,9` | `42,85%` (`241.288`) | `479,5 ± 72,7` | `+45,05 pts` | **`12,77%`** ($\ge 654{,}7$) |

Como todos compartilham os 40 itens comuns, ajustar um **único modelo 3PL conjunto de 50 itens com máscara de ausência por desenho** ancora automaticamente Inglês e Espanhol na **mesma** escala $\theta$ — mesmo quando Espanhol cai para `10%` de uma amostra enviesada (Seção 5.4).

---

## 2. Estado da Arte e Evolução dos Experimentos (Exp 01 → Exp 10)

A literatura brasileira anterior sobre TRI no ENEM — incluindo Bonet (2015, *PFC UFSC*), Castro (2017, *FGV EMAp*), Travitzki (2017), Gonçalves et al. (2020) e Soares et al. (2024) — mostrou que a MML 3PL padrão (`mirt` / `ltm` / BILOG-MG) recupera notas oficiais com **~5–15 pts de MAE em amostras nacionais sem viés**, com erro persistente no Top-1%. Nenhum trabalho anterior abordou a **calibração apenas com respostas sob viés severo (+150–250 pts) combinado com 15%–30% de envenenamento adversarial**, nem auditou a cobertura real de intervalos de confiança de 95% em uma edição futura fora da amostra.

### Comparação Direta: Bonet (2015) vs. Enemona (2026 `M2`, 100% Cego no ENEM 2021)

Aplicando exatamente o método de 2015 (*Quero Minha Nota*: MML 3PL cega $\mathcal{N}(0, 1)$ + escala linear fixa `505+120θ` MT, `500+100θ` CN/CH, `495+80θ` LC) ao **ENEM 2021** sob condições reais de domingo à noite (viés severo de autosseleção + 15% de veneno misto, $N = 10\text{k}$), vemos o salto de 10 anos ([Experimento 12](../experiments/12_2015_vs_2026_comparison/run.py)): o **Enemona 2026 (`M2` Cego)** reduz o MAE em **5,5× a 10,0×** nas quatro áreas (`MT: 190,8 → 34,7/39,1`, `CN: 113,0 → 15,8`, `CH: 144,6 → 15,6`, `LC: 99,6 → 10,0`) e melhora também a amostra limpa sem viés (`LC: 13,5 → 7,2`, `CH: 23,5 → 14,7`, `MT: 31,2 → 23,7`).

![Bonet 2015 vs. Enemona 2026 M2 Cego no ENEM 2021](../experiments/12_2015_vs_2026_comparison/fig_2015_vs_2026_comparison.png)

### Progressão Experimental (Como Cada Experimento Construiu o Pipeline Final)

| Exp | Base | Pergunta Central / Inovação | Resultado Quantitativo e Aprendizado |
| :---: | :---: | :--- | :--- |
| **01** | 2017 (4 áreas) | MML-EM 3PL Bock–Aitkin vetorizada em Python puro (`10k–100k` SRS) | `100k` ajusta em `4,6–7s`; `MT` 2017 MAE ALL `13,4–14,1 pts` (`14,07` em `100k`; mediana AE de `LC` `5,00 pts`). |
| **02** | 2017 `MT` | Correção de cauda: Skew-Normal livre vs. Mapeamento Quantílico | Skew-Normal livre **falhou** (não identificável, $\hat{\alpha} = -2{,}29$); baseline Top-1% era **`21,5 pts`**, reduzido a `6,5 pts` por mapeamento quantílico (que exige a distribuição oficial). |
| **03** | 2014–2020 | Engenharia reversa exata do motor INEP e estabilidade entre anos | **Acerto exato em 2020**: $D = 1{,}0$, 40 nós em $[-4, 4]$, EAP $\mathcal{N}(0, 1)$ + constantes fixas de 2009 → **`0,0250–0,0251 pt` MAE (`0,0511` máx em `MT`)**. |
| **04** | 2020 (4 áreas) | Primeiro EM de Mistura de Contaminação 3PL sob viés moderado + 10–25% veneno | Mistura EM rejeitou falsos perfeitos e spam; mostrou colapso da MML ingênua (substituído pela separação estrita Cego/Oráculo do Exp 10). |
| **05** | 2020 `MT` | Viés extremo `+250 / +295 pts` + 15% veneno | Evidenciou ganho bruto de informação de Fisher nos itens difíceis pré-desempeno e os limites do alinhamento linear. |
| **06** | 2020 `MT` | 9 ataques adversariais (`P0–P8`): `M0` vs. `M1` (alinhamento linear superior) | `M1` protegeu `750–975`, **mas expôs colapso de `-40 a -104 pts` abaixo de `650`** pelo esticamento dos itens fáceis. |
| **07** | 2020 `MT` | Introdução do **desempeno suave $C^\infty$ por partes (`M2`)** | Corrigiu `<650` em 2020 `MT` (nota: numeração de cenários do Exp 07 difere do Exp 10): ex., Limpo `+200` (`M1` `84,0` → `M2` `15,7`), 20% Falsos Perfeitos (`M0` `106,8` → `M2` `16,9`, `900+` `4,7`), 30% Misto Extremo (`M0` `35,1` → `M2` `21,7`). |
| **08** | 2020 `MT` | Curva de tamanho amostral ($N \in \{1\text{k}, 2\text{k}, 5\text{k}, 10\text{k}\}$) | Mostrou queda rápida de variância de `1k → 2k`; auditoria posterior apontou sobreposição em população finita e confusão entre variância e cobertura (corrigidas no Exp 10). |
| **09** | **2021 (4 áreas)** | Primeira replicação fora do tempo (zero ajuste em 2021) | Confirmou constantes de 2009 **invariantes entre anos (`0,0250` MAE)**; revelou bug de `IN_ITEM_ABAN == 1` com gabarito não-`'X'` em 2021 `CN`/`LC` E inflação de dispersão em bancos calibrados de ano único. |
| **10** | **2021 (4 áreas)** | **Validação endurecida**: correção de bugs, priori exata de 2020, ablação justa em 4 etapas, 5 ataques adaptativos, auditoria determinística de cobertura 95% | Validação completa sem vazamento reportada nas Seções 4–6 abaixo. |
| **11** | **2020 e 2021 (4 áreas)** | **Janela deslizante de 3 anos** (Defasagem 1 e Defasagem realista 2+, recuperando pesos pré-2020 por inversão híbrida do EAP) | A inversão do EAP recupera `a/b/c` de 2020 com `a_r = 0,974–1,000`, `b_r = 0,949–0,997` e erro de dispersão `-0,95%` a `+5,9%`. A janela de 3 anos vence **4/4 áreas em 2020** (`25,2 → 19,8` pts) e corta erros extremos em `2021 CN/CH/LC` (`CN` Top-1% `49,5 → 15,0` mesmo sem dados de 2020!), expondo tendência secular de queda em `MT`. |

---

## 3. Metodologia: O Pipeline Endurecido `M2`

O pipeline `M2` transforma matrizes binárias autoenviadas em parâmetros na escala do INEP $(\hat{a}_j, \hat{b}_j, \hat{c}_j)$ e notas de estudantes **sem usar notas oficiais do ano corrente nem variáveis demográficas**.

### Resumo Etapa por Etapa

| Etapa | Módulo / Função | Papel Matemático | Modo de Falha Combatido |
| :---: | :--- | :--- | :--- |
| **1. Filtro de Itens Ativos** | `filter_dataset_to_active_official_items` | Exclui anulados (`'X'`) e abandonados (`IN_ITEM_ABAN == 1`); valida casamento de `TX_GABARITO`; preserva `observed_mask` de 50 itens em `LC`. | Evita `NaN` nos itens abandonados de 2021 `CN`/`LC`, bloqueia pareamento errado de caderno e alinha `LC` EN/ES. |
| **2. Corte de Duplicatas Exatas e Próximas** | `dedup_cap_responses` + `near_dedup_cap_responses` | Limita cópias idênticas de `(respostas, observed_mask)` a $\le 5$; opcionalmente limita bolas de Hamming $\le 4$ a $\le 6$ (isentando piso `prop <= 0,15` e teto `prop >= 0,90`). | Neutraliza chaves virais de cursinho (`P8`), enxurradas de `44/44` (`P2`) e clones alterados em 2–4 bits (`A2`) com `0,01%` FP em SRS / `1,03%` em viés severo. |
| **3. Priori Informativa de Chute** | `PriorConfig(c_alpha=40*c_m, ...)` | Na escala interna $D = 1{,}7$: $\log a_j \sim \mathcal{N}(0, 0{,}45^2)$, $b_j \sim \mathcal{N}(0, 2{,}5^2)$, $c_j \sim \text{Beta}(40\bar{c}_{\text{ant}}, 40(1-\bar{c}_{\text{ant}}))$. | Estabiliza a assíntota inferior $c_j$ quando quase não há respondentes de baixa proficiência. |
| **4. EM de Mistura de Contaminação 3PL** | `fit_3pl_mml_robust` | $P(\mathbf{u}_i) = \pi_0 P_{\text{3PL}}(\mathbf{u}_i) + \pi_{\text{noise}} \text{Bern}(p_{\text{noise}})^{J_i} + \pi_{\text{perf}} \text{Bern}(p_{\text{perf}})^{J_i}$ ($p_{\text{perf}} = 0{,}975$, $p_{\text{noise}} \in [0{,}04,\; 0{,}42]$). | Reduz suavemente o peso de cliques aleatórios, folhas desalinhadas não estruturadas e trolls de 0–2 erros nas estatísticas suficientes do EM. |
| **5. Filtro $l_z$ por Metades Observadas** | `compute_split_half_lz` (`cutoff = -2.2`) | Calcula o índice Drasgow (1985) na prova inteira, 1ª metade observada e 2ª metade observada; reajusta sem desajustes extremos. | Detecta cartões deslocados na metade da prova com divisões balanceadas `22/23` em `LC` EN/ES. |
| **6. Desempeno Suave $C^\infty$ por Partes** | `piecewise_unwarp_params` | Mapa suave de duas inclinações $\phi(b)$ ancorado em $(Q_{08}, Q_{40}, Q_{50}, Q_{85})$ oficiais do ano anterior, recentralizado para $\phi(Q_{50}) = Q_{50,\text{ref}}$ exatamente, com Jacobiano exato $a^* = a_{\log} / \phi'(b)$. | Desfaz o esticamento dos itens fáceis ($b < Q_{40}$) preservando linearidade superior e monotonicidade ($\phi'(b) \ge 0{,}10$). |
| **7. Pontuação EAP de Produção do INEP** | `score_on_inep_scale` | `log_icc_3pl` exato em espaço logarítmico, 40 nós em $[-4, 4]$, $D = 1{,}0$, priori $\mathcal{N}(0, 1)$, constantes fixas de 2009. | Reproduz o motor oficial do INEP com `0,0250 pt` de MAE sem distorção de recorte nas caudas. |

### Por que Bancos Oficiais Exatos Superam Bancos Calibrados de Ano Único

Experimentos anteriores (Exp 04–09) combinaram calibrações de ano único de 2014–2017 com o `NU_PARAM_B` oficial de 2020. Uma auditoria reproduzível no [Experimento 10 Parte 1](../experiments/10_hardened_2021_validation/metrics.json) (`prior_bank_2020_cal_vs_official`, $N = 15.000$ SRS em 2020) demonstra o problema: a dispersão $Q_{85}-Q_{15}$ calibrada em um único ano desvia substancialmente dos parâmetros pré-equalizados do INEP — inflando a dispersão em **`+23,1%` em `CN`** (`1,557` vs `1,266`), **`+26,3%` em `CH`** (`1,609` vs `1,274`) e **`+38,4%` em `LC`** (`2,284` vs `1,650`), enquanto contrai ligeiramente `MT` (`1,614` vs `1,794`, `-10,0%`). Ancorar diretamente no **`NU_PARAM_B/C` oficial exato** (publicado pelo INEP a partir de 2020) elimina essa distorção.

---

## 4. Verificação Exata de Pontuação e Deriva Entre Anos (ENEM 2021)

Usando `filter_dataset_to_active_official_items` (removendo itens com `IN_ITEM_ABAN == 1` ou `NU_PARAM_*` nulo/não finito, mesmo quando `TX_GABARITO` mantém uma letra `A–E`), verificamos a fórmula exata de 2009 em `50.000` participantes por área do **ENEM 2021** ([Experimento 10 Parte 1](../experiments/10_hardened_2021_validation/metrics.json)):

| Área 2021 (`CO_PROVA`) | Itens Ativos / Total | MAE Exato 2021 | Erro Máx. | $Q_{50}$ Oficial 2020 | $Q_{50}$ Oficial 2021 | $\Delta Q_{50}$ 2020→2021 | $\Delta(Q_{85}-Q_{15})$ 2020→2021 |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **MT** (`899`) | `44 / 45` (`1` aban) | **0,0250** | 0,0503 | `+1,868` | `+1,781` | `-11,35 pts` | **`-34,72%`** (`1,794 → 1,171`) |
| **CN** (`909`) | `44 / 45` (`1` aban) | **0,0250** | 0,0501 | `+1,239` | `+1,573` | **`+37,79 pts`** | `+7,56%` (`1,266 → 1,361`) |
| **CH** (`879`) | `45 / 45` (`0` aban) | **0,0250** | 0,0501 | `+1,219` | `+1,078` | `-15,93 pts` | `-7,54%` (`1,274 → 1,178`) |
| **LC** (`889`) | `48 / 50` (`2` aban) | **0,0250** | 0,0502 | `+1,057` | `+0,771` | **`-30,89 pts`** | `-11,28%` (`1,650 → 1,464`) |

> **Conclusão Crucial sobre Acurácia Cega e Atraso de Publicação**: Em `LC`, a pontuação exata bate `0,0250` em Inglês e `0,0249` em Espanhol. As duas colunas à direita medem a **deriva irredutível de montagem da prova entre anos**: `2021 CN` foi montada **`+37,8 pts` mais difícil** que `2020 CN`, `2021 LC` ficou **`-30,9 pts` mais fácil**, e a dispersão de `2021 MT` encolheu **`-34,7%`**. Qualquer estimador baseado apenas em respostas e ancorado em anos anteriores absorve esses deslocamentos como viés cego — e, na operação real, o atraso de 12–24 meses do INEP significa que frequentemente só temos disponíveis os dados de **$t-2$ e anteriores** (não de $t-1$). Por isso sempre reportamos a **Escala Cega** (o único cenário realista na noite da prova) separada da **Escala Oráculo** (um **diagnóstico de laboratório irrealista e não implantável**, que consulta os 4 quantis oficiais do ano-alvo apenas para isolar a qualidade do estimador e da defesa contra veneno).

---

## 5. Resultados Fora do Tempo no ENEM 2021 (Ablações, Ataques Adaptativos e 4 Áreas)

### 5.1 Ablação Justa em 4 Etapas em `2021 MT` ($N = 10.000$, Teste Disjunto de 20k)

Avaliamos quatro estimadores sobre sorteios idênticos de `2021 MT`:
1. **`M0_linear`**: `fit_3pl_mml` padrão (`Beta(5, 20)`, `bounds_b = (-6, 6)`) + alinhamento linear `robust_align_params`.
2. **`M0_unwarped` (`M0_uw`, Baseline Justo)**: `fit_3pl_mml` padrão + `piecewise_unwarp_params`.
3. **`M0 + Dedup + Priori + Desempeno` (`M0_d+p`)**: Dedup exata ($\le 5$) + priori informativa `c_mean` do `M2` + `fit_3pl_mml` padrão + `piecewise_unwarp_params`. (Difere do `M2` apenas por omitir Mistura EM, $l_z$ por metades e `bounds_b = (-7,5, 6)`.)
4. **`M2_full` (`M2`)**: Dedup exata + priori `c_mean` + Mistura de Contaminação 3PL + $l_z$ por metades (`-2,2`) + `piecewise_unwarp_params`.

| Cenário (`2021 MT`, $N = 10\text{k}$) | Viés Genuíno | Oráculo ALL (`M0_uw` / `M0_d+p` / `M2`) | Oráculo `850+` (`M0_uw` / `M2`) | Oráculo $r(b)$ (`M0_uw` / `M2`) | Oráculo $r(a)$ (`M0_uw` / `M2`) | Cego ALL (`M0_lin` / `M0_uw` / `M2`) | Cego `850+` (`M2`) |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | ---: |
| `S0_SRS` (Sem viés) | `-0,2` | **`18,9`** / `19,5` / `21,2` | `22,2` / `22,9` | `0,966` / `0,965` | `0,712` / `0,696` | `85,1` / `25,9` / `23,3` | `19,6` |
| `P0_Clean_Bias` (0% veneno) | `+182,5` | `38,0` / `25,7` / **`23,9`** | `31,7` / `31,0` | `0,879` / **`0,913`** | `0,440` / `0,441` | `118,9` / `72,1` / `41,5` | `11,8`* |
| `P1_Mixed_15` (40/35/25) | `+183,1` | `48,6` / `48,3` / **`25,5`** | `45,9` / `37,6` | `0,867` / **`0,898`** | `-0,216` / **`0,357`** | `49,1` / `18,7`* / `39,8` | `15,2`* |
| `P2_FakePerf_15` (42–44/44) | `+183,3` | `75,1` / `31,0` / **`22,1`** | `33,1` / **`18,8`** | `0,787` / **`0,909`** | `0,235` / **`0,408`** | `175,8` / `127,7` / `40,6` | `24,5` |
| `P3_Spam_20` (bots aleat.) | `+182,6` | `51,8` / `50,1` / **`20,1`** | **`7,1`** / `17,1` | **`0,941`** / `0,902` | **`0,667`** / `0,427` | `16,9`* / `16,5`* / `36,0` | `26,4` |
| `P4_WrongBook_15` (sintét.) | `+183,9` | `48,5` / `46,5` / **`20,6`** | **`12,4`** / `26,7` | `0,920` / `0,917` | `0,614` / `0,572` | `23,2`* / `17,2`* / `45,4` | `16,1`* |
| `P5_Wishful_15` (+3–6 flips) | `+182,1` | `37,3` / `27,6` / **`24,4`** | `34,7` / **`18,2`** | `0,877` / **`0,916`** | `0,391` / **`0,430`** | `130,8` / `64,5` / `46,2` | `23,5` |
| `P6_Bimodal` (50/50 em U) | `+25,8` | `33,5` / **`32,6`** / `39,4` | `22,2` / `25,7` | `0,971` / `0,970` | `0,710` / `0,674` | `38,7` / `14,0` / `13,2` | `18,6` |
| `P7_HardCliff` (todos $\ge 720$) | `+234,6` | `62,0` / `26,0` / **`22,3`** | `74,1` / `75,1` | **`0,840`** / `0,801` | `0,172` / `0,146` | `116,9` / `72,0` / `29,6` | `40,6`* |
| `P8_ViralClone_10` (exato) | `+182,1` | `40,5` / `23,6` / **`23,4`** | `110,3` / `26,6` | `0,672` / **`0,917`** | `-0,144` / **`0,442`** | `42,3` / `41,7` / `38,5` | `15,6`* |

![Ablação Justa em 4 Etapas no ENEM 2021 MT](../experiments/10_hardened_2021_validation/fig1_2021_mt_fair_ablation.png)

**Leitura Honesta da Tabela de Ablação**:
1. **Contribuição real de cada componente**:
   - **Desempeno por partes (`M0_lin` → `M0_uw`)**: Elimina a distorção catastrófica da cauda inferior (`S0_SRS` Cego `85,1 → 25,9`; `P0` Cego `118,9 → 72,1`), embora em `S0_SRS` Oráculo `850+` adicione `+15 pts` frente ao `M0_linear` (`22,2` vs `7,2`) e em `P6_Bimodal` o `M0_linear` Oráculo ALL (`15,6`) vença ambos os modelos desempenados.
   - **Priori informativa `c_mean` + dedup exata (`M0_uw` → `M0_d+p`)**: Em `P0_Clean_Bias` (`dedup_dropped = 2`) e `P7_HardCliff` (`5`), quase nada foi deduplicado, logo o ganho Oráculo (`38,0 → 25,7` e `62,0 → 26,0`) vem **puramente da priori `c_mean`**. Em `P8` (`996` removidos) e `P2` (`1.106`), a **dedup exata** responde pela maior parte do ganho (`40,5 → 23,6`, `75,1 → 31,0`).
   - **Mistura EM + $l_z$ por metades (`M0_d+p` → `M2`)**: Entrega **23–30 pts extras de ganho Oráculo puro** em envenenamento não estruturado: **`P1` (`48,3 → 25,5`, $r(a): -0{,}216 \to +0{,}357$)**, **`P3` (`50,1 → 20,1`)**, **`P4` (`46,5 → 20,6`)** e **`P2` (`31,0 → 22,1`)**.
2. ***Contabilidade Simétrica do Cancelamento Acidental de Erros**: Como `2020 MT` tinha dispersão `+53%` maior que `2021 MT`, o alinhamento Cego empurra notas altas ~`+35 pts` para cima e notas baixas ~`-30 pts` para baixo. Isso gera cancelamento acidental para **AMBOS** os modelos:
   - O `M0_uw` parece artificialmente bom em Cego ALL (`16,5–18,7` em `P1/P3/P4`, apesar de Oráculo `48,5–51,8`) porque a compressão do spam cancela a contração de dispersão.
   - Igualmente, o **`M2` parece artificialmente bom em Cego `850+`** (`11,8–16,1` em `P0/P1/P4/P8`) mesmo tendo **Oráculo `850+` de `26,6–37,6 pts`** (viés de `-26,5 a -37,2 pts`, e `-75,1 pts` em `P7`), porque a dispersão mais larga de 2020 cancela por sorte a subestimação superior do `M2`.
3. **Auditoria Real de Retenção do Topo no `M2_full` (Pós-Dedup + Mistura + $l_z$)**:
   - Em `P0` limpo: legítimos `40–44/44` retêm **`97,1%`** de peso efetivo (`98,9%` sobrevivem à dedup), `42–44/44` retêm **`88,8%`**, e exatos `44/44` (`n = 7`) retêm **`47,2%`** (`71,4%` sobrevivem a `max_copies = 5`).
   - Sob 15% de falsos perfeitos (`P1` / `P2`): o `M2_full` rejeita **`94,1%` / `97,4%`** dos falsos perfeitos, enquanto legítimos `40–44/44` mantêm **`78,7%` / `69,7%`**, `42–44/44` caem para **`53,1%` / `33,7%`**, e legítimos **`44/44` (`n = 4` / `3`) têm `0,0%` de sobrevivência**, soterrados no balde de `44/44` da deduplicação.

### 5.2 Bateria de Ataques Adaptativos Realistas em `2021 MT` ($N = 10.000$, Viés Harmonizado `+182 pts`)

Todos os cinco ataques adaptativos rodam no **mesmo viés severo** (`gamma = 3,5, center = 90`, viés genuíno `+181,3 a +183,0 pts`) da Parte 2 ([Experimento 10 Parte 3](../experiments/10_hardened_2021_validation/metrics.json)):

- **Auditoria de Falsos Positivos da `near_dedup` em Dados Limpos** (`max_hamming = 4, max_cluster_copies = 6`, com isenção de **piso `<= 0,15`** e **teto `>= 0,90`**):
  - `S0_SRS`: **`1 / 10.000` (`0,01%`)** (a isenção de piso evita podar alunos legítimos com `<= 6` acertos!).
  - `P0_SevBias (+183 pts)`: **`103 / 10.000` (`1,03%`)**.
  - `P7_HardCliff (>= 720)`: **`244 / 10.000` (`2,44%`)**.

| Ataque Adaptativo (`2021 MT`, $N = 10\text{k}$, `+182 pts`) | Método | Oráculo $r(b)$ | Oráculo $r(a)$ | Oráculo ALL (`850+`) | Cego ALL (`850+`) | Avaliação Honesta e Defesa Necessária |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **`A1`: 15% Trolls Variados (`35–41/44`)** | `M0_uw` / `M2` | `0,757` / `0,785` | `0,329` / `0,293` | `33,5` (`42,9`) / **`25,3`** (`44,7`) | `58,9` / `49,5` (`15,0`) | **Evasão parcial**: dribla dedup e `pi_perf`; degrada `b_r` para `0,785`. Mitigar com simulador "E se?" + limite de envios. |
| **`A2`: 10% Clones Alterados (`2–4` bits)** | `M0_uw` | `0,660` | `0,008` | `34,4` (`51,8`) | `65,3` (`15,6`) | Dedup exata remove **`0`** linhas — totalmente contornada! |
| **`A2` (mesmos dados)** | `M2` (só exata) | `0,809` | `0,022` | `24,4` (`44,5`) | `43,5` (`14,4`) | `a_r` desaba para `0,022` sem `near_dedup`. |
| **`A2` (mesmos dados + Near-Dedup)** | **`M2 + Near-Dedup`** | **`0,871`** | **`0,399`** | **`20,2`** (**`32,4`**) | **`36,0`** (`14,1`) | **Defendido**: `near_dedup` remove **`846`** clones e restaura `a_r` e Oráculo ALL/850+! |
| **`A3`: 15% Abandono Parcial (últimas 15 em branco)** | `M0_uw` / `M2` | `0,813` / `0,897` | `0,475` / `0,388` | `68,5` (`31,4`) / `80,2` (`49,2`) | `49,0` / `63,5` (`15,4`) | **Modo de falha**: zeros finais parecem erros legítimos (`M2` piora frente ao `M0_uw`). Exigir preenchimento completo na UI. |
| **`A4`: 15% Real *Amarela*→*Azul*** | `M0_uw` / `M2` | `0,963` / `0,965` | `0,562` / `0,528` | `73,3` (`5,9`) / `74,0` (`6,4`) | `33,1` / `33,9` (`40,1`) | **Modo de falha (invalida `P4` sintético)**: sobreposição real média é `12,6%` (`3/45` chaves iguais) com acerto não uniforme por item — vence `Bern(p_noise)` i.i.d. mesmo com piso `0,04`! Validar frase da capa na UI. |
| **`A5`: 2 Gabaritos Extraoficiais Errados** | `M0_uw` / `M2` | `0,668` / `0,664` | `0,438` / `0,412` | `31,9` (`37,9`) / **`25,9`** (`45,1`) | `58,2` / `38,4` (`13,4`) | **Corrupção pontual**: 2 chaves invertidas derrubam `b_r` (`0,664`), facilmente detectadas por alarme `r_pb < 0`. |

**Evasões Adaptativas Residuais Conhecidas**: Mesmo com `near_dedup_cap_responses`, um atacante determinado pode (1) alterar **5–6 bits** por clone (acima de `max_hamming = 4`), (2) clonar uma folha isenta no teto **`40/44` (`90,9%`)** trocando 1–2 zeros/uns, (3) alternar posições em branco se brancos virarem `observed_mask = False` (fragmentando os baldes de hash) ou (4) injetar $>40\%$ de spam coordenado (acima de `max_contam_rate = 0,40`). Robustez estatística eleva o custo de sabotagem casual/viral, mas **não** substitui autenticação e controle de taxa na entrada.

### 5.3 Todas as Quatro Áreas no ENEM 2021 ($N = 10.000$, Priori Exata de 2020)

| Área 2021 | Cenário | Viés Genuíno | Cego ALL (`M0_uw` / `M2`) | Cego Top-1% (`M2`) | Oráculo ALL (`M0_uw` / `M2`) | Oráculo Top-1% (`M2`) |
| :---: | :--- | ---: | :---: | ---: | :---: | ---: |
| **MT** | `S0_SRS` (Sem viés) | `0,0` | `21,4` / **`19,9`** | `10,5` | `21,8` / `24,4` | `28,6` |
| **MT** | `S1_Mod_10pct` | `+75,2` | `34,6` / `37,3` | `20,1` | `21,5` / **`18,6`** | `18,6` |
| **MT** | `S2_Sev_15pct` | `+183,0` | `18,6`* / `41,7` | `16,4`* | `47,8` / **`22,0`** | `23,1` |
| **CN** | `S0_SRS` (Sem viés) | `-0,5` | `12,2` / `13,0` | `39,7` | `9,1` / `10,1` | `6,3` |
| **CN** | `S1_Mod_10pct` | `+54,9` | `15,2` / `15,1` | `37,9` | `11,6` / `13,6` | **`5,9`** |
| **CN** | `S2_Sev_15pct` | `+135,2` | `40,5` / **`17,9`** | `49,3` (ano `+37,8`pt) | `40,9` / **`18,9`** | **`15,3`** |
| **CH** | `S0_SRS` (Sem viés) | `+1,1` | **`15,3`** / `23,3` | `33,3` | **`7,5`** / `10,5` | `15,1` |
| **CH** | `S1_Mod_10pct` | `+64,9` | **`15,9`** / `26,2` | `29,3` | `11,6` / `12,0` | **`9,9`** |
| **CH** | `S2_Sev_15pct` | `+134,4` | `47,1` / **`16,7`** | `7,0`* | `30,3` / **`9,8`** | **`14,3`** |
| **LC** | `S0_SRS` (Sem viés) | `-0,7` | `15,8` / `15,5` | `21,2` | `7,3` / `7,9` | `10,4` |
| **LC** | `S1_Mod_10pct` | `+50,0` | **`9,4`** / `15,5` | `16,7` | `18,1` / **`9,9`** | `14,8` |
| **LC** | `S2_Sev_15pct` | `+107,7` | `40,7` / **`16,5`** | `18,6` | `15,2` / **`14,1`** | **`14,2`** |

![Todas as 4 Áreas no ENEM 2021](../experiments/10_hardened_2021_validation/fig3_2021_all_4_areas.png)

**Compromisso Honesto em Dados Limpos / Moderados**: Sob viés severo + 15% veneno (`S2`), o `M2` supera amplamente o `M0_uw` em todas as áreas (Oráculo ALL: `MT 22,0 vs 47,8`, `CN 18,9 vs 40,9`, `CH 9,8 vs 30,3`; Cego ALL em `CN/CH/LC`: `16,5–17,9` vs `40,5–47,1`). **Contudo**, em `S0_SRS` limpo, o `M2` fica ligeiramente pior que o `M0_uw` em Oráculo ALL nas 4 áreas (`+0,6 a +3,0 pts`) — e em **`CH S0/S1`**, o `M2` adiciona **`+8,0 a +10,3 pts` de erro Cego ALL** (`23,3/26,2` vs `15,3/15,9`) porque descartar ~2–3% de respondentes legítimos via Drasgow $l_z < -2{,}2$ / metades $< -2{,}5$ reduz levemente a variância legítima quando não há envenenamento.

### 5.4 Teste de Estresse `LC` com Desbalanceamento `90/10` Inglês/Espanhol ($N = 2.000$)

Sob autosseleção severa em que **90% dos legítimos fizeram Inglês (`1.530`) e apenas 10% fizeram Espanhol (`170`)** mais `300` envios envenenados ($N = 2.000$ no total), o modelo conjunto `M2` de 50 itens conecta ambas as línguas pelos 40 itens comuns:
- **5 itens de Inglês (`b_MAE`)**: `0,118` (Cego) / `0,300` (Oráculo) → **MAE Nota Inglês: `13,4 pts` (Cego) / `15,7 pts` (Oráculo)**.
- **5 itens de Espanhol (`b_MAE`)**: `0,163` (Cego) / `0,117` (Oráculo) → **MAE Nota Espanhol: `13,1 pts` (Cego) / `13,6 pts` (Oráculo)**.

### 5.5 Banco de Referência com Janela Deslizante de 3 Anos (Defasagem 1 e Defasagem Realista de 2+ Anos)

Como o INEP libera os microdados com 12 a 24 meses de atraso (logo $t-1$ frequentemente não está disponível na noite da prova) e um ano isolado pode ser atípico (`2020 CN` foi excepcionalmente fácil; `2020 LC` excepcionalmente difícil), o [Experimento 11](../experiments/11_sliding_window_prior/results.md) substitui a âncora de ano único por uma **janela deslizante de 3 anos** com pesos iguais. Para edições pré-2020 sem `NU_PARAM_A/B/C` oficiais (`2014`, `2015`, `2017`), recuperamos pesos sem distorção diretamente na escala do INEP via **inversão diferenciável híbrida do EAP + NLL marginal** (`recover_params_from_official_scores`, Apêndice A.11) — validada em `2020` com `a_r = 0,974–1,000`, `b_r = 0,949–0,997`, `c_mae = 0,017–0,024` e erro de dispersão entre `-0,95%` e `+5,88%` (eliminando a inflação de `+23%–38%` da MML isolada).

#### Ano-Alvo 1: ENEM 2021 (`S2` Viés Severo + 15% Veneno, $N = 10.000$)

| Área 2021 | `1 Ano: 2020` (Def. 1) ALL / Top-1% | **`Janela 3 Anos` (`15,17,20`; Def. 1)** ALL / Top-1% | `1 Ano: 2017` (Def. 2+) ALL / Top-1% | **`Janela 3 Anos` (`14,15,17`; Def. 2+)** ALL / Top-1% | `Oráculo` *(Só Diagnóstico)* ALL / Top-1% |
| :---: | :---: | :---: | :---: | :---: | :---: |
| **MT** | **`42,7`** / **`19,1`** | `48,8` / `53,4` | **`35,9`** / `58,3` | `55,2` / `63,9` | `21,7` / `20,2` |
| **CN** | `17,8` / `49,5` | `18,6` / **`23,6`** | `26,6` / **`8,2`** | **`20,1`** / **`15,0`** | `18,7` / `15,5` |
| **CH** | `16,1` / `6,5` | **`13,0`** / **`5,6`** | `24,9` / `17,4` | **`18,6`** / **`9,4`** | `10,0` / `15,5` |
| **LC** | `16,6` / `18,8` | **`9,2`** / **`10,6`** | `14,8` / `51,5` | **`13,4`** / **`21,0`** | `14,1` / `14,0` |

#### Ano-Alvo 2: ENEM 2020 (`S2` Viés Severo + 15% Veneno, $N = 10.000$ — Vitória em 4/4 Áreas)

| Área 2020 | `1 Ano: 2017` ALL / Top-1% | **`Janela 3 Anos` (`2014, 2015, 2017`)** ALL / Top-1% | `Oráculo` *(Só Diagnóstico)* ALL / Top-1% |
| :---: | :---: | :---: | :---: |
| **MT** | `21,0` / `34,2` | **`20,3`** / **`34,1`** | `18,5` / `18,2` |
| **CN** | `32,7` / `39,0` | **`24,0`** / **`23,9`** | `15,4` / `15,1` |
| **CH** | `22,3` / `22,1` | **`16,0`** / **`11,0`** | `17,0` / `6,9` |
| **LC** | `24,8` / `60,1` | **`19,0`** / **`37,3`** | `26,6` / `8,3` |

![Ano Único vs Janela Deslizante de 3 Anos no ENEM 2021 e 2020](../experiments/11_sliding_window_prior/fig1_sliding_window_2021_and_2020.png)

**Conclusões Práticas**:
- **Ganho expressivo em áreas estacionárias e sob Defasagem 2+ realista**: Em `2020`, a janela de 3 anos vence o ano único em **todas as 4 áreas** (MAE ALL médio cai de `25,2 → 19,8 pts`; Top-1% de `38,9 → 26,6 pts`). Em `2021`, ela neutraliza os outliers de `2020` — derrubando `CN` Top-1% de **`49,5 → 23,6` (Def. 1) / `15,0` (Def. 2+, zero dados de 2020!)**, `LC` ALL de **`16,6 → 9,2`** e cortando o erro Cego de `CH` em `S0/S1` em **`-9 a -11 pts`** (`23,3 → 14,6`, `25,8 → 14,9`).
- **Ressalva de tendência secular em `MT`**: A trajetória de 5 edições mostra que o INEP foi tornando `MT` progressivamente mais fácil e estreita (`Q50`: `2015 +2,29 → 2017 +2,24 → 2020 +1,87 → 2021 +1,78`; dispersão `2,55 → 1,17`). Puxar provas de 4–7 anos atrás (`2014–2015`) para `2021` prejudica `MT` (`42,7 → 48,8 / 55,2`). Em produção com edições consecutivas recentes (`t-2, t-3, t-4`), uma **janela consecutiva recente de 3 anos** (ou ponderada por recência) suaviza anos atípicos sem importar regimes antigos.

---

## 6. Escala Amostral e Auditoria Honesta de Cobertura de IC 95%

Reportar **bandas de repetibilidade amostral** ($\hat{\theta} \pm t \cdot \text{DP}_{\text{amostral}}$) como se fossem **intervalos de confiança de 95% válidos** para os parâmetros oficiais é estatisticamente inválido sempre que existe viés sistemático. No [Experimento 10 Parte 4](../experiments/10_hardened_2021_validation/metrics.json), executamos **$M = 20$ sorteios determinísticos com reposição** ($t_{19, 0{,}975} = 2{,}093$, eliminando sobreposição de amostra finita) em $N \in \{1\text{k}, 2\text{k}, 5\text{k}, 10\text{k}\}$ em `2021 MT` e auditamos a **cobertura real de 95%** sobre `NU_PARAM_B` e `NU_NOTA` (com EP de Fisher escalado pelo Jacobiano local exato por item $\phi'(b_j)$):

| Cenário (`2021 MT`, $M=20$) | $N$ | Cego ALL (Oráculo) | Cego `b` Semi-Larg. 95% | Cob. Cega `b` (Amostr. / `+Deriva`) | Cego Nota Semi-Larg. 95% | Cob. Cega Nota (Amostr. / `+Deriva`) | Cob. Orác. Nota (Amostr.) | DP Emp. / EP Fisher |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | ---: |
| `S1_Mod_10pct` (`+75`pt, 10%) | `1k` | `33,7` (`17,6`) | `±0,297` | `62,4%` / `87,4%` | `±23,2 pt` | `30,3%` / `85,0%` | `67,5%` | `1,10x` |
| `S1_Mod_10pct` | `2k` | `33,3` (`18,2`) | `±0,214` | `52,6%` / `89,1%` | `±17,8 pt` | `23,4%` / `83,2%` | `53,3%` | `1,13x` |
| `S1_Mod_10pct` | `5k` | `32,8` (`18,6`) | `±0,129` | `34,9%` / `87,3%` | `±13,0 pt` | `16,4%` / `82,6%` | `39,1%` | `1,09x` |
| `S1_Mod_10pct` | `10k` | `33,5` (`19,0`) | `±0,109` | `25,0%` / `85,8%` | `±10,7 pt` | `13,8%` / `80,8%` | `32,9%` | `1,27x` |
| `S2_Sev_15pct` (`+183`pt, 15%) | `1k` | `31,0` (`16,8`) | `±0,211` | `49,9%` / `84,7%` | `±23,0 pt` | `36,2%` / `87,3%` | `61,6%` | `0,93x` |
| `S2_Sev_15pct` | `2k` | `28,2` (`18,0`) | `±0,160` | `40,7%` / `84,9%` | `±19,7 pt` | `35,8%` / `89,2%` | `51,7%` | `0,95x` |
| `S2_Sev_15pct` | `5k` | `31,3` (`19,6`) | `±0,157` | `37,7%` / `82,4%` | `±16,4 pt` | `25,5%` / `84,5%` | `46,5%` | `1,28x` |
| `S2_Sev_15pct` | `10k` | `37,4` (`21,5`) | `±0,139` | `30,6%` / `78,5%` | `±14,9 pt` | `18,2%` / `75,2%` | `42,5%` | `1,46x` |
| `S3_Sev_Clean` (`+183`pt, 0%) | `1k` | `26,7` (`18,4`) | `±0,208` | `50,7%` / `84,7%` | `±20,2 pt` | `40,9%` / `91,3%` | `54,6%` | `0,97x` |
| `S3_Sev_Clean` | `2k` | `28,8` (`18,2`) | `±0,170` | `43,2%` / `84,2%` | `±16,7 pt` | `28,9%` / `87,7%` | `47,5%` | `1,05x` |
| `S3_Sev_Clean` | `5k` | `34,1` (`19,6`) | `±0,132` | `32,0%` / `82,8%` | `±17,2 pt` | `22,7%` / `80,3%` | `47,5%` | `1,09x` |
| `S3_Sev_Clean` | `10k` | `42,0` (`24,5`) | `±0,186` | `35,2%` / `75,9%` | `±16,7 pt` | `16,8%` / `68,9%` | `40,1%` | `2,06x` |

![Escala Amostral e Cobertura Real 95% no ENEM 2021 MT](../experiments/10_hardened_2021_validation/fig2_2021_mt_small_n_coverage.png)

**Quatro Lições Práticas para Implantação**:
1. **Por que o Erro *Piora* de $N = 2\text{k} \to 10\text{k}$ Sob Viés Severo**: Em `S2` e `S3`, o MAE ALL Oráculo cresce monotonicamente de $N = 2\text{k} \to 10\text{k}$ (**`18,0 → 21,5`** em `S2`, **`18,2 → 24,5`** em `S3`), e o Cego ALL sobe de **`28,2 → 37,4`** (`S2`) e **`28,8 → 42,0`** (`S3`). À medida que $N$ cresce, a verossimilhança mal especificada ($\theta \sim \mathcal{N}(0, 1)$ sobre amostra truncada à esquerda) sobrepuja as prioris MAP de força fixa, amplificando o viés sistemático. Na prática, **`N = 2.000–5.000`** é o ponto ótimo empírico.
2. **Precisão Pós-Desempeno (Itens Difíceis vs. Fáceis) e Razão DP / Fisher**: Embora a informação de Fisher bruta seja maior em itens difíceis sob viés severo, `piecewise_unwarp_params` multiplica itens fáceis por $\sigma_{\text{lo}} < \sigma_{\text{hi}}$, comprimindo o DP pós-desempeno dos itens fáceis — de modo que, na maioria das células da Parte 4, os ICs pós-desempeno dos itens difíceis permanecem mais largos que os dos fáceis. Com o Jacobiano local exato $\phi'(b_j)$, o DP empírico é **`1,05x–2,06x` maior** que o EP de Fisher de dados completos para $N \ge 2\text{k}$ (com `0,93x–0,97x` em `1k–2k` por covariância negativa da ancoragem quantílica), consistente com a perda de informação ausente de Louis.
3. **Nunca Exiba ICs Puramente Amostrais aos Estudantes**: Uma banda puramente amostral (`±15–20 pts`) cobre a nota oficial em apenas `13,8%–40,9%` dos casos fora da amostra. Intervalos honestos precisam somar deriva anual e viés de modelo (cerca de **`±50–55 pts`** em `MT` com âncora de ano único, estreitando conforme mais anos oficiais pós-2020 são combinados).
4. **Controles de Produto e Interface (UI) São Obrigatórios Junto ao `M2`**:
   - **Oferecer um simulador "E se?"** para evitar envios duplicados alterados (`A1`, `P5`).
   - **Validar a cor do caderno pela frase da capa do INEP** para eliminar erros de caderno na origem (`A4`).
   - **Distinguir questão em branco de erro** e barrar formulários incompletos na calibração (`A3`).
   - **Rodar alarme automático `r_pb < 0`** antes da calibração para detectar erros no gabarito extraoficial (`A5`).

---

## Apêndice Técnico: Métodos Matemáticos e Computacionais Utilizados

### A.1 CCI 3PL Exata em Espaço Logarítmico (`log_icc_3pl`)

Avaliar $P = c + (1 - c)\sigma(z)$ e depois recortar `np.clip(P, 1e-12, 1 - 1e-12)` corrompe $\log(1 - P)$ e os gradientes analíticos sempre que $z = D a (\theta - b) > 27{,}6$. Por isso, `src/enemona/irt.py` calcula log-probabilidades exatas via `scipy.special.log_expit`:

$$\log P(\theta) = \operatorname{logaddexp}\!\big(\log c,\; \log(1 - c) + \operatorname{log\_expit}(z)\big), \qquad \log Q(\theta) = \log(1 - c) + \operatorname{log\_expit}(-z)$$

Cancelando analiticamente o denominador $Q = (1-c)\sigma(-z)$, as derivadas exatas são:

$$\frac{\partial \ell}{\partial z} = r \exp\!\big(\log(1 - c) + \operatorname{log\_expit}(z) + \operatorname{log\_expit}(-z) - \log P\big) - (n - r)\sigma(z)$$

$$\frac{\partial \ell}{\partial c} = r \exp\!\big(\operatorname{log\_expit}(-z) - \log P\big) - \frac{n - r}{1 - c}$$

Verificadas contra diferenças finitas (`scipy.optimize.check_grad`) com erro relativo $< 10^{-5}$ mesmo em $|z| = 65$.

### A.2 MML-EM Bock–Aitkin Vetorizado (`fit_3pl_mml`)

A Máxima Verossimilhança Marginal (Bock & Aitkin, 1981) integra a proficiência latente $\theta_i$ sobre uma grade discreta fixa $\{\theta_q, w_q\}_{q=1}^{Q}$: em nossa configuração ENEM, $Q = 40$ **nós igualmente espaçados com extremos inclusos** (`np.linspace(-4.0, 4.0, 40)`, passo $8/39$) e pesos normalizados de $\mathcal{N}(0, 1)$ (idêntica à grade de pontuação do INEP, e não quadratura de Gauss–Hermite ou ponto médio). A calibração interna usa $D = 1{,}7$ (`a_norm`), convertida para a métrica logística do INEP ($D = 1{,}0$) via $a_{\log} = 1{,}7\, a_{\text{norm}}$ antes do alinhamento e da pontuação:
- **Passo E**: Calcula pesos posteriores $W_{iq} = P(\theta_q \mid \mathbf{u}_i)$ via duas multiplicações matriciais BLAS `dgemm` (`U_pos @ logP + U_neg @ logQ`), obtendo contagens esperadas $r_{jq} = \sum_i u_{ij} m_{ij} W_{iq}$ e $n_{jq} = \sum_i m_{ij} W_{iq}$ (mascarando células não observadas com `np.where(obs_mask, ...)` para evitar propagação de `NaN`).
- **Passo M**: Maximiza a log-posteriori esperada de dados completos de cada item independentemente via `L-BFGS-B` (`bounds_a = (0.05, 5.0)`, `bounds_c = (0.001, 0.50)`, e `bounds_b = (-6.0, 6.0)` em `fit_3pl_mml` vs. `bounds_b = (-7.5, 6.0)` em `fit_3pl_mml_robust` para acomodar itens fáceis sob truncamento à esquerda).

### A.3 Pontuação EAP e Escala Fixa ENEM 2009

Com os parâmetros na métrica logística do INEP ($D = 1{,}0$), a estimativa EAP e o desvio-padrão posterior de cada estudante são:

$$\hat{\theta}_i = \sum_{q=1}^{40} \theta_q W_{iq}, \qquad \text{EP}(\hat{\theta}_i) = \sqrt{\sum_{q=1}^{40} \theta_q^2 W_{iq} - \hat{\theta}_i^2}$$

mapeados linearmente pelas constantes fixas de 2009 (`MT: 129.646*θ + 500.020`, `CN: 113.102*θ + 501.144`, `CH: 112.310*θ + 501.489`, `LC: 108.086*θ + 499.978`).

### A.4 Prioris MAP Empirical-Bayes (`PriorConfig`)

Para evitar colapso nas fronteiras sob viés severo, o `M2` impõe prioris informativas em $(a_j, b_j, c_j)$ na métrica interna $D = 1{,}7$:
- $\log a_j \sim \mathcal{N}(0, 0{,}45^2)$ — em coordenadas brutas de $a_j$, a densidade inclui o Jacobiano $-\log a_j$: $\log p(a_j) = -\frac{(\log a_j - m)^2}{2 s^2} - \log a_j + \text{const}$.
- $b_j \sim \mathcal{N}(0, 2{,}5^2)$.
- $c_j \sim \text{Beta}(40 \bar{c}_{\text{ant}}, 40 (1 - \bar{c}_{\text{ant}}))$, onde $\bar{c}_{\text{ant}}$ é a média oficial exata de chute em 2020 (`0,1597` MT, `0,1697` CN, `0,1930` CH, `0,1657` LC).

### A.5 Erros-Padrão MAP/Fisher de Dados Completos em Coordenadas $(\log a, b, c)$

Em coordenadas brutas de $a$, a segunda derivada negativa da log-priori LogNormal torna-se negativa para $a > \exp(m + 1 - s^2)$ ($a > 2{,}12$ nos padrões), podendo gerar Hessiana $3 \times 3$ indefinida. `compute_item_fisher_se` avalia, portanto, a matriz de informação de Fisher em **$(\alpha = \log a, b, c)$** — onde a curvatura da priori $1/s^2 > 0$ é estritamente positiva para todo $a > 0$ — usando derivadas escaladas exatas em espaço logarítmico $g_\phi = (\partial P / \partial \phi) / \sqrt{PQ}$ e recuperando $\text{EP}(a) = a \cdot \text{EP}(\log a)$ pelo método delta. (Nota: o Passo M maximiza a posteriori MAP em coordenadas brutas de $a$ enquanto a curvatura de Laplace usa a precisão gaussiana em $\log a$; essa pequena aproximação desaparece em $N$ moderado/grande.) Por usar contagens esperadas $n_{jq}$, trata-se de um **limite inferior de Cramér–Rao de dados completos** que omite a perda de informação ausente de Louis e a variância de alinhamento.

### A.6 EM de Mistura de Contaminação de 3 Componentes (`fit_3pl_mml_robust`)

Cada envio $\mathbf{u}_i$ com $J_i$ itens observados e $k_i$ acertos é modelado como uma mistura de 3 componentes:

$$P(\mathbf{u}_i) = \pi_0 P_{\text{3PL}}(\mathbf{u}_i) + \pi_{\text{noise}} p_{\text{noise}}^{k_i}(1 - p_{\text{noise}})^{J_i - k_i} + \pi_{\text{perf}} p_{\text{perf}}^{k_i}(1 - p_{\text{perf}})^{J_i - k_i}$$

com $p_{\text{perf}} = 0{,}975$ fixo e $p_{\text{noise}} \in [0{,}04,\; 0{,}42]$ aprendido. No Passo E, a probabilidade posterior de genuinidade $\gamma_{i0} = P(\text{genuíno} \mid \mathbf{u}_i)$ pondera as estatísticas suficientes ($W_{iq}^{\text{rob}} = \gamma_{i0} W_{iq}$). Os pesos da mistura usam uma atualização assimétrica $\text{Dirichlet}(3{,}0,\; 1{,}5,\; 1{,}5)$ com soma igual a $1$:

$$\pi_{\text{noise}} = \frac{\sum_i \gamma_{i,\text{noise}} + 0{,}5}{N + 3{,}0}, \qquad \pi_{\text{perf}} = \frac{\sum_i \gamma_{i,\text{perf}} + 0{,}5}{N + 3{,}0}, \qquad \pi_0 = 1 - \pi_{\text{noise}} - \pi_{\text{perf}} = \frac{\sum_i \gamma_{i0} + 2{,}0}{N + 3{,}0}$$

com contaminação total limitada a $\pi_{\text{noise}} + \pi_{\text{perf}} \le 0{,}40$.

### A.7 Índice de Ajuste Pessoal ($l_z$) e Verificação por Metades Observadas

Utilizamos o índice clássico de **Drasgow, Levine & Williams (1985)** baseado na log-verossimilhança padronizada:

$$l_z(\mathbf{u}_i; \hat{\theta}_i) = \frac{\ell_i - \mathbb{E}[\ell_i \mid \hat{\theta}_i]}{\sqrt{\operatorname{Var}(\ell_i \mid \hat{\theta}_i)}}$$

onde $\mathbb{E}[\ell_i] = \sum_j [P_j \log P_j + Q_j \log Q_j]$ e $\operatorname{Var}(\ell_i) = \sum_j P_j Q_j [\log(P_j / Q_j)]^2$ somados sobre os itens observados (trata-se do $l_z$ clássico de Drasgow, distinto do $l_z^*$ de Snijders 2001, que aplica correção adicional de variância para $\hat{\theta}_i$ estimado). `compute_split_half_lz` divide cada estudante no **ponto médio dos seus próprios itens observados** (garantindo metades balanceadas `22/23` em `LC` EN/ES), sinalizando respondentes com $l_{z,\text{full}} < -2{,}2$ ou qualquer metade $< -2{,}5$ antes de um único reajuste.

### A.8 Corte de Duplicatas Exatas e por Bola de Hamming (Princípio da Casa dos Pombos)

- **Corte exato (`dedup_cap_responses`)**: Faz hash tanto dos bits mascarados de resposta quanto dos bits de `observed_mask` (`np.packbits`), limitando pares idênticos `(resposta, máscara)` a $\le 5$ cópias sem colidir trilhas EN/ES em `LC`.
- **Corte de quase-duplicatas (`near_dedup_cap_responses`)**: Particiona os $J$ itens em $B = d + 1$ blocos intercalados (`col % B`, recorrendo a agrupamento apenas por máscara quando $d \ge J$) e remove imediatamente padrões consumidos dos baldes invertidos. Pelo princípio da casa dos pombos, quaisquer duas linhas com distância de Hamming $\le d$ (e mesma `observed_mask`) coincidem identicamente em pelo menos um bloco. Bolas densas de Hamming $\le 4$ acima de `max_cluster_copies = 6` são limitadas, enquanto linhas próximas do piso (`prop <= 0,15`) e do teto (`prop >= 0,90`) são isentas (`0,01%` de FP em SRS limpo; `1,03%` em viés severo limpo).

### A.9 Desempeno Suave $C^\infty$ por Partes (`piecewise_unwarp_params`)

Dadas as dificuldades brutas $b_{\text{est}}$ com quantis empíricos $(q_{08}, q_{40}, q_{50}, q_{85})$ e quantis oficiais de referência do ano anterior $(r_{08}, r_{40}, r_{50}, r_{85})$:
1. Inclinação superior: $\sigma_{\text{hi}} = \max\!\big((r_{85} - r_{40}) / (q_{85} - q_{40}),\; 0{,}10\big)$, com pivô da assíntota superior $r_{\text{piv}} = r_{50} - \sigma_{\text{hi}}(q_{50} - q_{40})$.
2. Inclinação inferior: $\sigma_{\text{lo}} = \operatorname{clip}\!\big((r_{\text{piv}} - r_{08}) / (q_{40} - q_{08}),\; \max(0{,}10, 0{,}15\sigma_{\text{hi}}),\; 1{,}5\sigma_{\text{hi}}\big)$.
3. Largura de transição $w = \max(0{,}20 (q_{85} - q_{40}), 0{,}15)$, $z(b) = (q_{40} - b) / w$, e recentralização exata da mediana $\mu_{\text{hi}} = r_{50} - \sigma_{\text{hi}} q_{50} - (\sigma_{\text{hi}} - \sigma_{\text{lo}}) w \operatorname{softplus}\!\big((q_{40} - q_{50}) / w\big)$ para que $\phi(q_{50}) = r_{50}$ identicamente:

$$\phi(b) = (\sigma_{\text{hi}} b + \mu_{\text{hi}}) + (\sigma_{\text{hi}} - \sigma_{\text{lo}}) w \log(1 + e^{z(b)}), \qquad \phi'(b) = \sigma_{\text{hi}} - (\sigma_{\text{hi}} - \sigma_{\text{lo}})\sigma(z(b)) \ge 0{,}10$$

Como $\phi'(b) \ge 0{,}10 > 0$ em toda parte, $\phi$ é estritamente monótona e $C^\infty$, e as discriminações transformam-se pelo Jacobiano local exato $a_j^* = a_{j,\log} / \phi'(b_j)$.

### A.10 Intervalos Empíricos de Reamostragem e Decomposição do Erro

Para $M = 20$ sorteios determinísticos **com reposição** de tamanho $N$, a semi-largura de repetibilidade amostral usa o quantil Student-$t$ $t_{19, 0{,}975} = 2{,}093$. Para qualquer **ano-alvo único** (como o ENEM 2021), o erro quadrático médio total decompõe-se como:

$$\text{EQM}_{\text{total}}(N) = \text{Var}_{\text{amostral}}(N) + \big(\text{Viés}_{\text{modelo}}(N) + \text{Deriva}_{\text{ano}}\big)^2 = \text{Var}_{\text{amostral}}(N) + \text{Viés}_{\text{modelo}}(N)^2 + \text{Deriva}_{\text{ano}}^2 + 2\,\text{Viés}_{\text{modelo}}(N)\,\text{Deriva}_{\text{ano}}$$

Três propriedades importantes observadas empiricamente na Seção 6:
1. O termo cruzado $2\,\text{Viés}_{\text{modelo}}\,\text{Deriva}_{\text{ano}}$ só se anula em esperança ao longo de muitos anos independentes de média zero; em um ano isolado (`2021 MT`), um termo cruzado negativo gera o cancelamento acidental observado no `M0` Cego ALL e no `M2` Cego `850+`.
2. Sob truncamento severo à esquerda, $\text{Viés}_{\text{modelo}}(N)$ **não é constante** — cresce com $N$ à medida que a verossimilhança mal especificada sobrepuja a priori MAP fixa — e a ancoragem quantílica impede que $\text{Var}_{\text{amostral}}(N)$ decaia estritamente como $1/N$.
3. O intervalo ilustrativo `+Deriva` $1{,}96\sqrt{\text{DP}_{\text{amostral}}^2 + \sigma_{\text{drift}}^2}$ na Seção 6 (usando um orçamento ilustrativo de ano único $\sigma_{\text{drift}} = 25\text{ pts} / 0{,}20\text{ logits}$ e multiplicador normal $1{,}96$) omite $\text{Viés}_{\text{modelo}}^2$ e é auditado em um único ano fora da amostra (`2021`); bancos oficiais multianuais pós-2020 (`2020–2025+`) permitirão calibrar empiricamente $\sigma_{\text{drift}}$ entre edições.

### A.11 Inversão Híbrida do EAP para Recuperação de Parâmetros Pré-2020 (`recover_params_from_official_scores`)

Para edições históricas anteriores a 2020 (nas quais há notas oficiais `NU_NOTA`, mas o INEP não publicou `NU_PARAM_A/B/C`), `recover_params_from_official_scores` inverte exatamente o motor EAP de 40 nós do INEP minimizando:

$$\mathcal{L}(\log \mathbf{a}, \mathbf{b}, \operatorname{logit} \mathbf{c}) = \frac{10^4}{2N} \sum_{i=1}^{N} \big(\hat{\theta}_{\text{EAP}}(\mathbf{u}_i) - \theta_i^*\big)^2 - \frac{\lambda}{N} \sum_{i=1}^{N} \log P(\mathbf{u}_i), \qquad \theta_i^* = \frac{y_i - \beta_{2009}}{\alpha_{2009}}$$

com $\lambda = 0{,}05$ via retropropagação analítica BLAS pelo softmax posterior ($\partial \hat{\theta}_i / \partial \log L_{iq} = W_{iq}(\theta_q - \hat{\theta}_i)$). O EQM do EAP fixa com altíssima precisão as discriminações $a_j$ (`a_r = 0,974–1,000`) e a escala global (`RMSE = 0,03–0,37 pt`), enquanto o termo leve de NLL marginal resolve a troca entre $(b_j, c_j)$ na assíntota inferior (`b_r = 0,949–0,997`, erro de dispersão de `-0,95%` a `+5,88%` em 2020 nas 4 áreas).
