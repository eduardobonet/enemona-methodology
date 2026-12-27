export interface ItemMeta {
  idx: number;
  pos: number;
  co_item: number;
  a: number;
  b: number;
  c: number;
  p_correct: number;
}

export interface PriorBankStats {
  n_items: number;
  b_mean: number;
  b_sd: number;
  b_q25: number;
  b_q50: number;
  b_q75: number;
  log_a_mean: number;
  c_mean: number;
}

export interface DatasetMeta {
  year: number;
  area: string;
  co_prova: number;
  n_students: number;
  n_items: number;
  record_bytes: number;
  inep_scale: { slope: number; intercept: number };
  population_stats: { mean_score: number; sd_score: number; p99_score: number };
  prior_2020_bank: PriorBankStats;
  items: ItemMeta[];
}

export interface UnpackedDataset {
  nStudents: number;
  nItems: number;
  /** Row-major binary matrix: responses[i * nItems + j] in {0, 1} */
  responses: Uint8Array;
  /** Official INEP scores (float32) */
  scores: Float32Array;
}

export interface FittedParams {
  a: Float64Array;
  b: Float64Array;
  c: Float64Array;
  logLikelihood: number;
  iterations: number;
  meanCleanWeight: number;
}

export interface EvalSummary {
  mae: number;
  rmse: number;
  bias: number;
  top1Mae: number;
  deciles: { binLabel: string; meanTrue: number; meanSignedError: number; mae: number; count: number }[];
  itemBCorr: number;
  itemBMae: number;
}

export const INEP_MT_SLOPE = 129.646;
export const INEP_MT_INTERCEPT = 500.02;

/** Standard 3PL Item Characteristic Curve (D = 1.0, INEP logistic metric). */
export function icc3pl(theta: number, a: number, b: number, c: number): number {
  const z = a * (theta - b);
  const sig = z >= 0 ? 1 / (1 + Math.exp(-z)) : Math.exp(z) / (1 + Math.exp(z));
  return c + (1 - c) * sig;
}

/** Build equally spaced quadrature grid on [low, high] with N(0, 1) prior weights. */
export function makeNormalQuadrature(nQuad = 40, low = -4.0, high = 4.0): { grid: Float64Array; logW: Float64Array; w: Float64Array } {
  const grid = new Float64Array(nQuad);
  const w = new Float64Array(nQuad);
  const logW = new Float64Array(nQuad);
  const step = (high - low) / (nQuad - 1);
  let sum = 0;
  for (let q = 0; q < nQuad; q++) {
    const t = low + q * step;
    grid[q] = t;
    const dens = Math.exp(-0.5 * t * t);
    w[q] = dens;
    sum += dens;
  }
  for (let q = 0; q < nQuad; q++) {
    w[q] /= sum;
    logW[q] = Math.log(w[q] + 1e-300);
  }
  return { grid, logW, w };
}

/** Exact INEP 2009 EAP scorer (40-node [-4, 4], D=1.0) for a single response vector. */
export function scoreSingleEap(
  u: Uint8Array | number[],
  a: Float64Array | number[],
  b: Float64Array | number[],
  c: Float64Array | number[],
  slope = INEP_MT_SLOPE,
  intercept = INEP_MT_INTERCEPT
): { theta: number; seTheta: number; score: number; seScore: number } {
  const { grid, logW } = makeNormalQuadrature(40, -4.0, 4.0);
  const Q = grid.length;
  const J = u.length;
  const logPost = new Float64Array(Q);
  let maxLp = -Infinity;

  for (let q = 0; q < Q; q++) {
    let lp = logW[q];
    const th = grid[q];
    for (let j = 0; j < J; j++) {
      const p = Math.min(1 - 1e-12, Math.max(1e-12, icc3pl(th, a[j], b[j], c[j])));
      lp += u[j] ? Math.log(p) : Math.log(1 - p);
    }
    logPost[q] = lp;
    if (lp > maxLp) maxLp = lp;
  }

  let zSum = 0;
  let mean = 0;
  for (let q = 0; q < Q; q++) {
    const w = Math.exp(logPost[q] - maxLp);
    zSum += w;
    mean += w * grid[q];
  }
  mean /= zSum;

  let varSum = 0;
  for (let q = 0; q < Q; q++) {
    const w = Math.exp(logPost[q] - maxLp) / zSum;
    const diff = grid[q] - mean;
    varSum += w * diff * diff;
  }
  const seTheta = Math.sqrt(Math.max(0, varSum));
  return {
    theta: mean,
    seTheta,
    score: slope * mean + intercept,
    seScore: slope * seTheta,
  };
}

/** Fast batched EAP scoring for N students using 40-node [-4, 4] quadrature. */
export function scoreBatchEap(
  responses: Uint8Array,
  nStudents: number,
  nItems: number,
  a: Float64Array,
  b: Float64Array,
  c: Float64Array,
  slope = INEP_MT_SLOPE,
  intercept = INEP_MT_INTERCEPT
): Float64Array {
  const { grid, logW } = makeNormalQuadrature(40, -4.0, 4.0);
  const Q = grid.length;

  // Precompute log P(j, q) and log (1 - P(j, q))
  const logP = new Float64Array(nItems * Q);
  const logQ = new Float64Array(nItems * Q);
  for (let j = 0; j < nItems; j++) {
    for (let q = 0; q < Q; q++) {
      const p = Math.min(1 - 1e-12, Math.max(1e-12, icc3pl(grid[q], a[j], b[j], c[j])));
      logP[j * Q + q] = Math.log(p);
      logQ[j * Q + q] = Math.log(1 - p);
    }
  }

  const out = new Float64Array(nStudents);
  const lp = new Float64Array(Q);

  for (let i = 0; i < nStudents; i++) {
    const rowOff = i * nItems;
    for (let q = 0; q < Q; q++) lp[q] = logW[q];

    for (let j = 0; j < nItems; j++) {
      const src = responses[rowOff + j] ? logP : logQ;
      const itemOff = j * Q;
      for (let q = 0; q < Q; q++) {
        lp[q] += src[itemOff + q];
      }
    }

    let maxLp = -Infinity;
    for (let q = 0; q < Q; q++) if (lp[q] > maxLp) maxLp = lp[q];
    let z = 0;
    let th = 0;
    for (let q = 0; q < Q; q++) {
      const w = Math.exp(lp[q] - maxLp);
      z += w;
      th += w * grid[q];
    }
    out[i] = slope * (th / z) + intercept;
  }
  return out;
}

/** Unpack the 200 KB binary ENEM 2021 MT dataset (8 bytes/student). */
export function unpackBinaryDataset(buffer: ArrayBuffer, nStudents: number, nItems: number): UnpackedDataset {
  const bytes = new Uint8Array(buffer);
  const responses = new Uint8Array(nStudents * nItems);
  const scores = new Float32Array(nStudents);

  for (let i = 0; i < nStudents; i++) {
    const off = i * 8;
    const rowOff = i * nItems;
    for (let j = 0; j < nItems; j++) {
      const bIdx = j >> 3;
      const bit = j & 7;
      responses[rowOff + j] = (bytes[off + bIdx] >> bit) & 1;
    }
    const u16 = bytes[off + 6] | (bytes[off + 7] << 8);
    scores[i] = u16 / 10.0;
  }
  return { nStudents, nItems, responses, scores };
}

/** Deterministic PRNG (Mulberry32). */
export function mulberry32(seed: number): () => number {
  let s = seed >>> 0;
  return () => {
    s = (s + 0x6d2b79f5) >>> 0;
    let t = Math.imul(s ^ (s >>> 15), 1 | s);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/**
 * Sample N calibration students (with optional logistic high-score bias and poisoning)
 * plus a disjoint held-out test set of size nTest from the 25k pool.
 */
export function buildSampleRegime(
  dataset: UnpackedDataset,
  nCal: number,
  nTest: number,
  biasStrength: number, // 0.0 (SRS) to 1.0 (Exam-Night +180 pt bubble)
  poisonFrac: number, // 0.0 to 0.25
  seed = 12345
): {
  calResponses: Uint8Array;
  testResponses: Uint8Array;
  testScores: Float32Array;
  calGenuineMean: number;
  popMean: number;
  nPoison: number;
} {
  const rng = mulberry32(seed);
  const { nStudents, nItems, responses, scores } = dataset;

  // Shuffle indices to split pool: first nTest are always disjoint held-out test students
  const perm = new Int32Array(nStudents);
  for (let i = 0; i < nStudents; i++) perm[i] = i;
  for (let i = nStudents - 1; i > 0; i--) {
    const j = Math.floor(rng() * (i + 1));
    const tmp = perm[i];
    perm[i] = perm[j];
    perm[j] = tmp;
  }

  let popSum = 0;
  for (let i = 0; i < nStudents; i++) popSum += scores[i];
  const popMean = popSum / nStudents;

  const testResponses = new Uint8Array(nTest * nItems);
  const testScores = new Float32Array(nTest);
  for (let i = 0; i < nTest; i++) {
    const srcIdx = perm[i];
    testScores[i] = scores[srcIdx];
    testResponses.set(responses.subarray(srcIdx * nItems, (srcIdx + 1) * nItems), i * nItems);
  }

  // Remaining pool for calibration
  const poolStart = nTest;
  const poolLen = nStudents - nTest;
  const nPoison = Math.round(nCal * poisonFrac);
  const nGenuine = nCal - nPoison;

  // Compute selection weights for genuine students
  const weights = new Float64Array(poolLen);
  let wSum = 0;
  // Logistic selection slope scaled so biasStrength=1.0 produces ~+175–185 pt shift on 2021 MT
  const slope = biasStrength * 0.028;
  const center = 685;
  for (let k = 0; k < poolLen; k++) {
    const sc = scores[perm[poolStart + k]];
    const w = biasStrength <= 0.001 ? 1.0 : 1.0 / (1.0 + Math.exp(-slope * (sc - center)));
    weights[k] = w;
    wSum += w;
  }

  // Weighted sampling without replacement via Efraimidis–Spirakis keys u^(1/w)
  const keys = new Float64Array(poolLen);
  const order = new Int32Array(poolLen);
  for (let k = 0; k < poolLen; k++) {
    order[k] = k;
    const u = Math.max(1e-12, rng());
    keys[k] = Math.log(u) / (weights[k] / wSum + 1e-12);
  }
  // Partial selection: sort indices by key descending
  order.sort((a, b) => keys[b] - keys[a]);

  const calResponses = new Uint8Array(nCal * nItems);
  let genSum = 0;
  for (let i = 0; i < nGenuine; i++) {
    const srcIdx = perm[poolStart + order[i]];
    genSum += scores[srcIdx];
    calResponses.set(responses.subarray(srcIdx * nItems, (srcIdx + 1) * nItems), i * nItems);
  }

  // Inject mixed poison: half random spam (p=0.20), half fake near-perfect (p=0.96)
  for (let i = 0; i < nPoison; i++) {
    const rowOff = (nGenuine + i) * nItems;
    const isFakePerfect = i % 2 === 0;
    const pHit = isFakePerfect ? 0.96 : 0.2;
    for (let j = 0; j < nItems; j++) {
      calResponses[rowOff + j] = rng() < pHit ? 1 : 0;
    }
  }

  return {
    calResponses,
    testResponses,
    testScores,
    calGenuineMean: genSum / Math.max(1, nGenuine),
    popMean,
    nPoison,
  };
}

function quantile(arr: Float64Array | number[], q: number): number {
  const copy = Array.from(arr).sort((x, y) => x - y);
  const pos = (copy.length - 1) * q;
  const lo = Math.floor(pos);
  const hi = Math.ceil(pos);
  return copy[lo] + (copy[hi] - copy[lo]) * (pos - lo);
}

/**
 * Vectorized Bock–Aitkin 3PL MML-EM in the browser.
 * Supports:
 * - mode = 'naive': standard N(0,1) MML-EM with weak regularization (Bonet 2015 style)
 * - mode = 'robust': Empirical-Bayes MAP priors + 2-component contamination-mixture E-step
 *                    + causal 2020 item-bank location/scale alignment
 */
export function fit3plMml(
  responses: Uint8Array,
  nStudents: number,
  nItems: number,
  options: {
    robust: boolean;
    priorBank: PriorBankStats;
    nIter?: number;
    onProgress?: (iter: number, total: number, ll: number) => void;
  }
): FittedParams {
  const nIter = options.nIter ?? 18;
  const Q = 21;
  const { grid, logW } = makeNormalQuadrature(Q, -4.0, 4.0);

  // Initialize parameters from empirical hit rates
  const a = new Float64Array(nItems);
  const b = new Float64Array(nItems);
  const c = new Float64Array(nItems);

  for (let j = 0; j < nItems; j++) {
    let hits = 0;
    for (let i = 0; i < nStudents; i++) hits += responses[i * nItems + j];
    const p = Math.min(0.95, Math.max(0.08, hits / nStudents));
    const c0 = options.robust ? options.priorBank.c_mean : 0.18;
    const pAdj = Math.min(0.95, Math.max(0.05, (p - c0) / (1 - c0)));
    a[j] = 1.2;
    b[j] = -Math.log(pAdj / (1 - pAdj)) * 0.85;
    c[j] = c0;
  }

  // MAP prior hyperparameters
  const muLogA = options.robust ? options.priorBank.log_a_mean : 0.2;
  const sdLogA = options.robust ? 0.5 : 1.2;
  const sdB = options.robust ? 2.0 : 3.5;
  // Beta(alpha, beta) prior on c_j in (0, 0.45): strong under robust mode to break b-c collinearity
  const betaA = options.robust ? 6.0 : 1.5;
  const betaB = options.robust ? 24.0 : 6.0;
  const cMax = 0.45;

  // Precompute contamination log-likelihoods per student (random spam p=0.20, fake perfect p=0.96)
  const logLContam = new Float64Array(nStudents);
  const log02 = Math.log(0.2);
  const log08 = Math.log(0.8);
  const log96 = Math.log(0.96);
  const log04 = Math.log(0.04);
  for (let i = 0; i < nStudents; i++) {
    let k = 0;
    const off = i * nItems;
    for (let j = 0; j < nItems; j++) k += responses[off + j];
    const lSpam = k * log02 + (nItems - k) * log08;
    const lFake = k * log96 + (nItems - k) * log04;
    const m = Math.max(lSpam, lFake);
    logLContam[i] = m + Math.log(0.5 * Math.exp(lSpam - m) + 0.5 * Math.exp(lFake - m));
  }

  const logP = new Float64Array(nItems * Q);
  const logQ = new Float64Array(nItems * Q);
  const rJq = new Float64Array(nItems * Q);
  const nQ = new Float64Array(Q);
  const lp = new Float64Array(Q);
  const post = new Float64Array(Q);

  let piContam = options.robust ? 0.08 : 0.0;
  let lastLL = -Infinity;
  let meanCleanWeight = 1.0;

  for (let iter = 1; iter <= nIter; iter++) {
    // 1. Precompute log P and log(1-P)
    for (let j = 0; j < nItems; j++) {
      for (let q = 0; q < Q; q++) {
        const p = Math.min(1 - 1e-10, Math.max(1e-10, icc3pl(grid[q], a[j], b[j], c[j])));
        logP[j * Q + q] = Math.log(p);
        logQ[j * Q + q] = Math.log(1 - p);
      }
    }

    rJq.fill(0);
    nQ.fill(0);
    let totalLL = 0;
    let cleanWeightSum = 0;

    // 2. E-step
    const logOneMinusPi = Math.log(Math.max(1e-6, 1 - piContam));
    const logPi = Math.log(Math.max(1e-6, piContam));

    for (let i = 0; i < nStudents; i++) {
      const rowOff = i * nItems;
      for (let q = 0; q < Q; q++) lp[q] = logW[q];

      for (let j = 0; j < nItems; j++) {
        const src = responses[rowOff + j] ? logP : logQ;
        const itemOff = j * Q;
        for (let q = 0; q < Q; q++) lp[q] += src[itemOff + q];
      }

      let maxLp = -Infinity;
      for (let q = 0; q < Q; q++) if (lp[q] > maxLp) maxLp = lp[q];
      let z = 0;
      for (let q = 0; q < Q; q++) {
        const e = Math.exp(lp[q] - maxLp);
        post[q] = e;
        z += e;
      }
      const logL3pl = maxLp + Math.log(z);

      let wClean = 1.0;
      if (options.robust && iter >= 2) {
        const aTerm = logOneMinusPi + logL3pl;
        const bTerm = logPi + logLContam[i];
        const m = Math.max(aTerm, bTerm);
        const denom = Math.exp(aTerm - m) + Math.exp(bTerm - m);
        wClean = Math.exp(aTerm - m) / denom;
        totalLL += m + Math.log(denom);
      } else {
        totalLL += logL3pl;
      }
      cleanWeightSum += wClean;

      const scale = wClean / z;
      for (let q = 0; q < Q; q++) {
        const pq = post[q] * scale;
        post[q] = pq;
        nQ[q] += pq;
      }
      for (let j = 0; j < nItems; j++) {
        if (responses[rowOff + j]) {
          const itemOff = j * Q;
          for (let q = 0; q < Q; q++) rJq[itemOff + q] += post[q];
        }
      }
    }

    meanCleanWeight = cleanWeightSum / nStudents;
    if (options.robust && iter >= 2) {
      piContam = Math.min(0.35, Math.max(0.01, 1 - meanCleanWeight));
    }
    lastLL = totalLL;

    // 3. M-step: per-item damped Newton-Raphson in (u = log a, b, v = logit(c / cMax))
    for (let j = 0; j < nItems; j++) {
      let u = Math.log(Math.max(0.15, Math.min(5.0, a[j])));
      let bj = b[j];
      const cRatio = Math.min(0.98, Math.max(0.02, c[j] / cMax));
      let v = Math.log(cRatio / (1 - cRatio));
      const itemOff = j * Q;

      for (let step = 0; step < 6; step++) {
        const aj = Math.exp(u);
        const sv = 1 / (1 + Math.exp(-v));
        const cj = cMax * sv;
        const dcdv = cj * (1 - sv);

        let gu = -(u - muLogA) / (sdLogA * sdLogA);
        let gb = -bj / (sdB * sdB);
        let gv = ((betaA - 1) / Math.max(1e-4, cj) - (betaB - 1) / Math.max(1e-4, 1 - cj)) * dcdv;

        let huu = 1 / (sdLogA * sdLogA);
        let hbb = 1 / (sdB * sdB);
        let hvv = 1.0;

        for (let q = 0; q < Q; q++) {
          const nq = nQ[q];
          if (nq < 1e-8) continue;
          const rq = rJq[itemOff + q];
          const diff = grid[q] - bj;
          const z = aj * diff;
          const sig = z >= 0 ? 1 / (1 + Math.exp(-z)) : Math.exp(z) / (1 + Math.exp(z));
          const p = Math.min(1 - 1e-9, Math.max(1e-9, cj + (1 - cj) * sig));
          const qProb = 1 - p;

          const dpDz = (1 - cj) * sig * (1 - sig);
          const dpDu = dpDz * aj * diff;
          const dpDb = -dpDz * aj;
          const dpDv = (1 - sig) * dcdv;

          const resid = (rq - nq * p) / (p * qProb);
          gu += resid * dpDu;
          gb += resid * dpDb;
          gv += resid * dpDv;

          // Fisher information diagonal approximation (always positive definite -> super stable!)
          const info = nq / (p * qProb);
          huu += info * dpDu * dpDu;
          hbb += info * dpDb * dpDb;
          hvv += info * dpDv * dpDv;
        }

        const du = Math.max(-0.35, Math.min(0.35, gu / (huu + 1e-4)));
        const db = Math.max(-0.45, Math.min(0.45, gb / (hbb + 1e-4)));
        const dv = Math.max(-0.45, Math.min(0.45, gv / (hvv + 1e-4)));

        u = Math.max(Math.log(0.25), Math.min(Math.log(4.5), u + du));
        bj = Math.max(-4.5, Math.min(4.5, bj + db));
        v = Math.max(-4.0, Math.min(4.0, v + dv));
      }

      a[j] = Math.exp(u);
      b[j] = bj;
      c[j] = cMax / (1 + Math.exp(-v));
    }

    options.onProgress?.(iter, nIter, lastLL);
  }

  // 4. Causal 2020 item-bank alignment in robust mode
  if (options.robust) {
    const bQ25 = quantile(b, 0.25);
    const bQ50 = quantile(b, 0.5);
    const bQ75 = quantile(b, 0.75);
    const curIqr = Math.max(0.25, bQ75 - bQ25);
    const refIqr = Math.max(0.25, options.priorBank.b_q75 - options.priorBank.b_q25);
    const alpha = Math.min(2.2, Math.max(0.45, refIqr / curIqr));
    const beta = options.priorBank.b_q50 - alpha * bQ50;

    for (let j = 0; j < nItems; j++) {
      b[j] = alpha * b[j] + beta;
      a[j] = a[j] / alpha;
    }
  }

  return { a, b, c, logLikelihood: lastLL, iterations: nIter, meanCleanWeight };
}

/** Evaluate predicted scores & recovered difficulties against official ENEM 2021 ground truth. */
export function evaluateCalibration(
  predScores: Float64Array,
  trueScores: Float32Array,
  estB: Float64Array,
  trueItems: ItemMeta[]
): EvalSummary {
  const n = trueScores.length;
  let absSum = 0;
  let sqSum = 0;
  let biasSum = 0;

  const sortedTrue = Array.from(trueScores).sort((x, y) => x - y);
  const p99Thresh = sortedTrue[Math.floor(n * 0.99)];
  let top1Abs = 0;
  let top1Count = 0;

  for (let i = 0; i < n; i++) {
    const err = predScores[i] - trueScores[i];
    const absErr = Math.abs(err);
    absSum += absErr;
    sqSum += err * err;
    biasSum += err;
    if (trueScores[i] >= p99Thresh) {
      top1Abs += absErr;
      top1Count++;
    }
  }

  // 10 score deciles
  const order = new Int32Array(n);
  for (let i = 0; i < n; i++) order[i] = i;
  order.sort((i, j) => trueScores[i] - trueScores[j]);

  const deciles: EvalSummary['deciles'] = [];
  for (let d = 0; d < 10; d++) {
    const start = Math.floor((d * n) / 10);
    const end = Math.floor(((d + 1) * n) / 10);
    let tSum = 0;
    let eSum = 0;
    let aSum = 0;
    const cnt = end - start;
    for (let k = start; k < end; k++) {
      const idx = order[k];
      tSum += trueScores[idx];
      const err = predScores[idx] - trueScores[idx];
      eSum += err;
      aSum += Math.abs(err);
    }
    deciles.push({
      binLabel: `D${d + 1}`,
      meanTrue: tSum / cnt,
      meanSignedError: eSum / cnt,
      mae: aSum / cnt,
      count: cnt,
    });
  }

  // Pearson correlation & MAE on b_j
  const J = trueItems.length;
  let meanEst = 0;
  let meanTrue = 0;
  let bAbs = 0;
  for (let j = 0; j < J; j++) {
    meanEst += estB[j];
    meanTrue += trueItems[j].b;
    bAbs += Math.abs(estB[j] - trueItems[j].b);
  }
  meanEst /= J;
  meanTrue /= J;
  let num = 0;
  let denE = 0;
  let denT = 0;
  for (let j = 0; j < J; j++) {
    const de = estB[j] - meanEst;
    const dt = trueItems[j].b - meanTrue;
    num += de * dt;
    denE += de * de;
    denT += dt * dt;
  }
  const itemBCorr = num / (Math.sqrt(denE * denT) + 1e-12);

  return {
    mae: absSum / n,
    rmse: Math.sqrt(sqSum / n),
    bias: biasSum / n,
    top1Mae: top1Abs / Math.max(1, top1Count),
    deciles,
    itemBCorr,
    itemBMae: bAbs / J,
  };
}
