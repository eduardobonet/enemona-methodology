import {
  buildSampleRegime,
  evaluateCalibration,
  fit3plMml,
  INEP_MT_INTERCEPT,
  INEP_MT_SLOPE,
  scoreBatchEap,
  unpackBinaryDataset,
  type DatasetMeta,
  type EvalSummary,
  type UnpackedDataset,
} from './engine';

export type WorkerRequest =
  | { type: 'load'; buffer: ArrayBuffer; meta: DatasetMeta }
  | {
      type: 'run';
      nCal: number;
      biasStrength: number;
      poisonFrac: number;
      seed: number;
    };

export interface ModelRunResult {
  a: number[];
  b: number[];
  c: number[];
  eval: EvalSummary;
  meanCleanWeight: number;
  elapsedMs: number;
}

export type WorkerResponse =
  | { type: 'loaded'; nStudents: number; nItems: number; popMean: number }
  | { type: 'progress'; phase: 'naive' | 'robust'; iter: number; total: number }
  | {
      type: 'result';
      calGenuineMean: number;
      popMean: number;
      nCal: number;
      nTest: number;
      nPoison: number;
      naive: ModelRunResult;
      robust: ModelRunResult;
    }
  | { type: 'error'; message: string };

let cachedDataset: UnpackedDataset | null = null;
let cachedMeta: DatasetMeta | null = null;

self.onmessage = (event: MessageEvent<WorkerRequest>) => {
  const msg = event.data;
  try {
    if (msg.type === 'load') {
      cachedMeta = msg.meta;
      cachedDataset = unpackBinaryDataset(msg.buffer, msg.meta.n_students, msg.meta.n_items);
      let sum = 0;
      for (let i = 0; i < cachedDataset.nStudents; i++) sum += cachedDataset.scores[i];
      const res: WorkerResponse = {
        type: 'loaded',
        nStudents: cachedDataset.nStudents,
        nItems: cachedDataset.nItems,
        popMean: sum / cachedDataset.nStudents,
      };
      self.postMessage(res);
      return;
    }

    if (msg.type === 'run') {
      if (!cachedDataset || !cachedMeta) {
        throw new Error('Dataset not loaded yet.');
      }

      const nTest = 5000;
      const sample = buildSampleRegime(
        cachedDataset,
        msg.nCal,
        nTest,
        msg.biasStrength,
        msg.poisonFrac,
        msg.seed
      );

      // 1. Naive MML (Bonet 2015 style: fixed N(0,1), MT constants 120 * theta + 505)
      const t0 = performance.now();
      const naiveFit = fit3plMml(sample.calResponses, msg.nCal, cachedMeta.n_items, {
        robust: false,
        priorBank: cachedMeta.prior_2020_bank,
        nIter: 16,
        onProgress: (iter, total) => {
          self.postMessage({ type: 'progress', phase: 'naive', iter, total } satisfies WorkerResponse);
        },
      });
      const naivePred = scoreBatchEap(
        sample.testResponses,
        nTest,
        cachedMeta.n_items,
        naiveFit.a,
        naiveFit.b,
        naiveFit.c,
        120.0,
        505.0
      );
      const naiveEval = evaluateCalibration(naivePred, sample.testScores, naiveFit.b, cachedMeta.items);
      const naiveMs = performance.now() - t0;

      // 2. Anchored Robust MML (Empirical-Bayes MAP + Contamination Mixture + Causal 2020 Item-Bank Alignment)
      const t1 = performance.now();
      const robustFit = fit3plMml(sample.calResponses, msg.nCal, cachedMeta.n_items, {
        robust: true,
        priorBank: cachedMeta.prior_2020_bank,
        nIter: 16,
        onProgress: (iter, total) => {
          self.postMessage({ type: 'progress', phase: 'robust', iter, total } satisfies WorkerResponse);
        },
      });
      const robustPred = scoreBatchEap(
        sample.testResponses,
        nTest,
        cachedMeta.n_items,
        robustFit.a,
        robustFit.b,
        robustFit.c,
        INEP_MT_SLOPE,
        INEP_MT_INTERCEPT
      );
      const robustEval = evaluateCalibration(robustPred, sample.testScores, robustFit.b, cachedMeta.items);
      const robustMs = performance.now() - t1;

      const out: WorkerResponse = {
        type: 'result',
        calGenuineMean: sample.calGenuineMean,
        popMean: sample.popMean,
        nCal: msg.nCal,
        nTest,
        nPoison: sample.nPoison,
        naive: {
          a: Array.from(naiveFit.a),
          b: Array.from(naiveFit.b),
          c: Array.from(naiveFit.c),
          eval: naiveEval,
          meanCleanWeight: naiveFit.meanCleanWeight,
          elapsedMs: naiveMs,
        },
        robust: {
          a: Array.from(robustFit.a),
          b: Array.from(robustFit.b),
          c: Array.from(robustFit.c),
          eval: robustEval,
          meanCleanWeight: robustFit.meanCleanWeight,
          elapsedMs: robustMs,
        },
      };
      self.postMessage(out);
    }
  } catch (err) {
    self.postMessage({
      type: 'error',
      message: err instanceof Error ? err.message : String(err),
    } satisfies WorkerResponse);
  }
};
