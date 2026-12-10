/**
 * HMWK 10 — Poisson Process Simulation & Parabolic (Quadratic) Regression
 * Part 1: Poisson process simulator, empirical vs theoretical distributions
 *         of interarrival times (Exponential), arrival times (Erlang / Gamma),
 *         counts N(T) (Poisson) and conditional uniformity of arrival epochs.
 * Part 2: Least-squares parabola y = b0 + b1 x + b2 x^2, coefficient of
 *         determination R^2, comparison with the linear case and with r^2.
 * Author: Emanuele Orlandi (ID: 2021953)
 */

(function (window) {
  'use strict';

  // =========================================================================
  // SEEDED PSEUDO-RANDOM NUMBER GENERATOR (mulberry32) — reproducible runs
  // =========================================================================

  function createRng(seed) {
    let a = seed >>> 0;
    return function () {
      a = (a + 0x6D2B79F5) >>> 0;
      let t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function gaussian(rng) {
    let u = 0;
    while (u <= 1e-12) u = rng();
    const v = rng();
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
  }

  // =========================================================================
  // SPECIAL FUNCTIONS
  // =========================================================================

  const LOG_FACT_CACHE = [0];
  function logFactorial(n) {
    for (let i = LOG_FACT_CACHE.length; i <= n; i++) {
      LOG_FACT_CACHE[i] = LOG_FACT_CACHE[i - 1] + Math.log(i);
    }
    return LOG_FACT_CACHE[n];
  }

  function lnGamma(z) {
    // Lanczos approximation (g = 7, n = 9)
    const c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028,
      771.32342877765313, -176.61502916214059, 12.507343278686905,
      -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
    if (z < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * z)) - lnGamma(1 - z);
    z -= 1;
    let x = c[0];
    for (let i = 1; i < 9; i++) x += c[i] / (z + i);
    const t = z + 7.5;
    return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
  }

  // Exponential(λ)
  function expPdf(x, lambda) { return x < 0 ? 0 : lambda * Math.exp(-lambda * x); }
  function expCdf(x, lambda) { return x < 0 ? 0 : 1 - Math.exp(-lambda * x); }

  // Erlang(k, λ) = Gamma(k, λ) with integer shape k
  function erlangPdf(x, k, lambda) {
    if (x <= 0) return 0;
    return Math.exp(k * Math.log(lambda) + (k - 1) * Math.log(x) - lambda * x - logFactorial(k - 1));
  }
  function erlangCdf(x, k, lambda) {
    if (x <= 0) return 0;
    // F(x) = 1 - sum_{j=0}^{k-1} e^{-λx} (λx)^j / j!
    const lx = lambda * x;
    let term = Math.exp(-lx);
    let sum = term;
    for (let j = 1; j < k; j++) {
      term *= lx / j;
      sum += term;
    }
    return Math.max(0, Math.min(1, 1 - sum));
  }

  // Poisson(μ)
  function poissonPmf(n, mu) {
    if (n < 0) return 0;
    if (mu === 0) return n === 0 ? 1 : 0;
    return Math.exp(-mu + n * Math.log(mu) - logFactorial(n));
  }

  // Regularized incomplete beta I_x(a, b) (continued fraction, Numerical Recipes)
  function betacf(a, b, x) {
    const MAXIT = 300, EPS = 3e-14, FPMIN = 1e-300;
    const qab = a + b, qap = a + 1, qam = a - 1;
    let c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d;
    let h = d;
    for (let m = 1; m <= MAXIT; m++) {
      const m2 = 2 * m;
      let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      const del = d * c;
      h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }
  function incBeta(x, a, b) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const bt = Math.exp(lnGamma(a + b) - lnGamma(a) - lnGamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return bt * betacf(a, b, x) / a;
    return 1 - bt * betacf(b, a, 1 - x) / b;
  }
  // Upper tail of the F(d1, d2) distribution
  function fSurvival(f, d1, d2) {
    if (!(f > 0) || d2 <= 0) return 1;
    const x = d2 / (d2 + d1 * f);
    return incBeta(x, d2 / 2, d1 / 2);
  }

  // Kolmogorov–Smirnov one-sample statistic D_n = sup |F_n - F|
  function ksStatistic(sortedSample, cdf) {
    const n = sortedSample.length;
    let d = 0;
    for (let i = 0; i < n; i++) {
      const F = cdf(sortedSample[i]);
      const dPlus = (i + 1) / n - F;
      const dMinus = F - i / n;
      if (dPlus > d) d = dPlus;
      if (dMinus > d) d = dMinus;
    }
    return d;
  }
  // Asymptotic Kolmogorov p-value: Q_KS(λ) = 2 Σ (-1)^{j-1} e^{-2 j² λ²}
  function ksPValue(d, n) {
    const sn = Math.sqrt(n);
    const lam = (sn + 0.12 + 0.11 / sn) * d;
    if (lam < 0.2) return 1;
    let sum = 0;
    for (let j = 1; j <= 100; j++) {
      const term = 2 * (j % 2 === 1 ? 1 : -1) * Math.exp(-2 * j * j * lam * lam);
      sum += term;
      if (Math.abs(term) < 1e-12) break;
    }
    return Math.max(0, Math.min(1, sum));
  }

  function meanVar(arr) {
    const n = arr.length;
    if (n === 0) return { mean: NaN, variance: NaN };
    // Welford's online algorithm (numerically stable)
    let mean = 0, m2 = 0;
    for (let i = 0; i < n; i++) {
      const delta = arr[i] - mean;
      mean += delta / (i + 1);
      m2 += delta * (arr[i] - mean);
    }
    return { mean, variance: n > 1 ? m2 / (n - 1) : 0 };
  }

  // =========================================================================
  // PART 1 — POISSON PROCESS SIMULATION ENGINE
  // =========================================================================

  /**
   * Simulates M independent paths of a homogeneous Poisson process with rate λ.
   * Interarrival times are generated by inverse transform: X = -ln(U)/λ ~ Exp(λ).
   * Each path is extended until it holds at least k arrivals AND covers [0, T].
   */
  function simulatePoisson(params) {
    const lambda = params.lambda;
    const M = params.paths;
    const k = params.k;
    const T = params.horizon;
    const seed = params.seed >>> 0;
    const rng = createRng(seed);

    const interarrivals = [];      // all X_i pooled (i.i.d. Exp(λ))
    const firstInterarrivals = []; // X_1 of each path
    const arrivalK = [];           // T_k of each path
    const counts = [];             // N(T) of each path
    const arrivalsInWindow = [];   // epochs T_i ≤ T (pooled) — conditional uniformity
    const displayPaths = [];       // a few full paths for the sample-path plot
    const maxDisplay = 6;

    // Interarrivals are pooled only up to a DETERMINISTIC index nFixed per path.
    // Pooling "all gaps until the path passes T" would over-represent the gap
    // straddling T, which is length-biased (inspection paradox).
    const mu0 = lambda * T;
    const nFixed = Math.max(k, Math.ceil(mu0 + 6 * Math.sqrt(mu0) + 10));

    for (let m = 0; m < M; m++) {
      let t = 0;
      let n = 0;
      let countT = 0;
      const epochs = [];
      while (n < nFixed || t <= T) {
        let u = rng();
        while (u <= 1e-15) u = rng();
        const x = -Math.log(u) / lambda;
        t += x;
        n += 1;
        if (n <= nFixed) interarrivals.push(x);
        if (n === 1) firstInterarrivals.push(x);
        if (n === k) arrivalK.push(t);
        if (t <= T) {
          countT += 1;
          arrivalsInWindow.push(t);
        }
        if (m < maxDisplay) epochs.push(t);
        if (n > 100000) break; // safety
      }
      counts.push(countT);
      if (m < maxDisplay) displayPaths.push(epochs);
    }

    const sortedX = interarrivals.slice().sort((a, b) => a - b);
    const sortedTk = arrivalK.slice().sort((a, b) => a - b);
    const sortedU = arrivalsInWindow.slice().sort((a, b) => a - b);

    const statsX = meanVar(interarrivals);
    const statsTk = meanVar(arrivalK);
    const statsN = meanVar(counts);
    const statsU = meanVar(arrivalsInWindow);

    const ksX = ksStatistic(sortedX, x => expCdf(x, lambda));
    const ksTk = ksStatistic(sortedTk, x => erlangCdf(x, k, lambda));
    const ksU = ksStatistic(sortedU, x => Math.max(0, Math.min(1, x / T)));

    // Memoryless check on pooled interarrivals: P(X > s + t | X > s) vs P(X > t)
    const sMem = 1 / lambda;
    const tMem = 0.5 / lambda;
    let gtS = 0, gtSt = 0, gtT = 0;
    for (let i = 0; i < interarrivals.length; i++) {
      const x = interarrivals[i];
      if (x > sMem) gtS++;
      if (x > sMem + tMem) gtSt++;
      if (x > tMem) gtT++;
    }
    const memCond = gtS > 0 ? gtSt / gtS : NaN;
    const memUncond = gtT / interarrivals.length;

    // Count frequencies for N(T)
    let maxCount = 0;
    for (let i = 0; i < counts.length; i++) if (counts[i] > maxCount) maxCount = counts[i];
    const countFreq = new Array(maxCount + 1).fill(0);
    for (let i = 0; i < counts.length; i++) countFreq[counts[i]]++;

    // Chi-square-like total variation distance between empirical and Poisson pmf
    const mu = lambda * T;
    let tvd = 0;
    const upper = Math.max(maxCount, Math.ceil(mu + 8 * Math.sqrt(mu) + 10));
    for (let j = 0; j <= upper; j++) {
      const emp = j <= maxCount ? countFreq[j] / M : 0;
      tvd += Math.abs(emp - poissonPmf(j, mu));
    }
    tvd *= 0.5;

    return {
      lambda, M, k, T, seed,
      interarrivals: sortedX,
      firstInterarrivals,
      arrivalK: sortedTk,
      arrivalsInWindow: sortedU,
      counts, countFreq,
      displayPaths,
      statsX, statsTk, statsN, statsU,
      theory: {
        meanX: 1 / lambda, varX: 1 / (lambda * lambda),
        meanTk: k / lambda, varTk: k / (lambda * lambda),
        meanN: mu, varN: mu,
        meanU: T / 2, varU: T * T / 12
      },
      ksX: { d: ksX, n: sortedX.length, p: ksPValue(ksX, sortedX.length), crit: 1.358 / Math.sqrt(sortedX.length) },
      ksTk: { d: ksTk, n: sortedTk.length, p: ksPValue(ksTk, sortedTk.length), crit: 1.358 / Math.sqrt(sortedTk.length) },
      ksU: { d: ksU, n: sortedU.length, p: ksPValue(ksU, sortedU.length), crit: 1.358 / Math.sqrt(Math.max(1, sortedU.length)) },
      memoryless: { s: sMem, t: tMem, conditional: memCond, unconditional: memUncond, theory: Math.exp(-lambda * tMem) },
      tvd
    };
  }

  // =========================================================================
  // PART 2 — QUADRATIC (PARABOLIC) LEAST-SQUARES ENGINE
  // =========================================================================

  const PRESET_DATASETS = {
    projectile: {
      id: 'projectile',
      title: 'Projectile Trajectory',
      varX: 'Horizontal distance x (m)',
      varY: 'Height y (m)',
      points: [
        [0.0, 1.1], [1.0, 5.6], [2.0, 9.4], [3.0, 12.1], [4.0, 14.3],
        [5.0, 15.2], [6.0, 15.6], [7.0, 14.9], [8.0, 13.6], [9.0, 11.2],
        [10.0, 8.3], [11.0, 4.6], [1.5, 7.8], [4.5, 14.6], [7.5, 14.5], [9.5, 9.9]
      ]
    },
    symmetric_square: {
      id: 'symmetric_square',
      title: 'Symmetric Parabola Y ≈ X²',
      varX: 'Centered input x',
      varY: 'Response y',
      points: [
        [-4, 16.3], [-3.5, 12.0], [-3, 9.2], [-2.5, 6.1], [-2, 4.3], [-1.5, 2.0],
        [-1, 1.2], [-0.5, 0.1], [0, 0.3], [0.5, 0.4], [1, 0.8], [1.5, 2.5],
        [2, 3.8], [2.5, 6.4], [3, 8.8], [3.5, 12.4], [4, 15.8]
      ]
    },
    nearly_linear: {
      id: 'nearly_linear',
      title: 'Essentially Linear Trend',
      varX: 'Advertising spend x',
      varY: 'Sales y',
      points: [
        [1, 3.4], [2, 4.6], [3, 7.1], [4, 8.2], [5, 10.6], [6, 11.5],
        [7, 14.2], [8, 15.4], [9, 17.3], [10, 19.6], [11, 21.0], [12, 23.5],
        [13, 24.9], [14, 27.4]
      ]
    },
    convex_growth: {
      id: 'convex_growth',
      title: 'Convex Monotone Growth',
      varX: 'Time t (months)',
      varY: 'Active users (k)',
      points: [
        [1, 2.1], [2, 2.9], [3, 4.6], [4, 5.8], [5, 8.4], [6, 10.9],
        [7, 14.6], [8, 17.8], [9, 22.9], [10, 27.1], [11, 33.4], [12, 38.9]
      ]
    }
  };

  function parseBivariateText(text) {
    const lines = String(text || '').split(/\r?\n/);
    const points = [];
    for (const raw of lines) {
      const line = raw.trim();
      if (!line || line.startsWith('#')) continue;
      const parts = line.split(/[\s,;]+/).filter(Boolean);
      if (parts.length < 2) continue;
      const x = parseFloat(parts[0]);
      const y = parseFloat(parts[1]);
      if (Number.isFinite(x) && Number.isFinite(y)) points.push([x, y]);
    }
    const distinctX = new Set(points.map(p => p[0])).size;
    if (points.length < 4 || distinctX < 3) return null;
    return { id: 'custom', title: 'Custom Dataset', varX: 'x', varY: 'y', points };
  }

  function generateQuadraticDataset(params) {
    const { b0, b1, b2, sigma, n, seed } = params;
    const rng = createRng(seed >>> 0);
    const xMin = -5, xMax = 5;
    const points = [];
    for (let i = 0; i < n; i++) {
      const x = xMin + (xMax - xMin) * rng();
      const y = b0 + b1 * x + b2 * x * x + sigma * gaussian(rng);
      points.push([Number(x.toFixed(3)), Number(y.toFixed(3))]);
    }
    points.sort((a, b) => a[0] - b[0]);
    return {
      id: 'synthetic',
      title: 'Synthetic Quadratic Sample',
      varX: 'x', varY: 'y',
      points
    };
  }

  // Solves A β = c (3x3) by Gaussian elimination with partial pivoting
  function solve3(A, c) {
    const M = A.map((row, i) => [...row, c[i]]);
    const n = 3;
    for (let col = 0; col < n; col++) {
      let piv = col;
      for (let r = col + 1; r < n; r++) if (Math.abs(M[r][col]) > Math.abs(M[piv][col])) piv = r;
      if (Math.abs(M[piv][col]) < 1e-14) return null;
      [M[col], M[piv]] = [M[piv], M[col]];
      for (let r = col + 1; r < n; r++) {
        const f = M[r][col] / M[col][col];
        for (let cc = col; cc <= n; cc++) M[r][cc] -= f * M[col][cc];
      }
    }
    const beta = [0, 0, 0];
    for (let r = n - 1; r >= 0; r--) {
      let s = M[r][n];
      for (let cc = r + 1; cc < n; cc++) s -= M[r][cc] * beta[cc];
      beta[r] = s / M[r][r];
    }
    return beta;
  }

  function pearson(u, v) {
    const n = u.length;
    let mu = 0, mv = 0;
    for (let i = 0; i < n; i++) { mu += u[i]; mv += v[i]; }
    mu /= n; mv /= n;
    let suv = 0, suu = 0, svv = 0;
    for (let i = 0; i < n; i++) {
      const du = u[i] - mu, dv = v[i] - mv;
      suv += du * dv; suu += du * du; svv += dv * dv;
    }
    if (suu <= 0 || svv <= 0) return 0;
    return suv / Math.sqrt(suu * svv);
  }

  /**
   * Fits both the straight line and the parabola by OLS and computes the full
   * variance decomposition, R², adjusted R², r², partial correlation and F-test.
   */
  function analyzeQuadratic(points) {
    const n = points.length;
    if (n < 4) return null;
    const xs = points.map(p => p[0]);
    const ys = points.map(p => p[1]);
    const distinctX = new Set(xs).size;
    if (distinctX < 3) return null;

    let meanX = 0, meanY = 0;
    for (let i = 0; i < n; i++) { meanX += xs[i]; meanY += ys[i]; }
    meanX /= n; meanY /= n;

    // ---- Linear OLS ----
    let sxx = 0, sxy = 0, syy = 0;
    for (let i = 0; i < n; i++) {
      const dx = xs[i] - meanX, dy = ys[i] - meanY;
      sxx += dx * dx; sxy += dx * dy; syy += dy * dy;
    }
    const bLin = sxy / sxx;
    const aLin = meanY - bLin * meanX;
    const r = (sxx > 0 && syy > 0) ? sxy / Math.sqrt(sxx * syy) : 0;

    // ---- Quadratic OLS (centred & scaled design for numerical stability) ----
    // u = (x - x̄)/s; fit y = g0 + g1 u + g2 u², then map back to x.
    const s = Math.sqrt(sxx / n) || 1;
    const us = xs.map(x => (x - meanX) / s);
    let S0 = n, S1 = 0, S2 = 0, S3 = 0, S4 = 0, T0 = 0, T1 = 0, T2 = 0;
    for (let i = 0; i < n; i++) {
      const u = us[i], u2 = u * u, y = ys[i];
      S1 += u; S2 += u2; S3 += u2 * u; S4 += u2 * u2;
      T0 += y; T1 += u * y; T2 += u2 * y;
    }
    const g = solve3([[S0, S1, S2], [S1, S2, S3], [S2, S3, S4]], [T0, T1, T2]);
    if (!g) return null;
    // Back-transform: y = g0 + g1 (x - m)/s + g2 (x - m)²/s²
    const m = meanX;
    const b2 = g[2] / (s * s);
    const b1 = g[1] / s - 2 * g[2] * m / (s * s);
    const b0 = g[0] - g[1] * m / s + g[2] * m * m / (s * s);

    // Raw normal-equation sums (for display): Σx^k, Σx^k y
    let sx1 = 0, sx2 = 0, sx3 = 0, sx4 = 0, sy0 = 0, sxy1 = 0, sx2y = 0;
    for (let i = 0; i < n; i++) {
      const x = xs[i], x2 = x * x, y = ys[i];
      sx1 += x; sx2 += x2; sx3 += x2 * x; sx4 += x2 * x2;
      sy0 += y; sxy1 += x * y; sx2y += x2 * y;
    }

    const rows = [];
    let sst = 0, sseLin = 0, sseQuad = 0, ssrLin = 0, ssrQuad = 0, crossQuad = 0;
    let sumResLin = 0, sumResQuad = 0;
    const yHatQ = [];
    const resLinArr = [];
    for (let i = 0; i < n; i++) {
      const x = xs[i], y = ys[i];
      const yl = aLin + bLin * x;
      const yq = g[0] + g[1] * us[i] + g[2] * us[i] * us[i];
      const el = y - yl;
      const eq = y - yq;
      sst += (y - meanY) ** 2;
      sseLin += el * el;
      sseQuad += eq * eq;
      ssrLin += (yl - meanY) ** 2;
      ssrQuad += (yq - meanY) ** 2;
      crossQuad += (yq - meanY) * eq;
      sumResLin += el;
      sumResQuad += eq;
      yHatQ.push(yq);
      resLinArr.push(el);
      rows.push({ index: i + 1, x, y, yLin: yl, eLin: el, yQuad: yq, eQuad: eq, ssrTerm: (yq - meanY) ** 2 });
    }

    const r2Lin = sst > 0 ? 1 - sseLin / sst : 1;
    const r2Quad = sst > 0 ? 1 - sseQuad / sst : 1;
    const r2QuadRatio = sst > 0 ? ssrQuad / sst : 1;
    const adjLin = n > 2 ? 1 - (1 - r2Lin) * (n - 1) / (n - 2) : NaN;
    const adjQuad = n > 3 ? 1 - (1 - r2Quad) * (n - 1) / (n - 3) : NaN;

    // Multiple correlation: Pearson r between y and ŷ_quad
    const rYYhat = pearson(ys, yHatQ);
    // Pearson r between y and x²
    const x2s = xs.map(x => x * x);
    const rYX2 = pearson(ys, x2s);
    const rXX2 = pearson(xs, x2s);

    // Residualize x² on (1, x): z̃ = x² - (c0 + c1 x)
    let mX2 = 0;
    for (let i = 0; i < n; i++) mX2 += x2s[i];
    mX2 /= n;
    let sxz = 0;
    for (let i = 0; i < n; i++) sxz += (xs[i] - meanX) * (x2s[i] - mX2);
    const c1 = sxz / sxx;
    const zTilde = x2s.map((z, i) => (z - mX2) - c1 * (xs[i] - meanX));
    let zz = 0, ez = 0;
    for (let i = 0; i < n; i++) { zz += zTilde[i] * zTilde[i]; ez += resLinArr[i] * zTilde[i]; }
    // Partial correlation r_{y,x²·x} = <e_lin, z̃> / (||e_lin|| ||z̃||)
    const partial = (zz > 0 && sseLin > 0) ? ez / Math.sqrt(zz * sseLin) : 0;
    const b2ViaFWL = zz > 0 ? ez / zz : 0; // Frisch–Waugh–Lovell: β̂₂ = <y, z̃>/||z̃||²
    const decomposition = r * r + (1 - r * r) * partial * partial;

    // Third central moment of x (symmetry of the design)
    let m3 = 0;
    for (let i = 0; i < n; i++) m3 += (xs[i] - meanX) ** 3;
    m3 /= n;

    // Nested-model F-test for H0: β₂ = 0
    const dfRes = n - 3;
    const fStat = (dfRes > 0 && sseQuad > 0) ? (sseLin - sseQuad) / (sseQuad / dfRes) : Infinity;
    const fP = Number.isFinite(fStat) ? fSurvival(fStat, 1, dfRes) : 0;
    // t-statistic for β₂ (t² = F)
    const tStat = Math.sign(b2) * Math.sqrt(Math.max(0, fStat));

    // Vertex of the parabola
    const vertexX = Math.abs(b2) > 1e-12 ? -b1 / (2 * b2) : NaN;
    const vertexY = Number.isFinite(vertexX) ? b0 + b1 * vertexX + b2 * vertexX * vertexX : NaN;

    return {
      n, points, xs, ys, rows,
      meanX, meanY,
      sxx, sxy, syy,
      aLin, bLin, r,
      b0, b1, b2,
      normalSums: { n, sx1, sx2, sx3, sx4, sy0, sxy1, sx2y },
      sst, sseLin, sseQuad, ssrLin, ssrQuad, crossQuad,
      sumResLin, sumResQuad,
      r2Lin, r2Quad, r2QuadRatio, adjLin, adjQuad,
      rYYhat, rYX2, rXX2,
      partial, b2ViaFWL, decomposition,
      m3,
      fStat, fP, tStat, dfRes,
      vertexX, vertexY
    };
  }

  // =========================================================================
  // HIGH-DPI CANVAS HELPERS
  // =========================================================================

  function setupHiDpiCanvas(canvas) {
    const dpr = window.devicePixelRatio || 1;
    const rect = canvas.getBoundingClientRect();
    const displayWidth = Math.max(100, Math.floor(rect.width));
    const displayHeight = Math.max(100, Math.floor(rect.height));
    if (canvas.width !== displayWidth * dpr || canvas.height !== displayHeight * dpr) {
      canvas.width = displayWidth * dpr;
      canvas.height = displayHeight * dpr;
    }
    const ctx = canvas.getContext('2d');
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.scale(dpr, dpr);
    return { ctx, width: displayWidth, height: displayHeight };
  }

  function getThemeColors() {
    const root = document.documentElement;
    const style = getComputedStyle(root);
    const isDark = root.getAttribute('data-theme') === 'dark';
    return {
      isDark,
      borderSubtle: style.getPropertyValue('--border-subtle').trim() || (isDark ? '#1e2638' : '#e2e8f0'),
      textMain: style.getPropertyValue('--text-main').trim() || (isDark ? '#f1f5f9' : '#0f172a'),
      textMuted: style.getPropertyValue('--text-muted').trim() || (isDark ? '#94a3b8' : '#64748b'),
      indigo: isDark ? '#818cf8' : '#4f46e5',
      indigoFill: isDark ? 'rgba(129, 140, 248, 0.32)' : 'rgba(79, 70, 229, 0.22)',
      emerald: isDark ? '#34d399' : '#059669',
      emeraldFill: isDark ? 'rgba(52, 211, 153, 0.28)' : 'rgba(5, 150, 105, 0.2)',
      orange: isDark ? '#fb923c' : '#ea580c',
      amber: isDark ? '#fbbf24' : '#d97706',
      rose: isDark ? '#fb7185' : '#e11d48',
      point: isDark ? '#f8fafc' : '#0f172a',
      pathPalette: isDark
        ? ['#818cf8', '#34d399', '#fb923c', '#f472b6', '#38bdf8', '#fbbf24']
        : ['#4f46e5', '#059669', '#ea580c', '#db2777', '#0284c7', '#d97706']
    };
  }

  function niceNum(v) {
    const a = Math.abs(v);
    if (a === 0) return '0';
    if (a >= 1000) return v.toFixed(0);
    if (a >= 100) return v.toFixed(0);
    if (a >= 10) return v.toFixed(1);
    if (a >= 1) return v.toFixed(1);
    return v.toFixed(2);
  }

  /**
   * Draws axes/grid in a plotting frame and returns coordinate mappers.
   */
  function drawFrame(ctx, width, height, vp, colors, labels = {}) {
    const padL = 50, padR = 16, padT = 22, padB = 40;
    const plotW = width - padL - padR;
    const plotH = height - padT - padB;
    const sx = x => padL + ((x - vp.xMin) / (vp.xMax - vp.xMin)) * plotW;
    const sy = y => padT + plotH - ((y - vp.yMin) / (vp.yMax - vp.yMin)) * plotH;

    ctx.strokeStyle = colors.borderSubtle;
    ctx.lineWidth = 1;
    ctx.setLineDash([3, 3]);
    ctx.font = '10px "JetBrains Mono", monospace';
    ctx.fillStyle = colors.textMuted;
    const ticks = 5;
    ctx.textAlign = 'center';
    ctx.textBaseline = 'top';
    for (let t = 0; t <= ticks; t++) {
      const xv = vp.xMin + (t / ticks) * (vp.xMax - vp.xMin);
      const px = sx(xv);
      ctx.beginPath(); ctx.moveTo(px, padT); ctx.lineTo(px, padT + plotH); ctx.stroke();
      ctx.fillText(labels.xFmt ? labels.xFmt(xv) : niceNum(xv), px, padT + plotH + 5);
    }
    ctx.textAlign = 'right';
    ctx.textBaseline = 'middle';
    for (let t = 0; t <= ticks; t++) {
      const yv = vp.yMin + (t / ticks) * (vp.yMax - vp.yMin);
      const py = sy(yv);
      ctx.beginPath(); ctx.moveTo(padL, py); ctx.lineTo(padL + plotW, py); ctx.stroke();
      ctx.fillText(labels.yFmt ? labels.yFmt(yv) : niceNum(yv), padL - 6, py);
    }
    ctx.setLineDash([]);
    ctx.strokeRect(padL, padT, plotW, plotH);

    if (labels.x) {
      ctx.font = '600 11px Inter, sans-serif';
      ctx.fillStyle = colors.textMuted;
      ctx.textAlign = 'center';
      ctx.textBaseline = 'bottom';
      ctx.fillText(labels.x, padL + plotW / 2, height - 3);
    }
    return { padL, padR, padT, padB, plotW, plotH, sx, sy };
  }

  function drawLegend(ctx, items, x, y, colors) {
    ctx.font = '600 10.5px Inter, sans-serif';
    ctx.textAlign = 'left';
    ctx.textBaseline = 'middle';
    let cy = y;
    for (const it of items) {
      ctx.fillStyle = it.color;
      ctx.strokeStyle = it.color;
      if (it.kind === 'box') {
        ctx.fillRect(x, cy - 5, 14, 10);
      } else {
        ctx.lineWidth = 2.2;
        ctx.setLineDash(it.dash || []);
        ctx.beginPath(); ctx.moveTo(x, cy); ctx.lineTo(x + 14, cy); ctx.stroke();
        ctx.setLineDash([]);
      }
      ctx.fillStyle = colors.textMain;
      ctx.fillText(it.label, x + 20, cy);
      cy += 15;
    }
  }

  // ---- Part 1 renderers ----

  function renderSamplePaths(canvas, sim) {
    if (!canvas || !sim) return;
    const { ctx, width, height } = setupHiDpiCanvas(canvas);
    const colors = getThemeColors();
    ctx.clearRect(0, 0, width, height);

    const T = sim.T;
    let maxN = 1;
    sim.displayPaths.forEach(p => {
      let c = 0;
      for (const e of p) if (e <= T) c++;
      if (c > maxN) maxN = c;
    });
    const vp = { xMin: 0, xMax: T, yMin: 0, yMax: Math.max(maxN, sim.lambda * T) * 1.12 + 1 };
    const f = drawFrame(ctx, width, height, vp, colors, { x: 'Time t', yFmt: v => v.toFixed(0) });

    ctx.save();
    ctx.beginPath(); ctx.rect(f.padL, f.padT, f.plotW, f.plotH); ctx.clip();

    // Mean function E[N(t)] = λt
    ctx.strokeStyle = colors.textMuted;
    ctx.lineWidth = 1.6;
    ctx.setLineDash([6, 4]);
    ctx.beginPath(); ctx.moveTo(f.sx(0), f.sy(0)); ctx.lineTo(f.sx(T), f.sy(sim.lambda * T)); ctx.stroke();
    ctx.setLineDash([]);

    sim.displayPaths.forEach((epochs, idx) => {
      const col = colors.pathPalette[idx % colors.pathPalette.length];
      ctx.strokeStyle = col;
      ctx.lineWidth = 1.8;
      ctx.beginPath();
      let level = 0;
      ctx.moveTo(f.sx(0), f.sy(0));
      for (const e of epochs) {
        if (e > T) break;
        ctx.lineTo(f.sx(e), f.sy(level));
        level += 1;
        ctx.lineTo(f.sx(e), f.sy(level));
      }
      ctx.lineTo(f.sx(T), f.sy(level));
      ctx.stroke();
      // arrival markers on the first path only
      if (idx === 0) {
        ctx.fillStyle = col;
        let lv = 0;
        for (const e of epochs) {
          if (e > T) break;
          lv++;
          ctx.beginPath(); ctx.arc(f.sx(e), f.sy(lv), 2.6, 0, Math.PI * 2); ctx.fill();
          ctx.globalAlpha = 0.5;
          ctx.fillRect(f.sx(e) - 0.75, f.padT + f.plotH - 7, 1.5, 7);
          ctx.globalAlpha = 1;
        }
      }
    });
    ctx.restore();

    drawLegend(ctx, [
      { label: `E[N(t)] = λt`, color: colors.textMuted, dash: [6, 4] },
      { label: `${sim.displayPaths.length} simulated paths N(t)`, color: colors.pathPalette[0] }
    ], f.padL + 10, f.padT + 12, colors);
  }

  /**
   * Generic continuous-distribution panel: histogram vs pdf, or ECDF vs CDF.
   */
  function renderContinuousPanel(canvas, sample, pdf, cdf, opts) {
    if (!canvas || !sample || sample.length === 0) return;
    const { ctx, width, height } = setupHiDpiCanvas(canvas);
    const colors = getThemeColors();
    ctx.clearRect(0, 0, width, height);

    const n = sample.length;
    const xMax = opts.xMax;
    const mode = opts.mode || 'pdf';
    const barColor = opts.accent === 'emerald' ? colors.emeraldFill : colors.indigoFill;
    const barStroke = opts.accent === 'emerald' ? colors.emerald : colors.indigo;
    const curveColor = opts.curveColor || colors.orange;

    if (mode === 'pdf') {
      const bins = opts.bins || Math.max(12, Math.min(60, Math.round(Math.sqrt(n))));
      const w = xMax / bins;
      const freq = new Array(bins).fill(0);
      for (let i = 0; i < n; i++) {
        const b = Math.floor(sample[i] / w);
        if (b >= 0 && b < bins) freq[b]++;
      }
      const dens = freq.map(c => c / (n * w));
      let peak = 0;
      for (const d of dens) if (d > peak) peak = d;
      for (let i = 0; i <= 200; i++) {
        const v = pdf((i / 200) * xMax);
        if (v > peak) peak = v;
      }
      const vp = { xMin: 0, xMax, yMin: 0, yMax: peak * 1.15 || 1 };
      const f = drawFrame(ctx, width, height, vp, colors, { x: opts.xLabel, yFmt: v => v.toFixed(2) });
      ctx.save();
      ctx.beginPath(); ctx.rect(f.padL, f.padT, f.plotW, f.plotH); ctx.clip();
      for (let b = 0; b < bins; b++) {
        const x0 = f.sx(b * w), x1 = f.sx((b + 1) * w);
        const y0 = f.sy(dens[b]);
        ctx.fillStyle = barColor;
        ctx.fillRect(x0 + 0.5, y0, Math.max(0.5, x1 - x0 - 1), f.sy(0) - y0);
        ctx.strokeStyle = barStroke;
        ctx.lineWidth = 0.8;
        ctx.strokeRect(x0 + 0.5, y0, Math.max(0.5, x1 - x0 - 1), f.sy(0) - y0);
      }
      ctx.strokeStyle = curveColor;
      ctx.lineWidth = 2.4;
      ctx.beginPath();
      for (let i = 0; i <= 300; i++) {
        const x = (i / 300) * xMax;
        const px = f.sx(x), py = f.sy(pdf(x));
        if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
      }
      ctx.stroke();
      ctx.restore();
      drawLegend(ctx, [
        { label: 'Empirical density (histogram)', color: barStroke, kind: 'box' },
        { label: opts.theoryLabel, color: curveColor }
      ], f.padL + f.plotW - 190, f.padT + 12, colors);
    } else {
      const vp = { xMin: 0, xMax, yMin: 0, yMax: 1.05 };
      const f = drawFrame(ctx, width, height, vp, colors, { x: opts.xLabel, yFmt: v => v.toFixed(1) });
      ctx.save();
      ctx.beginPath(); ctx.rect(f.padL, f.padT, f.plotW, f.plotH); ctx.clip();
      // ECDF step function (sub-sampled for very large samples)
      ctx.strokeStyle = barStroke;
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.moveTo(f.sx(0), f.sy(0));
      const step = Math.max(1, Math.floor(n / 1500));
      let lastY = 0;
      for (let i = 0; i < n; i += step) {
        const x = sample[i];
        ctx.lineTo(f.sx(x), f.sy(lastY));
        lastY = (i + 1) / n;
        ctx.lineTo(f.sx(x), f.sy(lastY));
      }
      ctx.lineTo(f.sx(xMax), f.sy(1));
      ctx.stroke();
      // Theoretical CDF
      ctx.strokeStyle = curveColor;
      ctx.lineWidth = 2.2;
      ctx.setLineDash([6, 4]);
      ctx.beginPath();
      for (let i = 0; i <= 300; i++) {
        const x = (i / 300) * xMax;
        const px = f.sx(x), py = f.sy(cdf(x));
        if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
      }
      ctx.stroke();
      ctx.setLineDash([]);
      // KS location marker
      if (opts.ks) {
        let best = 0, bestX = 0, bestE = 0, bestF = 0;
        for (let i = 0; i < n; i++) {
          const Fv = cdf(sample[i]);
          const a = Math.abs((i + 1) / n - Fv), b = Math.abs(Fv - i / n);
          if (a > best) { best = a; bestX = sample[i]; bestE = (i + 1) / n; bestF = Fv; }
          if (b > best) { best = b; bestX = sample[i]; bestE = i / n; bestF = Fv; }
        }
        ctx.strokeStyle = colors.rose;
        ctx.lineWidth = 2;
        ctx.beginPath(); ctx.moveTo(f.sx(bestX), f.sy(bestE)); ctx.lineTo(f.sx(bestX), f.sy(bestF)); ctx.stroke();
      }
      ctx.restore();
      drawLegend(ctx, [
        { label: 'Empirical CDF F̂ₙ(x)', color: barStroke },
        { label: opts.theoryCdfLabel, color: curveColor, dash: [6, 4] },
        { label: 'KS distance Dₙ', color: colors.rose }
      ], f.padL + f.plotW - 170, f.padT + f.plotH - 50, colors);
    }
  }

  function renderCountsPanel(canvas, sim) {
    if (!canvas || !sim) return;
    const { ctx, width, height } = setupHiDpiCanvas(canvas);
    const colors = getThemeColors();
    ctx.clearRect(0, 0, width, height);

    const mu = sim.lambda * sim.T;
    const lo = Math.max(0, Math.floor(mu - 4.5 * Math.sqrt(mu) - 1));
    const hi = Math.max(sim.countFreq.length - 1, Math.ceil(mu + 4.5 * Math.sqrt(mu) + 1));
    let peak = 0;
    for (let j = lo; j <= hi; j++) {
      const e = j < sim.countFreq.length ? sim.countFreq[j] / sim.M : 0;
      peak = Math.max(peak, e, poissonPmf(j, mu));
    }
    const vp = { xMin: lo - 0.7, xMax: hi + 0.7, yMin: 0, yMax: peak * 1.18 || 1 };
    const f = drawFrame(ctx, width, height, vp, colors, {
      x: 'Number of arrivals n in [0, T]', xFmt: v => Math.round(v).toString(), yFmt: v => v.toFixed(2)
    });
    ctx.save();
    ctx.beginPath(); ctx.rect(f.padL, f.padT, f.plotW, f.plotH); ctx.clip();
    const unit = f.plotW / (vp.xMax - vp.xMin);
    const bw = Math.max(1.5, unit * 0.62);
    for (let j = lo; j <= hi; j++) {
      const e = j < sim.countFreq.length ? sim.countFreq[j] / sim.M : 0;
      const px = f.sx(j);
      ctx.fillStyle = colors.emeraldFill;
      ctx.fillRect(px - bw / 2, f.sy(e), bw, f.sy(0) - f.sy(e));
      ctx.strokeStyle = colors.emerald;
      ctx.lineWidth = 0.8;
      ctx.strokeRect(px - bw / 2, f.sy(e), bw, f.sy(0) - f.sy(e));
    }
    // Theoretical pmf as lollipops
    ctx.strokeStyle = colors.orange;
    ctx.fillStyle = colors.orange;
    ctx.lineWidth = 1.6;
    for (let j = lo; j <= hi; j++) {
      const p = poissonPmf(j, mu);
      const px = f.sx(j);
      ctx.beginPath(); ctx.moveTo(px, f.sy(0)); ctx.lineTo(px, f.sy(p)); ctx.stroke();
      ctx.beginPath(); ctx.arc(px, f.sy(p), Math.min(3.6, Math.max(2, unit * 0.18)), 0, Math.PI * 2); ctx.fill();
    }
    ctx.restore();
    drawLegend(ctx, [
      { label: 'Empirical frequency of N(T)', color: colors.emerald, kind: 'box' },
      { label: `Poisson(λT = ${mu.toFixed(2)}) pmf`, color: colors.orange }
    ], f.padL + f.plotW - 190, f.padT + 12, colors);
  }

  // ---- Part 2 renderers ----

  function computeViewport(points, extraY = []) {
    let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    for (const [x, y] of points) {
      if (x < minX) minX = x; if (x > maxX) maxX = x;
      if (y < minY) minY = y; if (y > maxY) maxY = y;
    }
    for (const y of extraY) {
      if (Number.isFinite(y)) { if (y < minY) minY = y; if (y > maxY) maxY = y; }
    }
    const spanX = Math.max(1e-4, maxX - minX);
    const spanY = Math.max(1e-4, maxY - minY);
    return { xMin: minX - spanX * 0.08, xMax: maxX + spanX * 0.08, yMin: minY - spanY * 0.12, yMax: maxY + spanY * 0.12 };
  }

  function renderFitCanvas(canvas, an, options = {}) {
    if (!canvas || !an) return;
    const { ctx, width, height } = setupHiDpiCanvas(canvas);
    const colors = getThemeColors();
    ctx.clearRect(0, 0, width, height);

    const vp = computeViewport(an.points);
    const f = drawFrame(ctx, width, height, vp, colors, { x: options.varX || 'x' });
    canvas._viewport = { padL: f.padL, padT: f.padT, plotW: f.plotW, plotH: f.plotH, ...vp };

    ctx.save();
    ctx.beginPath(); ctx.rect(f.padL, f.padT, f.plotW, f.plotH); ctx.clip();

    // Mean line ȳ
    ctx.strokeStyle = colors.textMuted;
    ctx.lineWidth = 1;
    ctx.setLineDash([2, 4]);
    ctx.beginPath(); ctx.moveTo(f.padL, f.sy(an.meanY)); ctx.lineTo(f.padL + f.plotW, f.sy(an.meanY)); ctx.stroke();
    ctx.setLineDash([]);

    // Residuals of the parabola
    if (options.showResiduals) {
      ctx.strokeStyle = colors.emerald;
      ctx.globalAlpha = 0.6;
      ctx.lineWidth = 1.3;
      ctx.setLineDash([3, 2]);
      for (const row of an.rows) {
        ctx.beginPath(); ctx.moveTo(f.sx(row.x), f.sy(row.y)); ctx.lineTo(f.sx(row.x), f.sy(row.yQuad)); ctx.stroke();
      }
      ctx.setLineDash([]);
      ctx.globalAlpha = 1;
    }

    // Linear fit
    if (options.showLinear) {
      ctx.strokeStyle = colors.indigo;
      ctx.lineWidth = 2;
      ctx.setLineDash([7, 5]);
      ctx.beginPath();
      ctx.moveTo(f.sx(vp.xMin), f.sy(an.aLin + an.bLin * vp.xMin));
      ctx.lineTo(f.sx(vp.xMax), f.sy(an.aLin + an.bLin * vp.xMax));
      ctx.stroke();
      ctx.setLineDash([]);
    }

    // Parabola
    if (options.showQuadratic) {
      ctx.strokeStyle = colors.emerald;
      ctx.lineWidth = 2.6;
      ctx.beginPath();
      for (let i = 0; i <= 300; i++) {
        const x = vp.xMin + (i / 300) * (vp.xMax - vp.xMin);
        const y = an.b0 + an.b1 * x + an.b2 * x * x;
        const px = f.sx(x), py = f.sy(y);
        if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
      }
      ctx.stroke();
      if (Number.isFinite(an.vertexX) && an.vertexX >= vp.xMin && an.vertexX <= vp.xMax) {
        ctx.fillStyle = colors.amber;
        ctx.beginPath(); ctx.arc(f.sx(an.vertexX), f.sy(an.vertexY), 5, 0, Math.PI * 2); ctx.fill();
      }
    }

    // Points
    ctx.fillStyle = colors.point;
    for (const [x, y] of an.points) {
      ctx.beginPath(); ctx.arc(f.sx(x), f.sy(y), 3.6, 0, Math.PI * 2); ctx.fill();
    }
    ctx.restore();

    drawLegend(ctx, [
      { label: 'Parabola ŷ = b₀ + b₁x + b₂x²', color: colors.emerald },
      { label: 'Straight line ŷ = a + bx', color: colors.indigo, dash: [7, 5] },
      { label: 'Mean ȳ / vertex', color: colors.amber }
    ], f.padL + 10, f.padT + 12, colors);
  }

  function renderResidualCanvas(canvas, an) {
    if (!canvas || !an) return;
    const { ctx, width, height } = setupHiDpiCanvas(canvas);
    const colors = getThemeColors();
    ctx.clearRect(0, 0, width, height);

    let maxAbs = 0;
    for (const row of an.rows) maxAbs = Math.max(maxAbs, Math.abs(row.eLin), Math.abs(row.eQuad));
    maxAbs = maxAbs || 1;
    const vpPts = computeViewport(an.points);
    const vp = { xMin: vpPts.xMin, xMax: vpPts.xMax, yMin: -maxAbs * 1.2, yMax: maxAbs * 1.2 };
    const f = drawFrame(ctx, width, height, vp, colors, { x: 'x  (residual eᵢ = yᵢ − ŷᵢ)' });

    ctx.save();
    ctx.beginPath(); ctx.rect(f.padL, f.padT, f.plotW, f.plotH); ctx.clip();
    ctx.strokeStyle = colors.textMuted;
    ctx.lineWidth = 1.2;
    ctx.beginPath(); ctx.moveTo(f.padL, f.sy(0)); ctx.lineTo(f.padL + f.plotW, f.sy(0)); ctx.stroke();

    // Smooth curvature trace of linear residuals: e_lin(x) = (b0 + b1x + b2x²) - (a + bx)
    ctx.strokeStyle = colors.indigo;
    ctx.globalAlpha = 0.5;
    ctx.lineWidth = 1.6;
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    for (let i = 0; i <= 200; i++) {
      const x = vp.xMin + (i / 200) * (vp.xMax - vp.xMin);
      const y = (an.b0 + an.b1 * x + an.b2 * x * x) - (an.aLin + an.bLin * x);
      if (i === 0) ctx.moveTo(f.sx(x), f.sy(y)); else ctx.lineTo(f.sx(x), f.sy(y));
    }
    ctx.stroke();
    ctx.setLineDash([]);
    ctx.globalAlpha = 1;

    for (const row of an.rows) {
      ctx.fillStyle = colors.indigo;
      ctx.beginPath(); ctx.arc(f.sx(row.x) - 2, f.sy(row.eLin), 3.4, 0, Math.PI * 2); ctx.fill();
      ctx.fillStyle = colors.emerald;
      ctx.fillRect(f.sx(row.x) + 2 - 3, f.sy(row.eQuad) - 3, 6, 6);
    }
    ctx.restore();

    drawLegend(ctx, [
      { label: 'Linear residuals e_lin', color: colors.indigo, kind: 'box' },
      { label: 'Parabolic residuals e_quad', color: colors.emerald, kind: 'box' },
      { label: 'Systematic curvature (ŷ_quad − ŷ_lin)', color: colors.indigo, dash: [4, 4] }
    ], f.padL + 10, f.padT + 12, colors);
  }

  // =========================================================================
  // PUBLIC API EXPORT
  // =========================================================================

  window.Hw10Engine = {
    createRng,
    expPdf, expCdf, erlangPdf, erlangCdf, poissonPmf, fSurvival,
    simulatePoisson,
    renderSamplePaths, renderContinuousPanel, renderCountsPanel,
    PRESET_DATASETS,
    parseBivariateText,
    generateQuadraticDataset,
    analyzeQuadratic,
    renderFitCanvas,
    renderResidualCanvas
  };

})(window);
