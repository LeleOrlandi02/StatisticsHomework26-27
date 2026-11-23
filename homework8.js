/**
 * HMWK 8 — Modes of Convergence & Bayesian Statistical Inference
 * High-Performance Computational Engine & Hi-DPI Visualizations
 * Author: Emanuele Orlandi (ID: 2021953)
 */

(function (window) {
  'use strict';

  // =========================================================================
  // MATHEMATICAL & STATISTICAL UTILITIES
  // =========================================================================

  /**
   * Log-gamma function ln(Gamma(x)) via Lanczos approximation (g=5, n=7)
   */
  function logGamma(x) {
    if (x <= 0) return 0;
    const p = [
      676.5203681218851,
      -1259.1392167224028,
      771.32342877765313,
      -176.61502916214059,
      12.507343278686905,
      -0.13857109585652026,
      9.9843695780195716e-6,
      1.5056327351493116e-7
    ];
    let y = x;
    if (y < 0.5) {
      return Math.log(Math.PI / Math.sin(Math.PI * y)) - logGamma(1 - y);
    }
    y -= 1;
    let a = 0.99999999999980993;
    for (let i = 0; i < p.length; i++) {
      a += p[i] / (y + i + 1);
    }
    const t = y + p.length - 0.5;
    return 0.5 * Math.log(2 * Math.PI) + (y + 0.5) * Math.log(t) - t + Math.log(a);
  }

  /**
   * Log-Beta function ln(B(a, b)) = ln(Gamma(a)) + ln(Gamma(b)) - ln(Gamma(a + b))
   */
  function logBeta(a, b) {
    return logGamma(a) + logGamma(b) - logGamma(a + b);
  }

  /**
   * Probability Density Function of Beta(a, b) distribution at theta in (0, 1)
   */
  function betaPdf(theta, a, b) {
    if (theta <= 0.0 || theta >= 1.0) return 0.0;
    if (a <= 0 || b <= 0) return 0.0;
    const logVal = (a - 1) * Math.log(theta) + (b - 1) * Math.log(1 - theta) - logBeta(a, b);
    return Math.exp(logVal);
  }

  /**
   * Regularized Incomplete Beta function I_x(a, b) via continued fraction (Betacf)
   */
  function incompleteBeta(x, a, b) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;

    // Use symmetry transformation if x > (a + 1)/(a + b + 2)
    if (x > (a + 1.0) / (a + b + 2.0)) {
      return 1.0 - incompleteBeta(1.0 - x, b, a);
    }

    const front = Math.exp(a * Math.log(x) + b * Math.log(1.0 - x) - logBeta(a, b)) / a;

    // Lentz continued fraction
    const maxIter = 200;
    const eps = 1e-15;
    let c = 1.0;
    let d = 1.0 - (a + b) * x / (a + 1.0);
    if (Math.abs(d) < 1e-30) d = 1e-30;
    d = 1.0 / d;
    let h = d;

    for (let m = 1; m <= maxIter; m++) {
      const m2 = 2 * m;
      // Numerator for 2m
      let num = m * (b - m) * x / ((a + m2 - 1.0) * (a + m2));
      d = 1.0 + num * d;
      if (Math.abs(d) < 1e-30) d = 1e-30;
      c = 1.0 + num / c;
      if (Math.abs(c) < 1e-30) c = 1e-30;
      d = 1.0 / d;
      h *= d * c;

      // Numerator for 2m + 1
      num = -(a + m) * (a + b + m) * x / ((a + m2) * (a + m2 + 1.0));
      d = 1.0 + num * d;
      if (Math.abs(d) < 1e-30) d = 1e-30;
      c = 1.0 + num / c;
      if (Math.abs(c) < 1e-30) c = 1e-30;
      d = 1.0 / d;
      const delta = d * c;
      h *= delta;

      if (Math.abs(delta - 1.0) < eps) break;
    }

    return front * h;
  }

  /**
   * Beta distribution quantile function (inverse CDF) via bisection & Newton-Raphson
   */
  function betaQuantile(p, a, b) {
    if (p <= 0.0) return 0.0;
    if (p >= 1.0) return 1.0;

    // Initial guess via mean
    let low = 0.0;
    let high = 1.0;
    let x = a / (a + b);

    // Initial bisection refinement
    for (let i = 0; i < 15; i++) {
      const mid = 0.5 * (low + high);
      const cdfVal = incompleteBeta(mid, a, b);
      if (cdfVal < p) low = mid;
      else high = mid;
      x = mid;
    }

    // Newton-Raphson refinement
    for (let iter = 0; iter < 12; iter++) {
      const cdfVal = incompleteBeta(x, a, b);
      const pdfVal = betaPdf(x, a, b);
      if (pdfVal < 1e-20) break;
      const diff = cdfVal - p;
      if (Math.abs(diff) < 1e-12) break;
      const step = diff / pdfVal;
      x = Math.max(1e-6, Math.min(1.0 - 1e-6, x - step));
    }
    return x;
  }

  // =========================================================================
  // SIMULATION ENGINES
  // =========================================================================

  /**
   * Generates sample paths for the convergence simulator:
   * S_n / n^alpha where S_n = sum_{i=1}^n (X_i - mu)
   *
   * @param {number} m Number of Monte Carlo trajectories
   * @param {number} n Total steps
   * @param {number} alpha Normalization exponent (0.0 to 1.0)
   * @param {string} dist Distribution of X_i ('rademacher', 'bernoulli', 'uniform')
   */
  function simulateConvergencePaths(m = 25, n = 500, alpha = 0.5, dist = 'rademacher') {
    const trajectories = [];
    const varianceHistory = new Float64Array(n + 1);
    const meanHistory = new Float64Array(n + 1);

    // Theoretical distribution properties
    let mu = 0.0;
    let sigma2 = 1.0;
    let sampler;

    if (dist === 'rademacher') {
      mu = 0.0;
      sigma2 = 1.0;
      sampler = () => (Math.random() < 0.5 ? 1.0 : -1.0);
    } else if (dist === 'bernoulli') {
      const p = 0.5;
      mu = p;
      sigma2 = p * (1 - p); // 0.25
      sampler = () => (Math.random() < p ? 1.0 : 0.0);
    } else {
      // Uniform on [0, 1]
      mu = 0.5;
      sigma2 = 1.0 / 12.0;
      sampler = () => Math.random();
    }

    const sigma = Math.sqrt(sigma2);

    for (let t = 0; t < m; t++) {
      const path = new Float64Array(n + 1);
      path[0] = 0.0;
      let sum = 0.0;

      for (let i = 1; i <= n; i++) {
        const x = sampler();
        sum += (x - mu);
        const normFactor = Math.pow(i, alpha);
        path[i] = sum / normFactor;
      }
      trajectories.push(path);
    }

    // Compute cross-trajectory empirical mean and variance at each step i
    for (let i = 1; i <= n; i++) {
      let s = 0.0;
      for (let t = 0; t < m; t++) {
        s += trajectories[t][i];
      }
      const mean = s / m;
      meanHistory[i] = mean;

      let ss = 0.0;
      for (let t = 0; t < m; t++) {
        const d = trajectories[t][i] - mean;
        ss += d * d;
      }
      varianceHistory[i] = m > 1 ? ss / (m - 1) : 0.0;
    }

    // Theoretical variance scaling: Var((S_n - n*mu)/n^alpha) = n * sigma2 / n^(2*alpha) = n^(1 - 2*alpha) * sigma2
    const finalStep = n;
    const empiricalFinalVar = varianceHistory[finalStep];
    const theoreticalFinalVar = Math.pow(finalStep, 1.0 - 2.0 * alpha) * sigma2;

    return {
      m: m,
      n: n,
      alpha: alpha,
      dist: dist,
      mu: mu,
      sigma: sigma,
      sigma2: sigma2,
      trajectories: trajectories,
      meanHistory: meanHistory,
      varianceHistory: varianceHistory,
      empiricalFinalVar: empiricalFinalVar,
      theoreticalFinalVar: theoreticalFinalVar
    };
  }

  /**
   * Generates the "Typewriter Sequence" counterexample:
   * A classic sequence of random variables on [0, 1] that converges in probability to 0
   * and in L2 to 0, but DIVERGES almost surely at every point omega.
   *
   * Formally: X_{k, j}(omega) = 1 if omega in [(j-1)/2^k, j/2^k], else 0,
   * indexed linearly by n = 2^k + j - 1.
   */
  function simulateTypewriterSequence(nSteps = 63, omegaVal = 0.35) {
    const history = [];
    let n = 1;
    let k = 1; // Stage / power of 2

    while (n <= nSteps) {
      const numIntervals = Math.pow(2, k);
      for (let j = 1; j <= numIntervals && n <= nSteps; j++) {
        const left = (j - 1) / numIntervals;
        const right = j / numIntervals;
        const width = 1.0 / numIntervals;
        const valueAtOmega = (omegaVal >= left && omegaVal < right) ? 1.0 : 0.0;

        history.push({
          n: n,
          k: k,
          j: j,
          left: left,
          right: right,
          width: width, // P(|X_n - 0| >= epsilon) = width -> 0
          valueAtOmega: valueAtOmega,
          l2Norm: Math.sqrt(width) // E[|X_n|^2] = width -> 0
        });
        n++;
      }
      k++;
    }

    return {
      omegaVal: omegaVal,
      history: history
    };
  }

  /**
   * Computes exact Bayesian Beta-Binomial conjugate update:
   * Prior: Beta(alpha_0, beta_0)
   * Data: k successes in n trials
   * Likelihood: L(theta; k, n) proportional to theta^k (1 - theta)^(n - k)
   * Posterior: Beta(alpha_post, beta_post) where alpha_post = alpha_0 + k, beta_post = beta_0 + n - k
   */
  function computeBayesianBetaBinomial(alpha0, beta0, nTrials, kSuccesses) {
    const alphaPost = alpha0 + kSuccesses;
    const betaPost = beta0 + (nTrials - kSuccesses);

    // Prior moments
    const priorMean = alpha0 / (alpha0 + beta0);
    const priorMode = (alpha0 > 1 && beta0 > 1) ? (alpha0 - 1) / (alpha0 + beta0 - 2) : (alpha0 === 1 && beta0 === 1 ? 0.5 : (alpha0 < 1 ? 0.0 : 1.0));
    const priorVar = (alpha0 * beta0) / (Math.pow(alpha0 + beta0, 2) * (alpha0 + beta0 + 1));
    const priorCI = [betaQuantile(0.025, alpha0, beta0), betaQuantile(0.975, alpha0, beta0)];

    // Likelihood moments (MLE)
    const mle = nTrials > 0 ? kSuccesses / nTrials : 0.5;
    const mleSe = nTrials > 0 ? Math.sqrt((mle * (1 - mle)) / nTrials) : 0.0;

    // Posterior moments
    const postMean = alphaPost / (alphaPost + betaPost);
    const postMode = (alphaPost > 1 && betaPost > 1) ? (alphaPost - 1) / (alphaPost + betaPost - 2) : postMean;
    const postVar = (alphaPost * betaPost) / (Math.pow(alphaPost + betaPost, 2) * (alphaPost + betaPost + 1));
    const postCI = [betaQuantile(0.025, alphaPost, betaPost), betaQuantile(0.975, alphaPost, betaPost)];

    // Weight of prior vs data in posterior mean:
    // E[theta | D] = (alpha0 + k)/(alpha0 + beta0 + n) = w * priorMean + (1 - w) * mle
    const effectiveSampleSize = alpha0 + beta0;
    const priorWeight = effectiveSampleSize / (effectiveSampleSize + nTrials);
    const dataWeight = nTrials / (effectiveSampleSize + nTrials);

    return {
      alpha0: alpha0,
      beta0: beta0,
      nTrials: nTrials,
      kSuccesses: kSuccesses,
      alphaPost: alphaPost,
      betaPost: betaPost,
      priorMean: priorMean,
      priorMode: priorMode,
      priorVar: priorVar,
      priorCI: priorCI,
      mle: mle,
      mleSe: mleSe,
      postMean: postMean,
      postMode: postMode,
      postVar: postVar,
      postCI: postCI,
      effectiveSampleSize: effectiveSampleSize,
      priorWeight: priorWeight,
      dataWeight: dataWeight
    };
  }

  // =========================================================================
  // HIGH-DPI CANVAS RENDERING ENGINES
  // =========================================================================

  function setupHiDpiCanvas(canvas) {
    const dpr = window.devicePixelRatio || 1;
    const rect = canvas.getBoundingClientRect();
    const displayWidth = Math.floor(rect.width);
    const displayHeight = Math.floor(rect.height);

    if (canvas.width !== displayWidth * dpr || canvas.height !== displayHeight * dpr) {
      canvas.width = displayWidth * dpr;
      canvas.height = displayHeight * dpr;
    }
    const ctx = canvas.getContext('2d');
    ctx.resetTransform?.();
    ctx.scale(dpr, dpr);
    return { ctx, width: displayWidth, height: displayHeight };
  }

  function getThemeColors() {
    const isDark = document.documentElement.classList.contains('dark') ||
                   (!document.documentElement.classList.contains('light') &&
                    window.matchMedia('(prefers-color-scheme: dark)').matches);
    return {
      isDark: isDark,
      bgCard: isDark ? '#1a1f2e' : '#ffffff',
      bgSecondary: isDark ? '#131825' : '#f8fafc',
      borderSubtle: isDark ? 'rgba(255, 255, 255, 0.08)' : 'rgba(0, 0, 0, 0.08)',
      textMain: isDark ? '#f1f5f9' : '#0f172a',
      textMuted: isDark ? '#94a3b8' : '#64748b',
      accentPrimary: isDark ? '#818cf8' : '#4f46e5',
      accentGlow: isDark ? 'rgba(129, 140, 248, 0.25)' : 'rgba(79, 70, 229, 0.2)',
      statusOk: isDark ? '#34d399' : '#10b981',
      statusWarn: isDark ? '#fbbf24' : '#f59e0b',
      statusDanger: isDark ? '#f87171' : '#ef4444',
      priorBlue: isDark ? '#60a5fa' : '#2563eb',
      likelihoodOrange: isDark ? '#fb923c' : '#ea580c',
      posteriorGreen: isDark ? '#34d399' : '#059669'
    };
  }

  /**
   * Renders the Convergence Trajectories & Scaling Bounds Canvas
   */
  function renderConvergenceCanvas(canvas, simData) {
    if (!canvas || !simData) return;
    const { ctx, width, height } = setupHiDpiCanvas(canvas);
    const colors = getThemeColors();

    ctx.clearRect(0, 0, width, height);

    const { n, alpha, trajectories, sigma } = simData;

    const padL = 50;
    const padR = 25;
    const padT = 30;
    const padB = 40;

    const plotW = width - padL - padR;
    const plotH = height - padT - padB;

    // Determine Y range dynamically
    let maxAbsY = 1.0;
    for (let t = 0; t < trajectories.length; t++) {
      const p = trajectories[t];
      for (let i = 1; i <= n; i++) {
        const v = Math.abs(p[i]);
        if (v > maxAbsY) maxAbsY = v;
      }
    }
    // Set a sensible clamped max
    maxAbsY = Math.max(2.5, Math.min(100.0, maxAbsY * 1.08));

    function toScreenX(step) {
      return padL + (step / n) * plotW;
    }
    function toScreenY(val) {
      return padT + plotH / 2 - (val / maxAbsY) * (plotH / 2);
    }

    // Grid lines & Zero Axis
    ctx.strokeStyle = colors.borderSubtle;
    ctx.lineWidth = 1;
    ctx.setLineDash([3, 3]);

    const yTicks = [-maxAbsY * 0.8, -maxAbsY * 0.4, 0, maxAbsY * 0.4, maxAbsY * 0.8];
    ctx.font = '10px "JetBrains Mono", monospace';
    ctx.fillStyle = colors.textMuted;
    ctx.textAlign = 'right';
    ctx.textBaseline = 'middle';

    yTicks.forEach(val => {
      const sy = toScreenY(val);
      ctx.beginPath();
      ctx.moveTo(padL, sy);
      ctx.lineTo(padL + plotW, sy);
      ctx.stroke();
      ctx.fillText(val.toFixed(1), padL - 8, sy);
    });

    const xTicks = [0, Math.floor(n * 0.25), Math.floor(n * 0.5), Math.floor(n * 0.75), n];
    ctx.textAlign = 'center';
    ctx.textBaseline = 'top';
    xTicks.forEach(step => {
      const sx = toScreenX(step);
      ctx.beginPath();
      ctx.moveTo(sx, padT);
      ctx.lineTo(sx, padT + plotH);
      ctx.stroke();
      ctx.fillText(`n=${step}`, sx, padT + plotH + 6);
    });
    ctx.setLineDash([]);

    // Solid Zero Reference Axis
    ctx.strokeStyle = colors.textMuted;
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    ctx.moveTo(padL, toScreenY(0));
    ctx.lineTo(padL + plotW, toScreenY(0));
    ctx.stroke();

    // Theoretical Envelope: +/- 1.96 * sigma * n^(0.5 - alpha)
    ctx.save();
    ctx.fillStyle = colors.isDark ? 'rgba(129, 140, 248, 0.08)' : 'rgba(79, 70, 229, 0.06)';
    ctx.strokeStyle = colors.accentPrimary;
    ctx.lineWidth = 1.5;
    ctx.setLineDash([4, 4]);

    ctx.beginPath();
    for (let i = 1; i <= n; i++) {
      const bound = 1.96 * sigma * Math.pow(i, 0.5 - alpha);
      const sx = toScreenX(i);
      const sy = Math.max(padT, Math.min(padT + plotH, toScreenY(bound)));
      if (i === 1) ctx.moveTo(sx, sy);
      else ctx.lineTo(sx, sy);
    }
    for (let i = n; i >= 1; i--) {
      const bound = -1.96 * sigma * Math.pow(i, 0.5 - alpha);
      const sx = toScreenX(i);
      const sy = Math.max(padT, Math.min(padT + plotH, toScreenY(bound)));
      ctx.lineTo(sx, sy);
    }
    ctx.closePath();
    ctx.fill();
    ctx.stroke();
    ctx.restore();

    // Draw individual Monte Carlo trajectories
    for (let t = 0; t < trajectories.length; t++) {
      const p = trajectories[t];
      ctx.beginPath();
      // Highlight first path
      if (t === 0) {
        ctx.strokeStyle = colors.statusWarn;
        ctx.lineWidth = 2.4;
      } else {
        ctx.strokeStyle = colors.isDark ? 'rgba(148, 163, 184, 0.28)' : 'rgba(100, 116, 139, 0.25)';
        ctx.lineWidth = 1.0;
      }

      for (let i = 0; i <= n; i++) {
        const sx = toScreenX(i);
        const sy = Math.max(padT, Math.min(padT + plotH, toScreenY(p[i])));
        if (i === 0) ctx.moveTo(sx, sy);
        else ctx.lineTo(sx, sy);
      }
      ctx.stroke();
    }

    // Legend
    ctx.save();
    const legX = padL + 12, legY = padT + 6;
    ctx.fillStyle = colors.bgCard;
    ctx.strokeStyle = colors.borderSubtle;
    ctx.beginPath();
    ctx.roundRect?.(legX, legY, 250, 48, 6) || ctx.rect(legX, legY, 250, 48);
    ctx.fill();
    ctx.stroke();

    ctx.font = '10px Inter, sans-serif';
    ctx.textAlign = 'left';
    ctx.textBaseline = 'middle';

    ctx.strokeStyle = colors.accentPrimary;
    ctx.lineWidth = 1.5;
    ctx.setLineDash([4, 4]);
    ctx.beginPath(); ctx.moveTo(legX + 8, legY + 14); ctx.lineTo(legX + 22, legY + 14); ctx.stroke();
    ctx.fillStyle = colors.textMain;
    ctx.fillText(`Theoretical 95% Envelope (±1.96·σ·n^(0.5-α))`, legX + 28, legY + 14);

    ctx.setLineDash([]);
    ctx.strokeStyle = colors.statusWarn;
    ctx.lineWidth = 2;
    ctx.beginPath(); ctx.moveTo(legX + 8, legY + 32); ctx.lineTo(legX + 22, legY + 32); ctx.stroke();
    ctx.fillText(`Simulated Path (${trajectories.length} trajectories)`, legX + 28, legY + 32);
    ctx.restore();
  }

  /**
   * Renders the Bayesian Prior, Likelihood, and Posterior Distributions Canvas
   */
  function renderBayesianCanvas(canvas, bayesData) {
    if (!canvas || !bayesData) return;
    const { ctx, width, height } = setupHiDpiCanvas(canvas);
    const colors = getThemeColors();

    ctx.clearRect(0, 0, width, height);

    const { alpha0, beta0, alphaPost, betaPost, nTrials, kSuccesses, postMean, postCI } = bayesData;

    const padL = 45;
    const padR = 25;
    const padT = 30;
    const padB = 40;

    const plotW = width - padL - padR;
    const plotH = height - padT - padB;

    // Normalizing likelihood for comparison: scale likelihood to have unit integral (Beta(k+1, n-k+1))
    const likAlpha = kSuccesses + 1.0;
    const likBeta = (nTrials - kSuccesses) + 1.0;

    // Find peak density across [0, 1] to set Y scale
    let yMax = 1.5;
    const samplePts = 300;
    for (let i = 1; i < samplePts; i++) {
      const th = i / samplePts;
      const fPrior = betaPdf(th, alpha0, beta0);
      const fPost = betaPdf(th, alphaPost, betaPost);
      const fLik = (nTrials > 0) ? betaPdf(th, likAlpha, likBeta) : 0;
      if (fPrior > yMax) yMax = fPrior;
      if (fPost > yMax) yMax = fPost;
      if (fLik > yMax) yMax = fLik;
    }
    yMax = Math.min(25.0, yMax * 1.15);

    function toScreenX(th) {
      return padL + th * plotW;
    }
    function toScreenY(density) {
      return padT + plotH - (density / yMax) * plotH;
    }

    // Grid lines
    ctx.strokeStyle = colors.borderSubtle;
    ctx.lineWidth = 1;
    ctx.setLineDash([3, 3]);

    for (let th = 0.0; th <= 1.05; th += 0.2) {
      const sx = toScreenX(th);
      ctx.beginPath();
      ctx.moveTo(sx, padT);
      ctx.lineTo(sx, padT + plotH);
      ctx.stroke();

      ctx.font = '10px "JetBrains Mono", monospace';
      ctx.fillStyle = colors.textMuted;
      ctx.textAlign = 'center';
      ctx.textBaseline = 'top';
      ctx.fillText(th.toFixed(1), sx, padT + plotH + 6);
    }
    ctx.setLineDash([]);

    // 1. Shaded 95% Credible Interval under Posterior
    ctx.save();
    ctx.beginPath();
    const sxCILeft = toScreenX(postCI[0]);
    ctx.moveTo(sxCILeft, toScreenY(0));
    const ciSteps = 100;
    for (let s = 0; s <= ciSteps; s++) {
      const th = postCI[0] + (s / ciSteps) * (postCI[1] - postCI[0]);
      const dens = betaPdf(th, alphaPost, betaPost);
      ctx.lineTo(toScreenX(th), toScreenY(dens));
    }
    ctx.lineTo(toScreenX(postCI[1]), toScreenY(0));
    ctx.closePath();
    ctx.fillStyle = colors.isDark ? 'rgba(52, 211, 153, 0.18)' : 'rgba(5, 150, 105, 0.15)';
    ctx.fill();
    ctx.restore();

    // 2. Curve 1: Prior Density p(theta)
    ctx.strokeStyle = colors.priorBlue;
    ctx.lineWidth = 2.0;
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    for (let i = 1; i < samplePts; i++) {
      const th = i / samplePts;
      const dens = betaPdf(th, alpha0, beta0);
      const sx = toScreenX(th);
      const sy = Math.max(padT, toScreenY(dens));
      if (i === 1) ctx.moveTo(sx, sy);
      else ctx.lineTo(sx, sy);
    }
    ctx.stroke();

    // 3. Curve 2: Normalized Likelihood L(theta; D)
    if (nTrials > 0) {
      ctx.strokeStyle = colors.likelihoodOrange;
      ctx.lineWidth = 2.0;
      ctx.setLineDash([2, 2]);
      ctx.beginPath();
      for (let i = 1; i < samplePts; i++) {
        const th = i / samplePts;
        const dens = betaPdf(th, likAlpha, likBeta);
        const sx = toScreenX(th);
        const sy = Math.max(padT, toScreenY(dens));
        if (i === 1) ctx.moveTo(sx, sy);
        else ctx.lineTo(sx, sy);
      }
      ctx.stroke();
    }

    // 4. Curve 3: Posterior Density p(theta | D)
    ctx.strokeStyle = colors.posteriorGreen;
    ctx.lineWidth = 3.0;
    ctx.setLineDash([]);
    ctx.beginPath();
    for (let i = 1; i < samplePts; i++) {
      const th = i / samplePts;
      const dens = betaPdf(th, alphaPost, betaPost);
      const sx = toScreenX(th);
      const sy = Math.max(padT, toScreenY(dens));
      if (i === 1) ctx.moveTo(sx, sy);
      else ctx.lineTo(sx, sy);
    }
    ctx.stroke();

    // Posterior Mean Indicator Line
    const sxMean = toScreenX(postMean);
    ctx.strokeStyle = colors.posteriorGreen;
    ctx.lineWidth = 1.5;
    ctx.setLineDash([3, 3]);
    ctx.beginPath();
    ctx.moveTo(sxMean, padT);
    ctx.lineTo(sxMean, padT + plotH);
    ctx.stroke();
    ctx.setLineDash([]);

    ctx.font = '600 10px Inter, sans-serif';
    ctx.fillStyle = colors.posteriorGreen;
    ctx.textAlign = 'center';
    ctx.fillText(`E[θ|D] = ${postMean.toFixed(3)}`, sxMean, padT + 8);

    // Axis Labels
    ctx.font = '600 11px Inter, sans-serif';
    ctx.fillStyle = colors.textMuted;
    ctx.textAlign = 'center';
    ctx.fillText('Parameter Space θ ∈ [0, 1]', padL + plotW / 2, height - 8);

    // Legend
    ctx.save();
    const legW = 210, legH = 68;
    const legX = padL + 10, legY = padT + 6;
    ctx.fillStyle = colors.bgCard;
    ctx.strokeStyle = colors.borderSubtle;
    ctx.beginPath();
    ctx.roundRect?.(legX, legY, legW, legH, 6) || ctx.rect(legX, legY, legW, legH);
    ctx.fill();
    ctx.stroke();

    ctx.font = '10px Inter, sans-serif';
    ctx.textAlign = 'left';
    ctx.textBaseline = 'middle';

    // Prior
    ctx.strokeStyle = colors.priorBlue;
    ctx.lineWidth = 2;
    ctx.setLineDash([4, 4]);
    ctx.beginPath(); ctx.moveTo(legX + 8, legY + 14); ctx.lineTo(legX + 22, legY + 14); ctx.stroke();
    ctx.fillStyle = colors.textMain;
    ctx.fillText(`Prior: Beta(${alpha0.toFixed(1)}, ${beta0.toFixed(1)})`, legX + 28, legY + 14);

    // Likelihood
    ctx.strokeStyle = colors.likelihoodOrange;
    ctx.lineWidth = 2;
    ctx.setLineDash([2, 2]);
    ctx.beginPath(); ctx.moveTo(legX + 8, legY + 34); ctx.lineTo(legX + 22, legY + 34); ctx.stroke();
    ctx.fillText(`Likelihood: k=${kSuccesses}, n=${nTrials}`, legX + 28, legY + 34);

    // Posterior
    ctx.strokeStyle = colors.posteriorGreen;
    ctx.lineWidth = 3;
    ctx.setLineDash([]);
    ctx.beginPath(); ctx.moveTo(legX + 8, legY + 54); ctx.lineTo(legX + 22, legY + 54); ctx.stroke();
    ctx.fillText(`Posterior: Beta(${alphaPost.toFixed(1)}, ${betaPost.toFixed(1)})`, legX + 28, legY + 54);

    ctx.restore();
  }

  // =========================================================================
  // PUBLIC API EXPORT
  // =========================================================================

  window.Hw8Engine = {
    simulateConvergencePaths: simulateConvergencePaths,
    simulateTypewriterSequence: simulateTypewriterSequence,
    computeBayesianBetaBinomial: computeBayesianBetaBinomial,
    betaPdf: betaPdf,
    betaQuantile: betaQuantile,
    renderConvergenceCanvas: renderConvergenceCanvas,
    renderBayesianCanvas: renderBayesianCanvas,
    setupHiDpiCanvas: setupHiDpiCanvas,
    getThemeColors: getThemeColors
  };

})(window);
