/**
 * HMWK 7 — Statistical Independence & Contingency Table Analysis
 * High-Performance Statistical Engine & Hi-DPI Visualizations
 * Author: Emanuele Orlandi (ID: 2021953)
 */

(function (window) {
  'use strict';

  // =========================================================================
  // MATHEMATICAL UTILITIES & SPECIAL FUNCTIONS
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
   * Regularized lower incomplete gamma function P(s, x) = gamma(s, x) / Gamma(s)
   */
  function lowerIncompleteGamma(s, x) {
    if (x <= 0) return 0.0;
    if (s <= 0) return 0.0;
    let sum = 1.0 / s;
    let term = sum;
    for (let k = 1; k < 250; k++) {
      term *= x / (s + k);
      sum += term;
      if (Math.abs(term / sum) < 1e-15) break;
    }
    return sum * Math.exp(-x + s * Math.log(x) - logGamma(s));
  }

  /**
   * Regularized upper incomplete gamma function Q(s, x) = Gamma(s, x) / Gamma(s)
   * via Legendre continued fraction
   */
  function upperIncompleteGamma(s, x) {
    if (x <= 0) return 1.0;
    if (s <= 0) return 0.0;
    let a0 = 1.0, a1 = x;
    let b0 = 0.0, b1 = 1.0;
    let fac = 1.0;
    let g = 0.0, gold = 0.0;
    for (let n = 1; n < 300; n++) {
      const ana = n - s;
      a0 = (a1 + a0 * ana) * fac;
      b0 = (b1 + b0 * ana) * fac;
      const anf = n * fac;
      a1 = x * a0 + anf * a1;
      b1 = x * b0 + anf * b1;
      if (a1 !== 0) {
        fac = 1.0 / a1;
        g = b1 * fac;
        if (Math.abs((g - gold) / g) < 1e-15) break;
        gold = g;
      }
    }
    return Math.exp(-x + s * Math.log(x) - logGamma(s)) * g;
  }

  /**
   * Chi-Square Cumulative Distribution Function P(X <= chiSq) with df degrees of freedom
   */
  function chiSquareCdf(chiSq, df) {
    if (chiSq <= 0 || df <= 0) return 0.0;
    const s = df / 2.0;
    const x = chiSq / 2.0;
    if (x < s + 1.0) {
      return Math.min(1.0, Math.max(0.0, lowerIncompleteGamma(s, x)));
    } else {
      return Math.min(1.0, Math.max(0.0, 1.0 - upperIncompleteGamma(s, x)));
    }
  }

  /**
   * Chi-Square p-value P(X >= chiSq) = 1 - CDF
   */
  function chiSquarePValue(chiSq, df) {
    if (chiSq <= 0 || df <= 0) return 1.0;
    const s = df / 2.0;
    const x = chiSq / 2.0;
    if (x < s + 1.0) {
      return Math.min(1.0, Math.max(0.0, 1.0 - lowerIncompleteGamma(s, x)));
    } else {
      return Math.min(1.0, Math.max(0.0, upperIncompleteGamma(s, x)));
    }
  }

  /**
   * Chi-Square Probability Density Function
   */
  function chiSquarePdf(x, df) {
    if (x <= 0 || df <= 0) return 0.0;
    const k = df / 2.0;
    const logVal = (k - 1) * Math.log(x) - (x / 2.0) - k * Math.log(2.0) - logGamma(k);
    return Math.exp(logVal);
  }

  /**
   * Numerical Inverse Chi-Square CDF (Quantile function) via Newton-Raphson
   */
  function chiSquareQuantile(p, df) {
    if (p <= 0.0) return 0.0;
    if (p >= 1.0) return Infinity;

    // Wilson-Hilferty initial estimate
    const z = normalQuantile(p);
    const h = 2.0 / (9.0 * df);
    let x = df * Math.pow(Math.max(0.01, 1.0 - h + z * Math.sqrt(h)), 3);

    // Newton-Raphson refinement
    for (let iter = 0; iter < 20; iter++) {
      const cdfVal = chiSquareCdf(x, df);
      const pdfVal = chiSquarePdf(x, df);
      if (pdfVal < 1e-18) break;
      const diff = cdfVal - p;
      if (Math.abs(diff) < 1e-12) break;
      const step = diff / pdfVal;
      x = Math.max(0.0001, x - step);
    }
    return x;
  }

  /**
   * Standard normal quantile via rational approximation
   */
  function normalQuantile(p) {
    if (p <= 0) return -8.0;
    if (p >= 1) return 8.0;
    if (p === 0.5) return 0.0;

    const q = p < 0.5 ? p : 1.0 - p;
    const t = Math.sqrt(-2.0 * Math.log(q));
    // Coefficients for rational approximation
    const c0 = 2.515517, c1 = 0.802853, c2 = 0.010328;
    const d1 = 1.432788, d2 = 0.189269, d3 = 0.001308;
    const num = (c2 * t + c1) * t + c0;
    const den = ((d3 * t + d2) * t + d1) * t + 1.0;
    const x = t - (num / den);
    return p < 0.5 ? -x : x;
  }

  // =========================================================================
  // PRESET BIVARIATE DATASETS
  // =========================================================================

  const PRESET_DATASETS = {
    cybersecurity: {
      id: 'cybersecurity',
      title: 'Cybersecurity Threat Vector vs. Breach Impact',
      variableX: 'Attack Vector',
      variableY: 'Impact Severity',
      description: 'Analysis of 1,250 logged cyber intrusions categorizing threat vector against corporate damage severity. Strong statistical dependence.',
      rows: ['Phishing', 'Ransomware', 'DDoS', 'Insider Threat'],
      cols: ['Critical', 'Moderate', 'Low'],
      matrix: [
        [ 45, 120, 185], // Phishing
        [160,  65,  25], // Ransomware
        [ 30, 140, 180], // DDoS
        [ 95, 110,  95]  // Insider Threat
      ]
    },
    hardware_vendors: {
      id: 'hardware_vendors',
      title: 'Firewall Hardware Vendor vs. Exploit Mechanism',
      variableX: 'Hardware Vendor',
      variableY: 'Exploit Class',
      description: 'Audit of 900 penetration attempts across 3 firewall vendors. Demonstrates true statistical independence (exploit distribution identical across hardware).',
      rows: ['Vendor A (Palo Alto)', 'Vendor B (Fortinet)', 'Vendor C (Cisco)'],
      cols: ['Buffer Overflow', 'SQL Injection', 'Cross-Site Scripting'],
      matrix: [
        [100, 120,  80],
        [102, 118,  80],
        [ 98, 122,  80]
      ]
    },
    clinical_trial: {
      id: 'clinical_trial',
      title: 'Clinical Drug Trial (2 × 2 Contingency)',
      variableX: 'Treatment Group',
      variableY: 'Health Outcome',
      description: 'Classic 2 × 2 randomized medical trial comparing active therapeutic drug against placebo over 500 patient cohorts.',
      rows: ['Active Treatment', 'Placebo Control'],
      cols: ['Fully Recovered', 'Not Recovered'],
      matrix: [
        [195,  55],
        [120, 130]
      ]
    },
    education_tech: {
      id: 'education_tech',
      title: 'Academic Discipline vs. Preferred Learning Modality',
      variableX: 'Field of Study',
      variableY: 'Learning Preference',
      description: 'Survey of 800 university students investigating pedagogical preference by academic specialization. Moderate correlation.',
      rows: ['STEM', 'Humanities', 'Business', 'Fine Arts'],
      cols: ['Interactive / Hands-On', 'Visual / Media', 'Text / Theoretical'],
      matrix: [
        [160,  80,  60],
        [ 40,  70,  90],
        [ 75,  95,  30],
        [ 35,  50,  15]
      ]
    }
  };

  // =========================================================================
  // CORE CONTINGENCY & INDEPENDENCE ANALYSIS ENGINE
  // =========================================================================

  /**
   * Programmatically parses raw text input into a contingency matrix
   * Supports two formats:
   * 1. Raw observation pairs: "CategoryX, CategoryY" (one per line)
   * 2. Matrix table format: "RowLabel, ColVal1, ColVal2, ..."
   */
  function parseRawData(text) {
    if (!text || typeof text !== 'string') return null;
    const lines = text.trim().split(/\r?\n/).map(l => l.trim()).filter(l => l.length > 0 && !l.startsWith('#'));
    if (lines.length < 2) return null;

    // Check if the lines are observation pairs (X, Y)
    // If the first line has exactly 2 comma/tab separated tokens, test for observation list
    const firstTokens = lines[0].split(/[,\t]+/).map(t => t.trim());
    const secondTokens = lines[1].split(/[,\t]+/).map(t => t.trim());

    if (firstTokens.length === 2 && secondTokens.length === 2) {
      // Format 1: Bivariate observation pairs (x_i, y_i)
      const xCounts = new Map();
      const yCounts = new Map();
      const pairCounts = new Map();

      lines.forEach(line => {
        const parts = line.split(/[,\t]+/).map(t => t.trim());
        if (parts.length >= 2) {
          const x = parts[0];
          const y = parts[1];
          xCounts.set(x, (xCounts.get(x) || 0) + 1);
          yCounts.set(y, (yCounts.get(y) || 0) + 1);
          const key = `${x}:::${y}`;
          pairCounts.set(key, (pairCounts.get(key) || 0) + 1);
        }
      });

      const rows = Array.from(xCounts.keys());
      const cols = Array.from(yCounts.keys());
      if (rows.length < 2 || cols.length < 2) return null;

      const matrix = rows.map(r => cols.map(c => pairCounts.get(`${r}:::${c}`) || 0));
      return {
        variableX: 'Variable X',
        variableY: 'Variable Y',
        rows: rows,
        cols: cols,
        matrix: matrix
      };
    } else {
      // Format 2: Header row with col names, following lines with row label + counts
      const header = lines[0].split(/[,\t]+/).map(t => t.trim());
      const cols = header.slice(1);
      const rows = [];
      const matrix = [];

      for (let i = 1; i < lines.length; i++) {
        const tokens = lines[i].split(/[,\t]+/).map(t => t.trim());
        if (tokens.length >= cols.length + 1) {
          rows.push(tokens[0]);
          const rowVals = tokens.slice(1, cols.length + 1).map(v => Math.max(0, parseInt(v, 10) || 0));
          matrix.push(rowVals);
        }
      }

      if (rows.length < 2 || cols.length < 2) return null;
      return {
        variableX: header[0] || 'Row Factor',
        variableY: 'Column Factor',
        rows: rows,
        cols: cols,
        matrix: matrix
      };
    }
  }

  /**
   * Generates a synthetic contingency dataset with controllable sample size and association strength
   * @param {number} n Total sample size
   * @param {number} associationDegree 0.0 (strictly independent) to 1.0 (strongly coupled)
   * @param {number} r Number of rows
   * @param {number} c Number of cols
   */
  function generateSyntheticData(n = 1000, associationDegree = 0.5, r = 3, c = 3) {
    const rowLabels = [];
    const colLabels = [];
    for (let i = 0; i < r; i++) rowLabels.push(`Factor X${i + 1}`);
    for (let j = 0; j < c; j++) colLabels.push(`Factor Y${j + 1}`);

    // Generate random marginal probabilities
    const rawP = Array.from({ length: r }, () => 0.5 + Math.random());
    const sumP = rawP.reduce((a, b) => a + b, 0);
    const pX = rawP.map(v => v / sumP);

    const rawQ = Array.from({ length: c }, () => 0.5 + Math.random());
    const sumQ = rawQ.reduce((a, b) => a + b, 0);
    const pY = rawQ.map(v => v / sumQ);

    const matrix = Array.from({ length: r }, () => new Array(c).fill(0));

    for (let k = 0; k < n; k++) {
      let chosenRow = 0;
      let randRow = Math.random();
      let cumRow = 0;
      for (let i = 0; i < r; i++) {
        cumRow += pX[i];
        if (randRow <= cumRow || i === r - 1) {
          chosenRow = i;
          break;
        }
      }

      let chosenCol = 0;
      if (Math.random() < associationDegree) {
        // Correlated assignment (diagonal preference)
        chosenCol = chosenRow % c;
        if (Math.random() < 0.25) {
          chosenCol = (chosenCol + 1) % c;
        }
      } else {
        // Independent assignment from marginal pY
        let randCol = Math.random();
        let cumCol = 0;
        for (let j = 0; j < c; j++) {
          cumCol += pY[j];
          if (randCol <= cumCol || j === c - 1) {
            chosenCol = j;
            break;
          }
        }
      }
      matrix[chosenRow][chosenCol]++;
    }

    return {
      variableX: 'Synthetic Factor X',
      variableY: 'Synthetic Factor Y',
      rows: rowLabels,
      cols: colLabels,
      matrix: matrix
    };
  }

  /**
   * Computes the full contingency table, marginals, conditionals, expected counts,
   * residuals, Chi-square statistic, p-value, and effect sizes.
   */
  function analyzeContingencyTable(dataset, alpha = 0.05) {
    const t0 = performance.now();
    const { matrix, rows, cols, variableX, variableY } = dataset;
    const r = rows.length;
    const c = cols.length;

    // 1. Calculate row totals and column totals
    const rowTotals = new Array(r).fill(0);
    const colTotals = new Array(c).fill(0);
    let grandTotal = 0;

    for (let i = 0; i < r; i++) {
      for (let j = 0; j < c; j++) {
        const val = matrix[i][j];
        rowTotals[i] += val;
        colTotals[j] += val;
        grandTotal += val;
      }
    }

    if (grandTotal === 0) {
      return null;
    }

    // 2. Marginal distributions
    const marginalX = rowTotals.map(rt => rt / grandTotal);
    const marginalY = colTotals.map(ct => ct / grandTotal);

    // 3. Expected frequencies under independence E_ij = (R_i * C_j) / N
    const expected = Array.from({ length: r }, () => new Array(c).fill(0));
    const jointProb = Array.from({ length: r }, () => new Array(c).fill(0));
    const rowConditionals = Array.from({ length: r }, () => new Array(c).fill(0));
    const colConditionals = Array.from({ length: r }, () => new Array(c).fill(0));
    const rawResiduals = Array.from({ length: r }, () => new Array(c).fill(0));
    const pearsonResiduals = Array.from({ length: r }, () => new Array(c).fill(0));
    const chiSquareCells = Array.from({ length: r }, () => new Array(c).fill(0));

    let chiSquare = 0.0;
    let cellsExpectedUnder5 = 0;
    let minExpected = Infinity;

    for (let i = 0; i < r; i++) {
      for (let j = 0; j < c; j++) {
        const O = matrix[i][j];
        const E = (rowTotals[i] * colTotals[j]) / grandTotal;
        expected[i][j] = E;
        if (E < minExpected) minExpected = E;
        if (E < 5.0) cellsExpectedUnder5++;

        jointProb[i][j] = O / grandTotal;
        rowConditionals[i][j] = rowTotals[i] > 0 ? O / rowTotals[i] : 0;
        colConditionals[i][j] = colTotals[j] > 0 ? O / colTotals[j] : 0;

        const diff = O - E;
        rawResiduals[i][j] = diff;
        const pResidual = E > 0 ? diff / Math.sqrt(E) : 0;
        pearsonResiduals[i][j] = pResidual;

        const cellChi = E > 0 ? (diff * diff) / E : 0;
        chiSquareCells[i][j] = cellChi;
        chiSquare += cellChi;
      }
    }

    // 4. Degrees of freedom and p-value
    const df = (r - 1) * (c - 1);
    const pValue = chiSquarePValue(chiSquare, df);
    const criticalValue = chiSquareQuantile(1.0 - alpha, df);
    const isSignificant = pValue < alpha;

    // 5. Effect size measures
    const minDim = Math.min(r - 1, c - 1);
    const phi = Math.sqrt(chiSquare / grandTotal);
    const cramersV = minDim > 0 ? Math.sqrt(chiSquare / (grandTotal * minDim)) : 0;
    const tschuprowT = minDim > 0 ? Math.sqrt(chiSquare / (grandTotal * Math.sqrt((r - 1) * (c - 1)))) : 0;

    // Qualitative interpretation of effect size (Cohen's conventions)
    let effectStrength = 'Negligible';
    if (cramersV >= 0.5) effectStrength = 'Very Strong';
    else if (cramersV >= 0.3) effectStrength = 'Strong';
    else if (cramersV >= 0.15) effectStrength = 'Moderate';
    else if (cramersV >= 0.05) effectStrength = 'Weak';

    // Cochran condition check
    const totalCells = r * c;
    const pctExpectedUnder5 = (cellsExpectedUnder5 / totalCells) * 100;
    const satisfiesCochran = minExpected >= 1.0 && pctExpectedUnder5 <= 20.0;

    const t1 = performance.now();

    return {
      variableX: variableX || 'Variable X',
      variableY: variableY || 'Variable Y',
      rows: rows,
      cols: cols,
      r: r,
      c: c,
      totalCells: totalCells,
      observed: matrix,
      rowTotals: rowTotals,
      colTotals: colTotals,
      grandTotal: grandTotal,
      marginalX: marginalX,
      marginalY: marginalY,
      expected: expected,
      jointProb: jointProb,
      rowConditionals: rowConditionals,
      colConditionals: colConditionals,
      rawResiduals: rawResiduals,
      pearsonResiduals: pearsonResiduals,
      chiSquareCells: chiSquareCells,
      chiSquare: chiSquare,
      df: df,
      alpha: alpha,
      pValue: pValue,
      criticalValue: criticalValue,
      isSignificant: isSignificant,
      phi: phi,
      cramersV: cramersV,
      tschuprowT: tschuprowT,
      effectStrength: effectStrength,
      minExpected: minExpected,
      cellsExpectedUnder5: cellsExpectedUnder5,
      pctExpectedUnder5: pctExpectedUnder5,
      satisfiesCochran: satisfiesCochran,
      elapsedMs: t1 - t0
    };
  }

  // =========================================================================
  // HIGH-DPI CANVAS RENDERING ENGINES
  // =========================================================================

  /**
   * Configures canvas for sharp Hi-DPI display
   */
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

  /**
   * Color palette matching global design system
   */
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
      bluePos: isDark ? '#38bdf8' : '#0284c7',
      redNeg: isDark ? '#f87171' : '#dc2626'
    };
  }

  /**
   * Renders the Association Heatmap & Pearson Residual Matrix
   */
  function renderHeatmapCanvas(canvas, analysis) {
    if (!canvas || !analysis) return;
    const { ctx, width, height } = setupHiDpiCanvas(canvas);
    const colors = getThemeColors();

    ctx.clearRect(0, 0, width, height);

    const { r, c, rows, cols, observed, expected, pearsonResiduals } = analysis;

    // Layout margins
    const padL = Math.max(120, Math.min(180, width * 0.22));
    const padR = 30;
    const padT = 55;
    const padB = 45;

    const gridW = width - padL - padR;
    const gridH = height - padT - padB;
    const cellW = gridW / c;
    const cellH = gridH / r;

    // Max absolute residual for color scaling
    let maxAbsRes = 1.0;
    for (let i = 0; i < r; i++) {
      for (let j = 0; j < c; j++) {
        const a = Math.abs(pearsonResiduals[i][j]);
        if (a > maxAbsRes) maxAbsRes = a;
      }
    }
    maxAbsRes = Math.max(2.5, maxAbsRes);

    // Column Headers
    ctx.font = '600 11px Inter, sans-serif';
    ctx.textAlign = 'center';
    ctx.textBaseline = 'bottom';
    ctx.fillStyle = colors.textMuted;
    for (let j = 0; j < c; j++) {
      const cx = padL + j * cellW + cellW / 2;
      const label = cols[j].length > 16 ? cols[j].substring(0, 14) + '…' : cols[j];
      ctx.fillText(label, cx, padT - 10);
    }

    // Row Headers
    ctx.textAlign = 'right';
    ctx.textBaseline = 'middle';
    for (let i = 0; i < r; i++) {
      const cy = padT + i * cellH + cellH / 2;
      const label = rows[i].length > 18 ? rows[i].substring(0, 16) + '…' : rows[i];
      ctx.fillText(label, padL - 12, cy);
    }

    // Draw Heatmap Cells
    for (let i = 0; i < r; i++) {
      for (let j = 0; j < c; j++) {
        const x0 = padL + j * cellW;
        const y0 = padT + i * cellH;
        const res = pearsonResiduals[i][j];
        const O = observed[i][j];
        const E = expected[i][j];

        // Diverging color interpolation
        // res > 0: Blue (O > E), res < 0: Red/Amber (O < E)
        const norm = Math.min(1.0, Math.abs(res) / maxAbsRes);
        let cellBg;
        if (res >= 0) {
          // Blue tint
          cellBg = colors.isDark
            ? `rgba(56, 189, 248, ${0.08 + norm * 0.72})`
            : `rgba(2, 132, 199, ${0.06 + norm * 0.68})`;
        } else {
          // Red tint
          cellBg = colors.isDark
            ? `rgba(248, 113, 113, ${0.08 + norm * 0.72})`
            : `rgba(220, 38, 38, ${0.06 + norm * 0.68})`;
        }

        ctx.fillStyle = cellBg;
        ctx.fillRect(x0 + 1, y0 + 1, cellW - 2, cellH - 2);

        // Border
        ctx.strokeStyle = colors.borderSubtle;
        ctx.lineWidth = 1;
        ctx.strokeRect(x0 + 1, y0 + 1, cellW - 2, cellH - 2);

        // Text inside cell
        const cx = x0 + cellW / 2;
        const cy = y0 + cellH / 2;

        ctx.textAlign = 'center';
        ctx.textBaseline = 'middle';

        // Observed value (bold)
        ctx.font = '700 13px "JetBrains Mono", monospace';
        ctx.fillStyle = colors.textMain;
        ctx.fillText(`O = ${O}`, cx, cy - 10);

        // Expected & Residual
        ctx.font = '500 10px Inter, sans-serif';
        ctx.fillStyle = colors.textMuted;
        const sign = res >= 0 ? '+' : '';
        ctx.fillText(`Exp: ${E.toFixed(1)}  (${sign}${res.toFixed(1)}σ)`, cx, cy + 9);
      }
    }

    // Color Legend at bottom
    ctx.save();
    const legW = 180;
    const legH = 8;
    const legX = width - padR - legW;
    const legY = height - 20;

    const grad = ctx.createLinearGradient(legX, 0, legX + legW, 0);
    grad.addColorStop(0, colors.redNeg);
    grad.addColorStop(0.5, colors.bgCard);
    grad.addColorStop(1, colors.bluePos);

    ctx.fillStyle = grad;
    ctx.fillRect(legX, legY, legW, legH);
    ctx.strokeStyle = colors.borderSubtle;
    ctx.strokeRect(legX, legY, legW, legH);

    ctx.font = '9px Inter, sans-serif';
    ctx.fillStyle = colors.textMuted;
    ctx.textAlign = 'left';
    ctx.fillText(`-${maxAbsRes.toFixed(1)}σ (O < E)`, legX - 55, legY + 7);
    ctx.textAlign = 'right';
    ctx.fillText(`+${maxAbsRes.toFixed(1)}σ (O > E)`, legX + legW + 55, legY + 7);
    ctx.restore();
  }

  /**
   * Renders the Theoretical Chi-Square Density Curve & Sample Test Statistic
   */
  function renderChiSquareCanvas(canvas, analysis) {
    if (!canvas || !analysis) return;
    const { ctx, width, height } = setupHiDpiCanvas(canvas);
    const colors = getThemeColors();

    ctx.clearRect(0, 0, width, height);

    const { df, chiSquare, criticalValue, alpha, pValue, isSignificant } = analysis;

    // Layout
    const padL = 45;
    const padR = 25;
    const padT = 30;
    const padB = 40;

    const plotW = width - padL - padR;
    const plotH = height - padT - padB;

    // Determine domain [0, xMax]
    const xMax = Math.max(criticalValue * 1.6, chiSquare * 1.25, df + 4 * Math.sqrt(2 * df), 15.0);

    // Compute peak of Chi-square distribution
    const mode = Math.max(0, df - 2);
    const yPeak = mode > 0 ? chiSquarePdf(mode, df) : (df === 1 ? 0.6 : chiSquarePdf(0.1, df));
    const yMax = Math.max(0.15, yPeak * 1.25);

    function toScreenX(x) {
      return padL + (x / xMax) * plotW;
    }
    function toScreenY(y) {
      return padT + plotH - (y / yMax) * plotH;
    }

    // Grid lines
    ctx.strokeStyle = colors.borderSubtle;
    ctx.lineWidth = 1;
    ctx.setLineDash([3, 3]);

    const numTicksX = 6;
    ctx.font = '10px "JetBrains Mono", monospace';
    ctx.fillStyle = colors.textMuted;
    ctx.textAlign = 'center';
    ctx.textBaseline = 'top';

    for (let t = 0; t <= numTicksX; t++) {
      const val = (t / numTicksX) * xMax;
      const sx = toScreenX(val);
      ctx.beginPath();
      ctx.moveTo(sx, padT);
      ctx.lineTo(sx, padT + plotH);
      ctx.stroke();
      ctx.fillText(val.toFixed(1), sx, padT + plotH + 6);
    }
    ctx.setLineDash([]);

    // 1. Fill Rejection Region: [criticalValue, xMax]
    ctx.save();
    ctx.beginPath();
    const sxCrit = toScreenX(criticalValue);
    ctx.moveTo(sxCrit, toScreenY(0));

    const steps = 150;
    for (let i = 0; i <= steps; i++) {
      const curX = criticalValue + (i / steps) * (xMax - criticalValue);
      const curY = chiSquarePdf(curX, df);
      ctx.lineTo(toScreenX(curX), toScreenY(curY));
    }
    ctx.lineTo(toScreenX(xMax), toScreenY(0));
    ctx.closePath();
    ctx.fillStyle = colors.isDark ? 'rgba(248, 113, 113, 0.28)' : 'rgba(239, 68, 68, 0.22)';
    ctx.fill();
    ctx.restore();

    // 2. Draw Chi-Square Density Curve
    ctx.beginPath();
    ctx.strokeStyle = colors.accentPrimary;
    ctx.lineWidth = 2.5;

    const curvePoints = 250;
    let started = false;
    for (let i = 0; i <= curvePoints; i++) {
      const curX = (i / curvePoints) * xMax;
      if (curX <= 0.001 && df === 1) continue;
      const curY = chiSquarePdf(curX, df);
      const sx = toScreenX(curX);
      const sy = Math.min(padT + plotH, Math.max(padT, toScreenY(curY)));
      if (!started) {
        ctx.moveTo(sx, sy);
        started = true;
      } else {
        ctx.lineTo(sx, sy);
      }
    }
    ctx.stroke();

    // 3. Draw Critical Value Line
    ctx.strokeStyle = colors.statusDanger;
    ctx.lineWidth = 2;
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(sxCrit, padT);
    ctx.lineTo(sxCrit, padT + plotH);
    ctx.stroke();
    ctx.setLineDash([]);

    ctx.font = '600 10px Inter, sans-serif';
    ctx.fillStyle = colors.statusDanger;
    ctx.textAlign = 'right';
    ctx.fillText(`Critical χ² = ${criticalValue.toFixed(2)} (α = ${alpha})`, sxCrit - 6, padT + 12);

    // 4. Draw Observed Statistic Line
    const sxObs = toScreenX(Math.min(xMax, chiSquare));
    const obsColor = isSignificant ? colors.statusDanger : colors.statusOk;

    ctx.strokeStyle = obsColor;
    ctx.lineWidth = 3;
    ctx.beginPath();
    ctx.moveTo(sxObs, padT);
    ctx.lineTo(sxObs, padT + plotH);
    ctx.stroke();

    // Point on curve
    const obsPdf = chiSquarePdf(chiSquare, df);
    ctx.fillStyle = obsColor;
    ctx.beginPath();
    ctx.arc(sxObs, toScreenY(Math.min(yMax, obsPdf)), 5, 0, 2 * Math.PI);
    ctx.fill();

    // Annotation banner
    ctx.font = '700 11px Inter, sans-serif';
    ctx.textAlign = sxObs > width * 0.7 ? 'right' : 'left';
    const annotX = sxObs > width * 0.7 ? sxObs - 10 : sxObs + 10;
    ctx.fillText(`Observed χ² = ${chiSquare.toFixed(2)}`, annotX, padT + 30);
    ctx.font = '500 10px "JetBrains Mono", monospace';
    ctx.fillText(`p-value = ${pValue < 1e-4 ? pValue.toExponential(2) : pValue.toFixed(4)}`, annotX, padT + 44);

    // Axis Labels
    ctx.font = '600 11px Inter, sans-serif';
    ctx.fillStyle = colors.textMuted;
    ctx.textAlign = 'center';
    ctx.fillText(`Chi-Square Distribution χ²(df = ${df})`, padL + plotW / 2, height - 8);

    // Legend box
    ctx.save();
    const legX = padL + 8, legY = padT + 4;
    ctx.fillStyle = colors.bgCard;
    ctx.strokeStyle = colors.borderSubtle;
    ctx.beginPath();
    ctx.roundRect?.(legX, legY, 190, 48, 6) || ctx.rect(legX, legY, 190, 48);
    ctx.fill();
    ctx.stroke();

    ctx.font = '10px Inter, sans-serif';
    ctx.textAlign = 'left';
    ctx.textBaseline = 'middle';

    // Curve legend
    ctx.strokeStyle = colors.accentPrimary;
    ctx.lineWidth = 2;
    ctx.beginPath(); ctx.moveTo(legX + 8, legY + 14); ctx.lineTo(legX + 22, legY + 14); ctx.stroke();
    ctx.fillStyle = colors.textMain;
    ctx.fillText(`Theoretical Density χ²(${df})`, legX + 28, legY + 14);

    // Rejection zone legend
    ctx.fillStyle = colors.statusDanger;
    ctx.fillRect(legX + 8, legY + 28, 14, 10);
    ctx.fillStyle = colors.textMain;
    ctx.fillText(`Rejection Region (α = ${alpha})`, legX + 28, legY + 33);

    ctx.restore();
  }

  // =========================================================================
  // PUBLIC API EXPORT
  // =========================================================================

  window.Hw7Engine = {
    PRESET_DATASETS: PRESET_DATASETS,
    parseRawData: parseRawData,
    generateSyntheticData: generateSyntheticData,
    analyzeContingencyTable: analyzeContingencyTable,
    chiSquareCdf: chiSquareCdf,
    chiSquarePValue: chiSquarePValue,
    chiSquarePdf: chiSquarePdf,
    chiSquareQuantile: chiSquareQuantile,
    renderHeatmapCanvas: renderHeatmapCanvas,
    renderChiSquareCanvas: renderChiSquareCanvas,
    setupHiDpiCanvas: setupHiDpiCanvas,
    getThemeColors: getThemeColors
  };

})(window);

