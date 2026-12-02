/**
 * HMWK 9 — Correlation, Least-Squares Regression & Independence
 * Dual Regression Solver, Geometric Mean Verification & Hi-DPI Visualizations
 * Author: Emanuele Orlandi (ID: 2021953)
 */

(function (window) {
  'use strict';

  // =========================================================================
  // PRESET BIVARIATE DATASETS
  // =========================================================================

  const PRESET_DATASETS = {
    study_scores: {
      id: 'study_scores',
      title: 'Study Hours vs. Exam Score',
      varX: 'Weekly Study Hours (X)',
      varY: 'Exam Score (Y)',
      badge: 'r ≈ +0.94',
      badgeType: 'pos',
      description: 'Strong positive linear correlation illustrating tight agreement between the two regression lines.',
      points: [
        [2, 54], [3, 58], [4, 61], [5, 65], [6, 67],
        [7, 73], [8, 76], [9, 82], [10, 84], [11, 89],
        [12, 91], [4.5, 66], [6.5, 70], [8.5, 79], [10.5, 86]
      ]
    },
    latency_throughput: {
      id: 'latency_throughput',
      title: 'Firewall Latency vs. Throughput',
      varX: 'Inspection Latency ms (X)',
      varY: 'Throughput Gbps (Y)',
      badge: 'r ≈ -0.82',
      badgeType: 'neg',
      description: 'Inverse linear relationship showing negative regression slopes and distinct Y|X vs X|Y lines.',
      points: [
        [1.2, 9.4], [1.8, 8.9], [2.4, 8.1], [3.0, 8.4], [3.5, 7.2],
        [4.2, 6.8], [4.8, 6.1], [5.5, 6.4], [6.1, 5.2], [6.8, 4.9],
        [7.4, 4.1], [8.0, 3.8], [8.7, 3.2], [2.1, 8.5], [5.0, 5.7]
      ]
    },
    independent_cloud: {
      id: 'independent_cloud',
      title: 'Independent Noise Cloud',
      varX: 'Feature X',
      varY: 'Feature Y',
      badge: 'r ≈ 0.00',
      badgeType: 'zero',
      description: 'Nearly uncorrelated observations: the two regression lines approach orthogonality (y = ȳ and x = x̄).',
      points: [
        [2.0, 7.5], [2.5, 3.2], [3.2, 5.8], [4.0, 2.5], [4.3, 8.2],
        [5.0, 4.9], [5.4, 7.9], [6.0, 2.9], [6.6, 5.4], [7.2, 8.0],
        [7.5, 3.4], [8.1, 6.1], [8.6, 2.8], [9.0, 7.2], [5.2, 5.1]
      ]
    },
    parabolic_dependent: {
      id: 'parabolic_dependent',
      title: 'Nonlinear Dependence (Y = X²)',
      varX: 'Centered Input X',
      varY: 'Quadratic Output Y = X²',
      badge: 'Dep, r = 0',
      badgeType: 'zero',
      description: 'Counterexample: Y is strictly determined by X, yet zero linear covariance forces r = 0.',
      points: [
        [-4, 16], [-3, 9], [-2, 4], [-1, 1], [0, 0],
        [1, 1], [2, 4], [3, 9], [4, 16],
        [-3.5, 12.25], [-1.5, 2.25], [1.5, 2.25], [3.5, 12.25]
      ]
    }
  };

  // =========================================================================
  // PARSING & SYNTHETIC GENERATION
  // =========================================================================

  /**
   * Parses arbitrary raw text containing pairs (x, y) separated by comma, semicolon, tab, or whitespace.
   */
  function parseBivariateText(text) {
    if (!text || typeof text !== 'string') return null;
    const lines = text.split(/\r?\n/)
      .map(l => l.trim())
      .filter(l => l.length > 0 && !l.startsWith('#'));

    const points = [];
    for (let i = 0; i < lines.length; i++) {
      const tokens = lines[i].split(/[,\t;\s]+/).filter(Boolean);
      if (tokens.length >= 2) {
        const x = parseFloat(tokens[0]);
        const y = parseFloat(tokens[1]);
        if (Number.isFinite(x) && Number.isFinite(y)) {
          points.push([x, y]);
        }
      }
    }

    if (points.length < 2) return null;
    return {
      id: 'custom',
      title: 'Custom Bivariate Dataset',
      varX: 'Variable X',
      varY: 'Variable Y',
      points: points
    };
  }

  /**
   * Generates a bivariate normal-like sample of size n with target Pearson correlation rho.
   */
  function generateCorrelatedDataset(n = 30, targetRho = 0.75) {
    const points = [];
    const rho = Math.max(-0.99, Math.min(0.99, targetRho));
    const rootComplement = Math.sqrt(1.0 - rho * rho);

    function randNormal() {
      let u1 = 0, u2 = 0;
      while (u1 <= 1e-12) u1 = Math.random();
      u2 = Math.random();
      return Math.sqrt(-2.0 * Math.log(u1)) * Math.cos(2.0 * Math.PI * u2);
    }

    for (let i = 0; i < n; i++) {
      const z1 = randNormal();
      const z2 = randNormal();
      const x = 5.0 + 1.8 * z1;
      const y = 5.0 + 1.8 * (rho * z1 + rootComplement * z2);
      points.push([Number(x.toFixed(3)), Number(y.toFixed(3))]);
    }

    return {
      id: 'synthetic',
      title: `Synthetic Bivariate Sample (Target ρ = ${rho.toFixed(2)})`,
      varX: 'Variable X',
      varY: 'Variable Y',
      points: points
    };
  }

  // =========================================================================
  // REGRESSION & CORRELATION SOLVER
  // =========================================================================

  /**
   * Computes sample means, variances, covariance, Pearson r,
   * both OLS regression lines (Y on X and X on Y), SSE/SSR/SST,
   * and verifies r = sgn(b) * sqrt(b_{Y|X} * b_{X|Y}).
   */
  function analyzeBivariate(points) {
    if (!Array.isArray(points) || points.length < 2) {
      return null;
    }

    const n = points.length;
    let sumX = 0.0;
    let sumY = 0.0;

    for (let i = 0; i < n; i++) {
      sumX += points[i][0];
      sumY += points[i][1];
    }

    const meanX = sumX / n;
    const meanY = sumY / n;

    let sxx = 0.0; // sum (x_i - meanX)^2
    let syy = 0.0; // sum (y_i - meanY)^2
    let sxy = 0.0; // sum (x_i - meanX)(y_i - meanY)

    for (let i = 0; i < n; i++) {
      const dx = points[i][0] - meanX;
      const dy = points[i][1] - meanY;
      sxx += dx * dx;
      syy += dy * dy;
      sxy += dx * dy;
    }

    const varX = sxx / (n - 1);
    const varY = syy / (n - 1);
    const sdX = Math.sqrt(varX);
    const sdY = Math.sqrt(varY);
    const covXY = sxy / (n - 1);

    // Correlation r
    const denomR = Math.sqrt(sxx * syy);
    const r = denomR > 1e-15 ? (sxy / denomR) : 0.0;

    // Regression 1: Y on X => y_hat = a_YX + b_YX * x
    const bYX = sxx > 1e-15 ? (sxy / sxx) : 0.0;
    const aYX = meanY - bYX * meanX;

    // Regression 2: X on Y => x_hat = a_XY + b_XY * y
    const bXY = syy > 1e-15 ? (sxy / syy) : 0.0;
    const aXY = meanX - bXY * meanY;

    // Geometric average verification
    const slopeProduct = bYX * bXY;
    const absGeoMean = Math.sqrt(Math.max(0.0, slopeProduct));
    const sign = (bYX > 1e-15) ? 1.0 : (bYX < -1e-15 ? -1.0 : 0.0);
    const signedGeoMean = sign * absGeoMean;
    const verificationDiff = Math.abs(r - signedGeoMean);

    // Residuals & Sum of Squares
    let sseYX = 0.0;
    let sseXY = 0.0;
    const rows = new Array(n);

    for (let i = 0; i < n; i++) {
      const x = points[i][0];
      const y = points[i][1];
      const yHat = aYX + bYX * x;
      const xHat = aXY + bXY * y;
      const resY = y - yHat;
      const resX = x - xHat;

      sseYX += resY * resY;
      sseXY += resX * resX;

      rows[i] = {
        index: i + 1,
        x: x,
        y: y,
        dx: x - meanX,
        dy: y - meanY,
        prod: (x - meanX) * (y - meanY),
        yHat: yHat,
        xHat: xHat,
        resY: resY,
        resX: resX
      };
    }

    const rSquared = r * r;
    const ssrYX = syy - sseYX;

    // Angle (degrees) between the two lines in (x, y) coordinates
    // Line 1 slope m1 = bYX; Line 2 in y-as-function-of-x has slope m2 = 1 / bXY (or vertical if bXY == 0)
    let angleDeg = 90.0;
    if (Math.abs(bXY) > 1e-12) {
      const m1 = bYX;
      const m2 = 1.0 / bXY;
      const denomAngle = Math.abs(1.0 + m1 * m2);
      if (denomAngle < 1e-12) {
        angleDeg = 90.0;
      } else {
        angleDeg = Math.atan(Math.abs((m1 - m2) / (1.0 + m1 * m2))) * (180.0 / Math.PI);
      }
    } else {
      // Line 2 is vertical x = meanX, angle with y = a + bYX*x
      angleDeg = 90.0 - Math.atan(Math.abs(bYX)) * (180.0 / Math.PI);
    }

    return {
      n: n,
      points: points,
      meanX: meanX,
      meanY: meanY,
      sxx: sxx,
      syy: syy,
      sxy: sxy,
      varX: varX,
      varY: varY,
      sdX: sdX,
      sdY: sdY,
      covXY: covXY,
      r: r,
      rSquared: rSquared,
      aYX: aYX,
      bYX: bYX,
      aXY: aXY,
      bXY: bXY,
      slopeProduct: slopeProduct,
      signedGeoMean: signedGeoMean,
      verificationDiff: verificationDiff,
      sseYX: sseYX,
      sseXY: sseXY,
      ssrYX: ssrYX,
      angleDeg: angleDeg,
      rows: rows
    };
  }

  // =========================================================================
  // HIGH-DPI CANVAS RENDERING ENGINES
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
    ctx.resetTransform?.();
    ctx.scale(dpr, dpr);
    return { ctx, width: displayWidth, height: displayHeight };
  }

  function getThemeColors() {
    const root = document.documentElement;
    const style = getComputedStyle(root);
    const isDark = root.getAttribute('data-theme') === 'dark' ||
                   root.classList.contains('dark');

    return {
      isDark: isDark,
      bgCard: style.getPropertyValue('--bg-card').trim() || (isDark ? '#151a27' : '#ffffff'),
      bgSecondary: style.getPropertyValue('--bg-secondary').trim() || (isDark ? '#0f1420' : '#f1f5f9'),
      borderSubtle: style.getPropertyValue('--border-subtle').trim() || (isDark ? '#1e2638' : '#e2e8f0'),
      textMain: style.getPropertyValue('--text-main').trim() || (isDark ? '#f1f5f9' : '#0f172a'),
      textMuted: style.getPropertyValue('--text-muted').trim() || (isDark ? '#94a3b8' : '#64748b'),
      accentPrimary: style.getPropertyValue('--accent-primary').trim() || '#4f46e5',
      lineYXColor: isDark ? '#818cf8' : '#4f46e5',
      lineXYColor: isDark ? '#34d399' : '#059669',
      resVerticalColor: isDark ? 'rgba(129, 140, 248, 0.55)' : 'rgba(79, 70, 229, 0.45)',
      resHorizontalColor: isDark ? 'rgba(52, 211, 153, 0.55)' : 'rgba(5, 150, 105, 0.45)',
      pointColor: isDark ? '#f8fafc' : '#0f172a',
      centroidColor: isDark ? '#fbbf24' : '#d97706',
      sseCurveColor: isDark ? '#fb923c' : '#ea580c'
    };
  }

  /**
   * Computes viewport bounds for scatter plot and stores transform metadata on canvas
   */
  function computeViewport(points) {
    let minX = Infinity, maxX = -Infinity;
    let minY = Infinity, maxY = -Infinity;

    for (let i = 0; i < points.length; i++) {
      const [x, y] = points[i];
      if (x < minX) minX = x;
      if (x > maxX) maxX = x;
      if (y < minY) minY = y;
      if (y > maxY) maxY = y;
    }

    const spanX = Math.max(1e-4, maxX - minX);
    const spanY = Math.max(1e-4, maxY - minY);
    const padX = spanX * 0.16;
    const padY = spanY * 0.18;

    return {
      xMin: minX - padX,
      xMax: maxX + padX,
      yMin: minY - padY,
      yMax: maxY + padY
    };
  }

  /**
   * Renders Scatter Plot + Both OLS Regression Lines + Residual Drop-Lines + Centroid
   */
  function renderRegressionCanvas(canvas, analysis, options = {}) {
    if (!canvas || !analysis) return;
    const { ctx, width, height } = setupHiDpiCanvas(canvas);
    const colors = getThemeColors();

    const showLineYX = options.showLineYX !== false;
    const showLineXY = options.showLineXY !== false;
    const showResY = options.showResY !== false;
    const showResX = Boolean(options.showResX);

    ctx.clearRect(0, 0, width, height);

    const padL = 52;
    const padR = 24;
    const padT = 28;
    const padB = 42;
    const plotW = width - padL - padR;
    const plotH = height - padT - padB;
    if (plotW <= 0 || plotH <= 0) return;

    const vp = computeViewport(analysis.points);

    function toScreenX(x) {
      return padL + ((x - vp.xMin) / (vp.xMax - vp.xMin)) * plotW;
    }
    function toScreenY(y) {
      return padT + plotH - ((y - vp.yMin) / (vp.yMax - vp.yMin)) * plotH;
    }

    // Store viewport inverse mapper on canvas for interactive click-to-add
    canvas._regressionViewport = {
      padL, padT, plotW, plotH,
      xMin: vp.xMin, xMax: vp.xMax,
      yMin: vp.yMin, yMax: vp.yMax
    };

    // Gridlines
    ctx.strokeStyle = colors.borderSubtle;
    ctx.lineWidth = 1;
    ctx.setLineDash([3, 3]);
    ctx.font = '10px "JetBrains Mono", monospace';
    ctx.fillStyle = colors.textMuted;

    const numTicks = 5;
    ctx.textAlign = 'center';
    ctx.textBaseline = 'top';
    for (let t = 0; t <= numTicks; t++) {
      const xVal = vp.xMin + (t / numTicks) * (vp.xMax - vp.xMin);
      const sx = toScreenX(xVal);
      ctx.beginPath();
      ctx.moveTo(sx, padT);
      ctx.lineTo(sx, padT + plotH);
      ctx.stroke();
      ctx.fillText(xVal.toFixed(1), sx, padT + plotH + 6);
    }

    ctx.textAlign = 'right';
    ctx.textBaseline = 'middle';
    for (let t = 0; t <= numTicks; t++) {
      const yVal = vp.yMin + (t / numTicks) * (vp.yMax - vp.yMin);
      const sy = toScreenY(yVal);
      ctx.beginPath();
      ctx.moveTo(padL, sy);
      ctx.lineTo(padL + plotW, sy);
      ctx.stroke();
      ctx.fillText(yVal.toFixed(1), padL - 8, sy);
    }
    ctx.setLineDash([]);

    // Plot area border
    ctx.strokeStyle = colors.borderSubtle;
    ctx.lineWidth = 1;
    ctx.strokeRect(padL, padT, plotW, plotH);

    // Clip to plot area for lines and residuals
    ctx.save();
    ctx.beginPath();
    ctx.rect(padL, padT, plotW, plotH);
    ctx.clip();

    // 1. Vertical Residuals (Y on X)
    if (showResY && showLineYX) {
      ctx.strokeStyle = colors.resVerticalColor;
      ctx.lineWidth = 1.4;
      ctx.setLineDash([3, 2]);
      for (let i = 0; i < analysis.rows.length; i++) {
        const row = analysis.rows[i];
        const sx = toScreenX(row.x);
        ctx.beginPath();
        ctx.moveTo(sx, toScreenY(row.y));
        ctx.lineTo(sx, toScreenY(row.yHat));
        ctx.stroke();
      }
      ctx.setLineDash([]);
    }

    // 2. Horizontal Residuals (X on Y)
    if (showResX && showLineXY) {
      ctx.strokeStyle = colors.resHorizontalColor;
      ctx.lineWidth = 1.4;
      ctx.setLineDash([3, 2]);
      for (let i = 0; i < analysis.rows.length; i++) {
        const row = analysis.rows[i];
        const sy = toScreenY(row.y);
        ctx.beginPath();
        ctx.moveTo(toScreenX(row.x), sy);
        ctx.lineTo(toScreenX(row.xHat), sy);
        ctx.stroke();
      }
      ctx.setLineDash([]);
    }

    // 3. Line 2: Regression of X on Y => x = aXY + bXY * y
    if (showLineXY) {
      ctx.strokeStyle = colors.lineXYColor;
      ctx.lineWidth = 2.6;
      ctx.beginPath();
      const xAtBottom = analysis.aXY + analysis.bXY * vp.yMin;
      const xAtTop = analysis.aXY + analysis.bXY * vp.yMax;
      ctx.moveTo(toScreenX(xAtBottom), toScreenY(vp.yMin));
      ctx.lineTo(toScreenX(xAtTop), toScreenY(vp.yMax));
      ctx.stroke();
    }

    // 4. Line 1: Regression of Y on X => y = aYX + bYX * x
    if (showLineYX) {
      ctx.strokeStyle = colors.lineYXColor;
      ctx.lineWidth = 2.6;
      ctx.beginPath();
      const yAtLeft = analysis.aYX + analysis.bYX * vp.xMin;
      const yAtRight = analysis.aYX + analysis.bYX * vp.xMax;
      ctx.moveTo(toScreenX(vp.xMin), toScreenY(yAtLeft));
      ctx.lineTo(toScreenX(vp.xMax), toScreenY(yAtRight));
      ctx.stroke();
    }

    // 5. Data Points
    for (let i = 0; i < analysis.points.length; i++) {
      const [x, y] = analysis.points[i];
      const sx = toScreenX(x);
      const sy = toScreenY(y);
      ctx.beginPath();
      ctx.arc(sx, sy, 4.5, 0, 2 * Math.PI);
      ctx.fillStyle = colors.lineYXColor;
      ctx.fill();
      ctx.lineWidth = 1.5;
      ctx.strokeStyle = colors.bgCard;
      ctx.stroke();
    }

    // 6. Centroid Intersection (meanX, meanY)
    const cx = toScreenX(analysis.meanX);
    const cy = toScreenY(analysis.meanY);
    ctx.strokeStyle = colors.centroidColor;
    ctx.lineWidth = 2.0;
    ctx.beginPath();
    ctx.arc(cx, cy, 7.5, 0, 2 * Math.PI);
    ctx.stroke();

    ctx.fillStyle = colors.centroidColor;
    ctx.beginPath();
    ctx.arc(cx, cy, 3.2, 0, 2 * Math.PI);
    ctx.fill();

    ctx.restore();

    // Axis label
    ctx.font = '600 11px Inter, sans-serif';
    ctx.fillStyle = colors.textMuted;
    ctx.textAlign = 'center';
    ctx.textBaseline = 'bottom';
    ctx.fillText(options.varX || 'X', padL + plotW / 2, height - 4);

    // Legend Overlay
    ctx.save();
    const legX = padL + 10;
    const legY = padT + 8;
    const legW = 246;
    const legH = 66;
    ctx.fillStyle = colors.bgCard;
    ctx.globalAlpha = 0.92;
    ctx.beginPath();
    ctx.roundRect?.(legX, legY, legW, legH, 6) || ctx.rect(legX, legY, legW, legH);
    ctx.fill();
    ctx.globalAlpha = 1.0;
    ctx.strokeStyle = colors.borderSubtle;
    ctx.stroke();

    ctx.font = '10.5px Inter, sans-serif';
    ctx.textAlign = 'left';
    ctx.textBaseline = 'middle';

    ctx.strokeStyle = colors.lineYXColor;
    ctx.lineWidth = 2.5;
    ctx.beginPath(); ctx.moveTo(legX + 8, legY + 14); ctx.lineTo(legX + 24, legY + 14); ctx.stroke();
    ctx.fillStyle = colors.textMain;
    ctx.fillText(`Y on X: ŷ = ${analysis.aYX.toFixed(2)} + (${analysis.bYX.toFixed(2)})x`, legX + 30, legY + 14);

    ctx.strokeStyle = colors.lineXYColor;
    ctx.lineWidth = 2.5;
    ctx.beginPath(); ctx.moveTo(legX + 8, legY + 33); ctx.lineTo(legX + 24, legY + 33); ctx.stroke();
    ctx.fillText(`X on Y: x̂ = ${analysis.aXY.toFixed(2)} + (${analysis.bXY.toFixed(2)})y`, legX + 30, legY + 33);

    ctx.fillStyle = colors.centroidColor;
    ctx.beginPath(); ctx.arc(legX + 16, legY + 52, 4, 0, 2 * Math.PI); ctx.fill();
    ctx.fillStyle = colors.textMain;
    ctx.fillText(`Centroid (x̄=${analysis.meanX.toFixed(2)}, ȳ=${analysis.meanY.toFixed(2)})`, legX + 30, legY + 52);

    ctx.restore();
  }

  /**
   * Renders the Least-Squares Cost Parabola S(b) = sum ( (y_i - meanY) - b*(x_i - meanX) )^2
   * visually demonstrating why b_{Y|X} = Sxy / Sxx is the unique global minimizer.
   */
  function renderLossCanvas(canvas, analysis) {
    if (!canvas || !analysis) return;
    const { ctx, width, height } = setupHiDpiCanvas(canvas);
    const colors = getThemeColors();

    ctx.clearRect(0, 0, width, height);

    const padL = 56;
    const padR = 24;
    const padT = 28;
    const padB = 42;
    const plotW = width - padL - padR;
    const plotH = height - padT - padB;
    if (plotW <= 0 || plotH <= 0) return;

    const bOpt = analysis.bYX;
    const spanB = Math.max(1.2, Math.abs(bOpt) * 1.4, analysis.sxx > 1e-12 ? Math.sqrt(analysis.syy / analysis.sxx) * 1.4 : 1.5);
    const bMin = bOpt - spanB;
    const bMax = bOpt + spanB;

    // Evaluate S(b) = syy - 2*b*sxy + b^2*sxx (since optimal a(b) = meanY - b*meanX)
    function evalSSE(b) {
      return Math.max(0.0, analysis.syy - 2.0 * b * analysis.sxy + b * b * analysis.sxx);
    }

    const sseMin = evalSSE(bOpt);
    const sseMax = Math.max(sseMin + 1.0, evalSSE(bMin), evalSSE(bMax));
    const yBottom = Math.max(0.0, sseMin - (sseMax - sseMin) * 0.12);
    const yTop = sseMax + (sseMax - sseMin) * 0.10;

    function toScreenX(b) {
      return padL + ((b - bMin) / (bMax - bMin)) * plotW;
    }
    function toScreenY(sse) {
      return padT + plotH - ((sse - yBottom) / (yTop - yBottom)) * plotH;
    }

    // Gridlines
    ctx.strokeStyle = colors.borderSubtle;
    ctx.lineWidth = 1;
    ctx.setLineDash([3, 3]);
    ctx.font = '10px "JetBrains Mono", monospace';
    ctx.fillStyle = colors.textMuted;

    for (let t = 0; t <= 4; t++) {
      const bVal = bMin + (t / 4) * (bMax - bMin);
      const sx = toScreenX(bVal);
      ctx.beginPath();
      ctx.moveTo(sx, padT);
      ctx.lineTo(sx, padT + plotH);
      ctx.stroke();
      ctx.textAlign = 'center';
      ctx.textBaseline = 'top';
      ctx.fillText(bVal.toFixed(2), sx, padT + plotH + 6);
    }

    for (let t = 0; t <= 4; t++) {
      const sseVal = yBottom + (t / 4) * (yTop - yBottom);
      const sy = toScreenY(sseVal);
      ctx.beginPath();
      ctx.moveTo(padL, sy);
      ctx.lineTo(padL + plotW, sy);
      ctx.stroke();
      ctx.textAlign = 'right';
      ctx.textBaseline = 'middle';
      ctx.fillText(sseVal >= 1000 ? sseVal.toExponential(1) : sseVal.toFixed(1), padL - 8, sy);
    }
    ctx.setLineDash([]);

    ctx.strokeStyle = colors.borderSubtle;
    ctx.strokeRect(padL, padT, plotW, plotH);

    // Draw SSE(b) quadratic parabola
    ctx.strokeStyle = colors.sseCurveColor;
    ctx.lineWidth = 2.6;
    ctx.beginPath();
    const steps = 160;
    for (let i = 0; i <= steps; i++) {
      const b = bMin + (i / steps) * (bMax - bMin);
      const sse = evalSSE(b);
      const sx = toScreenX(b);
      const sy = toScreenY(sse);
      if (i === 0) ctx.moveTo(sx, sy);
      else ctx.lineTo(sx, sy);
    }
    ctx.stroke();

    // Mark Optimal Slope b* = Sxy / Sxx and b = 0 (Total Sum of Squares SST = Syy)
    const sxOpt = toScreenX(bOpt);
    const syOpt = toScreenY(sseMin);

    ctx.strokeStyle = colors.lineYXColor;
    ctx.lineWidth = 1.6;
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(sxOpt, padT);
    ctx.lineTo(sxOpt, padT + plotH);
    ctx.stroke();
    ctx.setLineDash([]);

    ctx.fillStyle = colors.lineYXColor;
    ctx.beginPath();
    ctx.arc(sxOpt, syOpt, 5.5, 0, 2 * Math.PI);
    ctx.fill();

    // Marker at b = 0 (baseline horizontal mean model SSE = SST)
    if (0 >= bMin && 0 <= bMax) {
      const sxZero = toScreenX(0);
      const syZero = toScreenY(analysis.syy);
      ctx.fillStyle = colors.textMuted;
      ctx.beginPath();
      ctx.arc(sxZero, syZero, 4, 0, 2 * Math.PI);
      ctx.fill();

      ctx.font = '10px Inter, sans-serif';
      ctx.textAlign = bOpt >= 0 ? 'right' : 'left';
      const offsetZero = bOpt >= 0 ? -8 : 8;
      ctx.fillText(`b=0 (SST=${analysis.syy.toFixed(1)})`, sxZero + offsetZero, syZero - 6);
    }

    // Annotation for Global Minimum
    ctx.font = '700 10.5px Inter, sans-serif';
    ctx.fillStyle = colors.lineYXColor;
    ctx.textAlign = 'center';
    ctx.fillText(`min SSE at b* = ${bOpt.toFixed(3)}`, sxOpt, Math.max(padT + 14, syOpt - 16));

    // Axis title
    ctx.font = '600 11px Inter, sans-serif';
    ctx.fillStyle = colors.textMuted;
    ctx.textAlign = 'center';
    ctx.textBaseline = 'bottom';
    ctx.fillText('Candidate Slope b (Minimizing Vertical Squared Error S(a, b))', padL + plotW / 2, height - 4);
  }

  // =========================================================================
  // PUBLIC API EXPORT
  // =========================================================================

  window.Hw9Engine = {
    PRESET_DATASETS: PRESET_DATASETS,
    parseBivariateText: parseBivariateText,
    generateCorrelatedDataset: generateCorrelatedDataset,
    analyzeBivariate: analyzeBivariate,
    renderRegressionCanvas: renderRegressionCanvas,
    renderLossCanvas: renderLossCanvas,
    setupHiDpiCanvas: setupHiDpiCanvas,
    getThemeColors: getThemeColors
  };

})(window);
