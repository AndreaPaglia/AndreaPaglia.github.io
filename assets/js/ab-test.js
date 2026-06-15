/*
 * A/B Test Sample Sizing — interactive calculator.
 *
 * Estimates the sample size (and resulting test duration) needed to detect a
 * given uplift, for two metric types:
 *   - Proportion test  : normal-approximation z-test for a conversion rate.
 *   - T-test           : two-sample t-test for a continuous mean, matching
 *                        statsmodels' tt_ind_solve_power (noncentral-t power).
 *
 * The relevant pieces of scipy.stats and statsmodels are reimplemented below so
 * everything runs client-side, with no backend.
 */

/* ------------------------------------------------------------------ *
 * Statistics primitives
 * ------------------------------------------------------------------ */

// Lanczos approximation of ln(Gamma(x)).
function logGamma(x) {
    const g = 7;
    const c = [
        0.99999999999980993, 676.5203681218851, -1259.1392167224028,
        771.32342877765313, -176.61502916214059, 12.507343278686905,
        -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7
    ];
    if (x < 0.5) {
        // Reflection formula
        return Math.log(Math.PI / Math.sin(Math.PI * x)) - logGamma(1 - x);
    }
    x -= 1;
    let a = c[0];
    const t = x + g + 0.5;
    for (let i = 1; i < g + 2; i++) a += c[i] / (x + i);
    return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
}

// Standard normal CDF via erf (Abramowitz & Stegun 7.1.26, ~1e-7 accuracy).
function normCdf(x) {
    const t = 1 / (1 + 0.3275911 * Math.abs(x) / Math.SQRT2);
    const y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t
        - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x / 2);
    return x >= 0 ? 0.5 * (1 + y) : 0.5 * (1 - y);
}

// Inverse standard normal CDF (Acklam's algorithm, ~1e-9 accuracy).
function normPpf(p) {
    if (p <= 0) return -Infinity;
    if (p >= 1) return Infinity;
    const a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
        1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
    const b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
        6.680131188771972e+01, -1.328068155288572e+01];
    const c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
        -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
    const d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
        3.754408661907416e+00];
    const plow = 0.02425, phigh = 1 - plow;
    let q, r;
    if (p < plow) {
        q = Math.sqrt(-2 * Math.log(p));
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    } else if (p <= phigh) {
        q = p - 0.5; r = q * q;
        return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
            (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
    } else {
        q = Math.sqrt(-2 * Math.log(1 - p));
        return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    }
}

// Regularized incomplete beta I_x(a,b) (Numerical Recipes continued fraction).
function betacf(x, a, b) {
    const FPMIN = 1e-300;
    let qab = a + b, qap = a + 1, qam = a - 1;
    let c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d;
    let h = d;
    for (let m = 1; m <= 200; m++) {
        const m2 = 2 * m;
        let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
        c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
        d = 1 / d; h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
        c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
        d = 1 / d;
        const del = d * c; h *= del;
        if (Math.abs(del - 1) < 3e-12) break;
    }
    return h;
}

function betai(x, a, b) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const bt = Math.exp(logGamma(a + b) - logGamma(a) - logGamma(b)
        + a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return bt * betacf(x, a, b) / a;
    return 1 - bt * betacf(1 - x, b, a) / b;
}

// Central Student-t CDF.
function tCdf(t, df) {
    const x = df / (df + t * t);
    const ib = 0.5 * betai(x, df / 2, 0.5);
    return t > 0 ? 1 - ib : ib;
}

// Inverse-survival-function for central t: returns t with P(T > t) = p.
// For large df we fall back to the normal quantile (t -> z).
function tIsf(p, df) {
    if (df >= 300) return normPpf(1 - p);
    let lo = -100, hi = 100;
    for (let i = 0; i < 100; i++) {
        const mid = (lo + hi) / 2;
        // survival function 1 - cdf, which is decreasing in mid
        if (1 - tCdf(mid, df) > p) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
}

// Noncentral-t CDF: P(T <= x) where T = (Z + nc) / sqrt(W/df), W ~ chi2(df).
// Computed as E_u[ Phi(x*u - nc) ] over u = sqrt(W/df) by Simpson integration.
// For large df the distribution tends to N(nc, 1), so we short-circuit.
function nctCdf(x, df, nc) {
    if (df >= 300) return normCdf(x - nc);
    const N = 2000;                       // even number of Simpson intervals
    const hi = 1 + 12 / Math.sqrt(df) + 0.5;
    const h = hi / N;
    const halfDfLog2 = (df / 2) * Math.log(2);
    const lgHalfDf = logGamma(df / 2);
    const dfLog = (df / 2) * Math.log(df);
    const uDensity = (u) => {
        if (u <= 0) return 0;
        // log density of u = sqrt(chi2_df / df)
        const logh = Math.log(2) + dfLog + (df - 1) * Math.log(u)
            - df * u * u / 2 - halfDfLog2 - lgHalfDf;
        return Math.exp(logh);
    };
    const f = (u) => normCdf(x * u - nc) * uDensity(u);
    let sum = f(0) + f(hi);
    for (let i = 1; i < N; i++) {
        sum += (i % 2 === 0 ? 2 : 4) * f(i * h);
    }
    return Math.min(1, Math.max(0, sum * h / 3));
}

/* ------------------------------------------------------------------ *
 * Power / sample-size for the two-independent-sample t-test
 * (mirrors statsmodels TTestIndPower)
 * ------------------------------------------------------------------ */

function ttIndPower(effectSize, nobs1, alpha, ratio, alternative) {
    const nobs2 = nobs1 * ratio;
    const df = (nobs1 - 1) + (nobs2 - 1);
    if (df <= 0) return 0;
    const nobs = (nobs1 * nobs2) / (nobs1 + nobs2);
    const nc = effectSize * Math.sqrt(nobs);
    if (alternative === 'two-sided') {
        const crit = tIsf(alpha / 2, df);
        return (1 - nctCdf(crit, df, nc)) + nctCdf(-crit, df, nc);
    } else if (alternative === 'larger') {
        const crit = tIsf(alpha, df);
        return 1 - nctCdf(crit, df, nc);
    } else { // 'smaller'
        const crit = -tIsf(alpha, df);
        return nctCdf(crit, df, nc);
    }
}

// Solve for nobs1 such that power == target (bisection; power is monotone in n).
function ttIndSolveNobs1(effectSize, alpha, power, ratio, alternative) {
    if (effectSize === 0) return Infinity;
    const target = power;
    let lo = 2, hi = 2e7;
    if (ttIndPower(effectSize, hi, alpha, ratio, alternative) < target) return hi;
    for (let i = 0; i < 80; i++) {
        const mid = (lo + hi) / 2;
        if (ttIndPower(effectSize, mid, alpha, ratio, alternative) < target) lo = mid;
        else hi = mid;
    }
    return (lo + hi) / 2;
}

/* ------------------------------------------------------------------ *
 * The two calculators, for a single allocation split.
 * `s2` is the test (small) group's share; control gets s1 = 1 - s2.
 * ------------------------------------------------------------------ */

// Proportion z-test for an unequal-allocation two-proportion comparison.
function proportionSample(cfg, uplift, s2) {
    const P1 = cfg.p1;
    const raw = P1 * (1 + uplift);
    const P2 = Math.min(raw, 1);
    const capped = raw > 1;
    const xa = cfg.bilateral ? normPpf(1 - cfg.alpha / 2) : normPpf(1 - cfg.alpha);
    const xb = normPpf(1 - cfg.beta);
    const s1 = 1 - s2;
    let arg1 = P1 * (1 - P1) / s1 + P2 * (1 - P2) / s2;
    let arg2 = (s1 * P1 + s2 * P2) * (1 - s1 * P1 - s2 * P2) / (s1 * s2);
    if (arg1 > -1 && arg1 < 0) arg1 = 0;
    if (arg2 > -1 && arg2 < 0) arg2 = 0;
    const n = Math.pow(Math.sqrt(arg1) * xb + Math.sqrt(arg2) * xa, 2) / Math.pow(P1 - P2, 2);
    return {
        total: n,
        test: n * s2,
        control: n * s1,
        testConv: n * s2 * P2,
        controlConv: n * s1 * P1,
        weeks: n / cfg.population,
        capped, P1, P2
    };
}

// Two-sample t-test for a continuous mean.
function tTestSample(cfg, uplift, s2) {
    const meanTreatment = cfg.meanBaseline * (1 + uplift);
    const d = Math.abs(meanTreatment - cfg.meanBaseline) / cfg.sdBaseline;
    const s1 = 1 - s2;
    const ratio = s2 / s1;
    const n1 = ttIndSolveNobs1(d, cfg.alpha, 1 - cfg.beta, ratio, cfg.alternative);
    const n2 = n1 * ratio;
    return {
        total: n1 + n2,
        test: n2,        // small group
        control: n1,     // big group
        weeks: (n1 + n2) / cfg.population,
        effectSize: d,
        meanBaseline: cfg.meanBaseline,
        meanTreatment
    };
}

if (typeof module !== 'undefined' && module.exports) {
    module.exports = {
        normCdf, normPpf, tCdf, tIsf, nctCdf, ttIndPower, ttIndSolveNobs1,
        proportionSample, tTestSample
    };
}

/* ------------------------------------------------------------------ *
 * UI — tabs, controls, SVG chart, readout
 * ------------------------------------------------------------------ */

if (typeof document !== 'undefined') document.addEventListener('DOMContentLoaded', () => {
    const $ = (id) => document.getElementById(id);
    const num = (id) => parseFloat($(id).value);

    const pct = (v) => (v * 100).toLocaleString(undefined, { maximumFractionDigits: 2 }) + '%';
    const int = (v) => Math.round(v).toLocaleString();
    const round2 = (v) => v.toLocaleString(undefined, { minimumFractionDigits: 2, maximumFractionDigits: 2 });

    // Compact tick formatting for exact powers of ten (and sub-1 values).
    const fmtTick = (v) => {
        if (v >= 1e6) return (v / 1e6) + 'M';
        if (v >= 1e3) return (v / 1e3) + 'k';
        if (v >= 1) return String(v);
        return String(+v.toPrecision(2));
    };

    function readConfig() {
        return {
            population: num('in-population'),
            alpha: num('in-alpha'),
            beta: num('in-beta'),
            p1: num('in-p1'),
            bilateral: $('in-bilateral').checked,
            meanBaseline: num('in-mean'),
            sdBaseline: num('in-sd'),
            alternative: $('in-alternative').value
        };
    }

    /* ---- SVG chart geometry ---- */
    const VBW = 760, VBH = 380;
    const PADL = 64, PADR = 18, PADT = 22, PADB = 42;
    const PLOTL = PADL, PLOTR = VBW - PADR, PLOTW = PLOTR - PADL;
    const PLOTT = PADT, PLOTB = VBH - PADB, PLOTH = PLOTB - PADT;
    const svgns = 'http://www.w3.org/2000/svg';

    function el(tag, attrs, text) {
        const node = document.createElementNS(svgns, tag);
        for (const k in attrs) node.setAttribute(k, attrs[k]);
        if (text != null) node.textContent = text;
        return node;
    }

    // Build (or rebuild) the static curve + axes for a panel; returns scale fns.
    function drawChart(panel, cfg) {
        const svg = panel.svg;
        while (svg.firstChild) svg.removeChild(svg.firstChild);

        const xMin = 0.01;
        const xMax = panel.xMax(cfg);
        const sample = (u) => panel.value(cfg, u, panel.split);

        const N = 44;
        const pts = [];
        for (let i = 0; i <= N; i++) {
            const u = xMin + (xMax - xMin) * (i / N);
            const v = sample(u);
            if (isFinite(v) && v > 0) pts.push({ u, v });
        }
        if (!pts.length) return null;

        let dMin = Infinity, dMax = -Infinity;
        for (const p of pts) { if (p.v < dMin) dMin = p.v; if (p.v > dMax) dMax = p.v; }
        const l0 = Math.floor(Math.log10(dMin));
        const l1 = Math.max(l0 + 1, Math.ceil(Math.log10(dMax)));
        const yMin = Math.pow(10, l0), yMax = Math.pow(10, l1);

        const xpos = (u) => PLOTL + (u - xMin) / (xMax - xMin) * PLOTW;
        const ypos = (v) => PLOTT + (1 - (Math.log10(v) - l0) / (l1 - l0)) * PLOTH;

        // Gradient fill under the curve
        const defs = el('defs');
        const grad = el('linearGradient', { id: 'grad-' + panel.kind, x1: '0', y1: '0', x2: '0', y2: '1' });
        grad.appendChild(el('stop', { offset: '0%', 'stop-color': '#00daf3', 'stop-opacity': '0.28' }));
        grad.appendChild(el('stop', { offset: '100%', 'stop-color': '#00daf3', 'stop-opacity': '0' }));
        defs.appendChild(grad);
        svg.appendChild(defs);

        // Horizontal gridlines + y labels (decades)
        for (let k = l0; k <= l1; k++) {
            const v = Math.pow(10, k);
            const y = ypos(v);
            svg.appendChild(el('line', { x1: PLOTL, y1: y, x2: PLOTR, y2: y, stroke: 'rgba(255,255,255,0.06)', 'stroke-width': '1' }));
            svg.appendChild(el('text', { x: PLOTL - 8, y: y + 4, 'text-anchor': 'end', fill: 'rgba(196,198,204,0.55)', 'font-size': '12', 'font-family': 'Space Grotesk, sans-serif' }, fmtTick(v)));
        }

        // Vertical gridlines + x labels
        const xstep = xMax <= 0.12 ? 0.02 : (xMax <= 0.3 ? 0.05 : 0.1);
        for (let u = xstep; u <= xMax + 1e-9; u += xstep) {
            const x = xpos(u);
            svg.appendChild(el('line', { x1: x, y1: PLOTT, x2: x, y2: PLOTB, stroke: 'rgba(255,255,255,0.05)', 'stroke-width': '1' }));
            svg.appendChild(el('text', { x: x, y: PLOTB + 18, 'text-anchor': 'middle', fill: 'rgba(196,198,204,0.55)', 'font-size': '12', 'font-family': 'Space Grotesk, sans-serif' }, Math.round(u * 100) + '%'));
        }

        // Axis title + caption
        svg.appendChild(el('text', { x: PLOTL + PLOTW / 2, y: VBH - 6, 'text-anchor': 'middle', fill: 'rgba(196,198,204,0.7)', 'font-size': '12', 'font-family': 'Space Grotesk, sans-serif' }, 'Expected uplift'));
        svg.appendChild(el('text', { x: PLOTL, y: 13, 'text-anchor': 'start', fill: 'rgba(196,198,204,0.6)', 'font-size': '11.5', 'font-family': 'Space Grotesk, sans-serif' },
            (panel.axis === 'weeks' ? 'Test duration (weeks)' : 'Required total sample') + ' — log scale'));

        // Area + curve
        const linePts = pts.map((p) => xpos(p.u) + ',' + ypos(p.v)).join(' ');
        const first = pts[0], last = pts[pts.length - 1];
        svg.appendChild(el('polygon', {
            points: xpos(first.u) + ',' + PLOTB + ' ' + linePts + ' ' + xpos(last.u) + ',' + PLOTB,
            fill: 'url(#grad-' + panel.kind + ')', stroke: 'none'
        }));
        svg.appendChild(el('polyline', { points: linePts, fill: 'none', stroke: '#00daf3', 'stroke-width': '2.5', 'stroke-linejoin': 'round' }));

        // Marker elements (updated live by the slider)
        const mLine = el('line', { y1: PLOTT, y2: PLOTB, stroke: '#9cf0ff', 'stroke-width': '1.5', 'stroke-dasharray': '4 4' });
        const mDot = el('circle', { r: '5', fill: '#00daf3', stroke: '#061423', 'stroke-width': '2' });
        const mLabel = el('text', { 'text-anchor': 'middle', fill: '#9cf0ff', 'font-size': '12.5', 'font-weight': '700', 'font-family': 'Space Grotesk, sans-serif' });
        const mBg = el('rect', { rx: '5', fill: 'rgba(6,20,35,0.85)', stroke: 'rgba(0,218,243,0.4)' });
        svg.appendChild(mLine); svg.appendChild(mBg); svg.appendChild(mLabel); svg.appendChild(mDot);

        return { xpos, ypos, xMin, xMax, sample, mLine, mDot, mLabel, mBg };
    }

    function updateMarker(panel) {
        const sc = panel.scales;
        if (!sc) return;
        const u = Math.min(sc.xMax, Math.max(sc.xMin, panel.uplift));
        const v = sc.sample(u);
        if (!isFinite(v) || v <= 0) return;
        const x = sc.xpos(u), y = sc.ypos(v);
        sc.mLine.setAttribute('x1', x); sc.mLine.setAttribute('x2', x);
        sc.mDot.setAttribute('cx', x); sc.mDot.setAttribute('cy', y);
        const label = (panel.axis === 'weeks' ? round2(v) + ' wks' : int(v));
        sc.mLabel.textContent = label;
        const ly = Math.max(PLOTT + 12, y - 14);
        sc.mLabel.setAttribute('x', x); sc.mLabel.setAttribute('y', ly);
        const w = label.length * 7.5 + 14;
        sc.mBg.setAttribute('x', x - w / 2); sc.mBg.setAttribute('y', ly - 14);
        sc.mBg.setAttribute('width', w); sc.mBg.setAttribute('height', 19);
    }

    function renderReadout(panel, cfg) {
        const u = panel.uplift;
        const splitLabel = `${Math.round(panel.split * 100)} : ${Math.round((1 - panel.split) * 100)}`;
        let head, warn = '', stats;
        if (panel.kind === 'prop') {
            const r = proportionSample(cfg, u, panel.split);
            head = `Baseline CR ${pct(r.P1)} → treatment CR ${pct(r.P2)}`;
            if (r.capped) {
                warn = `<p class="result-warning"><span class="material-symbols-outlined">warning</span>
                    Treatment conversion is capped at 100%. The largest detectable uplift at this baseline is ${pct(1 / r.P1 - 1)}.</p>`;
            }
            stats = [
                ['Total sample', int(r.total), round2(r.weeks) + ' weeks'],
                ['Test group', int(r.test), int(r.testConv) + ' conversions'],
                ['Control group', int(r.control), int(r.controlConv) + ' conversions'],
                ['Duration', round2(r.weeks) + ' wks', `at ${int(cfg.population)}/week`]
            ];
        } else {
            const r = tTestSample(cfg, u, panel.split);
            head = `Mean ${round2(r.meanBaseline)} → ${round2(r.meanTreatment)} · Cohen's d ${r.effectSize.toFixed(3)}`;
            stats = [
                ['Total sample', int(r.total), round2(r.weeks) + ' weeks'],
                ['Test group', int(r.test), 'treatment'],
                ['Control group', int(r.control), 'baseline'],
                ['Duration', round2(r.weeks) + ' wks', `at ${int(cfg.population)}/week`]
            ];
        }
        const cards = stats.map(([l, v, s]) => `<div class="stat">
            <span class="stat-label">${l}</span>
            <span class="stat-val">${v}</span>
            <span class="stat-sub">${s}</span>
        </div>`).join('');
        panel.readout.innerHTML = `
            <div class="readout-head">
                <h4>At <span class="text-tertiary">${pct(u)}</span> uplift · ${splitLabel} split</h4>
                <p>${head}</p>
            </div>
            ${warn}
            <div class="stat-grid">${cards}</div>`;
    }

    function refreshPanel(panel) {
        const cfg = readConfig();
        // Keep the uplift slider within the feasible range for this config
        const maxPct = Math.round(panel.xMax(cfg) * 100);
        if (+panel.slider.max !== maxPct) {
            panel.slider.max = maxPct;
            if (+panel.slider.value > maxPct) panel.slider.value = maxPct;
        }
        panel.uplift = (+panel.slider.value) / 100;
        panel.upliftOut.textContent = pct(panel.uplift);
        panel.scales = drawChart(panel, cfg);
        updateMarker(panel);
        renderReadout(panel, cfg);
    }

    function buildPanel(kind) {
        const splits = [0.1, 0.2, 0.3, 0.4, 0.5];
        const panel = {
            kind,
            split: 0.5,
            axis: 'sample',
            uplift: 0.1,
            svg: $('chart-' + kind),
            slider: $('slider-' + kind),
            upliftOut: $('upliftval-' + kind),
            readout: $('readout-' + kind),
            value: (cfg, u, s2) => {
                const r = kind === 'prop' ? proportionSample(cfg, u, s2) : tTestSample(cfg, u, s2);
                return panel.axis === 'weeks' ? r.weeks : r.total;
            },
            xMax: (cfg) => {
                if (kind === 'prop') {
                    const feasible = (1 / cfg.p1) - 1;   // uplift that pushes treatment CR to 100%
                    return Math.max(0.05, Math.min(0.5, feasible * 0.999));
                }
                return 0.5;
            }
        };

        // Split buttons
        const splitWrap = $('splits-' + kind);
        splits.forEach((s2) => {
            const b = document.createElement('button');
            b.type = 'button';
            b.className = 'split-btn' + (s2 === panel.split ? ' is-active' : '');
            b.textContent = `${Math.round(s2 * 100)} : ${Math.round((1 - s2) * 100)}`;
            b.setAttribute('aria-pressed', s2 === panel.split ? 'true' : 'false');
            b.addEventListener('click', () => {
                panel.split = s2;
                splitWrap.querySelectorAll('.split-btn').forEach((x) => {
                    const on = x === b;
                    x.classList.toggle('is-active', on);
                    x.setAttribute('aria-pressed', on ? 'true' : 'false');
                });
                refreshPanel(panel);
            });
            splitWrap.appendChild(b);
        });

        // Axis toggle
        $('axis-' + kind).querySelectorAll('.toggle-btn').forEach((b) => {
            b.addEventListener('click', () => {
                panel.axis = b.dataset.axis;
                $('axis-' + kind).querySelectorAll('.toggle-btn').forEach((x) => {
                    const on = x === b;
                    x.classList.toggle('is-active', on);
                    x.setAttribute('aria-pressed', on ? 'true' : 'false');
                });
                refreshPanel(panel);
            });
        });

        // Uplift slider — moving the marker + readout is cheap (no curve rebuild)
        panel.slider.addEventListener('input', () => {
            panel.uplift = (+panel.slider.value) / 100;
            panel.upliftOut.textContent = pct(panel.uplift);
            updateMarker(panel);
            renderReadout(panel, readConfig());
        });

        return panel;
    }

    const panels = [buildPanel('prop'), buildPanel('ttest')];

    // Tabs
    const tabs = document.querySelectorAll('.tab-btn');
    tabs.forEach((tab) => {
        tab.addEventListener('click', () => {
            const target = tab.dataset.tab;
            tabs.forEach((t) => {
                const on = t === tab;
                t.classList.toggle('is-active', on);
                t.setAttribute('aria-selected', on ? 'true' : 'false');
            });
            document.querySelectorAll('.tab-panel').forEach((p) => {
                p.classList.toggle('hidden', p.dataset.panel !== target);
            });
        });
    });

    function updateDerived() {
        const cfg = readConfig();
        $('derived-power').textContent = pct(1 - cfg.beta);
        $('derived-confidence').textContent = pct(1 - cfg.alpha);
    }

    // Recompute the relevant panel(s) on input changes
    document.querySelectorAll('[data-affects]').forEach((elm) => {
        const handler = () => {
            const scope = elm.dataset.affects;            // 'all' | 'prop' | 'ttest'
            if (scope === 'all') updateDerived();
            panels.forEach((p) => { if (scope === 'all' || scope === p.kind) refreshPanel(p); });
        };
        elm.addEventListener('input', handler);
        elm.addEventListener('change', handler);
    });

    updateDerived();
    panels.forEach(refreshPanel);
});
