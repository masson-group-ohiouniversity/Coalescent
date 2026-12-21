'use strict';
// ---------------------------------------------------------------- state
const S = {traces: [], sheets: [], regions: [], pick: null, sel: null,
           job: null, results: null, seq: 0, xrange: null, amp: 1,
           redrawing: false, fitcurves: null, showfits: true,
           units: 'kcal', traceKey: 'full', preDirty: false, hasPre: false,
           tracesFull: null, traceSeq: 0, refs: [], refIdx: undefined};

// The server always reports energies in kJ/mol and entropies in J/(mol K);
// everything shown to the user is converted here, so switching units never
// needs a re-fit.
const CAL = 4.184;
const UNITS = {
  kcal: {energy: 'kcal/mol', entropy: 'cal/mol/K', ef: 1 / CAL, sf: 1 / CAL,
         edp: 2, sdp: 2},
  kJ:   {energy: 'kJ/mol', entropy: 'J/mol/K', ef: 1, sf: 1, edp: 2, sdp: 1}
};
const U = () => UNITS[S.units];
const eV = v => (v === null || v === undefined) ? null : v * U().ef;
const sV = v => (v === null || v === undefined) ? null : v * U().sf;
function fmtU(v, dp) {
  return (v === null || v === undefined || !isFinite(v)) ? '--' : v.toFixed(dp);
}
const fE = v => fmtU(eV(v), U().edp);
const fS = v => fmtU(sV(v), U().sdp);
function fErr(v, dp) {                 // keep small uncertainties visible
  if (v === null || v === undefined || !isFinite(v)) return '--';
  v = Math.abs(v);
  while (dp < 5 && v > 0 && v < 0.5 * Math.pow(10, -dp)) dp++;
  return v.toFixed(dp);
}
const fEe = v => fErr(eV(v), U().edp);
// a number to n significant digits, or a dash: a rate that is not
// identifiable at a temperature reaches the page as null (it was NaN on the
// server), and the rate table must still render
const sig = (v, n) => (v === null || v === undefined || !isFinite(v)) ? '\u2014' : (+v).toPrecision(n);
const fSe = v => fErr(sV(v), U().sdp);
const COLORS = ['#a4243b', '#2f5d8a', '#2c6e49', '#8a5a00', '#5c4b8a',
                '#0f6f74'];
const $ = s => document.querySelector(s);
const $$ = s => [...document.querySelectorAll(s)];
const num = v => (v === '' || v === null || v === undefined) ? null : +v;
const fmt = (v, d = 2) => (v === null || v === undefined || !isFinite(v))
  ? '--' : v.toFixed(d);
// the fitting core writes plain-ASCII names; make them look like chemistry
const pretty = t => String(t)
  .replace(/dH!/g, 'ΔH‡').replace(/dS!/g, 'ΔS‡').replace(/dG!/g, 'ΔG‡')
  .replace(/dH0/g, 'ΔH°').replace(/dS0/g, 'ΔS°').replace(/dG0/g, 'ΔG°')
  .replace(/->/g, '→').replace(/ -- /g, ' — ');

function toast(msg, ms = 2600) {
  const t = $('#toast'); t.textContent = msg; t.hidden = false;
  clearTimeout(t._t); t._t = setTimeout(() => t.hidden = true, ms);
}
async function api(path, body, isRaw) {
  const opt = {method: 'POST'};
  if (isRaw) { opt.body = body; opt.headers = isRaw; }
  else { opt.body = JSON.stringify(body || {});
         opt.headers = {'Content-Type': 'application/json'}; }
  const r = await fetch(path, opt);
  const j = await r.json();
  if (j.error) throw new Error(j.error);
  return j;
}

// ---------------------------------------------------------------- upload
$('#file').addEventListener('change', ev => {
  const fs = [...ev.target.files];
  if (!fs.length) return;
  const jsons = fs.filter(f => /\.json$/i.test(f.name));
  const data = fs.filter(f => !/\.json$/i.test(f.name));
  if (jsons.length === 1) {
    // A session or a configuration, alone or chosen together with its
    // spectra (a tutorial's workbook and JSON, say).  The JSON goes first; if
    // the spectra it names are not found on this computer, the chosen ones
    // are loaded and the JSON is applied to them.
    jsons[0].text().then(async t => {
      const j = JSON.parse(t);
      await (looksLikeConfig(j) ? loadConfig(j, jsons[0].name, t, data.length > 0)
                                : loadSession(j, jsons[0].name, data.length > 0));
      if (S.pendingSession && data.length) loadDataFiles(data);
    }).catch(e => alert('Could not read ' + jsons[0].name + ' as JSON.\n\n' + e.message));
    return;
  }
  loadDataFiles(fs);
});
// a workbook, or the CSV files of a series
function loadDataFiles(fs) {
  const csv = fs.filter(f => /\.(csv|txt)$/i.test(f.name));
  if (csv.length && csv.length === fs.length) loadCsvSeries(csv);
  else fs[0].arrayBuffer().then(b => loadWorkbook(b, fs[0].name));
}

// one CSV per temperature, named NAME_temperature.csv
async function loadCsvSeries(files, force) {
  $('#filechip').textContent = `reading ${files.length} CSV files …`;
  try {
    const payload = [];
    for (const f of files) payload.push({name: f.name, text: await f.text()});
    const append = S.traces.length > 0;      // more files add to the series
    let j = await api('/api/upload_csv',
                      {files: payload, unit: $('#tunit').value, force: !!force,
                       append});
    if (j.needs_confirm) {
      const list = j.detail.map(d => `  ${d.file}  →  ${d.name} @ ${d.T} K`)
                           .join('\n');
      const go = confirm(
        'These files do not all come from the same sample name:\n\n' +
        j.names.join(',  ') + '\n\n' + list +
        '\n\nThat usually means two experiments got mixed together. ' +
        'Load them as one series anyway?');
      if (!go) { $('#filechip').textContent = 'load cancelled'; return; }
      j = await api('/api/upload_csv',
                    {files: payload, unit: $('#tunit').value, force: true,
                     append});
    }
    afterLoad(j, j.file);
    if (j.replaced && j.replaced.length)
      toast('Replaced the spectra already loaded at ' + j.replaced.join(', ') + ' K.', 8000);
    if (S.pendingSession) { const ps = S.pendingSession; S.pendingSession = null; finishSession(ps); }
    if (j.duplicates && j.duplicates.length)
      toast('Warning: more than one file at ' +
            j.duplicates.join(', ') + ' K.', 8000);
  } catch (e) {
    $('#filechip').textContent = 'load failed';
    alert('Could not read those CSV files.\n\n' + e.message);
  }
}
const MULT_NAME = {1: 's', 2: 'd', 3: 't', 4: 'q', 5: 'p', 6: 'sext',
                   7: 'sept', 8: 'oct', 9: 'non'};
const R2_HELP = {
  reference: 'from the reference peak, tab by tab.',
  reference_scaled: 'from the reference peak, tab by tab, times one fitted factor.',
  per_temperature: 'fitted freely at each temperature; the reference peak is not used.',
  global: 'one value for the whole series; the reference peak is not used.'
};

async function loadWorkbook(buf, name) {
  $('#filechip').textContent = 'reading ' + name + ' ...';
  try {
    const j = await api('/api/upload', buf, {'X-Filename': name,
                                             'X-Append': S.traces.length ? '1' : '0'});
    afterLoad(j, j.file || name);
    if (S.pendingSession) { const ps = S.pendingSession; S.pendingSession = null; finishSession(ps); }
  } catch (e) {
    $('#filechip').textContent = 'load failed';
    alert('Could not read that workbook.\n\n' + e.message);
  }
}

function afterLoad(j, label) {
  const added = !!j.appended;             // more spectra joined a loaded series
  S.sheets = j.sheets; S.traces = j.traces; S.tracesFull = j.traces;
  S.tracesOffsets = {}; fillAlignSelect(); renderOffsets();
  S.xrange = null; S.traceKey = 'full'; $('#zoomchip').hidden = true;
  S.preDirty = true; S.hasPre = false;
  if (!added) { S.regions = []; S.sel = null; }   // regions and offsets survive an addition
  invalidateFits(false); renderRegions();
  $('#filechip').textContent = `${label} — ${j.sheets.length} temperatures`;
  $('#tempcount').textContent = `(${j.sheets.length})`;
  $('#empty').hidden = true; $('#stack').hidden = false;
  buildTempTable(); renderRefs(); drawStack();
  if (!added) {
    const g = guessWindows(j.sheets);
    if (g.noise) { $('#noise0').value = g.noise[0].toFixed(2);
                   $('#noise1').value = g.noise[1].toFixed(2); }
  }
  step(1, true); openStep(2);
  toast(added
    ? `Added ${j.added} spectra: ${j.sheets.length} temperatures now. Refit to use them.`
    : 'Loaded ' + j.sheets.length + ' temperatures. Check them, then set ' +
      'a reference peak in Preprocessing.', 6000);
}

// step panels: closed to begin with, and the next one opens as you finish
function openStep(n) { const d = $('#sec' + n); if (d) d.open = true; }
function step(n, done) {
  const d = $('#sec' + n);
  if (d) d.querySelector('summary').classList.toggle('done', !!done);
}

function guessWindows(sheets) {
  const lo = Math.min(...sheets.map(s => s.ppm_min));
  const hi = Math.max(...sheets.map(s => s.ppm_max));
  return {noise: [lo + 0.02 * (hi - lo), lo + 0.10 * (hi - lo)]};
}

// ---------------------------------------------------------------- temps
function buildTempTable() {
  const t = $('#temptable');
  t.innerHTML = '<tr><th>tab</th><th>T</th></tr>' + S.sheets.map((s, i) =>
    `<tr><td>${s.sheet}</td><td><input type="number" step="0.01"
      data-i="${i}" value="${s.T}"></td></tr>`).join('');
}
$('#btn-reparse').onclick = async () => {
  try {
    const j = await api('/api/temperatures', {unit: $('#tunit').value});
    S.sheets.forEach((s, i) => s.T = j.sheets[i].T);
    S.sheets = j.sheets.map((x, i) => Object.assign({}, S.sheets[i], x));
    S.traces = j.traces; buildTempTable(); drawStack(); toast('Re-read.');
  } catch (e) { alert(e.message); }
};
$('#btn-temps').onclick = async () => {
  const manual = $$('#temptable input').map(i => +i.value);
  const j = await api('/api/temperatures', {manual});
  S.sheets = j.sheets.map((x, i) => Object.assign({}, S.sheets[i], x));
  S.traces = j.traces; buildTempTable(); drawStack();
  toast('Temperatures applied.');
};

// ---------------------------------------------------------------- stack
function stackOffsets() {
  return S.traces.map((_, i) => i * 0.55);   // index 0 = lowest T = bottom
}
// Scale each trace to the tallest peak *currently in view*, the way a real
// stack plot behaves -- otherwise one big solvent or reference signal flattens
// everything else to a flat line.
function viewMax(tr) {
  const r = S.xrange;
  const d = pendingShift(tr.T);        // where the trace is drawn, not where it was fetched
  let mx = 0;
  for (let i = 0; i < tr.ppm.length; i++) {
    const x = tr.ppm[i] + d;
    if (r && (x < r[0] || x > r[1])) continue;
    const v = Math.abs(tr.y[i]);
    if (v > mx) mx = v;
  }
  return mx || Math.max(...tr.y.map(Math.abs)) || 1;
}
// The stack is decimated to a fixed number of points, so zooming in has to
// re-decimate for the new window or a narrow view ends up with a handful of
// points and sharp lines look like triangles.  Debounced: a zoom gesture
// fires plotly_relayout repeatedly.
let _traceTimer = null;
function refetchTraces() {
  clearTimeout(_traceTimer);
  const r = S.xrange;
  const key = r ? `${r[0].toFixed(5)}:${r[1].toFixed(5)}` : 'full';
  if (key === S.traceKey) return;
  // Zooming back out needs no round trip: the full-range traces are already
  // in hand.  Waiting for a fetch left the axis reset while the data were
  // still the previous zoom's slice, which is what made a double-click show
  // a wide axis with the traces bunched into a corner.
  if (!r && S.tracesFull) {
    S.traces = S.tracesFull; S.traceKey = 'full';
    S.redrawing = true; drawStack();
    setTimeout(() => S.redrawing = false, 60);
    return;
  }
  const seq = ++S.traceSeq;
  _traceTimer = setTimeout(async () => {
    try {
      // The server windows in ITS coordinates; a spectrum with a pending
      // manual shift is then moved on screen by that amount, so the fetched
      // slice must be wider by the largest such shift or that spectrum ends
      // short of the view (it did, by exactly the 0.107 ppm it was moved).
      const maxd = Math.max(0, ...S.traces.map(tr => Math.abs(pendingShift(tr.T))));
      const pad = 0.05 * (r[1] - r[0]) + maxd;
      const j = await api('/api/traces', {lo: r[0] - pad, hi: r[1] + pad});
      if (seq !== S.traceSeq) return;    // a newer request has superseded this
      S.traces = j.traces;
      S.traceKey = key;
      S.redrawing = true; drawStack();
      setTimeout(() => S.redrawing = false, 60);
    } catch (e) { /* keep whatever we already have */ }
  }, 220);
}

// One deterministic way back to the full range, instead of letting Plotly's
// own double-click autorange fight the refetch.
function resetZoom() {
  clearTimeout(_traceTimer);
  S.traceSeq++;
  S.xrange = null;
  if (S.tracesFull) { S.traces = S.tracesFull; S.traceKey = 'full'; }
  $('#zoomchip').hidden = true;
  S.redrawing = true; drawStack();
  setTimeout(() => S.redrawing = false, 60);
}

// ---------------------------------------------------------- manual alignment
// S.offsets: the rigid ppm shift the user wants for each spectrum, keyed by
// temperature.  The traces on screen may already carry part of it (the
// server applies the offsets when preprocessing is applied and sends the
// shifted traces back), so what is drawn is the DIFFERENCE between what is
// wanted and what the traces already contain.
// which Eyring line is drawn and quoted: ordinary least squares, or weighted
// with a systematic floor on the errors; remembered between sessions
// 'global': the line and the boxes are the lineshape fit (every spectrum
// fitted at once, the primary result); 'ols' / 'weighted': a regression
// through the fitted rates, unweighted or weighted by their formal errors.
// The boxes, the line and the R^2 always describe the same thing.
try { S.eyW = ['global', 'ols', 'weighted'].includes(localStorage.getItem('eyringWeighting'))
      ? localStorage.getItem('eyringWeighting') : 'global'; }
catch (e) { S.eyW = 'global'; }
// R^2 of ln K against 1/T about the van 't Hoff line that is drawn
function vantHoffR2(T, v, used) {
  if (!v || !v.lnK) return null;
  const R = 8.314462618, xs = [], ys = [];
  for (let i = 0; i < T.length; i++) {
    if (!(used ? used[i] : true) || !isFinite(v.lnK[i])) continue;
    xs.push(T[i]); ys.push(v.lnK[i]);
  }
  const n = ys.length;
  if (n < 3) return null;
  const my = ys.reduce((a, b) => a + b, 0) / n;
  let ssr = 0, sst = 0;
  for (let j = 0; j < n; j++) {
    const pred = (v.dS - 1000 * v.dH / xs[j]) / R;
    ssr += (ys[j] - pred) ** 2; sst += (ys[j] - my) ** 2;
  }
  return sst > 0 ? 1 - ssr / sst : null;
}
function vantHoffCards(v, T, used, which) {
  const rsq = vantHoffR2(T, v, used);
  return `<div class="kv" id="vhrow${which ?? ''}">
    ${stat('ΔG° (298.15 K)', fE(v.dG_298), fEe(v.dG_298_err), U().energy, true)}
    ${stat('ΔH°', fE(v.dH), fEe(v.dH_err), U().energy)}
    ${stat('ΔS°', fS(v.dS), fSe(v.dS_err), U().entropy)}
    ${stat("R² of the van 't Hoff line", rsq === null ? '--' : rsq.toFixed(5), null, '')}
    </div>`;
}

// Straight-line regression of y on x with sigma_i^2 = err_i^2 + s_sys^2, the
// floor grown until the reduced chi^2 is 1.  Returns slope, intercept and
// their covariance -- the error the points carry once their real scatter
// about the line is admitted.
function floorRegression(xs, ys, err) {
  const n = xs.length;
  if (n < 3) return null;
  const sSys = scatterSigma(xs, ys, err);
  let Sw = 0, Sx = 0, Sy = 0, Sxx = 0, Sxy = 0;
  const W = err.map(e => 1 / (e * e + sSys * sSys));
  for (let j = 0; j < n; j++) {
    Sw += W[j]; Sx += W[j] * xs[j]; Sy += W[j] * ys[j];
    Sxx += W[j] * xs[j] * xs[j]; Sxy += W[j] * xs[j] * ys[j];
  }
  const D = Sw * Sxx - Sx * Sx;
  if (!isFinite(D) || D === 0) return null;
  const b = (Sw * Sxy - Sx * Sy) / D, a = (Sxx * Sy - Sx * Sxy) / D;
  let chi = 0;
  for (let j = 0; j < n; j++) chi += W[j] * (ys[j] - (a + b * xs[j])) ** 2;
  const s2 = sSys > 0 ? 1 : Math.max(chi / (n - 2), 1e-12);   // floor => chi2red = 1
  return {a, b, va: s2 * Sxx / D, vb: s2 * Sw / D, cab: -s2 * Sx / D, sSys};
}
// dH, dS (kJ/mol, J/mol/K) and their errors from a ln(y) vs 1/T line:
// y = a + b/T  with  dH = -R b / 1000,  dS = R (a - shift)
function lineToThermo(f, shift) {
  const dH = -R_GAS * f.b / 1000, dS = R_GAS * (f.a - shift);
  const cHH = (R_GAS / 1000) ** 2 * f.vb, cSS = R_GAS * R_GAS * f.va,
        cHS = -(R_GAS * R_GAS / 1000) * f.cab;
  const g = [1, -298.15 / 1000];
  const vG = g[0] * g[0] * cHH + 2 * g[0] * g[1] * cHS + g[1] * g[1] * cSS;
  return {dH, dS, dG_298: dH - 298.15 * dS / 1000, dH_err: Math.sqrt(cHH),
          dS_err: Math.sqrt(cSS), dG_298_err: Math.sqrt(Math.max(vG, 0)), sSys: f.sSys};
}
// Temperature calibration, propagated on the page so the row follows the
// thermocouple inputs live: the derivative of (dH, dS, dG298) of the
// unweighted line with respect to each temperature, by a central difference
// of 0.01 K; then  var = (sum J)^2 s_sys^2 + sum J^2 s_rand^2  (a common
// offset moves every point together, the random part each point alone).
// The server runs the same arithmetic for the figures and the report, so
// the page, the figures and summary.txt agree to the last digit.
function lineByMeans(xs, ys, shift) {
  const m = xs.length;
  let sx = 0, sy = 0;
  for (let j = 0; j < m; j++) { sx += xs[j]; sy += ys[j]; }
  const mx = sx / m, my = sy / m;
  let sxy = 0, sxx = 0;
  for (let j = 0; j < m; j++) { sxy += (xs[j] - mx) * (ys[j] - my); sxx += (xs[j] - mx) ** 2; }
  const b = sxy / sxx, a = my - b * mx;
  const dH = -R_GAS * b / 1000, dS = R_GAS * (a - shift);
  return [dH, dS, dH - 298.15 * dS / 1000];
}
function thermoProp(T, yOfT, sRand, sSys, shift) {
  const m = T.length;
  if (m < 3) return null;
  const h = 0.01, sumJ = [0, 0, 0], sumJ2 = [0, 0, 0];
  for (let i = 0; i < m; i++) {
    const Tp = T.slice(); Tp[i] += h;
    const Tm = T.slice(); Tm[i] -= h;
    const fp = lineByMeans(Tp.map(t => 1 / t), Tp.map((t, j) => yOfT(j, t)), shift);
    const fm = lineByMeans(Tm.map(t => 1 / t), Tm.map((t, j) => yOfT(j, t)), shift);
    for (let c = 0; c < 3; c++) { const J = (fp[c] - fm[c]) / (2 * h); sumJ[c] += J; sumJ2[c] += J * J; }
  }
  const sd = c => Math.sqrt((sumJ[c] * sSys) ** 2 + sumJ2[c] * sRand * sRand);
  return {dH: sd(0), dS: sd(1), dG: sd(2)};
}
function thermoInputs() {
  return {sr: Math.max(+($('#tr') && $('#tr').value) || 0, 0), ss: Math.max(+($('#ts') && $('#ts').value) || 0, 0)};
}
// the spread (sample sd) of a quantity across regions, or null with < 2
function spreadAcross(vals) {
  const v = vals.filter(x => isFinite(x));
  if (v.length < 2) return null;
  const m = v.reduce((a, b) => a + b, 0) / v.length;
  return Math.sqrt(v.reduce((a, b) => a + (b - m) ** 2, 0) / (v.length - 1));
}
// One row per source, kJ-based values converted to the chosen units; the
// last row is the quadrature sum of everything above it.
function budgetTable(title, rows, id) {
  return `<div id="${id || ''}">${budgetTableInner(title, rows)}</div>`;
}
function budgetTableInner(title, rows) {
  const live = rows.filter(r => r && [r.dH, r.dS, r.dG].some(v => v !== null && isFinite(v)));
  if (!live.length) return '';
  const q = k => Math.sqrt(live.reduce((a, r) => a + ((r[k] !== null && isFinite(r[k])) ? r[k] * r[k] : 0), 0));
  const cell = (v, e) => (v === null || !isFinite(v)) ? '<td>&mdash;</td>' : `<td>${e ? fEe(v) : fSe(v)}</td>`;
  const tr = (r, bold) => `<tr${bold ? ' style="font-weight:600"' : ''}><td>${r.label}</td>${cell(r.dH, true)}${cell(r.dS, false)}${cell(r.dG, true)}</tr>`;
  return `<details class="notebox" open><summary>${title}</summary>
    <table class="data"><tr><th>source of uncertainty</th><th>±${title.includes('‡') ? 'ΔH‡' : 'ΔH°'} (${U().energy})</th>
      <th>±${title.includes('‡') ? 'ΔS‡' : 'ΔS°'} (${U().entropy})</th><th>±${title.includes('‡') ? 'ΔG‡' : 'ΔG°'}(298) (${U().energy})</th></tr>
    ${live.map(r => tr(r, false)).join('')}
    ${tr({label: 'combined (quadrature)', dH: q('dH'), dS: q('dS'), dG: q('dG')}, true)}</table></details>`;
}
// the rows for one panel; r is a region result or the group's pseudo-region
// lineInfo: the regression the panel shows instead of the lineshape fit
// (a chosen line, or a killed point); its errors are then the first row.
function budgetRows(kind, r, extra, lineInfo) {
  const rows = [];
  const R2 = 8.314462618;
  if (kind === 'vh') {
    const v = (r.vant_hoff || [])[0];
    if (!v) return [];
    if (lineInfo) rows.push({label: 'fit statistics (unweighted line)', dH: lineInfo.dH_err, dS: lineInfo.dS_err, dG: lineInfo.dG_298_err});
    else rows.push({label: 'fit statistics (lineshape fit)', dH: v.dH_err, dS: v.dS_err, dG: v.dG_298_err});
    const use = r.vh_used || v.used || r.used;
    const on = r.T.map((_, i) => i).filter(i => use[i] && !(r.vh_killed && r.vh_killed[i]) && isFinite(v.lnK[i]));
    if (on.length >= 3) {
      const f = floorRegression(on.map(i => 1 / r.T[i]), on.map(i => v.lnK[i]),
                                on.map(i => Math.min(Math.max(v.lnK_err[i] || 0, 1e-6), 10)));
      if (f) { const t = lineToThermo(f, 0);
        rows.push({label: `scatter of ln K about the line (σ_sys = ${t.sSys.toFixed(3)})`, dH: t.dH_err, dS: t.dS_err, dG: t.dG_298_err}); }
    }
    const {sr, ss} = thermoInputs();
    if (on.length >= 3 && (sr > 0 || ss > 0)) {
      const tm = thermoProp(on.map(i => r.T[i]), (j, t) => v.lnK[on[j]], sr, ss, 0);
      if (tm) rows.push({label: `temperature calibration (±${ss} K systematic, ±${sr} K random)`, dH: tm.dH, dS: tm.dS, dG: tm.dG});
    }
  } else {
    const g = r.eyring_global;
    if (lineInfo) rows.push({label: `fit statistics (${lineInfo.weighted ? 'weighted' : 'unweighted'} line)`,
                             dH: Math.sqrt(lineInfo.cov[0][0]), dS: Math.sqrt(lineInfo.cov[1][1]), dG: lineInfo.dGerr(298.15)});
    else rows.push({label: 'fit statistics (lineshape fit)', dH: g.dH_err, dS: g.dS_err, dG: g.dG_298_err});
    const on = r.T.map((_, i) => i).filter(i => r.used[i] && !(r.killed && r.killed[i]) && r.k[i] > 0);
    if (on.length >= 3) {
      const f = floorRegression(on.map(i => 1 / r.T[i]), on.map(i => Math.log(r.k[i] / r.T[i])),
                                on.map(i => Math.min(Math.max(r.k_err[i] / r.k[i], 1e-6), 10)));
      if (f) { const t = lineToThermo(f, Math.log(K_B / H_PL));
        rows.push({label: `scatter of the rates about the line (σ_sys = ${t.sSys.toFixed(2)})`, dH: t.dH_err, dS: t.dS_err, dG: t.dG_298_err}); }
    }
    const {sr, ss} = thermoInputs();
    if (on.length >= 3 && (sr > 0 || ss > 0)) {
      const tm = thermoProp(on.map(i => r.T[i]), (j, t) => Math.log(r.k[on[j]] / t), sr, ss, Math.log(K_B / H_PL));
      if (tm) rows.push({label: `temperature calibration (±${ss} K systematic, ±${sr} K random)`, dH: tm.dH, dS: tm.dS, dG: tm.dG});
    }
    const rs = r.r2_sensitivity;
    if (rs && rs.dH_shift !== undefined)
      rows.push({label: `1/T₂ assumption (reference peak ±${Math.round((rs.frac || 0.1) * 100)}%)`, dH: rs.dH_shift, dS: rs.dS_shift, dG: rs.dG_298_shift});
  }
  if (extra) rows.push(extra);
  return rows;
}
// what the regions of a group disagree by, one row for each table
function regionSpreadRow(L, kind) {
  const res = L.regions.map(nm => S.results.find(x => x.region === nm)).filter(Boolean);
  if (res.length < 2) return null;
  const pick = kind === 'vh'
    ? res.map(x => (x.vant_hoff || [])[0]).filter(Boolean)
    : res.map(x => x.eyring_global).filter(Boolean);
  if (pick.length < 2) return null;
  return {label: `disagreement between the ${pick.length} regions (sd of their own values)`,
          dH: spreadAcross(pick.map(v => v.dH)), dS: spreadAcross(pick.map(v => v.dS)),
          dG: spreadAcross(pick.map(v => v.dG_298))};
}

// The Notes card (warnings, 'About these numbers', the joint-fit description)
// is kept in the code but not shown; flip this to bring it back.  The same
// text is still in the full text report tab and the saved summary.
const SHOW_NOTES = false;

function eyringToggle(which) {
  const b = (v, label) => `<button class="pick small eyw${S.eyW === v ? ' active' : ''}" data-eyw="${v}" type="button">${label}</button>`;
  return `<div class="pickrow" style="margin:6px 0 4px;align-items:center"><span class="hint" style="flex:0 0 auto">Eyring line and boxes:</span>
    ${b('global', 'lineshape fit')} ${b('ols', 'unweighted')} ${b('weighted', 'weighted')}
    <span class="hint" id="eywnote${which}" style="flex:1 1 auto"></span></div>`;
}
// Switching redraws the plot and the numbers in place: the panel is not
// rebuilt, so the page does not jump.
function wireEyringToggle(host, id, r) {
  host.querySelectorAll('button.eyw').forEach(btn => btn.onclick = ev => {
    ev.preventDefault();
    if (S.eyW === btn.dataset.eyw) return;
    S.eyW = btn.dataset.eyw;
    if (S.results) markUnsaved();
    try { localStorage.setItem('eyringWeighting', S.eyW); } catch (e) { /* private mode */ }
    document.querySelectorAll('button.eyw').forEach(b =>
      b.classList.toggle('active', b.dataset.eyw === S.eyW));
    drawEyring(id, r);
  });
}
S.offsets = S.offsets || {};
S.tracesOffsets = S.tracesOffsets || {};
const tkey = T => (+T).toFixed(3);
// a temperature for display: as entered, up to two decimals (298.15, 275.5, 298)
const tfmt = T => String(+(+T).toFixed(2));
function pendingShift(T) {
  return (S.offsets[tkey(T)] || 0) - (S.tracesOffsets[tkey(T)] || 0);
}
function fillAlignSelect() {
  const sel = $('#alignT');
  if (!sel) return;
  const cur = sel.value;
  sel.innerHTML = S.traces.map(tr =>
    `<option value="${tkey(tr.T)}">${tfmt(tr.T)} K</option>`).join('');
  if ([...sel.options].some(o => o.value === cur)) sel.value = cur;
}
function selectedAlignT() {
  const sel = $('#alignT');
  return sel && sel.value ? sel.value : (S.traces[0] ? tkey(S.traces[0].T) : null);
}
function setOffset(key, v) {
  if (Math.abs(v) < 5e-5) delete S.offsets[key]; else S.offsets[key] = +v.toFixed(4);
  S.preDirty = true;
  renderOffsets();
  // a zoomed view holds a slice fetched for the old shift: get a wider one
  if (S.xrange) { S.traceKey = null; refetchTraces(); }
}
function renderOffsets() {
  const el = $('#offsetrows');
  if (!el) return;
  const keys = Object.keys(S.offsets).sort((a, b) => +a - +b);
  if (!keys.length) { el.style.display = ''; el.innerHTML = 'No spectrum has been moved.'; return; }
  el.style.display = 'flex'; el.style.flexWrap = 'wrap'; el.style.gap = '4px 10px'; el.style.alignItems = 'center';
  el.innerHTML = keys.map(k => `<span style="white-space:nowrap">${tfmt(k)} K ${S.offsets[k] > 0 ? '+' : ''}${S.offsets[k].toFixed(4)}
      <button class="ghost small" data-resetoff="${k}">reset</button></span>`).join('')
    + `<button class="ghost small" id="resetalloff">reset all</button>`;
  el.querySelectorAll('[data-resetoff]').forEach(b => b.onclick = () => {
    delete S.offsets[b.dataset.resetoff]; S.preDirty = true; renderOffsets(); drawStack(); });
  const all = $('#resetalloff');
  if (all) all.onclick = () => { S.offsets = {}; S.preDirty = true; renderOffsets(); drawStack(); };
}
// which stacked spectrum is under the cursor: the one whose baseline is the
// nearest below (peaks rise from the baseline, so a click on a peak is
// still attributed to the spectrum it belongs to)
function traceFromEvent(gd, ev) {
  const fl = gd._fullLayout;
  if (!fl || !fl.yaxis) return null;
  const drag = gd.querySelector('.nsewdrag') || gd.querySelector('.draglayer rect');
  if (!drag) return null;
  const rc = drag.getBoundingClientRect();
  const [lo, hi] = fl.yaxis.range;
  const y = hi - ((ev.clientY - rc.top) / rc.height) * (hi - lo);
  const off = stackOffsets();
  let best = 0, bd = Infinity;
  off.forEach((o, i) => {
    const d = y >= o - 0.12 * S.amp ? y - o : Infinity;   // baseline below the cursor
    if (d < bd) { bd = d; best = i; }
  });
  if (!isFinite(bd)) return 0;
  return best;
}
function dragModeFor(pick) {
  if (!pick) return 'zoom';
  if (pick === 'drag') return false;             // our own mouse handlers take over
  if (pick === 'site' || pick === 'calib') return 'zoom';
  return 'select';
}

function drawStack() {
  if (!S.traces.length) return;
  const off = stackOffsets();
  const r = S.xrange;
  const data = S.traces.map((tr, i) => {
    const mx = viewMax(tr);
    const d = pendingShift(tr.T);
    // plot only what is in view: a tall out-of-range peak divided by a small
    // in-view maximum would otherwise dominate the y autorange
    const X = [], Y = [];
    for (let n = 0; n < tr.ppm.length; n++) {
      const x = tr.ppm[n] + d;
      if (r && (x < r[0] - 0.02 || x > r[1] + 0.02)) continue;
      X.push(x); Y.push((tr.y[n] / mx) * S.amp + off[i]);
    }
    const chosen = (S.pick === 'drag' || S.pick === 'calib')
                   && selectedAlignT() === tkey(tr.T);
    return {x: X, y: Y, type: 'scatter', mode: 'lines',
            name: tfmt(tr.T) + ' K',
            line: {width: chosen ? 1.8 : 1, color: chosen ? '#2f5d8a' : '#33332f'},
            hoverinfo: 'name+x'};
  });

  if (S.showfits && S.fitcurves) {
    S.fitcurves.forEach(fc => {
      S.traces.forEach((tr, i) => {
        const p = fc.byT.get(tr.T.toFixed(3));
        if (!p) return;
        const mx = viewMax(tr);            // same normalisation as its data
        const d = pendingShift(tr.T);      // fits live in the traces' frame
        const X = [], Y = [];
        for (let n = 0; n < p.ppm.length; n++) {
          const x = p.ppm[n] + d;
          if (r && (x < r[0] - 0.02 || x > r[1] + 0.02)) continue;
          X.push(x); Y.push((p.fit[n] / mx) * S.amp + off[i]);
        }
        if (X.length) data.push({x: X, y: Y, type: 'scatter', mode: 'lines',
          line: {width: p.used === false ? 1.2 : 1.5, color: fc.color,
                 dash: p.used === false ? 'dot' : 'solid'},
          opacity: p.used === false ? 0.6 : 1,
          hoverinfo: 'skip', name: fc.name + ' fit', showlegend: false});
      });
    });
  }
  const shapes = [], ann = [];
  S.regions.forEach((r, i) => {
    if (r.windows) {
      // one band per spectrum: a staircase when the signals drift
      S.traces.forEach((tr, k) => {
        const w = r.windows[tkey(tr.T)] || [r.lo, r.hi];
        shapes.push({type: 'rect', xref: 'x', yref: 'y',
          x0: w[0], x1: w[1], y0: off[k] - 0.02, y1: off[k] + 0.53,
          fillcolor: COLORS[i % 6], opacity: r === S.sel ? 0.16 : 0.08,
          line: {width: 0}, layer: 'below'});
      });
    } else shapes.push({type: 'rect', xref: 'x', yref: 'paper',
      x0: r.lo, x1: r.hi, y0: 0, y1: 1, fillcolor: COLORS[i % 6],
      opacity: r === S.sel ? 0.16 : 0.08, line: {width: 0}, layer: 'below'});
    ann.push({x: (r.lo + r.hi) / 2, y: 1.012, xref: 'x', yref: 'paper',
      text: r.name, showarrow: false, font: {size: 11,
      color: COLORS[i % 6]}});
    r.sites.forEach(st => shapes.push({type: 'line', xref: 'x', yref: 'paper',
      x0: st.shift_ppm, x1: st.shift_ppm, y0: 0, y1: 1,
      line: {color: COLORS[i % 6], width: 1, dash: 'dot'}}));
  });
  const mark = (id, color) => {
    const v = num($(id).value);
    if (v !== null) shapes.push({type: 'line', xref: 'x', yref: 'paper',
      x0: v, x1: v, y0: 0, y1: 1, line: {color, width: 1.2, dash: 'dash'}});
  };
  const band = (a, b, color) => {
    const lo = num($(a).value), hi = num($(b).value);
    if (lo !== null && hi !== null) shapes.push({type: 'rect', xref: 'x',
      yref: 'paper', x0: lo, x1: hi, y0: 0, y1: 1, fillcolor: color,
      opacity: 0.13, line: {width: 0}, layer: 'below'});
  };
  (S.refs || []).forEach(rf => {
    if (rf.lo !== null && rf.hi !== null && rf.lo !== undefined)
      shapes.push({type: 'rect', xref: 'x', yref: 'paper',
        x0: rf.lo, x1: rf.hi, y0: 0, y1: 1, fillcolor: '#2f5d8a',
        opacity: 0.13, line: {width: 0}, layer: 'below'});
  });
  band('#noise0', '#noise1', '#6b6b66');

  const lab = S.traces.map((tr, i) => ({x: 0, y: off[i] + 0.06, xref: 'paper',
    yref: 'y', text: ' ' + tfmt(tr.T) + ' K', showarrow: false,
    xanchor: 'left', font: {size: 9, color: '#6b6b66'}}));

  Plotly.react('stack', data, {
    margin: {l: 46, r: 14, t: 22, b: 42},
    xaxis: Object.assign({title: 'δ / ppm', zeroline: false},
      S.xrange ? {range: [S.xrange[1], S.xrange[0]]}
               : {autorange: 'reversed'}),
    yaxis: {showticklabels: false, zeroline: false, fixedrange: false,
            title: 'low T (bottom)  →  high T (top)',
            // fixed: scaling the traces must not move the baselines, so the
            // range does not follow the scale; tall peaks simply run into the
            // spectrum above, as on paper
            range: [-0.35, off[off.length - 1] + 1.25]},
    showlegend: false, shapes, annotations: ann.concat(lab),
    dragmode: dragModeFor(S.pick),
    selectdirection: 'h', hovermode: 'closest',
    plot_bgcolor: '#fff', paper_bgcolor: '#fff', font: {size: 11}
  }, {responsive: true, displaylogo: false, doubleClick: false,
      modeBarButtonsToRemove: ['lasso2d', 'autoScale2d']});

  const gd = $('#stack');
  if (S.pick === 'drag') setDragLayer(false);
  if (!gd._wired) {
    gd._wired = true;
    gd.on('plotly_selected', ev => {
      if (!ev || !ev.range || !S.pick) return;
      const [a, b] = ev.range.x;
      onRange(Math.min(a, b), Math.max(a, b));
      if (!S.pick) Plotly.relayout(gd, {dragmode: 'zoom'});
    });
    // Use the cursor position, NOT plotly_click's ev.points[0].x.  That
    // reports the nearest data vertex found by hovermode:'closest' across
    // every stacked trace, so with traces overlapping it can land on a
    // neighbouring point some way from where the user actually clicked.
    // A plain DOM listener also lets a click land on empty space between
    // traces, which plotly_click ignores altogether.
    gd.addEventListener('dblclick', () => resetZoom());
    gd.addEventListener('click', ev => {
      if (S.pick !== 'site' && S.pick !== 'calib') return;
      if (ev.detail > 1) return;     // the second half of a double-click
      const x = ppmFromEvent(gd, ev);
      if (x !== null) onPoint(x);
    });
    // Drag a spectrum left or right.  Pressing on a spectrum selects it
    // (and the dropdown follows), moving shifts it live, releasing keeps
    // the shift as that spectrum's offset.  Plotly's drag layer sits on
    // top of the plot and takes the mouse for itself, so the press is
    // caught in the capture phase before Plotly sees it, the movement is
    // followed on the document (Plotly covers the page during its own
    // drags), and the layer is switched off while drag mode is on.
    const dragState = {on: false};
    gd.addEventListener('mousedown', ev => {
      if (S.pick !== 'drag' || ev.button !== 0) return;
      const x = ppmFromEvent(gd, ev);
      if (x === null) return;
      const i = traceFromEvent(gd, ev);
      if (i === null || !S.traces[i]) return;
      const key = tkey(S.traces[i].T);
      const sel = $('#alignT');
      if (sel) sel.value = key;
      dragState.on = true; dragState.key = key; dragState.x0 = x;
      dragState.off0 = S.offsets[key] || 0;
      ev.preventDefault(); ev.stopPropagation();
    }, true);
    document.addEventListener('mousemove', ev => {
      if (!dragState.on) return;
      const x = ppmFromEvent(gd, ev);
      if (x === null) return;
      S.offsets[dragState.key] = +(dragState.off0 + (x - dragState.x0)).toFixed(4);
      ev.preventDefault();
      if (!dragState.raf) dragState.raf = requestAnimationFrame(() => {
        dragState.raf = null; drawStack(); });
    }, true);
    document.addEventListener('mouseup', () => {
      if (!dragState.on) return;
      dragState.on = false;
      setOffset(dragState.key, S.offsets[dragState.key] || 0);
      drawStack();
    }, true);
    // show exactly what a click would take, so the mapping is never a guess
    gd.addEventListener('mousemove', ev => {
      const el = $('#pickppm');
      if (!S.pick || !el) return;
      const x = ppmFromEvent(gd, ev);
      el.textContent = x === null ? '' : x.toFixed(3) + ' ppm';
    });
    // re-scale to whatever is in view after a zoom / pan
    gd.on('plotly_relayout', ev => {
      // No timer-based guard against our own redraws here.  A fixed window
      // swallowed genuine zooms that arrived inside it, so Plotly applied the
      // new axis while this state kept the old one -- the axis then showed
      // one region and the traces another.  The range comparison below
      // already filters the echo of our own Plotly.react.
      if (!ev) return;
      let r = null;
      if (ev['xaxis.autorange']) r = null;
      else if (ev['xaxis.range[0]'] !== undefined)
        r = [ev['xaxis.range[0]'], ev['xaxis.range[1]']].sort((a, b) => a - b);
      else if (Array.isArray(ev['xaxis.range']))
        r = ev['xaxis.range'].slice().sort((a, b) => a - b);
      else return;
      const same = (!r && !S.xrange) ||
        (r && S.xrange && Math.abs(r[0] - S.xrange[0]) < 1e-9 &&
         Math.abs(r[1] - S.xrange[1]) < 1e-9);
      if (same) return;
      S.xrange = r;
      S.redrawing = true;
      drawStack();
      setTimeout(() => S.redrawing = false, 60);
      $('#zoomchip').hidden = !r;
      if (r) $('#zoomlabel').textContent =
        `${r[0].toFixed(3)} – ${r[1].toFixed(3)} ppm`;
      refetchTraces();
    });
  }
}

['#tr', '#ts'].forEach(sel => $(sel) && $(sel).addEventListener('change', () => {
  if (!S.results) return;
  const on = document.querySelector('#restabs button.on');
  renderPanel(on ? on.dataset.i : 0);
}));
$('#units').addEventListener('change', async ev => {
  S.units = ev.target.value;
  if (!S.results) return;
  try {
    const j = await api('/api/summary', {job: S.job, units: S.units});
    S.results.forEach((r, i) => r.summary_text = j.summaries[i]);
  } catch (e) { /* keep the old text if the job has gone */ }
  const on = document.querySelector('#restabs button.on');
  renderPanel(on ? on.dataset.i : 0);
  toast('Showing ' + U().energy + ' and ' + U().entropy);
});
$('#showfits').addEventListener('change', ev => {
  S.showfits = ev.target.checked; drawStack();
});
// Two-finger scroll (or a mouse wheel) over the stack scales the traces in
// place: the baselines stay put, only the peaks grow.  Scrolling up makes
// them taller.  The readout above the plot shows the factor.
let ampFrame = null;
function setAmp(v) {
  S.amp = Math.min(20, Math.max(0.2, v));
  $('#amplabel').textContent = 'scale ×' + S.amp.toFixed(1);
  if (!ampFrame) ampFrame = requestAnimationFrame(() => { ampFrame = null; drawStack(); });
}
$('#stack').addEventListener('wheel', ev => {
  if (!S.traces.length) return;
  ev.preventDefault();
  const step = ev.deltaMode === 1 ? 0.06 : 0.003;          // lines or pixels per notch
  setAmp(S.amp * Math.exp(-ev.deltaY * step));
}, {passive: false});
$('#zoomreset').addEventListener('click', resetZoom);
$('#zoomregion').addEventListener('click', () => {
  if (!S.sel) return toast('Select a region first.');
  const pad = 0.15 * (S.sel.hi - S.sel.lo);
  S.xrange = [S.sel.lo - pad, S.sel.hi + pad];
  $('#zoomchip').hidden = false;
  $('#zoomlabel').textContent =
    `${S.xrange[0].toFixed(3)} – ${S.xrange[1].toFixed(3)} ppm`;
  S.redrawing = true; drawStack(); setTimeout(() => S.redrawing = false, 60);
  refetchTraces();
});

// Exact chemical shift under the mouse, via the x-axis pixel mapping.
// Handles the reversed axis and any zoom level.
function ppmFromEvent(gd, ev) {
  const fl = gd._fullLayout;
  if (!fl || !fl.xaxis) return null;
  const xa = fl.xaxis;
  // Measure against Plotly's drag layer, whose bounding box IS the plotting
  // area. Deriving it from the container instead (rect.left + xa._offset)
  // silently picks up the container's 1px border and any padding, which puts
  // every pick a fraction of a ppm to one side of the cursor.
  const drag = gd.querySelector('.nsewdrag') ||
               gd.querySelector('.draglayer rect');
  let px, len;
  if (drag) {
    const r = drag.getBoundingClientRect();
    px = ev.clientX - r.left;
    len = r.width;
  } else {
    const bb = gd.getBoundingClientRect();
    px = ev.clientX - bb.left - (xa._offset || 0);
    len = xa._length || bb.width;
  }
  if (!(len > 0) || px < -1 || px > len + 1) return null;   // off the axes
  px = Math.min(Math.max(px, 0), len);
  const [a, b] = xa.range;
  return a + (px / len) * (b - a);            // handles the reversed axis
}

// ---------------------------------------------------------------- picking
// Which button is lit is derived from S, never set by hand: the reference
// and site rows are re-rendered while a pick is running, so any class put on
// the old button dies with it.  Call this after anything that redraws them.
function syncPickButtons() {
  $$('.pick').forEach(b => {
    let on;
    if (b.dataset.refdrag !== undefined) {
      on = S.pick === 'ref' && +b.dataset.refdrag === S.refIdx;
    } else if (b.dataset.addsite !== undefined) {
      on = S.pick === 'site' && S.sel && b.dataset.addsite === String(S.sel.id);
    } else {
      on = b.dataset.pick !== undefined && b.dataset.pick === S.pick;
    }
    b.classList.toggle('active', !!on);
  });
}
function startPick(kind, msg) {
  S.pick = kind;
  $('#pickbar').hidden = false; $('#pickmsg').textContent = msg;
  $('#pickppm').textContent = '';
  syncPickButtons();
  Plotly.relayout('stack', {dragmode: dragModeFor(kind)});
  setDragLayer(kind !== 'drag');
  if (kind === 'drag' || kind === 'calib') drawStack();   // highlight the chosen spectrum
}
// Plotly's drag layer is what turns mouse gestures into zooms and selects;
// while a spectrum is being dragged it must not see the mouse at all.
function setDragLayer(on) {
  $$('#stack .draglayer, #stack .nsewdrag').forEach(el => {
    el.style.pointerEvents = on ? '' : 'none'; });
}
function endPick() {
  const was = S.pick;
  S.pick = null; $('#pickbar').hidden = true;
  syncPickButtons();
  Plotly.relayout('stack', {dragmode: 'zoom'});
  setDragLayer(true);
  if (was === 'drag' || was === 'calib') drawStack();     // drop the highlight
}
$('#pickcancel').onclick = endPick;
$$('.pick').forEach(b => b.onclick = () => {
  const k = b.dataset.pick;
  if (S.pick === k) return endPick();
  startPick(k, {
    drag: 'Press on a spectrum and drag it left or right. Cancel when done.',
    calib: 'Click a point of the selected spectrum, then enter the chemical shift it should have.',
    ref: 'Drag across the non-exchanging reference peak.',
    noise: 'Drag across an empty stretch of baseline.',
    region: 'Drag across the chemical-shift range to fit.',
    site: 'Click each exchanging peak. Press cancel when done.'
  }[k]);
});
function onRange(lo, hi) {
  const k = S.pick;
  endPick();                       // before addRegion, which starts its own
  if (k === 'ref') {
    S.refs = S.refs || [];
    if (S.refIdx === undefined || !S.refs[S.refIdx]) {
      S.refs.push({lo: null, hi: null, mult: ''});
      S.refIdx = S.refs.length - 1;
    }
    S.refs[S.refIdx].lo = +lo.toFixed(3);
    S.refs[S.refIdx].hi = +hi.toFixed(3);
    S.refIdx = undefined;
    S.preDirty = true; renderRefs();
  }
  else if (k === 'noise') { $('#noise0').value = lo.toFixed(3);
                            $('#noise1').value = hi.toFixed(3); }
  else if (k === 'region') addRegion(lo, hi);
  drawStack();
}
function onPoint(x) {
  if (S.pick === 'calib') {
    const key = selectedAlignT();
    if (!key) return;
    const ans = prompt(`This point is at ${x.toFixed(4)} ppm on the ${tfmt(key)} K spectrum. Chemical shift it should have (ppm):`, x.toFixed(4));
    if (ans === null) return;
    const target = parseFloat(ans);
    if (!isFinite(target)) return toast('Not a number.');
    const d = target - x;
    const keys = $('#calibAll') && $('#calibAll').checked ? S.traces.map(tr => tkey(tr.T)) : [key];
    keys.forEach(k => setOffset(k, (S.offsets[k] || 0) + d));
    endPick();
  }
  else if (S.pick === 'site' && S.sel) {
    if (x < S.sel.lo || x > S.sel.hi) return toast('Click inside the region.');
    const site = {label: String.fromCharCode(65 + S.sel.sites.length),
                  shift_ppm: +x.toFixed(4), multiplicity: '', couplings: '',
                  population: 1, fit_dshift_dT: true};
    S.sel.sites.push(site);
    renderRegions();
    detectJ(S.sel, [site]);          // fill in the multiplicity for them
  }
  drawStack();
}

// ---------------------------------------------------------------- regions
// Ask the server what multiplet each site looks like, using whichever tab
// resolves it best.  Fitting a doublet as a singlet gives a confidently
// wrong barrier, so this should not be something the user has to remember.
async function detectJ(region, sites, force) {
  if (!region || !sites.length) return;
  try {
    const j = await api('/api/detect_j', {
      shifts: sites.map(s => +s.shift_ppm),
      multiplicities: sites.map(s => s.multiplicity || '')});
    const found = [], failed = [], own = [];
    // in mutual exchange the splitting between the sites is the J of the
    // region, not a passive coupling of either site: do not count it twice
    const jm = region.exchange_mode === 'mutual'
      ? String(region.j_mutual || '').split(/[,\s]+/).map(Number).filter(v => isFinite(v) && v > 0) : [];
    const isOwn = v => jm.some(J => Math.abs(v - J) <= Math.max(1.0, 0.1 * J));
    j.sites.forEach((r, i) => {
      const st = sites[i];
      if (r.error) { failed.push(`${st.label}: ${r.error}`); return; }
      if (r.couplings && r.couplings.length && jm.length) {
        const keep = r.couplings.filter(v => !isOwn(v));
        if (keep.length < r.couplings.length) {
          own.push(st.label);
          r = Object.assign({}, r, {couplings: keep, n_lines: keep.length ? r.n_lines : 1,
                                    singlet: !keep.length});
        }
      }
      if (r.couplings && r.couplings.length) {
        st.couplings = r.couplings.join(', ');
        // a pattern the user typed is authoritative; the button overrides
        if (force || !st.multiplicity)
          st.multiplicity = MULT_NAME[r.n_lines] || '';
        found.push(`${st.label}: ${st.multiplicity || r.n_lines +
                   ' lines'}, J = ${r.couplings[0]} Hz`);
      } else if (r.singlet) {
        // write it down: an empty box means "not determined", which is not
        // the same as "determined to be a singlet"
        if (force || !st.multiplicity) { st.multiplicity = 's';
                                         st.couplings = ''; }
        found.push(`${st.label}: s`);
      } else {
        // Report this whether or not a pattern was typed.  Only reporting
        // failures for sites that already had a multiplicity meant that
        // pressing "detect J" on a signal it could not measure gave no
        // feedback at all -- indistinguishable from a dead button.
        failed.push(`${st.label}: ${r.reason || 'no splitting found'}`);
      }
    });
    renderRegions();
    const msg = [];
    if (own.length) msg.push(`${own.join(', ')}: the ${jm.join('/')} Hz splitting is the coupling ` +
                             'between the sites (mutual exchange), already in the J box below, not a passive J');
    if (found.length) msg.push('Detected — ' + found.join('; '));
    if (failed.length)
      msg.push('No splitting measured — ' + failed.join('; ') +
               '. These will be fitted as singlets; type the pattern in the ' +
               'mult box if that is wrong.');
    toast(msg.join('  |  ') || 'Nothing to detect.',
          failed.length ? 9000 : 6000);
  } catch (e) {
    // never fail silently: "nothing happened" is the worst possible feedback
    toast('Multiplicity detection failed: ' + (e && e.message || e), 7000);
  }
}

// the overlay belongs to a particular set of regions and preprocessing; drop
// it as soon as either changes, so a stale fit is never shown over new data
function invalidateFits(redraw) {
  if (!S.fitcurves) return;
  S.fitcurves = null;
  $('#fitstoggle').hidden = true;
  if (redraw !== false) drawStack();
}
// The settings a region shares with its neighbours: how the populations and
// 1/T2 are treated and which link group it reports to.  The exchange mode,
// sites and windows are the region's own.
const SHARED_SETTINGS = ['population_model', 'r2_mode', 'link', 'baseline_order', 'fit_shift_offset'];

function addRegion(lo, hi) {
  invalidateFits();
  const r = {id: ++S.seq, name: 'region ' + S.seq, lo: +lo.toFixed(3),
             hi: +hi.toFixed(3), sites: [], windows: null, drawn: null, population_model: 'equal',
             r2_mode: 'reference_scaled', baseline_order: 1};
  // a new region takes the first one's settings: one choice for the series
  if (S.regions.length) SHARED_SETTINGS.forEach(k => { if (S.regions[0][k] !== undefined) r[k] = S.regions[0][k]; });
  S.regions.push(r); S.sel = r; renderRegions();
  step(3, true);
  findSites(r);
}

// Look for the exchanging signals as soon as a region is drawn.  Whatever is
// found is a starting point, not a verdict -- sites can be added by clicking
// and removed with the x.
async function findSites(r) {
  toast('Looking for signals in ' + r.lo + '–' + r.hi + ' ppm …', 3000);
  let found = [], j = {};
  try {
    // the server must look at the spectra as they are on screen: a spectrum
    // moved by hand is only moved on the server once preprocessing is applied
    if (S.preDirty || !S.hasPre) await applyPreprocessing();
    j = await api('/api/find_sites', {lo: r.lo, hi: r.hi});
    found = j.sites || [];
    r._fromT = j.from_T;
  } catch (e) { /* fall through to manual picking */ }

  if (found.length >= 2) {
    r.sites = found.map((s, i) => ({
      label: String.fromCharCode(65 + i),
      shift_ppm: +(+s.shift_ppm).toFixed(4),
      // only claim 's' when the peak is strong enough to have shown a
      // splitting had there been one; otherwise leave it undetermined
      multiplicity: (s.n_lines === 1 && (s.snr || 0) < 6)
                    ? '' : (MULT_NAME[s.n_lines] || ''),
      couplings: (s.couplings || []).length ? s.couplings[0] : '',
      population: 1, fit_dshift_dT: true}));
    if (j.mutual) {
      // two doublets whose splitting collapses with the exchange: the sites
      // are coupled to each other and swap -- mutual exchange
      r.exchange_mode = 'mutual'; r.j_mutual = String(j.mutual.J);
      r.population_model = 'equal';
      r.sites.forEach(st => { st.couplings = ''; st.multiplicity = 's'; });
    }
    renderRegions(); drawStack();
    if (j.mutual) {
      toast(`Two doublets, J = ${j.mutual.J} Hz, whose splitting disappears as the ` +
            `exchange speeds up: an AB pair swapping places. Exchange set to ` +
            `mutual with that J between the sites; change it back to classical ` +
            `if these are really four separate signals.`, 12000);
      return;
    }
    const desc = r.sites.map(s => `${s.label} ${s.shift_ppm}` +
      (s.couplings ? ` (${s.multiplicity}, J=${s.couplings})`
                   : ` (${s.multiplicity || 'multiplicity unclear'})`))
      .join(', ');
    toast(`Found ${found.length} signals at ${r._fromT}\u00A0K — ${desc}. ` +
          'Add more by clicking, or remove with the ×.', 9000);
  } else {
    renderRegions();
    toast(found.length === 1
      ? 'Only one signal found — click the exchanging peaks yourself.'
      : 'No signals found automatically — click the exchanging peaks.', 7000);
    startPick('site', 'Click each exchanging peak inside "' + r.name +
              '". Cancel when done.');
  }
}
// One window per spectrum, following the signals: the centre of the sites
// +- n x their separation on each tab.  The region drawn by hand only says
// where to look; the windows can stick out of it, and they form a staircase
// when the signals drift.
async function autoWindows(r) {
  if (r.sites.length < 2) {
    return toast('Auto window needs the two exchanging sites first (find sites, or click them).', 6000);
  }
  const margin = r.margin ?? 0.05;
  // Always search where the region was DRAWN.  After a first run from/to
  // hold the union of the windows, which can reach a neighbouring region's
  // signals; searching there a second time tracked those instead.
  const base = r.drawn || [r.lo, r.hi];
  toast(`Following the signals of ${r.name} (margin ${margin} ppm) …`, 3000);
  try {
    if (S.preDirty || !S.hasPre) await applyPreprocessing();
    const j = await api('/api/auto_windows', {lo: base[0], hi: base[1], margin,
      region: {name: r.name,
               shift_T: (r._fromT != null && isFinite(r._fromT)) ? +r._fromT : null,
               sites: r.sites.map(s => ({label: s.label, shift_ppm: +s.shift_ppm,
                 multiplicity: (s.multiplicity || '').trim(),
                 couplings: String(s.couplings || '').split(/[,\s]+/)
                   .filter(Boolean).map(Number).filter(v => isFinite(v))}))}});
    r.windows = {};
    j.windows.forEach(w => { r.windows[tkey(w.T)] = [w.lo, w.hi]; });
    r.drawn = base;
    r.lo = +j.union[0].toFixed(3); r.hi = +j.union[1].toFixed(3);
    invalidateFits(false);
    renderRegions(); drawStack();
    const res = j.windows.filter(w => w.resolved), mer = j.windows.filter(w => !w.resolved);
    const dd = j.windows[0].dd, sf = +$('#sf').value || 0;
    const w0 = j.windows[0], width = w0.hi - w0.lo;
    toast(`${r.name}: windows set on ${j.windows.length} spectra, each ` +
      `${width.toFixed(3)} ppm wide (Δδ = ${dd.toFixed(4)} ppm` +
      (sf ? ` = ${(dd * sf).toFixed(1)} Hz` : '') +
      (w0.T_dd != null ? ` measured at ${tfmt(w0.T_dd)} K` : ' from the entered shifts') +
      ` + ${margin} ppm beyond each signal` +
      `), centred on the signals of each spectrum: ${res.length} resolved` +
      (mer.length ? `, ${mer.length} merged (centre of the envelope)` : '') + '.', 9000);
  } catch (e) {
    toast('Auto window failed: ' + e.message, 8000);
  }
}

// The label permutation of a mutual event, from 'A-B, C-D' / 'A>B>C', as
// the list the server takes: perm[q] = where the nucleus at site q goes.
// Returns null for blank (the server's default cycle), an error string with
// ``explain`` set when the text does not parse.
function permutationOf(r, explain) {
  const txt = (r.permutation_text || '').trim();
  if (r.exchange_mode !== 'mutual' || r.sites.length < 3 || !txt) return null;
  const idx = {}; r.sites.forEach((s, i) => { idx[String(s.label).trim().toUpperCase()] = i; });
  const perm = r.sites.map((_, i) => i), seen = new Set();
  for (const part of txt.split(',').map(t => t.trim()).filter(Boolean)) {
    const names = part.split(/[-–>]+/).map(t => t.trim().toUpperCase()).filter(Boolean);
    if (names.length < 2) return explain ? `"${part}": name two or more sites` : null;
    const ids = names.map(n => idx[n]);
    if (ids.some(v => v === undefined)) return explain ? `"${part}": unknown site label` : null;
    if (ids.some(v => seen.has(v))) return explain ? `"${part}": a site appears twice` : null;
    ids.forEach(v => seen.add(v));
    for (let q = 0; q < ids.length; q++) perm[ids[q]] = ids[(q + 1) % ids.length];
  }
  return perm;
}

// Conformers mode: which sites form each conformer and the J inside each,
// as the server takes them.  Returns {conformers, j_conf}, or an error
// string with ``explain`` set, or null when not in that mode.
function conformersOf(r, explain) {
  if (r.exchange_mode !== 'conformers') return null;
  const labels = r.sites.map(st => String(st.label).trim().toUpperCase());
  const lists = [r.conf1_text, r.conf2_text].map(t => String(t || '').split(/[,\s]+/).filter(Boolean).map(v => v.toUpperCase()));
  if (!lists[0].length || !lists[1].length) return explain ? 'Conformers: list the sites of both conformers.' : null;
  if (lists[0].length !== lists[1].length) return explain ? 'Conformers: both conformers must have the same number of sites, in the same nucleus order.' : null;
  const all = lists.flat();
  for (const v of all) if (!labels.includes(v)) return explain ? `Conformers: unknown site "${v}".` : null;
  if (new Set(all).size !== all.length) return explain ? 'Conformers: a site appears twice.' : null;
  if (all.length !== labels.length) return explain ? 'Conformers: every site must belong to one conformer.' : null;
  const n = lists[0].length;
  const siteJ = lab => String((r.sites[labels.indexOf(lab)] || {}).couplings || '')
    .split(/[,\s]+/).map(Number).filter(v => isFinite(v) && v > 0)[0];
  const parts = String(r.jconf_text || '').split('|');
  const j_conf = lists.map((_, c) => {
    const part = parts[c] || '';
    const vals = part.split(/[,\s]+/).filter(Boolean).map(Number).filter(v => isFinite(v));
    if (!vals.length) {
      // not typed: the doublet splitting "find sites" read on this conformer's sites
      const own = (lists[c] || []).map(siteJ).filter(v => v);
      return own.length ? +(own.reduce((a, b) => a + b, 0) / own.length).toFixed(2) : null;
    }
    if (vals.length === 1) return vals[0];
    const M = Array.from({length: n}, () => Array(n).fill(0));
    let q = 0;
    for (let a = 0; a < n; a++) for (let b = a + 1; b < n; b++) M[a][b] = vals[q++] || 0;
    return M;
  });
  return {conformers: lists, j_conf};
}

// A site's passive couplings as sent with the fit: in conformers mode the
// coupling inside the conformer is the region's, so a site's J equal to it
// is not a passive partner and is left out.
function passiveCouplings(r, s, cf) {
  const vals = String(s.couplings || '').split(/[,\s]+/).filter(Boolean).map(Number).filter(v => isFinite(v));
  if (!cf || !cf.conformers) return vals;
  const lab = String(s.label).trim().toUpperCase();
  const c = cf.conformers.findIndex(l => l.includes(lab));
  const J = c >= 0 ? cf.j_conf[c] : null;
  if (typeof J !== 'number') return vals;
  return vals.filter(v => Math.abs(v - J) > Math.max(1.0, 0.1 * J));
}
// ... and its multiplicity with respect to those passive partners only
function passiveMult(r, s, cf) {
  const m = (s.multiplicity || '').trim();
  if (!cf || !cf.conformers) return m;
  const all = String(s.couplings || '').split(/[,\s]+/).filter(Boolean).map(Number).filter(v => isFinite(v));
  const left = passiveCouplings(r, s, cf);
  if (left.length === all.length) return m;
  return left.length ? m : 's';
}

// The J between mutually exchanging sites, as the server takes it: one
// number, or the upper triangle of the J matrix as a full matrix.
function mutualJ(r) {
  if (r.exchange_mode !== 'mutual') return null;
  const vals = String(r.j_mutual || '').split(/[,\s]+/).filter(Boolean).map(Number).filter(v => isFinite(v));
  if (!vals.length) return null;
  const n = r.sites.length;
  if (vals.length === 1) return vals[0];
  const M = Array.from({length: n}, () => Array(n).fill(0));
  let q = 0;
  for (let a = 0; a < n; a++) for (let b = a + 1; b < n; b++) M[a][b] = vals[q++] || 0;
  return M;
}

async function autoWindowsAll() {
  const todo = S.regions.filter(r => r.sites.length >= 2);
  const skipped = S.regions.length - todo.length;
  if (!todo.length) return toast('No region has its two sites yet.', 5000);
  const margin = Math.max(0, +$('#nwin-all').value || 0);   // one margin for every region
  S.regions.forEach(r => { r.margin = margin; });
  for (const r of todo) await autoWindows(r);
  if (skipped) toast(`${skipped} region${skipped > 1 ? 's' : ''} without two sites left as drawn.`, 6000);
}

function renderRegions() {
  $('#regions').innerHTML = S.regions.map((r, i) => `
  <div class="region ${r === S.sel ? 'sel' : ''}" data-id="${r.id}">
    <div class="region-head">
      <span class="swatch" style="background:${COLORS[i % 6]}"></span>
      <input value="${r.name}" data-f="name">
      <button class="xbtn" data-del="${r.id}" title="delete region">×</button>
    </div>
    <div class="row">
      <label>from <input type="number" step="0.001" value="${r.lo}"
        data-f="lo"></label>
      <label>to <input type="number" step="0.001" value="${r.hi}"
        data-f="hi"></label>
    </div>
    <div class="sub">${r.exchange_mode === 'mutual'
      ? `Sites (${r.sites.length}) — shift, then <b>mult</b> and <b>J / Hz</b> to
         <i>other</i>, passive partners only (the coupling between the sites themselves is
         the J below, so an AB pair is two <code>s</code> here), population`
      : `Sites (${r.sites.length}) — shift, <b>mult</b>
      (<code>d</code>, <code>t</code>, <code>dt</code>&hellip;; blank = work it
      out), <b>J / Hz</b> (one per splitting), population`}</div>
    ${r.sites.map((s, j) => `
      <div class="site">
        <input class="lab" value="${s.label}" data-s="${j}" data-f="label">
        <input class="shift" type="number" step="0.001" value="${s.shift_ppm}"
          data-s="${j}" data-f="shift_ppm">
        <input class="mult" value="${s.multiplicity || ''}" placeholder="mult"
          title="Multiplicity: s, d, t, q, p, sext, sept, or combinations like dd, dt, tt. Leave blank and it will be worked out from the spectra."
          data-s="${j}" data-f="multiplicity">
        <input class="j" value="${s.couplings}" placeholder="${r.exchange_mode === 'mutual' ? 'passive J' : 'J / Hz'}"
          title="One J per splitting, in the order written. 'dt' takes two values, e.g. 6.8, 7.2. Leave blank to measure them from the spectra."
          data-s="${j}" data-f="couplings">
        <input class="pop" type="number" step="0.01" value="${s.population}"
          data-s="${j}" data-f="population">
        <button class="xbtn" data-dels="${j}">×</button>
      </div>`).join('')}
    ${r.sites.some(s => s.r2_scale !== undefined && +s.r2_scale !== 1) ? `<div class="hint">relative intrinsic linewidth from the configuration: ${
      r.sites.filter(s => s.r2_scale !== undefined && +s.r2_scale !== 1).map(s => s.label + ' ×' + (+s.r2_scale)).join(', ')}</div>` : ''}
    <div class="row">
      <button class="pick" data-addsite="${r.id}">+ click to add sites</button>
      <button class="pick" data-detect="${r.id}">detect J</button>
      <button class="pick" data-find="${r.id}">find sites</button>
    </div>
    <div class="row nrow">
      <button class="pick" data-autowin="${r.id}"
        title="Set the window on every spectrum from the signals themselves: the two signals as they stand under slow exchange (their separation measured on the coldest resolved spectrum) plus this margin beyond each of them, centred on the signals of that spectrum. Once the signals have merged, the window is centred on the envelope. The region drawn by hand is only where to look; the windows may stick out of it.">auto window</button>
      <label>margin (ppm) <input type="number" step="0.01" min="0" class="nwin"
        data-nwin="${r.id}" value="${r.margin ?? 0.05}"></label>
    </div>
    <div class="row">
      <label>Populations
        <select data-f="population_model">
          ${['equal', 'fixed', 'thermo', 'free'].map(v =>
            `<option ${r.population_model === v ? 'selected' : ''}>${v}</option>`
          ).join('')}
        </select>
      </label>
      <label>1/T<sub>2</sub>
        <select data-f="r2_mode">
          ${['reference_scaled', 'reference', 'per_temperature', 'global']
            .map(v => `<option ${r.r2_mode === v ? 'selected' : ''}>${v}</option>`
          ).join('')}
      </select></label>
    </div>
    <div class="hint r2help"><b>${r.r2_mode}</b> ${R2_HELP[r.r2_mode] || ''}</div>
    <label class="check" title="A rigid shift of the ppm axis is fitted for each spectrum; it absorbs referencing drift between temperatures. Leave it on unless the spectra were aligned beforehand: a configuration with align_ppm turns it off, and so should you after aligning by hand, because fitting it on aligned spectra only costs a little precision.">
      <input type="checkbox" data-f="fit_shift_offset" ${r.fit_shift_offset === false ? '' : 'checked'}>
      rigid shift per spectrum (referencing drift)</label>
    <div class="row">
      <label>Exchange
        <select data-f="exchange_mode"
          title="classical: the sites are separate signals that exchange, and any J is to passive partners whose spin state survives the event (first-order multiplets). mutual: the sites are the nuclei of ONE coupled spin system and the event permutes them (AB ⇌ BA: ring inversion, a CH₂ whose two protons swap); strong coupling exact, J between the sites vanishes at fast exchange. conformers: the same coupled nuclei sit at their own shifts in each conformer and the event moves the molecule between conformers without swapping them; populations belong to the conformers. Exact for strong coupling — in the first-order limit it equals classical with the partner as a passive J.">
          ${[['classical', 'classical (passive J)'], ['mutual', 'mutual (AB ⇌ BA, coupled)'], ['conformers', 'conformers (coupled, no swap)']].map(([v, t]) =>
            `<option value="${v}" ${(r.exchange_mode || 'classical') === v ? 'selected' : ''}>${t}</option>`).join('')}
        </select>
      </label>
      ${(r.exchange_mode === 'mutual') ? `<label>J between the sites (Hz)
        <input class="jmut" data-jmut="${r.id}" value="${r.j_mutual || ''}" placeholder="e.g. 12.5"
          title="The coupling between the exchanging nuclei themselves (geminal J of a CH₂, for instance). One number for two sites; for more, the upper triangle row by row: J12, J13, …, J23, …"></label>` : ''}
    </div>
    ${(r.exchange_mode === 'mutual' && r.sites.length > 2) ? `<label>Which sites swap
      <input class="perm" data-perm="${r.id}" value="${r.permutation_text || ''}"
        placeholder="e.g. A-B, C-D   or   A>B>C"
        title="What the event does to the nuclei: 'A-B' swaps A and B; 'A>B>C' sends A to B's place, B to C's and C to A's; combine with commas, e.g. 'A-B, C-D' for two CH₂ groups inverting together. Blank = one cycle through all the sites in order."></label>` : ''}
    ${r.exchange_mode === 'conformers' ? `<div class="row nrow">
      <label>Conformer 1 sites <input class="conf" data-conf="1" data-rid="${r.id}" value="${r.conf1_text || ''}"
        placeholder="e.g. A, B" title="The sites of conformer 1, nucleus by nucleus, in the same order as conformer 2's."></label>
      <label>Conformer 2 sites <input class="conf" data-conf="2" data-rid="${r.id}" value="${r.conf2_text || ''}"
        placeholder="e.g. C, D" title="The sites of conformer 2 in the same nucleus order: the first of each list is the same nucleus, and so on."></label>
      <label>J in each (Hz) <input class="conf" data-jconf="${r.id}" value="${r.jconf_text || ''}"
        placeholder="e.g. 13 | 12" title="The coupling between the nuclei inside conformer 1, then inside conformer 2, separated by |. One number for two nuclei; for more, the upper triangle row by row. Starting values: the fit refines them."></label>
    </div>
    <div class="hint">Conformers: the same coupled nuclei at their own shifts in each conformer, no swap.
      Populations belong to the conformers (choose <b>thermo</b> for ΔH°, ΔS° of conformer 1 → 2);
      the sites' own mult and J are for other, passive partners.</div>` : ''}
    ${r.exchange_mode === 'mutual' ? `<div class="hint">Mutual exchange: the sites are one coupled
      spin system, populations are equal by symmetry, and the J above is between the sites themselves
      (a starting value; the fit refines it). Couplings to other, passive partners still go in each
      site's J box.</div>` : ''}
    <label>Link group
      <input class="link" data-link="${r.id}" value="${r.link || ''}" size="6"
        placeholder="none"
        title="Regions with the same letter report on the same A = B process and are pooled: one Eyring line and one van 't Hoff line. Labels need not agree; a swapped A/B is detected from the intensities.">
    </label>
    <label>Processes
      <input class="procs" data-procs="${r.id}" value="${r.processes || ''}"
        placeholder="blank = one process; e.g. A-B,C-D | A-C,B-D"
        title="Independent kinetic events, separated by |. Each lists the site pairs it swaps, by label or index. Blank = one process connecting all sites.">
    </label>
    ${r.population_model === 'equal' && r.sites.length > 1 ? '' :
      '<div class="hint">Uneven populations: choose <b>thermo</b> for ' +
      'ΔH°, ΔS° and ΔG° by van \'t Hoff.</div>'}
  </div>`).join('') || '<p class="hint">No regions yet.</p>';

  $$('#regions .region').forEach(el => {
    const r = S.regions.find(x => x.id == el.dataset.id);
    // Clicking a region selects it, which redraws the panel.  A click that
    // lands in a field must NOT do that: renderRegions() rebuilds the DOM,
    // so the box just clicked into is destroyed and focus falls to <body>
    // before a single character can be typed.  Only buttons were exempt;
    // the numeric boxes are filled by drag / pick / find-sites, so nobody
    // had typed into a region field until the link-group box arrived.
    el.onclick = ev => {
      if (ev.target.closest('input, select, textarea, label, button')) return;
      if (S.sel !== r) { S.sel = r; renderRegions(); drawStack(); }
    };
    const pin = el.querySelector('[data-procs]');
    if (pin) pin.onchange = () => { r.processes = pin.value; };
    const lin = el.querySelector('[data-link]');
    if (lin) lin.onchange = () => { r.link = lin.value.trim(); };
    el.querySelectorAll('[data-f]').forEach(inp => {
      inp.onchange = () => {
        const f = inp.dataset.f;
        if (inp.type === 'checkbox') {
          r[f] = inp.checked; invalidateFits(false); renderRegions(); return;
        }
        if (inp.dataset.s !== undefined) {
          const st = r.sites[+inp.dataset.s];
          st[f] = (f === 'shift_ppm' || f === 'population') ? +inp.value
                                                           : inp.value;
          // a pattern typed by hand tells the detector what to look for
          if (f === 'multiplicity' && inp.value.trim()) {
            renderRegions(); drawStack(); detectJ(r, [st]); return;
          }
        } else if (f === 'exchange_mode') {
          return;                                   // handled below
        } else {
          r[f] = (f === 'lo' || f === 'hi') ? +inp.value : inp.value;
          if ((f === 'lo' || f === 'hi') && r.windows) {
            r.windows = null; r.drawn = null;
            toast('Per-spectrum windows cleared: the region is one window again.', 4000);
          }
        }
        renderRegions(); drawStack();
      };
    });
    el.querySelectorAll('[data-dels]').forEach(b => b.onclick = ev => {
      ev.stopPropagation(); r.sites.splice(+b.dataset.dels, 1);
      renderRegions(); drawStack();
    });
    const fnd = el.querySelector('[data-find]');
    if (fnd) fnd.onclick = ev => { ev.stopPropagation(); S.sel = r;
      findSites(r); };
    el.querySelectorAll('[data-conf]').forEach(inp => inp.onchange = () => {
      r['conf' + inp.dataset.conf + '_text'] = inp.value.trim();
      const c = conformersOf(r, true);
      if (typeof c === 'string') toast(c, 7000); else invalidateFits(false);
    });
    const jc = el.querySelector('[data-jconf]');
    if (jc) jc.onchange = () => { r.jconf_text = jc.value.trim(); invalidateFits(false); };
    const pm = el.querySelector('[data-perm]');
    if (pm) pm.onchange = () => {
      r.permutation_text = pm.value.trim();
      const err = permutationOf(r, true);
      if (typeof err === 'string') toast(err, 7000); else invalidateFits(false);
    };
    const jm = el.querySelector('[data-jmut]');
    if (jm) jm.onchange = () => { r.j_mutual = jm.value.trim(); invalidateFits(false); };
    const xm = el.querySelector('[data-f="exchange_mode"]');
    if (xm) xm.onchange = () => {
      r.exchange_mode = xm.value;
      if (r.exchange_mode === 'conformers') {
        if (r.population_model === 'equal') r.population_model = 'thermo';
        toast('Conformers: list the sites of conformer 1 and of conformer 2 in the same nucleus order. ' +
              'A J that "find sites" read on those doublets is taken as the J inside the conformer.', 9000);
      }
      if (r.exchange_mode === 'mutual') {
        r.population_model = 'equal';
        // "find sites" reads the AB doublets as two sites each coupled to a
        // passive partner with the same J.  In mutual exchange that J is the
        // coupling between the sites themselves, so move it across.
        const js = r.sites.map(st => String(st.couplings || '').trim());
        if (r.sites.length >= 2 && js.every(v => v) && new Set(js).size === 1 && !/[,\s]/.test(js[0])) {
          if (!r.j_mutual) r.j_mutual = js[0];
          r.sites.forEach(st => { st.couplings = ''; st.multiplicity = 's'; });
          toast(`J = ${js[0]} Hz moved from the sites' passive couplings to the coupling between the sites.`, 7000);
        }
      }
      invalidateFits(false); renderRegions(); drawStack();
    };
    const nw = el.querySelector('[data-nwin]');
    if (nw) nw.onchange = () => { r.margin = Math.max(0, +nw.value || 0); };
    const aw = el.querySelector('[data-autowin]');
    if (aw) aw.onclick = ev => { ev.stopPropagation(); S.sel = r;
      autoWindows(r); };
    const det = el.querySelector('[data-detect]');
    if (det) det.onclick = ev => { ev.stopPropagation();
      detectJ(r, r.sites, true); };      // pressing it means "redo this" 
    const add = el.querySelector('[data-addsite]');
    if (add) add.onclick = ev => { ev.stopPropagation();
      if (S.pick === 'site' && S.sel && S.sel.id === r.id) return endPick();
      S.sel = r;
      renderRegions();
      startPick('site', 'Click each exchanging peak inside "' + r.name +
                '". Cancel when done.'); };
  });
  syncPickButtons();
  $$('#regions [data-del]').forEach(b => b.onclick = ev => {
    ev.stopPropagation();
    S.regions = S.regions.filter(x => x.id != b.dataset.del);
    if (S.sel && S.sel.id == b.dataset.del) S.sel = null;
    renderRegions(); drawStack();
  });
}

// ---------------------------------------------------------- reference peaks
function renderRefs() {
  const host = $('#refrows');
  if (!host) return;
  if (!S.refs) S.refs = [];
  host.innerHTML = S.refs.map((r, i) => `
    <div class="pickrow refrow">
      <span class="range">
        <input type="number" step="0.001" value="${r.lo ?? ''}"
          placeholder="from" data-r="${i}" data-f="lo">
        <input type="number" step="0.001" value="${r.hi ?? ''}"
          placeholder="to" data-r="${i}" data-f="hi">
        <input class="mult" value="${r.mult || ''}" placeholder="mult"
          title="s, d, t, q … leave blank for a singlet"
          data-r="${i}" data-f="mult">
      </span>
      <button class="pick" data-refdrag="${i}">drag</button>
      <button class="xbtn" data-refdel="${i}">×</button>
    </div>`).join('') ||
    '<p class="hint">None set.</p>';
  host.querySelectorAll('[data-f]').forEach(inp => {
    inp.onchange = () => {
      const r = S.refs[+inp.dataset.r], f = inp.dataset.f;
      r[f] = (f === 'mult') ? inp.value : num(inp.value);
      S.preDirty = true; drawStack();
    };
  });
  host.querySelectorAll('[data-refdel]').forEach(b => b.onclick = () => {
    S.refs.splice(+b.dataset.refdel, 1);
    S.preDirty = true; renderRefs(); drawStack();
  });
  host.querySelectorAll('[data-refdrag]').forEach(b => b.onclick = () => {
    const i = +b.dataset.refdrag;
    if (S.pick === 'ref' && S.refIdx === i) return endPick();
    S.refIdx = i;
    startPick('ref', 'Drag across reference peak ' + (i + 1) + '.');
  });
  syncPickButtons();
}
renderRefs();
$('#btn-addref').addEventListener('click', () => {
  S.refs = S.refs || []; S.refs.push({lo: null, hi: null, mult: ''});
  S.preDirty = true; renderRefs();
});

// ---------------------------------------------------------------- preprocess
$('#alignT') && $('#alignT').addEventListener('change', () => {
  if (S.pick === 'drag' || S.pick === 'calib') drawStack(); });
['#noise0', '#noise1'].forEach(
  s => $(s).addEventListener('change', () => { S.preDirty = true;
                                               drawStack(); }));
['#norm', '#als', '#sf'].forEach(
  s => $(s) && $(s).addEventListener('change', () => S.preDirty = true));

// Applying the preprocessing is what computes the reference linewidths, so a
// reference window typed but not applied used to fail the fit with "no
// reference peak window has been set" -- an invisible dependency on pressing
// a button.  The fit now applies anything outstanding itself.
async function applyPreprocessing() {
  const j = await api('/api/preprocess', {
    spectrometer_MHz: +$('#sf').value,
    normalise: $('#norm').value, baseline_als: $('#als').checked,
    offsets_ppm: S.offsets,
    references: (S.refs || []).filter(r => r.lo !== null && r.hi !== null),
    noise_window_ppm: [num($('#noise0').value), num($('#noise1').value)]
  });
  S.traces = j.traces; S.tracesFull = j.traces;
  S.tracesOffsets = Object.assign({}, S.offsets);   // the traces now carry them
  reportPreprocessing(j);
  S.traceKey = 'full'; S.preDirty = false;
  S.hasPre = true;
  invalidateFits(false); drawStack(); refetchTraces();
  return j;
}

// What the preprocessing found, written under step 2.  There is no button
// for it any more: the fit applies whatever is outstanding itself, and this
// report is filled in whenever that happens.
function reportPreprocessing(j) {
  const out = $('#r2out');
  if (!out) return;
  out.className = 'out';
  let msg = '';
  const d = j.r2_detail;
  if (j.r2_ref) {
    msg += 'intrinsic FWHM (Hz) from ' +
      (d ? d.windows.length : 1) + ' reference signal(s):\n  ' +
      j.T.map((t, i) => `${t.toFixed(0)}K ${(j.r2_ref[i] / Math.PI)
        .toFixed(2)}`).join('   ');
    if (d && d.spread) {
      const med = [...d.spread].sort((a, b) => a - b)[
        Math.floor(d.spread.length / 2)];
      msg += `\nthey disagree by ${(med * 100).toFixed(0)}% (median) — ` +
             'that is now the 1/T₂ uncertainty used in the error analysis';
      d.correlation.forEach((c, i) => {
        if (c < 0.3) msg += `\n! ${d.windows[i][0]}–${d.windows[i][1]} ppm ` +
          'does not track the others (r=' + c.toFixed(2) + ') — it may be a ' +
          'multiplet fitted as a singlet, too weak, or itself exchanging';
      });
    }
  }
  if (j.sigma) msg += (msg ? '\n' : '') + 'Noise measured for weighting.';
  out.textContent = msg; if (msg) out.classList.add('ok');
  step(2, true);
}

// ---------------------------------------------------------------- fit
// Python does not reload modules.  A server left running across an edit keeps
// answering with the old code, and its results look perfectly current -- they
// ARE current for that process.  Silent wrong numbers are the worst kind, so
// say it loudly and keep saying it until the server is restarted.
async function checkStaleCode() {
  let stale = false;
  try {
    const r = await fetch('/api/ping');
    const j = await r.json();
    const v = document.getElementById('version');
    if (v && j.version) v.textContent = 'v' + j.version;
    // A server old enough to lack the field is, by definition, old.
    stale = !('stale_code' in j) || !!j.stale_code;
  } catch (e) { return; }
  let bar = document.getElementById('stalebar');
  if (!stale) { if (bar) bar.remove(); return; }
  if (!bar) {
    bar = document.createElement('div');
    bar.id = 'stalebar';
    bar.style.cssText = 'position:fixed;top:0;left:0;right:0;z-index:9999;' +
      'background:#a4243b;color:#fff;padding:9px 14px;font-size:13px;' +
      'text-align:center';
    bar.textContent = 'This server started before the current source files. ' +
      'Its results come from the OLD code — restart it (quit server, then ' +
      'python3 coalescent.py) and fit again.';
    document.body.appendChild(bar);
  }
}
checkStaleCode();
setInterval(checkStaleCode, 20000);

if ($('#btn-autowin-all')) $('#btn-autowin-all').onclick = autoWindowsAll;
if ($('#btn-settings-all')) $('#btn-settings-all').onclick = () => {
  if (S.regions.length < 2) return toast('Only one region: nothing to copy to.', 4000);
  const src = S.regions[0];
  S.regions.slice(1).forEach(r => SHARED_SETTINGS.forEach(k => { r[k] = src[k]; }));
  invalidateFits(false); renderRegions(); drawStack();
  toast(`Populations ${src.population_model}, 1/T₂ ${src.r2_mode}, link group ${src.link || 'none'}` +
        `, baseline order ${src.baseline_order} copied from ${src.name} to ${S.regions.length - 1} region${S.regions.length > 2 ? 's' : ''}.`, 7000);
};

$('#btn-fit').onclick = async () => {
  await checkStaleCode();
  for (const r of S.regions) {
    const c = conformersOf(r, true);
    if (typeof c === 'string') return toast(`${r.name}: ${c}`, 8000);
  }
  const st = $('#fitstatus'); st.className = 'out'; $('#saverow').hidden = true;
  const regions = S.regions.map(r => ({
    name: r.name, ppm_window: [r.lo, r.hi], ppm_windows: r.windows || null,
    population_model: r.exchange_mode === 'mutual' ? 'equal' : r.population_model, r2_mode: r.r2_mode,
    exchange_mode: r.exchange_mode || 'classical', j_mutual: mutualJ(r),
    permutation: (p => Array.isArray(p) ? p : null)(permutationOf(r)),
    ...(c => (c && typeof c === 'object') ? c : {})(conformersOf(r)),
    processes: (r.processes || '').trim(), link: (r.link || '').trim(),
    baseline_order: +r.baseline_order, fit_shift_offset: r.fit_shift_offset !== false,
    killed: r.killed || [],
    killed_vh: r.killed_vh || [],
    forced: r.forced || [],
    shift_T: (r._fromT != null && isFinite(r._fromT)) ? +r._fromT : null,
    sites: r.sites.map(s => ({
      label: s.label, shift_ppm: +s.shift_ppm,
      population: +s.population || 1,
      multiplicity: passiveMult(r, s, conformersOf(r)),
      couplings: passiveCouplings(r, s, conformersOf(r)),
      fit_dshift_dT: !!s.fit_dshift_dT,
      r2_scale: (s.r2_scale !== undefined && isFinite(+s.r2_scale)) ? +s.r2_scale : 1}))
  }));
  try {
    setBar('#fitbar', 0.02);
    if (S.preDirty || !S.hasPre) {
      st.textContent = 'applying preprocessing…';
      await applyPreprocessing();     // computes the reference linewidths
    }
    st.textContent = 'starting…';
    S.units = $('#units').value;
    const j = await api('/api/fit', {regions, options: {
      sigma_T_random: +$('#tr').value, sigma_T_systematic: +$('#ts').value,
      units: S.units,
      eyring_weighting: S.eyW === 'weighted' ? 'weighted' : 'ols'}});
    // a new fit: the session file on disk is no longer this analysis until it is saved
    S.job = j.job; S.sess = null; poll(st);
  } catch (e) { st.textContent = e.message; st.classList.add('err'); }
};

function setBar(id, frac, done) {
  const el = $(id);
  if (!el) return;
  el.hidden = false;
  el.classList.toggle('done', !!done);
  el.firstElementChild.style.width =
    Math.max(0, Math.min(1, frac || 0)) * 100 + '%';
}

async function poll(st) {
  const r = await fetch('/api/job/' + S.job);
  const j = await r.json();
  st.textContent = j.message || j.status;
  setBar('#fitbar', j.progress, j.status === 'done');
  if (j.status === 'running') return setTimeout(() => poll(st), 500);
  if (j.status === 'error') {
    st.classList.add('err'); st.textContent = j.message; return;
  }
  st.classList.add('ok'); st.textContent = 'Fit complete.';
  S.results = j.results; S.linked = j.linked || []; $('#saverow').hidden = false;
  S.results.forEach(syncToggles);
  S.fitcurves = j.results.map((r, ri) => {
    const byT = new Map();
    r.panels.forEach(p => byT.set(p.T.toFixed(3), p));
    return {name: r.region, color: COLORS[ri % 6], byT, win: r.ppm_window};
  });
  S.showfits = true; $('#showfits').checked = true;
  $('#fitstoggle').hidden = false;
  drawStack();
  showResults();
  const nx = j.results.reduce((a, r) =>
    a + r.used.filter(u => !u).length, 0);
  toast('Fits are now drawn on the stack — use "zoom to selected region" ' +
        'to look closely.' + (nx ? '  Dotted curves are spectra that are not ' +
        'in the Eyring fit: killed by you, or with a rate that could not be ' +
        'determined from them.' : ''), nx ? 9000 : 5000);
}

// Everything the page holds that is not the spectra or the results: the
// settings and the regions, ready to be put back.
function sessionClient() {
  const plain = r => Object.fromEntries(Object.entries(r).filter(([k]) => !k.startsWith('_') || k === '_fromT'));
  return {sf: +$('#sf').value, tunit: $('#tunit') ? $('#tunit').value : 'K',
          norm: $('#norm').value, als: $('#als').checked,
          noise: [num($('#noise0').value), num($('#noise1').value)],
          offsets: S.offsets, refs: S.refs || [],
          regions: S.regions.map(plain), tr: +$('#tr').value, ts: +$('#ts').value,
          units: S.units, eyW: S.eyW, outdir: $('#outdir').value,
          figspec: $('#figspec').value, figwidth: $('#figwidth').value, figname: $('#figname').value,
          shown: shownSets()};
}
// Put a session back: the spectra from disk (found by name and content),
// then the settings, the regions and the saved results, without refitting.
// Is this JSON one of the results exports the program writes (all_results.json,
// <region>_results.json)?  Numbers only: it cannot be reopened, but we can say
// which file can.
function looksLikeResults(j) {
  const isPayload = v => v && typeof v === 'object' &&
    (('global' in v && 'diagnostics' in v) || ('eyring_global' in v && 'panels' in v));
  if (!j || typeof j !== 'object') return false;
  if (isPayload(j)) return true;
  const vals = Array.isArray(j) ? j : Object.values(j);
  return vals.length > 0 && vals.every(isPayload);
}
// A command-line configuration: the server looks the spectra up, translates
// the settings and regions into a session with no results, and the page opens
// that.  If the data are not where the config says, the user picks them and
// the configuration is applied afterwards (the same route a session takes).
function looksLikeConfig(j) {
  return !!j && typeof j === 'object' && !Array.isArray(j) && 'excel' in j && Array.isArray(j.regions);
}
async function loadConfig(cfg, name, text, quiet) {
  $('#filechip').textContent = 'reading ' + name + ' …';
  let j;
  try { j = await api('/api/config', {name, text: text || JSON.stringify(cfg)}); }
  catch (e) {
    $('#filechip').textContent = 'configuration not loaded';
    return alert('Could not use ' + name + ' as a configuration.\n\n' + e.message);
  }
  if (j.needs_files) {
    S.pendingSession = j.session;
    $('#filechip').textContent = name + ': spectra not found';
    if (quiet) return;                     // the spectra were chosen with it
    return alert(name + ' names spectra that were not found on this computer:\n\n' +
      (j.names || []).join('\n') + '\n\nUse the file picker to select them (the workbook, ' +
      'or all the CSV files of the series); the configuration is then applied.');
  }
  return loadSession(j.session);
}
async function loadSession(sess, name, quiet) {
  const what = name || 'That file';
  // sessions from before 1.0 carry "dnmr_session"; both load
  if (!sess || !(sess.coalescent_session || sess.dnmr_session)) {
    return alert(looksLikeResults(sess)
      ? what + ' is a results export written by Coalescent: the numbers of a fit, ' +
        'which cannot be reopened on their own.\n\nTo reopen the analysis, choose ' +
        'coalescent_session.json from the same folder (called session.dnmr.json in ' +
        'folders saved before version 1.0). The command line writes it too.'
      : what + ' is not a Coalescent file.\n\nThe picker takes a workbook, the CSV files ' +
        'of a series, a session (coalescent_session.json, written next to the results by ' +
        'save and by the command line), or a command-line configuration (a JSON with ' +
        '"excel" and "regions").');
  }
  $('#filechip').textContent = 'restoring session …';
  let j;
  try {
    j = await api('/api/session/spectra', {spectra: sess.spectra});
  } catch (e) {
    $('#filechip').textContent = 'session not restored';
    return alert('Could not load the spectra of that session.\n\n' + e.message);
  }
  if (j.needs_files) {
    S.pendingSession = sess;
    $('#filechip').textContent = 'session: spectra not found';
    if (quiet) return;                     // the spectra were chosen with it
    alert('The spectra of this session were not found on this computer.\n\n' +
          'Use the file picker to select these files, then the session will finish loading:\n\n' +
          (j.names || []).join('\n'));
    return;
  }
  afterLoad(j, j.file);
  finishSession(sess);
}
function finishSession(sess) {
  const c = sess.client || {};
  if (c.sf) $('#sf').value = c.sf;
  if (c.tunit && $('#tunit')) $('#tunit').value = c.tunit;
  if (c.norm !== undefined) $('#norm').value = c.norm;
  if (c.als !== undefined) $('#als').checked = !!c.als;
  // a session (or a configuration) without a noise window means an
  // unweighted fit, as on the command line: the boxes are cleared, not left
  // at the guess made when the workbook was loaded
  if (c.noise) { $('#noise0').value = c.noise[0] === null ? '' : c.noise[0];
                 $('#noise1').value = c.noise[1] === null ? '' : c.noise[1]; }
  if (c.tr !== undefined) $('#tr').value = c.tr;
  if (c.ts !== undefined) $('#ts').value = c.ts;
  if (c.units) { S.units = c.units; $('#units').value = c.units; }
  if (c.eyW) { S.eyW = c.eyW; try { localStorage.setItem('eyringWeighting', c.eyW); } catch (e) { /* */ } }
  if (c.outdir) $('#outdir').value = c.outdir;
  if (c.figspec !== undefined) $('#figspec').value = c.figspec;
  if (c.figwidth) $('#figwidth').value = c.figwidth;
  if (c.figname) $('#figname').value = c.figname;
  // the session file the page now works on: the folder it was saved in and
  // the time it carries.  A figure made later puts the figure box into it.
  S.sess = (sess.saved && c.outdir) ? {dir: c.outdir, saved: sess.saved} : null;
  S.offsets = Object.assign({}, c.offsets || {}); S.tracesOffsets = {};
  S.refs = (c.refs || []).map(r => Object.assign({}, r));
  S.regions = (c.regions || []).map(r => Object.assign({}, r));
  S.sel = S.regions[0] || null;
  renderOffsets(); renderRefs(); renderRegions();
  S.preDirty = true;
  applyPreprocessing().then(() => {
    if (sess.results && sess.results.length) {
      S.results = sess.results; S.linked = sess.linked || []; S.job = null;
      S.results.forEach(syncToggles);
      S.fitcurves = null;
      showResults();
      $('#saverow').hidden = false;
      step(3, true);
      toast('Session restored with its saved results. Press Fit all regions to recompute with the current code.', 8000);
    } else if (sess.from_config) {
      openStep(3);
      toast('Set up from ' + sess.from_config + ': ' + S.regions.length + ' region' +
            (S.regions.length === 1 ? '' : 's') + ' and the settings applied. Press Fit all regions.', 9000);
    } else {
      toast('Session restored (no results were saved with it).', 6000);
    }
    drawStack();
  }).catch(e => alert('Session restored, but the preprocessing failed: ' + e.message));
}

$('#btn-save').onclick = async () => {
  const out = $('#saveout'); out.className = 'out';
  if (!S.job) { out.textContent = 'Press Fit all regions before saving: the saved files are written from the fit.'; out.classList.add('err'); return; }
  try {
    const j = await api('/api/save', {job: S.job, outdir: $('#outdir').value,
                                      units: S.units, client: sessionClient()});
    S.unsaved = false;
    S.sess = j.saved ? {dir: j.outdir, saved: j.saved} : null;
    out.textContent = 'Saved ' + j.files.length + ' files (' + j.units +
      ') to ' + j.outdir + ' — coalescent_session.json there reopens this analysis (load it with the file picker).';
    out.classList.add('ok');
  } catch (e) { out.textContent = e.message; out.classList.add('err'); }
};

// ---------------------------------------------------------- figures (step 4)
// One line per column: "region: T, T, T" (bottom to top).  The region is its
// number in the list or its name.
// the file types the figure can be written in (the server checks them again)
const FIG_FORMATS = ['png', 'jpg', 'jpeg', 'tif', 'tiff', 'pdf', 'svg', 'eps', 'ps', 'webp'];

// The figure specification: one line per column, and optional lines:
// "font: 8" (size of the text in points), "format: png, pdf, svg" (the figure
// is written once in each), "line: 1, 0.4, green" (thickness of the spectrum
// and of the fit in points, then the colour of the fit, which can be left
// out), "width: 3.5" or "width: 8.9 cm" (width of the figure, in inches
// unless cm is written; it takes the place of the width chosen in the
// list).  A merge line puts regions in one column, on one chemical-shift
// axis: "merge: 3, 4" (those regions, the axis from the first to the last),
// "merge, 3.30, 2.90: 3, 4" (the same between those limits, with the measured
// spectrum drawn all along; a tick step may follow the limits) and
// "merge, 8.5, 2.8" (every fitted region between the limits).  The spectra of
// a merged column are written on the line of one of its regions, and a line
// for another must list the same.  A region may be followed by the limits of its chemical-shift axis
// and a tick step: "1, 8.40, 7.80, 0.1: 258, 268".
// The temperatures are written in kelvin; a line "Celsius", or "unit: C",
// writes them in degrees Celsius ("Kelvin" and "unit: K" are accepted and
// change nothing).  The spectra of a column are named in kelvin either way.
// Returns {columns, font, formats, spectrum, fit, color, width, unit}, width
// in inches, unit "C" or "K", an option being null when it is not given, or
// a message as a string.  A column is {labels, decimals} (temperatures only), {region,
// temps, hide, xlim, tick} or, merged, {merge: [region, ...], all, temps,
// hide, xlim, tick}, all being true when the merge line named no region.
function findFigureRegion(key) {
  const k = String(key).trim();
  if (/^\d+$/.test(k) && S.regions[+k - 1]) return S.regions[+k - 1];
  return S.regions.find(r => r.name.trim().toLowerCase() === k.toLowerCase()) || null;
}
function parseFigureSpec(text) {
  let cols = [];
  const merges = [];
  let font = null, formats = null, spectrum = null, fit = null, color = null, width = null, unit = null;
  for (const raw of String(text || '').split('\n')) {
    const line = raw.trim();
    if (!line) continue;
    // the unit the temperatures are written in: the word alone, or "unit: C"
    const un = line.match(/^(celsius|kelvin)\s*[:;]?$/i) || line.match(/^units?\s*[:;=]\s*(.*)$/i);
    if (un) {
      const v = un[1].trim().toLowerCase().replace(/°|deg|\./g, '').trim();
      const u = (v === 'c' || v === 'celsius') ? 'C' : (v === 'k' || v === 'kelvin') ? 'K' : null;
      if (!u) return `"${line}": unit takes K or C: the temperatures are written in kelvin or in degrees Celsius (unit: C, or the word Celsius alone on a line)`;
      if (unit && unit !== u) return `"${line}": the unit is given twice, once as kelvin and once as Celsius: keep one`;
      unit = u;
      continue;
    }
    if (/^merge(?![\w.-])/i.test(line)) {
      // merge, then if wanted the limits of the axis (and the tick step),
      // then if wanted a colon and the regions; without regions, all of them
      const how = `"${line}": after merge, write the regions (merge: 1, 2), the limits of the axis in ppm and the regions (merge, 8.40, 7.80: 1, 2), or the limits alone for every region (merge, 8.40, 7.80); a tick step can follow the limits`;
      const mg = line.match(/^merge\s*(?:,([^:;=]*))?(?:[:;=](.*))?$/i);
      if (!mg) return how;
      let xlim = null, tick = null;
      if (mg[1] !== undefined) {
        const f = mg[1].split(',').map(v => v.trim()), nums = f.map(Number);
        if (f.length < 2 || f.length > 3 || f.some(v => v === '') || nums.some(v => !isFinite(v))) return how;
        if (nums[0] === nums[1]) return `"${line}": the two limits of the axis must differ`;
        if (f.length === 3 && !(nums[2] > 0)) return `"${line}": the tick step must be a positive number of ppm`;
        if (f.length === 3 && Math.abs(nums[0] - nums[1]) / nums[2] > 60) return `"${line}": that tick step makes more than 60 ticks between the limits`;
        xlim = [Math.max(nums[0], nums[1]), Math.min(nums[0], nums[1])];
        tick = f.length === 3 ? nums[2] : null;
      }
      const val = (mg[2] || '').trim();
      let group = null;                          // null: every region
      if (val) {
        const keys = (/[,;]/.test(val) ? val.split(/[,;]/) : val.split(/\s+/)).map(v => v.trim()).filter(Boolean);
        group = [];
        for (const k of keys) {
          const r = findFigureRegion(k);
          if (!r) return `"${line}": "${k}" is no region (use its number, 1 = the first, or its name)`;
          if (group.includes(r.name)) return `"${line}": "${r.name}" is named twice`;
          group.push(r.name);
        }
        if (group.length < 2 && !xlim) return `"${line}": merge takes two or more regions (merge: 1, 2), or one region after the limits of the axis (merge, 8.40, 7.80: 1)`;
      }
      merges.push({regions: group, xlim, tick, line});
      continue;
    }
    const opt = line.match(/^(font|formats?|lines?|width)\s*[:;=]\s*(.*)$/i);
    if (opt) {
      const val = opt[2].trim(), word = opt[1].toLowerCase();
      if (word === 'font') {
        const n = Number(val.replace(/\s*pt$/i, ''));
        if (!val || !isFinite(n) || n < 4 || n > 24) return `"${line}": font takes the size of the text in points, from 4 to 24 (font: 8)`;
        font = n;
      } else if (word === 'width') {
        // inches unless cm is written
        const w = val.match(/^(\d*\.?\d+)\s*(in|inch|inches|cm)?$/i);
        const inches = w ? Number(w[1]) / ((w[2] || '').toLowerCase() === 'cm' ? 2.54 : 1) : NaN;
        if (!isFinite(inches) || inches < 1 - 1e-9 || inches > 20 + 1e-9) return `"${line}": width takes the width of the figure, from 1 to 20 in, in inches or, written with cm, in centimetres (width: 3.5 or width: 8.9 cm)`;
        width = inches;
      } else if (word.startsWith('line')) {
        // two numbers, the spectrum then the fit, and if wanted the colour
        // of the fit.  One number alone is refused: it would not say which
        // of the two lines it is for.
        const how = `"${line}": line takes the thickness of the spectrum, then that of the fit (points, 0.1 to 5), and if wanted the colour of the fit (line: 1, 0.4 or line: 1, 0.4, green)`;
        const fields = (val.includes(',') ? val.split(',') : val.split(/\s+/)).map(v => v.trim());
        if (fields.length < 2 || fields.length > 3) return how;
        const w = fields.slice(0, 2).map(v => v === '' ? NaN : Number(v.replace(/\s*pt$/i, '')));
        if (w.some(v => !isFinite(v) || v < 0.1 || v > 5)) return how;
        if (fields.length === 3 && (isFinite(Number(fields[2])) || !/^[#a-z][#a-z0-9:]*$/i.test(fields[2]))) return how;
        spectrum = w[0]; fit = w[1];
        color = fields.length === 3 ? fields[2].toLowerCase() : null;
      } else {
        const list = val.toLowerCase().split(/[,;\s]+/).map(v => v.replace(/^\./, '')).filter(Boolean);
        const bad = list.find(v => !FIG_FORMATS.includes(v));
        if (!list.length || bad !== undefined) return `"${line}": format takes one or more of ${FIG_FORMATS.join(', ')} (format: png, pdf)`;
        formats = [...new Set(list)];
      }
      continue;
    }
    const m = line.match(/^([^:;]+)[:;]\s*(.+)$/);
    if (!m) return `"${line}": write the region, a colon, then the temperatures`;
    const key = m[1].trim();
    // "#273" = that spectrum without its temperature written on it
    const items = m[2].split(/[,;\s]+/).filter(Boolean);
    const hide = items.map(v => v.startsWith('#'));
    let temps = items.map(v => Number(v.replace(/^#/, '')));
    if (!temps.length || temps.some(v => !isFinite(v))) return `"${line}": temperatures must be numbers`;
    // a small whole number is a spectrum number in the temperature table
    // (1 = the coldest), anything else a temperature in kelvin
    const order = S.traces.map(t => t.T).sort((a, b) => a - b);
    temps = temps.map(v => (Number.isInteger(v) && v >= 1 && v <= order.length && v < 100) ? order[v - 1] : v);
    const tcol = key.match(/^T(?:\s*,\s*(\d))?$/i);   // "T" or "T, 1": a column of temperatures only
    if (tcol) {
      cols.push({labels: temps, decimals: tcol[1] === undefined ? null : +tcol[1]});
      continue;
    }
    // the region alone, or the region, the two limits of its axis in ppm
    // and, if wanted, the tick step: "1, 8.40, 7.80, 0.1"
    let region = findFigureRegion(key), xlim = null, tick = null;
    if (!region && key.includes(',')) {
      const parts = key.split(',').map(v => v.trim());
      for (const n of [3, 2]) {
        if (parts.length <= n) continue;
        const tail = parts.slice(-n), nums = tail.map(Number);
        const r = findFigureRegion(parts.slice(0, -n).join(','));
        if (!r || tail.some(v => v === '') || nums.some(v => !isFinite(v))) continue;
        if (nums[0] === nums[1]) return `"${key}": the two limits of the axis must differ`;
        if (n === 3 && !(nums[2] > 0)) return `"${key}": the tick step must be a positive number of ppm`;
        if (n === 3 && Math.abs(nums[0] - nums[1]) / nums[2] > 60) return `"${key}": that tick step makes more than 60 ticks between the limits`;
        region = r; xlim = [Math.max(nums[0], nums[1]), Math.min(nums[0], nums[1])]; tick = n === 3 ? nums[2] : null;
        break;
      }
      if (!region) return `"${key}": after the region, write the two limits of its axis in ppm and, if wanted, the tick step (1, 8.40, 7.80, 0.1)`;
    }
    if (!region) return `"${key}": no such region (use its number, 1 = the first, or its name; T for a column of temperatures)`;
    cols.push({region: region.name, temps, hide, xlim, tick});
  }
  // merged regions: one column where the first of their lines stands, with
  // the spectra of that line; a line of another region of the group must
  // list the same spectra.  The axis is set on the merge line only.
  const every = merges.find(g => !g.regions);
  if (every && merges.length > 1) return `"${every.line}": a merge line without regions takes every region, so no other merge line can stand beside it`;
  const taken = [];
  for (const g of merges) {
    const group = g.regions || S.regions.map(r => r.name);
    for (const n of group) {
      if (taken.includes(n)) return `"${g.line}": "${n}" is already in another merge line`;
      taken.push(n);
    }
    const at = cols.map((c, i) => group.includes(c.region) ? i : -1).filter(i => i >= 0);
    const n1 = S.regions.findIndex(r => r.name === group[0]) + 1;
    if (!at.length) return `"${g.line}": write the spectra to show on the line of one of the merged regions (${n1}: 258, 268)`;
    const first = cols[at[0]];
    for (const i of at) {
      const c = cols[i];
      if (c.xlim) return `"${c.region}" is in a merge line: write the limits of the axis there, after merge (merge, ${c.xlim[0]}, ${c.xlim[1]}: …)`;
      if (c.temps.length !== first.temps.length || c.temps.some((T, k) => Math.abs(T - first.temps[k]) > 0.3))
        return `"${g.line}": "${first.region}" and "${c.region}" share one column, so their lines must list the same spectra (one line is enough)`;
    }
    cols[at[0]] = {merge: group, all: !g.regions, temps: first.temps, hide: first.hide, xlim: g.xlim, tick: g.tick};
    cols = cols.filter((c, i) => !at.slice(1).includes(i));
  }
  if (!cols.some(c => c.region || c.merge)) return 'Write at least one region column.';
  return {columns: cols, font, formats, spectrum, fit, color, width, unit};
}

$('#btn-figure').onclick = async () => {
  const out = $('#figout'); out.className = 'out';
  const img = $('#figpreview'); img.hidden = true;
  // The figure needs fitted spectra: those of the fit just made, or those a
  // session was saved with.  A session opened from its file has no fit on
  // the server, so the fitted curves it holds go with the request (only the
  // spectra asked for); the server draws from its own fit when it has one.
  if (!S.job && !(S.results && S.results.length)) { out.textContent = 'Fit all regions first: the figure shows the fitted spectra.'; out.classList.add('err'); return; }
  const spec = parseFigureSpec($('#figspec').value);
  if (typeof spec === 'string') { out.textContent = spec; out.classList.add('err'); return; }
  const curvesOf = (name, temps) => {
    const res = (S.results || []).find(r => r.region === name);
    return ((res && res.panels) || [])
      .filter(p => p.ppm && p.fit && temps.some(T => Math.abs(p.T - T) <= 0.3))
      .map(p => ({T: p.T, ppm: p.ppm, data: p.data, fit: p.fit}));
  };
  const columns = spec.columns.map(c => {
    if (c.merge) return Object.assign({}, c, {merge: c.merge.map(n => ({region: n, curves: curvesOf(n, c.temps)}))});
    if (!c.region) return c;
    return Object.assign({}, c, {curves: curvesOf(c.region, c.temps)});
  });
  out.textContent = 'Drawing …';
  try {
    // a width line in the specification takes the place of the list's choice
    const j = await api('/api/figure', {job: S.job, columns, width_in: spec.width != null ? spec.width : +$('#figwidth').value,
                                        font: spec.font, formats: spec.formats,
                                        spectrum: spec.spectrum, fit: spec.fit, color: spec.color, unit: spec.unit,
                                        outdir: $('#outdir').value, name: $('#figname').value.trim() || 'figure_stack.png',
                                        // the figure box goes into the session file, so that it reopens with it
                                        session: S.sess || null,
                                        box: {figspec: $('#figspec').value, figwidth: $('#figwidth').value, figname: $('#figname').value}});
    // every file written: the first with its folder, the others by name
    const more = (j.files || []).slice(1).map(f => f.split(/[\\/]/).pop());
    out.textContent = 'Saved ' + j.file + (more.length ? ' and, next to it, ' + more.join(', ') : '')
      + (j.from_saved ? (S.job ? ' (drawn from the results shown on the page)' : ' (drawn from the results saved with the session)') : '')
      + (j.missing && j.missing.length ? '. Not in the fit (skipped): ' + j.missing.join(', ') : '')
      + (j.box_saved ? '. The figure box is saved in the session file'
         : S.job ? '. To keep the figure box with the session, press save next to "Save results to"'
         : '. The figure box could not be saved: the session file is no longer in ' + ((S.sess && S.sess.dir) || 'its folder') + '; fit and save to keep it')
      + '.';
    out.classList.add(j.missing && j.missing.length ? 'warn' : 'ok');
    img.src = 'data:image/png;base64,' + j.png; img.hidden = false;
    img.title = 'double-click to open ' + j.file + ' in your image viewer';
    S.figfile = j.file;
  } catch (e) { out.textContent = e.message; out.classList.add('err'); }
};
$('#figpreview').ondblclick = async () => {
  if (!S.figfile) return;
  try { await api('/api/open', {path: S.figfile}); }
  catch (e) { toast('Could not open the figure: ' + e.message, 6000); }
};

$('#btn-reset').onclick = async () => {
  if (!confirm('Clear the loaded spectra, regions and results and start over?')) return;
  await fetch('/api/reset', {method: 'POST'}).catch(() => {});
  location.reload();
};
$('#btn-quit').onclick = async () => {
  if (!confirm('Stop the server? The page will stop working.')) return;
  await fetch('/api/shutdown', {method: 'POST'}).catch(() => {});
  document.body.innerHTML = '<p style="padding:40px;font:14px sans-serif">' +
    'Server stopped. Close this tab.</p>';
};

// ---------------------------------------------------------------- results
function showResults() {
  const box = $('#results'); box.hidden = false;
  const tabs = $('#restabs');
  const names = S.results.map(r => r.region);
  tabs.innerHTML = names.map((n, i) =>
    `<button data-i="${i}" class="${i ? '' : 'on'}">${n}</button>`).join('') +
    (S.linked || []).map((L, i) =>
      `<button data-i="link:${i}">linked ${L.group}: ${L.regions.join(' + ')}</button>`).join('') +
    `<button data-i="text">full text report</button>`;
  tabs.querySelectorAll('button').forEach(b => b.onclick = () => {
    tabs.querySelectorAll('button').forEach(x => x.classList.remove('on'));
    b.classList.add('on');
    renderPanel(b.dataset.i);
  });
  renderPanel(0);
  box.scrollIntoView({behavior: 'smooth', block: 'start'});
}

function stat(label, val, err, unit, hero) {
  return `<div class="stat ${hero ? 'hero' : ''}"><div class="l">${label}</div>
    <div class="v">${val}${err !== null && err !== undefined
      ? ` <small>± ${err}</small>` : ''} <small>${unit || ''}</small></div>
    </div>`;
}

function jointTable(L) {
  // 1/T2 per region per spectrum, side by side: they are fitted independently,
  // so if they track each other the shared line is doing no violence to any
  // region; a value that jumps out is a tab that disagrees with the line.
  const tabs = L.joint.tables;
  const temps = [...new Set(tabs.flatMap(t => t.T))].sort((a, b) => a - b);
  const head = tabs.map(t => `<th colspan="3">${t.region}${t.flipped ? ' (A&harr;B swapped)' : ''}</th>`).join('');
  const sub = tabs.map(() => `<th>1/T<sub>2</sub> (s<sup>-1</sup>)</th><th>k (s<sup>-1</sup>)</th><th>rms/&sigma; joint : free</th>`).join('');
  const rows = temps.map(T => {
    const cells = tabs.map(t => {
      const j = t.T.findIndex(v => Math.abs(v - T) < 0.05);
      if (j < 0) return '<td>&mdash;</td><td>&mdash;</td><td>&mdash;</td>';
      const worse = t.rms_joint[j] > 1.5 * t.rms_free[j];
      return `<td>${fmt(t.r2[j], 2)}</td><td>${fmt(t.k[j], 2)}</td>
        <td${worse ? ' style="color:#a4243b"' : ''}>${fmt(t.rms_joint[j], 1)} : ${fmt(t.rms_free[j], 1)}</td>`;
    }).join('');
    return `<tr><td>${T}</td>${cells}</tr>`;
  }).join('');
  return `<h4>Linewidths from the joint fit, region by region</h4>
    <table class="data"><tr><th rowspan="2">T (K)</th>${head}</tr><tr>${sub}</tr>${rows}</table>
    <p class="hint">1/T<sub>2</sub> is fitted separately for every region and every spectrum; nothing
      forces these columns to agree. k is what the shared line gives that temperature.
      rms/&sigma; compares how well the spectrum fits under the shared line with how well it fitted
      on its own; a red entry is a spectrum the line fits markedly worse.</p>`;
}

function renderLinked(i) {
  const L = S.linked[i], host = $('#respanels');
  if (L.error) { host.innerHTML = `<div class="card"><h3>Linked ${L.group}</h3>
    <p class="err">${L.error}</p></div>`; return; }
  const K = 1 / U().ef;                    // payload is kJ/mol
  const which = 'link' + i;
  const g = L.eyring, rv = L.eyring_reverse, v = L.vant_hoff;
  const labels = L.site_labels || ['A', 'B'];
  // the same object shape a region panel works from, so the same plot and
  // statistics code draws it -- with every region's points on it
  // a point's kill state lives with its region, so the two plots agree
  const state = L.T.map((t, k) => {
    const res = S.results.find(x => x.region === L.regions[L.region_index[k]]);
    const i = res ? res.T.findIndex(v => Math.abs(v - t) < 0.05) : -1;
    return {killed: i >= 0 && !!(res.killed && res.killed[i]),
            vh_killed: i >= 0 && !!(res.vh_killed && res.vh_killed[i]),
            used: i >= 0 ? !!res.used[i] : L.used[k]};
  });
  const r = {region: 'group ' + L.group, T: L.T, used: state.map(x => x.used),
             killed: state.map(x => x.killed),
             vh_killed: state.map(x => x.vh_killed),
             k: L.k, k_err: L.k_err, fit_used: L.used, eyring_global: g,
             eyring_linear: L.eyring_linear, site_labels: labels,
             eyring_reverse: rv, vant_hoff: v ? [v] : [],
             region_index: L.region_index, regions: L.regions,
             flipped: L.flipped, _idx: which, _L: L};
  const cons = Object.entries(L.consistency).map(([n, c]) => `<tr>
    <td>${n}</td><td>${c.flipped ? 'A&harr;B swapped' : ''}</td>
    <td>${c.n}</td><td>${c.mean_offset_ln === undefined ? '' : fmt(c.mean_offset_ln, 3)}</td>
    <td>${c.rms_sigma === undefined ? '' : fmt(c.rms_sigma, 1)}</td>
    <td>${c.dG_298_own === undefined ? '' : fmt(c.dG_298_own / K, 3)}</td></tr>`).join('');
  const desc = (L.joint ? `<b>Joint lineshape fit</b>: every spectrum of every region fitted at
      once with one shared ΔH‡, ΔS‡, ΔH°, ΔS°; each region keeps its own shifts, offsets, baseline and
      one 1/T<sub>2</sub> per spectrum (${L.joint.n_par} parameters).`
      : `Pooled weighted regressions of the per-region rates${L.joint_error ? ' (joint fit failed: ' + L.joint_error + ')' : ''}.`)
      + ` Rates and ln K are in the labels of <b>${L.regions[0]}</b>; a region whose labels run the other
      way was detected from its populations and refitted the other way round.`
      + (L.pooled_eyring ? ` Pooled regression of the per-region rates, for comparison:
      ΔH‡ ${fmt(L.pooled_eyring.dH / K, 2)} ± ${fmt(L.pooled_eyring.dH_err / K, 2)},
      ΔS‡ ${fmt(sV(L.pooled_eyring.dS), 2)} ± ${fmt(sV(L.pooled_eyring.dS_err), 2)},
      ΔG‡(298) ${fmt(L.pooled_eyring.dG_298 / K, 3)} ± ${fmt(L.pooled_eyring.dG_298_err / K, 3)}.` : '');
  host.innerHTML = `
  <div class="card">
    <h3>group ${L.group} <span class="muted">(${L.regions.join(' + ')}, ${labels[0]} ⇌ ${labels[1]})</span></h3>
    ${v ? `<h4>Van't Hoff — ${labels[0]} ⇌ ${labels[1]}</h4>
      ${vantHoffCards(Object.assign({}, v, {lnK: L.lnK}), L.T, L.measured, which)}
      <p class="hint" id="vhsrc${which}" hidden></p>
      <p class="hint">corr(ΔH°, ΔS°) = ${fmt(v.corr, 4)}</p>
      ${budgetTable('Error budget — ΔH°, ΔS°, ΔG°', budgetRows('vh', Object.assign({}, r, {vant_hoff: [Object.assign({}, v, {lnK: L.lnK, lnK_err: L.lnK_err})], vh_used: L.measured, thermometry: L.thermometry}), regionSpreadRow(L, 'vh')), 'budgetvh' + which)}` : ''}
    <h4>Eyring — ${labels[0]} → ${labels[1]}</h4>
    <div class="kv" id="statrow${which}">
      ${stat('ΔG‡ (298.15 K)', fE(g.dG_298), fEe(g.dG_298_err), U().energy, true)}
      ${stat('ΔH‡', fE(g.dH), fEe(g.dH_err), U().energy)}
      ${stat('ΔS‡', fS(g.dS), fSe(g.dS_err), U().entropy)}
    </div>
    <p class="hint" id="statsrc${which}" hidden></p>
    ${budgetTable('Error budget — ΔH‡, ΔS‡, ΔG‡', budgetRows('ey', Object.assign({}, r, {thermometry: L.thermometry}), regionSpreadRow(L, 'ey')), 'budgetey' + which)}
    ${rv ? `<h4>Eyring — ${labels[1]} → ${labels[0]}</h4><div class="kv" id="revrow${which}">
      ${stat('ΔG‡ (298.15 K)', fE(rv.dG_298), fEe(rv.dG_298_err), U().energy, true)}
      ${stat('ΔH‡', fE(rv.dH), fEe(rv.dH_err), U().energy)}
      ${stat('ΔS‡', fS(rv.dS), fSe(rv.dS_err), U().entropy)}
      </div><p class="hint">Fixed by detailed balance from the forward barrier
      and the ground-state thermodynamics.</p>` : ''}
  </div>

  ${v ? `<div class="card"><h3>van 't Hoff plot</h3><div id="vh${which}" style="height:300px"></div></div>`
      : '<div class="card"><p class="hint">Equal populations: K = 1 by assumption, so there is no van \'t Hoff line.</p></div>'}
  <div class="card"><h3>Eyring plot</h3>
    <p class="hint">Every usable rate of every region, coloured by region, and one line
      through all of them.</p>
    ${eyringToggle(which)}
    <div id="ey${which}" data-region="${which}" style="height:340px"></div></div>

  <div class="card"><h3>Region by region</h3>
    <table class="data"><tr><th>region</th><th>labels</th><th>rates used</th>
      <th>mean offset of its own rates from the line (ln k)</th><th>rms / &sigma;</th>
      <th>own &Delta;G&Dagger;(298)</th></tr>${cons}</table>
    <p class="hint">A region far from the line is telling you something; it is
      not averaged away, only down-weighted by its own error bars.</p>
    ${L.joint ? jointTable(L) : ''}
  </div>
  ${SHOW_NOTES ? `<div class="card"><h3>Notes</h3><p class="hint">${desc}</p></div>` : ''}`;
  wireEyringToggle(host, 'ey' + which, r);
  drawEyring('ey' + which, r);
  if (v) drawVH('vh' + which, Object.assign({}, r, {used: L.measured}),
                Object.assign({}, v, {lnK: L.lnK, lnK_err: L.lnK_err, used: L.measured}));
}

function renderPanel(which) {
  if (String(which).startsWith('link:')) return renderLinked(+String(which).slice(5));
  const host = $('#respanels');
  if (which === 'text') {
    host.innerHTML = '<div class="card"><pre class="summary">' +
      pretty(S.results.map(r => r.summary_text).join('\n\n')
        .replace(/[<>&]/g, c => ({'<': '&lt;', '>': '&gt;', '&': '&amp;'}[c]))) +
      '</pre></div>';
    return;
  }
  const r = S.results[+which];
  r._idx = which;
  const g = r.eyring_global, rv = r.eyring_reverse;
  const warn = (r.summary_text.match(/^ *! .*$/gm) || [])
    .map(w => `<div>${pretty(w.replace(/^ *! /, '⚠︎ '))}</div>`).join('');
  const note = (r.summary_text.match(/^ *i .*$/gm) || [])
    .map(w => `<div>${pretty(w.replace(/^ *i /, ''))}</div>`).join('');

  const A = r.site_labels[0], B = r.site_labels[1];
  host.innerHTML = `
  <div class="card">
    <h3>${r.region} <span class="muted">(${r.ppm_window[0]}–${r.ppm_window[1]} ppm,
      ${A} ⇌ ${B}${r.exchange_mode === 'conformers' ? ', coupled conformers' +
        (r.j_fitted && Object.keys(r.j_fitted).length ? ', J = ' + Object.values(r.j_fitted).map(v => v.toFixed(2)).join(' / ') + ' Hz (fitted)' : '') : ''}${r.exchange_mode === 'mutual' ? ', mutual exchange' +
        (r.j_fitted && Object.keys(r.j_fitted).length
          ? ', J = ' + Object.values(r.j_fitted).map(v => v.toFixed(2)).join(', ') + ' Hz (fitted)'
          : (r.j_mutual != null ? ', J = ' + (Array.isArray(r.j_mutual) ? r.j_mutual.flat().filter(v => v).join(', ') : r.j_mutual) + ' Hz' : '')) : ''})</span></h3>
    ${r.vant_hoff.map(v => `<h4>Van't Hoff — ${A} ⇌ ${B}</h4>
      ${vantHoffCards(v, r.T, v.used || r.used, which)}
      <p class="hint" id="vhsrc${which}" hidden></p>
      <p class="hint">corr(ΔH°, ΔS°) = ${fmt(v.corr, 4)}</p>
      ${budgetTable('Error budget — ΔH°, ΔS°, ΔG°', budgetRows('vh', r), 'budgetvh' + which)}`).join('')}
    <h4>Eyring — ${A} → ${B}</h4>
    <div class="kv" id="statrow${which}">
      ${stat('ΔG‡ (298.15 K)', fE(g.dG_298), fEe(g.dG_298_err), U().energy, true)}
      ${stat('ΔH‡', fE(g.dH), fEe(g.dH_err), U().energy)}
      ${stat('ΔS‡', fS(g.dS), fSe(g.dS_err), U().entropy)}
    </div>
    <p class="hint" id="statsrc${which}" hidden></p>
    ${budgetTable('Error budget — ΔH‡, ΔS‡, ΔG‡', budgetRows('ey', r), 'budgetey' + which)}
    ${rv ? `<h4>Eyring — ${B} → ${A}</h4><div class="kv" id="revrow${which}">
      ${stat('ΔG‡ (298.15 K)', fE(rv.dG_298), fEe(rv.dG_298_err), U().energy, true)}
      ${stat('ΔH‡', fE(rv.dH), fEe(rv.dH_err), U().energy)}
      ${stat('ΔS‡', fS(rv.dS), fSe(rv.dS_err), U().entropy)}
      </div><p class="hint">Fixed by detailed balance from the forward barrier
      and the ground-state thermodynamics.</p>` : ''}
  </div>

  ${r.vant_hoff.map(v => `<div class="card"><h3>van 't Hoff plot</h3>
    <div id="vh${which}" style="height:300px"></div></div>`).join('')}
  <div class="card"><h3>Eyring plot</h3>
    <p class="hint">Double-click a point to kill or revive it; the line is
      refitted immediately over whatever is left.</p>
    ${eyringToggle(which)}
    <div id="ey${which}" data-region="${which}" style="height:340px"></div>
    </div>
  ${(r.processes && r.processes.length > 1) ? r.processes.map((pr, p) => `
  <div class="card"><h3>Process ${p + 1} &mdash; ${pr.pairs.map(q =>
      r.site_labels[q[0]] + '&harr;' + r.site_labels[q[1]]).join(', ')}</h3>
    <p class="hint">${p === 0 ? 'This is the process shown above.' :
      `&Delta;H&Dagger; = ${fE(pr.eyring_global.dH)} &plusmn; ${fEe(pr.eyring_global.dH_err)} ${U().energy},
       &Delta;S&Dagger; = ${fS(pr.eyring_global.dS)} &plusmn; ${fSe(pr.eyring_global.dS_err)} ${U().entropy},
       &Delta;G&Dagger;(298.15 K) = ${fE(pr.eyring_global.dG_298)} &plusmn; ${fEe(pr.eyring_global.dG_298_err)} ${U().energy}
       &nbsp;(${pr.used.filter(Boolean).length} of ${r.T.length} temperatures; formal errors)`}</p>
    ${p === 0 ? '' : `<div id="eyp${which}_${p}" style="height:300px"></div>`}
  </div>`).join('') : ''}
  <div class="card"><h3>Rate constants</h3>
    <table class="data" id="rt${which}"><tr><th>T / K</th><th>k / s⁻¹</th><th>±</th>
      <th>ΔG‡(T) / ${U().energy}</th><th>rmse</th></tr>
      ${r.T.map((t, i) => `<tr class="${r.used[i] ? '' : 'excl'}" data-exrow="${i}">
        <td>${t.toFixed(2)}</td><td>${sig(r.k[i], 4)}</td>
        <td>${sig(r.k_err[i], 3)}</td>
        <td>${fE(r.dG_per_T[i])}</td><td>${sig(r.rmse[i], 3)}</td>
      </tr>`).join('')}</table>
    <p class="hint">Struck-through rows are temperatures where k is not
      identifiable; they are excluded from the Eyring fit and not plotted.
      Double-click a row to use it anyway.</p></div>
  <div class="card"><h3>Fits at each temperature</h3>
    <div id="fp${which}"></div></div>
  ${(SHOW_NOTES && (warn || note || r.labels_swapped)) ? `<div class="card"><h3>Notes</h3>
    ${r.labels_swapped ? `<div class="warnbox">&#9888; ${r.swap_note}</div>` : ''}
    ${warn ? `<div class="warnbox">${warn}</div>` : ''}
    ${note ? `<details class="notebox"><summary>About these numbers</summary>
      ${note}</details>` : ''}
  </div>` : ''}`;

  wireEyringToggle(host, 'ey' + which, r);
  drawEyring('ey' + which, r);
  if (r.processes && r.processes.length > 1) {
    r.processes.forEach((pr, p) => {
      if (p === 0 || !document.getElementById(`eyp${which}_${p}`)) return;
      // _idx names no element on purpose: the boxes, the budget and the
      // note of the region's card describe process 1, and the plot of
      // another process must not write its numbers into them (it did)
      drawEyring(`eyp${which}_${p}`, {
        T: r.T, used: pr.used, killed: r.killed, k: pr.k, k_err: pr.k_err,
        eyring_global: pr.eyring_global, eyring_linear: pr.eyring_linear,
        _idx: `${which}p${p}`});
    });
  }
  r.vant_hoff.forEach(v => drawVH('vh' + which, r, v));
  drawPanels('fp' + which, r);
  // the rate table is where an automatically excluded temperature can be
  // put back in, since it is no longer drawn on the Eyring plot
  const rt = document.getElementById('rt' + which);
  if (rt) rt.querySelectorAll('tr[data-exrow]').forEach(tr => {
    tr.style.cursor = 'pointer';
    tr.ondblclick = () => togglePoint(+which, +tr.dataset.exrow);
  });
}

// Weighted Eyring regression, the same one the server runs, so that killing
// or reviving a point gives an answer straight away instead of waiting on a
// full lineshape refit.
const R_GAS = 8.314462618, K_B = 1.380649e-23, H_PL = 6.62607015e-34;
// Ordinary least squares of ln(k/T) on 1/T over the points in use -- the
// line on the plot, whose R^2 is reported next to it.  (The error bars are
// not used as weights: a weighted line and an R^2 about it never agreed
// with what the eye sees, and the per-tab errors are optimistic anyway.)
function eyringLinear(T, k, kerr, alive) {
  const idx = T.map((_, i) => i).filter(i => alive[i] && k[i] > 0);
  if (idx.length < 2) return null;
  const xs = idx.map(i => 1 / T[i]), ys = idx.map(i => Math.log(k[i] / T[i]));
  // relative error of k = error of ln k; only used in weighted mode
  const rel = idx.map(i => Math.min(Math.max((kerr && kerr[i] || 0) / k[i], 1e-6), 10));
  const dof = Math.max(idx.length - 2, 1);
  // weighted solve with sigma_i^2 = rel_i^2 + ss^2 (ss = 0, rel = 1 -> OLS)
  const weighted = S.eyW === 'weighted';       // S is the app state, not a sum
  const solve = ss => {
    let Sw = 0, Sx = 0, Sy = 0, Sxx = 0, Sxy = 0;
    const W = xs.map((_, j) => weighted ? 1 / (rel[j] ** 2 + ss * ss) : 1);
    for (let j = 0; j < xs.length; j++) {
      Sw += W[j]; Sx += W[j] * xs[j]; Sy += W[j] * ys[j];
      Sxx += W[j] * xs[j] * xs[j]; Sxy += W[j] * xs[j] * ys[j];
    }
    const D = Sw * Sxx - Sx * Sx;
    if (!isFinite(D) || D === 0) return null;
    const b = (Sw * Sxy - Sx * Sy) / D, a = (Sxx * Sy - Sx * Sxy) / D;
    let chi = 0;
    for (let j = 0; j < xs.length; j++) chi += W[j] * (ys[j] - (a + b * xs[j])) ** 2;
    return {a, b, chi, S: Sw, Sx, Sxx, D};
  };
  // weighted = 1/sigma^2 with each point's formal error, nothing added: the
  // line then follows the most precise points, which is what "weighted"
  // means to a reader and is visibly different from the unweighted line.
  // (A version that added the scatter to every error in quadrature was
  // tried: on real data that term is forty times the formal errors, the
  // weights come out uniform, and the two lines coincide -- correct, but
  // it made the toggle look dead.)  The covariance is scaled by the
  // reduced chi^2, which is reported.
  const ss = 0;
  const f = solve(ss);
  if (!f) return null;
  const {a, b, chi, S: Sw, Sx, Sxx, D} = f;
  const s2 = chi / dof;
  const va = s2 * Sxx / D, vb = s2 * Sw / D, cab = -s2 * Sx / D;
  const dH = -R_GAS * b / 1000, dS = R_GAS * (a - Math.log(K_B / H_PL));
  const cov = [[(R_GAS / 1000) ** 2 * vb, -(R_GAS * R_GAS / 1000) * cab],
               [-(R_GAS * R_GAS / 1000) * cab, R_GAS * R_GAS * va]];
  return {dH, dS, cov, n: idx.length, chi2red: s2, weighted,
          dG: T2 => dH - T2 * dS / 1000,
          dGerr: T2 => Math.sqrt(Math.max(cov[0][0]
                        - 2 * (T2 / 1000) * cov[0][1]
                        + (T2 / 1000) ** 2 * cov[1][1], 0))};
}

const LAY = {margin: {l: 54, r: 12, t: 10, b: 44}, showlegend: true,
  legend: {font: {size: 10}}, plot_bgcolor: '#fff', paper_bgcolor: '#fff',
  font: {size: 11}};

// Kill/revive (a point the experimenter rejects) and force (a point the
// program excluded because k is not identifiable there) are different acts,
// so they are shown in different places: killed points stay on the Eyring
// plot as open circles, while automatically excluded ones are not plotted at
// all -- their k is often orders of magnitude out and would flatten the axis
// on to the points that matter.  The rate table still lists them, struck
// through, and that is where they can be forced back in.
// Something changed on the page since the last save (a kill, a revive, the
// line choice): the saved figures no longer show what the page shows.
function markUnsaved() {
  S.unsaved = true;
  const out = $('#saveout');
  if (out && !$('#saverow').hidden) {
    out.className = 'out';
    out.textContent = 'Changed since the last save — press save to write the figures as the page now shows them.';
  }
}
// The lineshape fit describes the points it was made with.  It is stale as
// soon as the page shows other points -- one killed, revived or forced since
// the fit -- and the boxes then fall back to the regression over the points
// shown.  A point killed BEFORE the fit is not in the fit, so after a refit
// the lineshape fit applies again (any killed point used to count, and the
// page stayed on the regression for ever).
function eyShown(r) {
  return r.T.map((_, i) => !!(r.used[i] && !(r.killed && r.killed[i]) && r.k[i] > 0));
}
function eyFitted(r) {
  const u = r.fit_used || r.used;
  return r.T.map((_, i) => !!(u[i] && r.k[i] > 0));
}
function fitStale(r) {
  const a = eyShown(r), b = eyFitted(r);
  return a.some((v, i) => v !== b[i]);
}
// A result arrives as the fit made it.  The region's own lists say what the
// user has killed, revived or forced since (a session saved after such a
// change carries them): put the result in that state, keeping the fit's own
// points in fit_used.
function syncToggles(res) {
  if (!res.fit_used) res.fit_used = res.used.slice();
  const reg = S.regions.find(q => q.name === res.region);
  if (!reg) return;
  const has = (list, t) => (list || []).some(x => Math.abs(x - t) < 0.05);
  res.killed = res.killed || res.T.map(() => false);
  res.forced = res.forced || res.T.map(() => false);
  res.vh_killed = res.vh_killed || res.T.map(() => false);
  res.T.forEach((t, i) => {
    const k = has(reg.killed, t), f = has(reg.forced, t);
    if (k && !res.killed[i]) res.killed[i] = true;                         // killed since the fit
    if (!k && res.killed[i]) { res.killed[i] = false; res.used[i] = true; }  // revived since
    if (f && !res.forced[i] && !res.used[i]) { res.forced[i] = true; res.used[i] = true; }
    if (!f && res.forced[i]) { res.forced[i] = false; res.used[i] = false; }
    res.vh_killed[i] = has(reg.killed_vh, t);
  });
}
// the temperatures on each region's Eyring and van 't Hoff lines, sent with a
// save so that the files show exactly the points the page shows
function shownSets() {
  return Object.fromEntries((S.results || []).map(res => {
    const v = (res.vant_hoff || [])[0];
    const uk = v ? (v.used || res.used) : null;
    return [res.region, {
      ey: res.T.filter((_, i) => res.used[i] && !(res.killed && res.killed[i])),
      vh: (v && v.lnK) ? res.T.filter((_, i) => Number.isFinite(v.lnK[i]) && uk[i] &&
                                          !(res.vh_killed && res.vh_killed[i])) : []}];
  }));
}
function togglePoint(which, i) {
  const res = S.results[which];
  if (!res) return null;
  markUnsaved();
  res.killed = res.killed || res.T.map(() => false);
  res.forced = res.forced || res.T.map(() => false);
  const reg = S.regions.find(q => q.name === res.region);
  let msg;
  if (!res.used[i] && !res.killed[i]) {
    res.forced[i] = !res.forced[i];
    if (res.forced[i]) {
      res.used[i] = true;
      msg = 'Forced ' + res.T[i].toFixed(1) + ' K back in — its rate is ' +
            'poorly determined, so check its error bar';
    } else {
      res.used[i] = false;
      msg = res.T[i].toFixed(1) + ' K excluded again';
    }
  } else {
    res.killed[i] = !res.killed[i];
    // a point you killed was excluded for that reason alone: reviving it
    // puts it back in use, it does not leave it in limbo
    if (!res.killed[i]) res.used[i] = true;
    msg = (res.killed[i] ? 'Killed ' : 'Revived ') + tfmt(res.T[i]) + ' K';
  }
  if (reg) {
    reg.killed = res.T.filter((_, j) => res.killed[j]);
    reg.forced = res.T.filter((_, j) => res.forced[j]);
  }
  if (document.getElementById('ey' + which)) drawEyring('ey' + which, res);
  const row = document.querySelector(`#rt${which} tr[data-exrow="${i}"]`);
  if (row) row.className = (res.used[i] && !res.killed[i]) ? '' : 'excl';
  toast(msg + ' — line refitted over ' +
        res.T.filter((_, j) => res.used[j] && !res.killed[j]).length +
        ' points.', 5000);
  return msg;
}

// The systematic scatter about a straight line: the sigma_sys that, added in
// quadrature to every point's formal error, makes the reduced chi^2 of the
// weighted line equal to 1.  Zero when the formal errors already explain
// the scatter.  Shown as a second, lighter error bar behind the formal one.
function scatterSigma(xs, ys, err) {
  const n = xs.length;
  if (n < 3) return 0;
  const dof = n - 2;
  const chi = ss => {
    let Sw = 0, Sx = 0, Sy = 0, Sxx = 0, Sxy = 0;
    const W = err.map(e => 1 / (e * e + ss * ss));
    for (let j = 0; j < n; j++) {
      Sw += W[j]; Sx += W[j] * xs[j]; Sy += W[j] * ys[j];
      Sxx += W[j] * xs[j] * xs[j]; Sxy += W[j] * xs[j] * ys[j];
    }
    const D = Sw * Sxx - Sx * Sx;
    if (!isFinite(D) || D === 0) return 0;
    const b = (Sw * Sxy - Sx * Sy) / D, a = (Sxx * Sy - Sx * Sxy) / D;
    let c = 0;
    for (let j = 0; j < n; j++) c += W[j] * (ys[j] - (a + b * xs[j])) ** 2;
    return c;
  };
  if (chi(0) / dof <= 1) return 0;
  let lo = 0, hi = 10;
  for (let it = 0; it < 80; it++) {
    const mid = 0.5 * (lo + hi);
    if (chi(mid) / dof > 1) lo = mid; else hi = mid;
  }
  return hi;
}
const LIGHT = c => c.startsWith('#') && c.length === 7
  ? `rgba(${parseInt(c.slice(1, 3), 16)},${parseInt(c.slice(3, 5), 16)},${parseInt(c.slice(5, 7), 16)},0.35)` : c;

function drawEyring(id, r) {
  const idx = r.T.map((_, i) => i);
  const killed = i => !!(r.killed && r.killed[i]);
  const alive = idx.map(i => r.used[i] && !killed(i));
  const xs = i => 1000 / r.T[i], ys = i => Math.log(r.k[i] / r.T[i]);
  const on = idx.filter(i => alive[i]);
  const off = idx.filter(i => !r.used[i] && !killed(i));
  const dead = idx.filter(killed);

  const lin = eyringLinear(r.T, r.k, r.k_err, alive);
  // the lineshape fit applies while the points shown are the ones it was made with
  const useGlobal = S.eyW === 'global' && !fitStale(r) && !!r.eyring_global;
  const g = useGlobal ? {dH: r.eyring_global.dH, dS: r.eyring_global.dS}
                      : (lin || {dH: r.eyring_global.dH, dS: r.eyring_global.dS});
  const lo = Math.min(...r.T), hi = Math.max(...r.T);
  const Tline = [], yline = [];
  for (let n = 0; n <= 60; n++) {
    const T = lo + (hi - lo) * n / 60;
    Tline.push(1000 / T);
    yline.push(Math.log(K_B / H_PL) + (g.dS - 1000 * g.dH / T) / R_GAS);
  }

  const traces = [];
  const REGCOL = ['#a4243b', '#2f5d8a', '#2e7d4f', '#8a5d2f', '#5d2f8a', '#1c1c1a'];
  const groups = r.region_index ? [...new Set(on.map(i => r.region_index[i]))].sort() : [null];
  const relOf = i => Math.min(Math.max(r.k_err[i] / r.k[i], 1e-6), 10);
  const sSys = scatterSigma(on.map(i => 1 / r.T[i]), on.map(ys), on.map(relOf));
  r._sSys = sSys;
  groups.forEach((gi, gn) => {
    const pts = gi === null ? on : on.filter(i => r.region_index[i] === gi);
    const col = gi === null ? '#1c1c1a' : REGCOL[gi % REGCOL.length];
    // always present, so that when the surviving points are consistent with
    // one line the legend says so instead of the bars just disappearing
    traces.push({x: pts.map(xs), y: pts.map(ys), mode: 'markers', type: 'scatter',
      name: sSys > 0 ? `formal error + scatter about the line (σ_sys = ${sSys.toFixed(2)} in ln k)`
                     : 'scatter about the line: none beyond the formal errors (σ_sys = 0)',
      showlegend: gn === 0, legendgroup: 'sys', hoverinfo: 'skip',
      marker: {size: 1, opacity: 0},
      error_y: {type: 'data', array: pts.map(i => Math.sqrt(relOf(i) ** 2 + sSys * sSys)),
                color: LIGHT(col), thickness: 4, width: 0}});
    // A tab past coalescence shows one linewidth for two unknowns, k and
    // 1/T2; the 1/T2 smoothness prior is what fixes k there, and such
    // points are drawn as diamonds with the prior-included error.
    const cst = i => r.constrained && r.constrained[i];
    const plain = pts.filter(i => !cst(i)), prior = pts.filter(cst);
    traces.push({x: plain.map(xs), y: plain.map(ys), mode: 'markers', type: 'scatter',
      name: gi === null ? 'used (formal error)' : (r.regions[gi] + (r.flipped && r.flipped[gi] ? ' (relabelled)' : '')),
      marker: {size: 7, color: col}, customdata: plain,
      error_y: {type: 'data', array: plain.map(i => r.k_err[i] / r.k[i]),
                color: col, thickness: 1, width: 3}});
    if (prior.length) traces.push({x: prior.map(xs), y: prior.map(ys), mode: 'markers', type: 'scatter',
      name: (gi === null ? 'used' : r.regions[gi]) + ', k fixed with the 1/T₂ smoothness prior (fast exchange)',
      marker: {size: 8, color: col, symbol: 'diamond'}, customdata: prior,
      error_y: {type: 'data', array: prior.map(i => r.k_err[i] / r.k[i]),
                color: col, thickness: 1, width: 3}});
  });
  if (dead.length) traces.push({x: dead.map(xs), y: dead.map(ys),
     mode: 'markers', type: 'scatter', name: 'killed (double-click to revive)',
     customdata: dead,
     marker: {size: 6, color: '#000', symbol: 'circle-open',
              line: {width: 1.2, color: '#000'}}});
  traces.push({x: Tline, y: yline, mode: 'lines', type: 'scatter',
     name: useGlobal ? 'lineshape fit' : (lin ? `${lin.weighted ? 'weighted' : 'unweighted'} fit, ${lin.n} points` : 'lineshape fit'),
     line: {color: '#a4243b', width: 2}, hoverinfo: 'skip'});

  Plotly.react(id, traces,
    Object.assign({}, LAY, {xaxis: {title: '1000 / T  (K⁻¹)'},
                            yaxis: {title: 'ln(k / T)'}}),
    {responsive: true, displaylogo: false, doubleClick: false});

  if (lin) updateStats(r, lin, dead.length, useGlobal);

  const gd = document.getElementById(id);
  if (gd) gd._eyR = r;
  if (gd && !gd._killWired) {
    gd._killWired = true;
    gd.on('plotly_click', ev => {
      if (!ev.event || ev.event.detail < 2) return;      // double-click only
      const p = ev.points && ev.points[0];
      if (!p || p.customdata === undefined) return;
      if (isFinite(+gd.dataset.region)) return togglePoint(+gd.dataset.region, p.customdata);
      // a group plot: the point belongs to one region -- kill it there, so
      // the region's own plot and table agree, then redraw this plot
      const rr = gd._eyR, k = p.customdata;
      const ri = S.results.findIndex(x => x.region === rr.regions[rr.region_index[k]]);
      if (ri < 0) return;
      const i = S.results[ri].T.findIndex(v => Math.abs(v - rr.T[k]) < 0.05);
      if (i < 0) return;
      togglePoint(ri, i);
      rr.killed[k] = !!(S.results[ri].killed && S.results[ri].killed[i]);
      rr.used[k] = !!S.results[ri].used[i];
      drawEyring(id, rr);
    });
  }
}

// With points killed the headline numbers must follow, or they would still be
// quoting a fit that includes data the user has just rejected.
function updateStats(r, lin, nDead, useGlobal) {
  const host = document.getElementById('statrow' + (r._idx ?? 0));
  if (!host) return;
  // The boxes describe whatever line is drawn: the lineshape fit, or the
  // chosen regression (also once a point is killed, which makes the
  // lineshape fit stale).
  const g = r.eyring_global;
  const alive = r.T.map((_, i) => r.used[i] && !(r.killed && r.killed[i]));
  const line = useGlobal ? {dH: g.dH, dS: g.dS} : lin;
  const rsq = eyringR2(r.T, r.k, alive, line);
  const fromLine = !useGlobal;
  host.innerHTML = (fromLine
    ? stat('ΔG‡ (298.15 K)', fE(lin.dG(298.15)), fEe(lin.dGerr(298.15)),
           U().energy, true) +
      stat('ΔH‡', fE(lin.dH), fEe(Math.sqrt(lin.cov[0][0])), U().energy) +
      stat('ΔS‡', fS(lin.dS), fSe(Math.sqrt(lin.cov[1][1])), U().entropy)
    : stat('ΔG‡ (298.15 K)', fE(g.dG_298), fEe(g.dG_298_err), U().energy, true) +
      stat('ΔH‡', fE(g.dH), fEe(g.dH_err), U().energy) +
      stat('ΔS‡', fS(g.dS), fSe(g.dS_err), U().entropy))
    + stat(useGlobal ? 'R² of the lineshape-fit line' : (lin.weighted ? 'R² of the weighted line' : 'R² of the unweighted line'),
           rsq === null ? '--' : rsq.toFixed(5), null, '');
  const note = document.getElementById('eywnote' + (r._idx ?? 0));
  if (note) {
    if (useGlobal) note.textContent = 'ΔH‡, ΔS‡ fitted to every spectrum at once; the points are the rates fitted tab by tab';
    else if (!lin.weighted) note.textContent = 'ordinary least squares through the fitted rates' + (nDead ? ' that survive' : '');
    else note.textContent = `weights 1/σ² from each point's formal error; reduced χ² = ${lin.chi2red.toFixed(0)}` +
      (lin.chi2red > 10 ? ' (the formal errors are much smaller than the scatter about the line, so the line follows the most precise points and the quoted errors are scaled up accordingly)' : '');
  }
  // The reverse step follows the forward numbers shown: by detailed balance
  // dH!(B->A) = dH!(A->B) - dH0, dS!(B->A) = dS!(A->B) - dS0, so it must be
  // built from the same line as the forward row, or the two rows fail to
  // add up (they did: forward from the regression, reverse from the
  // lineshape fit).
  const rev = document.getElementById('revrow' + (r._idx ?? 0));
  const vh = (r.vant_hoff || [])[0];
  if (rev && vh) {
    let rd;
    if (useGlobal && r.eyring_reverse) rd = r.eyring_reverse;
    else {
      const q = (a, b) => Math.sqrt(a * a + b * b);
      rd = {dH: lin.dH - vh.dH, dS: lin.dS - vh.dS,
            dG_298: lin.dG(298.15) - vh.dG_298,
            dH_err: q(Math.sqrt(lin.cov[0][0]), vh.dH_err),
            dS_err: q(Math.sqrt(lin.cov[1][1]), vh.dS_err),
            dG_298_err: q(lin.dGerr(298.15), vh.dG_298_err)};
    }
    rev.innerHTML = stat('ΔG‡ (298.15 K)', fE(rd.dG_298), fEe(rd.dG_298_err), U().energy, true)
      + stat('ΔH‡', fE(rd.dH), fEe(rd.dH_err), U().energy)
      + stat('ΔS‡', fS(rd.dS), fSe(rd.dS_err), U().entropy);
  }
  const bt = document.getElementById('budgetey' + (r._idx ?? 0));
  if (bt) bt.innerHTML = budgetTableInner('Error budget — ΔH‡, ΔS‡, ΔG‡',
    budgetRows('ey', r, r._L ? regionSpreadRow(r._L, 'ey') : null, useGlobal ? null : lin));
  const src = document.getElementById('statsrc' + (r._idx ?? 0));
  if (src) {
    const stale = fitStale(r) && S.eyW === 'global';
    src.innerHTML = stale
      ? `A point was killed, revived or forced since the fit, so the lineshape fit no longer describes the points shown: ` +
        `these are the regression over them. Save writes the figures as shown; press <b>Fit all regions</b> to rebuild the lineshape fit.`
      : '';
    src.className = 'hint' + (stale ? ' stale' : '');
    src.hidden = !stale;
  }
}

// R^2 of the straight Eyring line through the points actually in use.
// Unweighted, so it means what it means on any other linear plot.
function eyringR2(T, k, alive, line) {
  // R^2 = 1 - SSres/SStot about the line that is actually drawn (for the
  // ordinary least-squares line this is the squared correlation).
  const xs = [], ys = [];
  for (let i = 0; i < T.length; i++) {
    if (!alive[i] || !(k[i] > 0)) continue;
    xs.push(T[i]); ys.push(Math.log(k[i] / T[i]));
  }
  const n = ys.length;
  if (n < 3 || !line) return null;
  const my = ys.reduce((a, b) => a + b, 0) / n;
  let ssr = 0, sst = 0;
  for (let j = 0; j < n; j++) {
    const pred = Math.log(K_B / H_PL) + (line.dS - 1000 * line.dH / xs[j]) / R_GAS;
    ssr += (ys[j] - pred) ** 2;
    sst += (ys[j] - my) ** 2;
  }
  return sst > 0 ? 1 - ssr / sst : null;
}

// temperature at which dG! is least uncertain, from the covariance
function bestT(lin, Ts) {
  const c = lin.cov;
  if (!(c[1][1] > 0)) return 298.15;
  const T = 1000 * c[0][1] / c[1][1];
  return Math.min(Math.max(T, Math.min(...Ts)), Math.max(...Ts));
}

function drawVH(id, r, v) {
  if (!v.lnK) return;
  const REGCOL = ['#a4243b', '#2f5d8a', '#2e7d4f', '#8a5d2f', '#5d2f8a', '#1c1c1a'];
  const colOf = i => r.region_index ? REGCOL[r.region_index[i] % REGCOL.length] : '#2f5d8a';
  const R = 8.314462618;
  // Filter by the tabs THIS analysis used.  r.used is the Eyring mask, and
  // deep in fast exchange a tab carries no rate but pins K better than
  // anywhere else -- filtering by r.used silently hid exactly the points
  // that matter most here.
  const uk = v.used || r.used;
  const vk = r.vh_killed || [];
  const idx = r.T.map((_, i) => i).filter(i => isFinite(v.lnK[i]) && (uk[i] || vk[i]));
  const on = idx.filter(i => !vk[i]);
  const dead = idx.filter(i => vk[i]);
  // A kill makes the fitted line stale: the line, the boxes and the R^2
  // then come from an ordinary least-squares line through the survivors,
  // until the next fit.
  let line = v;
  // stale only when a point the fit used has been killed since: one killed
  // before the fit is not in the fit, and the fitted line still applies
  const staleVh = idx.some(i => uk[i] && vk[i]);
  if (staleVh && on.length >= 3) {
    const xs = on.map(i => 1 / r.T[i]), ys = on.map(i => v.lnK[i]);
    const n = xs.length, mx = xs.reduce((a, b) => a + b, 0) / n, my = ys.reduce((a, b) => a + b, 0) / n;
    let sxy = 0, sxx = 0;
    for (let j = 0; j < n; j++) { sxy += (xs[j] - mx) * (ys[j] - my); sxx += (xs[j] - mx) ** 2; }
    const slope = sxy / sxx, icpt = my - slope * mx;      // ln K = icpt + slope / T
    const dH = -R * slope / 1000, dS = R * icpt;
    let ssr = 0;
    for (let j = 0; j < n; j++) ssr += (ys[j] - (icpt + slope * xs[j])) ** 2;
    const s2 = ssr / Math.max(n - 2, 1);
    const vb = s2 / sxx, va = s2 * (1 / n + mx * mx / sxx), cab = -s2 * mx / sxx;
    const x298 = 1 / 298.15;                     // var(ln K at 298) with the a-b covariance
    const vlnK = Math.max(va + x298 * x298 * vb + 2 * x298 * cab, 0);
    line = {dH, dS, dH_err: R * Math.sqrt(vb) / 1000, dS_err: R * Math.sqrt(va),
            dG_298: dH - 298.15 * dS / 1000,
            dG_298_err: R * 298.15 * Math.sqrt(vlnK) / 1000};
  }
  const lo = Math.min(...r.T), hi = Math.max(...r.T);
  const X = [], Y = [];
  for (let n = 0; n <= 60; n++) {
    const T = lo + (hi - lo) * n / 60;
    X.push(1000 / T); Y.push((line.dS - 1000 * line.dH / T) / R);
  }
  const errOf = i => Math.min(Math.max(v.lnK_err[i] || 0, 1e-6), 10);
  const sSys = scatterSigma(on.map(i => 1 / r.T[i]), on.map(i => v.lnK[i]), on.map(errOf));
  const traces = [];
  traces.push({x: on.map(i => 1000 / r.T[i]), y: on.map(i => v.lnK[i]),
     mode: 'markers', type: 'scatter', hoverinfo: 'skip',
     name: sSys > 0 ? `formal error + scatter about the line (σ_sys = ${sSys.toFixed(3)} in ln K)`
                    : 'scatter about the line: none beyond the formal errors (σ_sys = 0)',
     marker: {size: 1, opacity: 0},
     error_y: {type: 'data', array: on.map(i => Math.sqrt(errOf(i) ** 2 + sSys * sSys)),
               color: 'rgba(47,93,138,0.3)', thickness: 4, width: 0}});
  traces.push(
    {x: on.map(i => 1000 / r.T[i]), y: on.map(i => v.lnK[i]),
     mode: 'markers', type: 'scatter', name: 'ln K (formal error)', customdata: on,
     marker: {size: 7, color: on.map(colOf)},
     error_y: {type: 'data', array: on.map(i => v.lnK_err[i]),
               color: '#2f5d8a', thickness: 1, width: 3}});
  if (dead.length) traces.push({x: dead.map(i => 1000 / r.T[i]), y: dead.map(i => v.lnK[i]),
     mode: 'markers', type: 'scatter', name: 'killed (double-click to revive)', customdata: dead,
     marker: {size: 6, color: '#000', symbol: 'circle-open', line: {width: 1.2, color: '#000'}}});
  traces.push({x: X, y: Y, mode: 'lines', type: 'scatter',
     name: dead.length ? `van 't Hoff, ${on.length} points` : 'van \'t Hoff',
     line: {color: '#2f5d8a', width: 2}});
  Plotly.react(id, traces, Object.assign({}, LAY, {xaxis: {title: '1000 / T  (K⁻¹)'},
     yaxis: {title: 'ln K'}}), {responsive: true, displaylogo: false, doubleClick: false});
  updateVHStats(r, v, line, dead.length, on);

  const gd = document.getElementById(id);
  if (gd) { gd._vhR = r; gd._vhV = v; }
  if (gd && !gd._killWired) {
    gd._killWired = true;
    gd.on('plotly_click', ev => {
      if (!ev.event || ev.event.detail < 2) return;      // double-click only
      const p = ev.points && ev.points[0];
      if (!p || p.customdata === undefined) return;
      const rr = gd._vhR, k = p.customdata;
      if (rr.region_index) {
        // a group plot: kill it in its region, then redraw here
        const ri = S.results.findIndex(x => x.region === rr.regions[rr.region_index[k]]);
        if (ri < 0) return;
        const i = S.results[ri].T.findIndex(t => Math.abs(t - rr.T[k]) < 0.05);
        if (i < 0) return;
        toggleVHPoint(ri, i);
        rr.vh_killed[k] = !!S.results[ri].vh_killed[i];
        drawVH(id, rr, gd._vhV);
      } else {
        toggleVHPoint(+rr._idx, k);
      }
    });
  }
}

function toggleVHPoint(which, i) {
  const res = S.results[which];
  if (!res) return;
  markUnsaved();
  res.vh_killed = res.vh_killed || res.T.map(() => false);
  res.vh_killed[i] = !res.vh_killed[i];
  const reg = S.regions.find(q => q.name === res.region);
  if (reg) reg.killed_vh = res.T.filter((_, j) => res.vh_killed[j]);
  if (document.getElementById('vh' + which)) drawVH('vh' + which, res, res.vant_hoff[0]);
  toast((res.vh_killed[i] ? 'Killed ' : 'Revived ') + res.T[i].toFixed(1) +
        " K on the van 't Hoff plot — line refitted over " +
        res.T.filter((_, j) => (res.vant_hoff[0].used || res.used)[j] && !res.vh_killed[j]).length +
        ' points. Refit to carry this into the lineshape fit.', 5000);
}

function updateVHStats(r, v, line, nDead, on) {
  const host = document.getElementById('vhrow' + (r._idx ?? 0));
  if (!host) return;
  const used = r.T.map((_, i) => on.includes(i));
  const rsq = vantHoffR2(r.T, Object.assign({}, v, {dH: line.dH, dS: line.dS}), used);
  host.innerHTML = stat('ΔG° (298.15 K)', fE(line.dG_298), fEe(line.dG_298_err), U().energy, true)
    + stat('ΔH°', fE(line.dH), fEe(line.dH_err), U().energy)
    + stat('ΔS°', fS(line.dS), fSe(line.dS_err), U().entropy)
    + stat("R² of the van 't Hoff line", rsq === null ? '--' : rsq.toFixed(5), null, '');
  const bt = document.getElementById('budgetvh' + (r._idx ?? 0));
  if (bt) bt.innerHTML = budgetTableInner('Error budget — ΔH°, ΔS°, ΔG°',
    budgetRows('vh', Object.assign({}, r, {vant_hoff: [v], vh_used: v.used || r.vh_used}),
               r._L ? regionSpreadRow(r._L, 'vh') : null, line !== v ? line : null));
  const src = document.getElementById('vhsrc' + (r._idx ?? 0));
  if (src) {
    const stale = line !== v;
    src.innerHTML = stale ? `A point was killed since the fit, so the fitted van 't Hoff line no longer describes the points shown: these are the ` +
      `regression over them. Press <b>Fit all regions</b> to rebuild the fit.` : '';
    src.className = 'hint' + (stale ? ' stale' : '');
    src.hidden = !stale;
  }
}

function drawPanels(id, r) {
  const host = document.getElementById(id);
  host.innerHTML = r.panels.map((_, i) =>
    `<div id="${id}_${i}" style="height:210px;display:inline-block;
      width:33%;min-width:260px"></div>`).join('');
  r.panels.forEach((p, i) => {
    Plotly.react(`${id}_${i}`, [
      {x: p.ppm, y: p.data, mode: 'lines', type: 'scatter', name: 'data',
       line: {width: 1, color: '#55554f'}},
      {x: p.ppm, y: p.fit, mode: 'lines', type: 'scatter', name: 'fit',
       line: {width: 1.6, color: p.used === false ? '#8a8a84' : '#a4243b',
              dash: p.used === false ? 'dot' : 'solid'}}
    ], {margin: {l: 8, r: 8, t: p.used === false ? 36 : 24, b: 34}, showlegend: false,
        // the tag goes on its own line: appended, it made the title wider
        // than the panel and Plotly clipped both ends ("78.0 K")
        title: {text: `${tfmt(p.T)} K · k = ${sig(p.k, 3)} s⁻¹` +
                      (p.r2 === undefined ? '' :
                       ` · 1/T₂ = ${sig(p.r2, 3)} s⁻¹ (${
                         p.fwhm_hz.toFixed(2)} Hz)`) +
                      (p.killed ? '<br><span style="font-size:10px">killed: left out of the fit, shown for information</span>'
                       : p.used === false ? '<br><span style="font-size:10px">excluded from the Eyring fit: k not identifiable here</span>' : ''),
                font: {size: 11,
                       color: p.used === false ? '#8a8a84' : '#1c1c1a'}},
        xaxis: {autorange: 'reversed', title: {text: 'ppm', font: {size: 9}},
                tickfont: {size: 9}},
        yaxis: {showticklabels: false}, plot_bgcolor: '#fff',
        paper_bgcolor: '#fff'},
      {responsive: true, displaylogo: false, staticPlot: false,
       displayModeBar: false});
  });
}
