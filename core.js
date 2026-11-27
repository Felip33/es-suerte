/* ¿Es suerte? — motor de pruebas en el navegador. Mismas reglas que lab/es_suerte.py.
   El archivo del usuario se analiza aquí mismo: no se envía a ningún servidor. */
(function (root) {
  "use strict";
  const BLOCK = 20, REPS = 5000, PLACEBO_REPS = 1000, SEED = 20261127, COST = 0.001, G = 0.5772156649;

  // ---------- utilidades numéricas ----------
  function rng(seed) { // mulberry32
    let a = seed >>> 0;
    return function () {
      a = (a + 0x6D2B79F5) >>> 0;
      let t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  const mean = x => x.reduce((s, v) => s + v, 0) / x.length;
  function std(x) { const m = mean(x); return Math.sqrt(x.reduce((s, v) => s + (v - m) ** 2, 0) / x.length); }
  function skew(x) { const m = mean(x), s = std(x); return s > 0 ? x.reduce((a, v) => a + ((v - m) / s) ** 3, 0) / x.length : 0; }
  function kurt(x) { const m = mean(x), s = std(x); return s > 0 ? x.reduce((a, v) => a + ((v - m) / s) ** 4, 0) / x.length : 3; }
  function erf(z) { // Abramowitz-Stegun 7.1.26 mejorada con serie para |z| pequeño
    const t = 1 / (1 + 0.5 * Math.abs(z));
    const y = 1 - t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 +
      t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
    return z >= 0 ? y : -y;
  }
  const ncdf = z => 0.5 * (1 + erf(z / Math.SQRT2));
  function nppf(p) { // Acklam
    const a = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.357751867269, -30.66479806614716, 2.506628277459239];
    const b = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972, -13.28068155288572];
    const c = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
    const d = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416];
    const pl = 0.02425;
    let q, r;
    if (p < pl) { q = Math.sqrt(-2 * Math.log(p)); return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    if (p > 1 - pl) { q = Math.sqrt(-2 * Math.log(1 - p)); return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    q = p - 0.5; r = q * q;
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
  }
  function quantile(sorted, p) { const i = (sorted.length - 1) * p, lo = Math.floor(i), hi = Math.ceil(i); return sorted[lo] + (sorted[hi] - sorted[lo]) * (i - lo); }
  const sharpe = r => { const s = std(r); return s > 0 ? mean(r) / s : 0; };

  // ---------- pruebas ----------
  function bootstrapCI(r) { // bootstrap estacionario (Politis y Romano), bloque medio de 20 días
    const n = r.length, u = rng(SEED), p = 1 / BLOCK, sims = new Float64Array(REPS), buf = new Float64Array(n);
    for (let k = 0; k < REPS; k++) {
      let j = Math.floor(u() * n);
      for (let i = 0; i < n; i++) { if (i > 0 && u() < p) j = Math.floor(u() * n); else if (i > 0) j = (j + 1) % n; buf[i] = r[j]; }
      sims[k] = sharpe(Array.from(buf)) * Math.sqrt(365);
    }
    const s = Array.from(sims).sort((a, b) => a - b);
    return [quantile(s, 0.025), quantile(s, 0.975)];
  }
  function psr(r, sr0 = 0) {
    const sr = sharpe(r), t = r.length, den = 1 - skew(r) * sr + (kurt(r) - 1) / 4 * sr * sr;
    return den > 0 ? ncdf((sr - sr0) * Math.sqrt(t - 1) / Math.sqrt(den)) : 0;
  }
  function dsr(r, n) {
    if (n <= 1) return psr(r);
    const v = 1 / (r.length - 1);
    const sr0 = Math.sqrt(v) * ((1 - G) * nppf(1 - 1 / n) + G * nppf(1 - 1 / (n * Math.E)));
    return psr(r, sr0);
  }
  function minTrack(r) {
    const sr = sharpe(r);
    if (sr <= 0) return Infinity;
    return 1 + (1 - skew(r) * sr + (kurt(r) - 1) / 4 * sr * sr) * (nppf(0.95) / sr) ** 2;
  }
  function placebo(pos, ret) { // mismas posiciones desplazadas en el tiempo (circular, >= 30 días)
    const n = pos.length, u = rng(SEED);
    const srOf = x => { const out = x.map((p, i) => p * ret[i] - COST * Math.abs(p - (i ? x[i - 1] : 0))); return sharpe(out); };
    const real = srOf(pos);
    let below = 0;
    for (let k = 0; k < PLACEBO_REPS; k++) {
      const off = 30 + Math.floor(u() * (n - 60));
      const rolled = pos.map((_, i) => pos[(i - off + n) % n]);
      if (srOf(rolled) < real) below++;
    }
    return below / PLACEBO_REPS;
  }

  function evaluate(series, n, positions) {
    const x = series.values.filter(Number.isFinite);
    if (x.length < 60) throw new Error("hacen falta al menos 60 días de retornos");
    const [lo, hi] = bootstrapCI(x);
    const o = {
      dias: x.length, desde: series.dates[0], hasta: series.dates[series.dates.length - 1], ensayos: n,
      retorno_total: x.reduce((s, v) => s * (1 + v), 1) - 1, sharpe_anual: sharpe(x) * Math.sqrt(365), ic95_sharpe: [lo, hi],
      psr: psr(x), dsr: dsr(x, n), dias_minimos_necesarios: minTrack(x),
      placebo_percentil: positions ? placebo(positions.pos, positions.ret) : null,
    };
    if (lo <= 0 || o.psr < 0.95) { o.veredicto = "Parece suerte"; o.explicacion = "con estos datos no se distingue de un resultado sin habilidad"; }
    else if (o.dsr <= 0.95 || (positions && o.placebo_percentil <= 0.95)) {
      o.veredicto = "No se puede distinguir de la suerte"; o.explicacion = `pasa la prueba básica, pero no después de contar ${n} ensayos o frente al placebo`;
    } else { o.veredicto = "Pasa las pruebas básicas"; o.explicacion = "no es garantía: la auditoría completa revisa costos, datos del futuro y estabilidad"; }
    if (n <= 1) o.explicacion += " (ojo: declaraste 1 solo ensayo; si probaste más, el resultado es demasiado optimista)";
    return o;
  }

  // ---------- lectura de archivos ----------
  function parseCSV(text) {
    const rows = [], lines = text.replace(/\r/g, "").split("\n").filter(l => l.trim());
    const split = l => { const out = []; let cur = "", q = false; for (const ch of l) { if (ch === '"') q = !q; else if ((ch === "," || ch === ";") && !q) { out.push(cur); cur = ""; } else cur += ch; } out.push(cur); return out.map(s => s.trim()); };
    const head = split(lines[0]);
    for (const l of lines.slice(1)) { const v = split(l), o = {}; head.forEach((h, i) => (o[h] = v[i])); rows.push(o); }
    return { head, rows };
  }
  const dayKey = d => d.toISOString().slice(0, 10);
  function toDate(v) {
    if (v === undefined || v === null || v === "") return null;
    if (typeof v === "number" || /^\d+(\.\d+)?$/.test(String(v))) { const x = Number(v); return new Date(x > 1e11 ? x : x * 1000); }
    let s = String(v).trim();
    if (/^\d{4}-\d{2}-\d{2}$/.test(s)) s += "T00:00:00Z";
    else if (!/[zZ]|[+-]\d{2}:?\d{2}$/.test(s)) s = s.replace(" ", "T") + "Z";
    else s = s.replace(" ", "T");
    const d = new Date(s);
    return isNaN(d) ? null : d;
  }
  function findCol(keys, names, what) {
    const low = {}; keys.forEach(k => (low[String(k).toLowerCase().replace(/ /g, "_")] = k));
    for (const n of names) if (low[n.toLowerCase()] !== undefined) return low[n.toLowerCase()];
    throw new Error(`no encuentro la columna de ${what}; probé: ${names.join(", ")}`);
  }
  function fromTrades(trades, closeCol, openCol, pnlCol, capital) {
    const byDay = new Map(); let first = null, last = null;
    for (const t of trades) {
      const c = toDate(t[closeCol]), o = toDate(t[openCol]) || c, p = Number(t[pnlCol]);
      if (!c || !Number.isFinite(p)) continue;
      const k = dayKey(c); byDay.set(k, (byDay.get(k) || 0) + p);
      if (!first || o < first) first = o; if (!last || c > last) last = c;
    }
    if (!first) throw new Error("no hay operaciones válidas");
    const dates = [], values = []; let eq = capital;
    for (let d = new Date(dayKey(first) + "T00:00:00Z"); d <= last; d = new Date(d.getTime() + 864e5)) {
      const k = dayKey(d), prev = eq; eq += byDay.get(k) || 0;
      dates.push(k); values.push(prev > 0 ? eq / prev - 1 : 0);
    }
    return { dates, values };
  }
  function readFreqtrade(blob, strategy, capital) {
    const names = Object.keys(blob.strategy || {});
    if (!names.length) throw new Error("el archivo de Freqtrade no trae estrategias");
    const name = strategy && blob.strategy[strategy] ? strategy : names[0], st = blob.strategy[name];
    if (!st.trades || !st.trades.length) throw new Error("el resultado de Freqtrade no tiene operaciones");
    const keys = Object.keys(st.trades[0]);
    const cap = Number(st.starting_balance || st.dry_run_wallet || capital);
    const s = fromTrades(st.trades, findCol(keys, ["close_date", "close_timestamp", "exit_date"], "fecha de cierre"),
      findCol(keys, ["open_date", "open_timestamp", "close_date"], "fecha de apertura"), findCol(keys, ["profit_abs", "profit_amount", "pnl"], "ganancia absoluta"), cap);
    return { series: s, info: { origen: "Freqtrade", estrategia: name, operaciones: st.trades.length, capital_inicial: cap, otras: names.filter(k => k !== name) } };
  }
  function readJesse(rows, capital) {
    const keys = Object.keys(rows[0] || {});
    const s = fromTrades(rows, findCol(keys, ["closed_at", "exit_time", "exit_date", "close_time"], "hora de salida"),
      findCol(keys, ["opened_at", "entry_time", "entry_date", "open_time", "closed_at"], "hora de entrada"),
      findCol(keys, ["pnl", "profit", "p&l", "realized_pnl"], "ganancia (PNL)"), capital);
    return { series: s, info: { origen: "Jesse", operaciones: rows.length, capital_inicial: capital } };
  }
  function readOwn(csv, sol) {
    const date = findCol(csv.head, ["fecha", "date"], "fecha");
    const rows = csv.rows.map(r => ({ d: toDate(r[date]), r })).filter(x => x.d).sort((a, b) => a.d - b.d);
    const has = n => { try { return findCol(csv.head, n, ""); } catch (e) { return null; } };
    const ret = has(["retorno", "return"]), cap = has(["capital", "equity"]), pos = has(["posicion", "position"]);
    if (ret) return { series: { dates: rows.map(x => dayKey(x.d)), values: rows.map(x => Number(x.r[ret])) }, info: { origen: "propio" } };
    if (cap) {
      const e = rows.map(x => Number(x.r[cap]));
      return { series: { dates: rows.slice(1).map(x => dayKey(x.d)), values: e.slice(1).map((v, i) => v / e[i] - 1) }, info: { origen: "propio" } };
    }
    if (pos) {
      if (!sol) throw new Error("faltan los precios de SOL para evaluar posiciones");
      const idx = new Map(sol.dates.map((d, i) => [d, i])), dates = [], p = [], r = [];
      for (const x of rows) { const k = dayKey(x.d), i = idx.get(k); if (i === undefined || i === 0) continue; dates.push(k); p.push(Math.max(-1, Math.min(1, Number(x.r[pos])))); r.push(sol.closes[i] / sol.closes[i - 1] - 1); }
      const values = p.map((v, i) => v * r[i] - COST * Math.abs(v - (i ? p[i - 1] : 0)));
      return { series: { dates, values }, info: { origen: "posiciones en SOL" }, positions: { pos: p, ret: r } };
    }
    throw new Error("falta una columna retorno, capital o posicion");
  }
  function detect(name, text) {
    if (/\.zip$/i.test(name)) return "freqtrade";
    const low = text.slice(0, 4000).toLowerCase();
    if (/\.json$/i.test(name) && low.includes('"strategy"') && low.includes('"trades"')) return "freqtrade";
    if (/(closed_at|exit_time|exit_date)/.test(low) && /(pnl|p&l|profit)/.test(low)) return "jesse";
    return "propio";
  }

  root.EsSuerte = { evaluate, readFreqtrade, readJesse, readOwn, parseCSV, detect, sharpe, psr, dsr, minTrack, ncdf, nppf, skew, kurt, std };
  if (typeof module !== "undefined") module.exports = root.EsSuerte;
})(typeof window !== "undefined" ? window : globalThis);
