// 音の高さの測定。画面から切り離してあり、test/accuracy.mjs からも同じものを使う。
(root => {
const CENT = 1200 / Math.LN2;
const median = a => Float64Array.from(a).sort()[a.length >> 1];

// 約3kHzまで間引く（基音と倍音は1.1kHzまでしか使わない）
const taps = {};
function decimate(x, sr) {
  const D = Math.max(1, Math.round(sr / 3000)), fs = sr / D, H = Math.round(4.6 * D * 3), key = sr;
  const h = taps[key] ??= (() => {
    const w = new Float64Array(2 * H + 1), fc = 1450 / sr; let s = 0;
    for (let i = -H; i <= H; i++) { const u = Math.PI * i / H; s += w[i + H] = (i ? Math.sin(2 * Math.PI * fc * i) / (Math.PI * i) : 2 * fc) * (.42 + .5 * Math.cos(u) + .08 * Math.cos(2 * u)); }
    return w.map(v => v / s);
  })();
  const n = Math.floor((x.length - h.length) / D) + 1, y = new Float64Array(n), off = x.length - h.length - (n - 1) * D; // 末尾（最新）に合わせる
  for (let k = 0; k < n; k++) { const o = off + k * D; let s = 0; for (let i = 0; i < h.length; i++) s += h[i] * x[o + i]; y[k] = s; }
  return { y, fs };
}

function fft(re, im) {
  const n = re.length;
  for (let i = 1, j = 0; i < n; i++) { let b = n >> 1; for (; j & b; b >>= 1) j ^= b; j ^= b; if (i < j) { [re[i], re[j]] = [re[j], re[i]]; [im[i], im[j]] = [im[j], im[i]]; } }
  for (let l = 2; l <= n; l <<= 1) { const h = l >> 1, A = -2 * Math.PI / l; for (let k = 0; k < h; k++) { const c = Math.cos(A * k), s = Math.sin(A * k); for (let i = k; i < n; i += l) { const j = i + h, x = re[j] * c - im[j] * s, y = re[j] * s + im[j] * c; re[j] = re[i] - x; im[j] = im[i] - y; re[i] += x; im[i] += y; } } }
}

const rms = (y, a, b) => { let s = 0; for (let i = a; i < b; i++) s += y[i] * y[i]; return Math.sqrt(s / Math.max(1, b - a)); };

// 弾き直しがあれば、その直後から使う。前の弦の音やアタックを混ぜないため
function onset(y, fs) {
  const B = Math.round(.04 * fs), n = Math.floor(y.length / B), o = y.length - n * B, e = [];
  for (let i = 0; i < n; i++) e.push(rms(y, o + i * B, o + (i + 1) * B));
  for (let i = n - 1; i >= 2; i--) if (e[i] > 1.9 * Math.max(e[i - 1], e[i - 2]) && e[i] > 1e-5) return Math.min(y.length, o + (i + 2) * B);
  return 0;
}

// 窓をかけた波形 w の、周波数 f での対数振幅
function logMag(w, fs, f) {
  const a = 2 * Math.PI * f / fs, c = Math.cos(a), s = Math.sin(a); let cr = 1, ci = 0, re = 0, im = 0;
  for (let i = 0; i < w.length; i++) { re += w[i] * cr; im += w[i] * ci; const t = cr * c - ci * s; ci = cr * s + ci * c; cr = t; }
  return .5 * Math.log(re * re + im * im + 1e-300);
}

const N = 8192;
// y: 間引いた波形 / lo,hi: 基音を探す範囲 / prev: 直前の基音
function analyze(y, fs, { lo = 28, hi = 420, prev = 0 } = {}) {
  const L = y.length, T = L / fs; if (T < .28) return null;
  let mean = 0; for (const v of y) mean += v / L;
  const w = new Float64Array(L); for (let i = 0; i < L; i++) w[i] = (y[i] - mean) * (.5 - .5 * Math.cos(2 * Math.PI * (i + .5) / L));
  const re = new Float64Array(N), im = new Float64Array(N); re.set(w); fft(re, im);
  const hz = fs / N, M = new Float64Array(N / 2); for (let k = 0; k < N / 2; k++) M[k] = Math.hypot(re[k], im[k]);
  const a = Math.ceil(26 / hz), b = Math.floor(Math.min(1100, fs * .4) / hz);
  let top = 0; for (let k = a; k < b; k++) top = Math.max(top, M[k]);
  const floorAt = f => { const v = [], c = f / hz, u = 1 / T / hz; for (let d = 4; d <= 10; d += .5) for (const s of [-1, 1]) { const k = Math.round(c + s * d * u); if (k > 2 && k < N / 2) v.push(M[k]); } return median(v); };
  // 1. スペクトルの山
  const ps = [];
  for (let k = a; k < b; k++) if (M[k] > M[k - 1] && M[k] >= M[k + 1] && M[k] > .015 * top) {
    const p = Math.log(M[k - 1]), q = Math.log(M[k]), r = Math.log(M[k + 1]), f = (k + .5 * (p - r) / (p - 2 * q + r)) * hz;
    if (M[k] > 5 * floorAt(f)) ps.push({ f, w: Math.sqrt(M[k] / top) });
  }
  if (!ps.length) return null;
  // 2. 山の並びをいちばんよく説明する基音。基音そのものが聞こえなくても倍音の間隔から決まる
  const all = ps.reduce((s, p) => s + p.w, 0); let best = null;
  for (const p of ps) for (let k = 1; k <= 8; k++) {
    const f0 = p.f / k; if (f0 < lo || f0 > hi) continue;
    const seen = {}; let hit = 0, sum = 0, den = 0;
    for (const q of ps) { const n = Math.round(q.f / f0); if (n < 1 || n > 24 || Math.abs(q.f - n * f0) > Math.min(.2 * f0, Math.max(1, .012 * q.f))) continue; if (!(seen[n]?.w > q.w)) { hit += q.w - (seen[n]?.w || 0); seen[n] = q; } }
    const ns = Object.keys(seen).map(Number), top = Math.max(...ns); let miss = 0, tot = 0;
    for (let n = 1; n <= top; n++) { const g = n == 1 ? .4 : 1; tot += g; if (!seen[n]) miss += g; }
    for (const n of ns) if (n < 7) { sum += seen[n].w * seen[n].f / n; den += seen[n].w; }
    const f = den ? sum / den : f0, score = hit / all - .5 * miss / tot + (prev && Math.abs(CENT * Math.log(f / prev)) < 60 ? .06 : 0);
    if (!best || score > best.score) best = { f, score };
  }
  if (!best || best.score < .45) return null;
  // 電源ハム（50/60Hz とその倍音）の大きさ。弦の成分と重ならない所に2本以上（または 50/60Hz そのものが）見えたら、ハムがあるとみなす
  const hum = [50, 60].map(h => {
    const v = []; let first = false; for (let k = 1; k <= 9; k++) { const f = h * k, n = Math.max(1, Math.round(f / best.f)); if (Math.abs(f - n * best.f) * T < 5) continue; const c = Math.round(f / hz), m = Math.max(M[c - 1], M[c], M[c + 1]); if (m > 5 * floorAt(f) && m >= M[c - 3] && m >= M[c + 3]) { v.push(m); first ||= k == 1; } }
    return { h, a: v.length > 1 || first ? Math.max(...v) : 0 };
  });
  // 3. 各倍音の周波数を精密に求める。f_n = n·f1·(1 + 硬さによるずれ)
  const obs = [];
  for (let n = 1; n <= 12 && n * best.f < Math.min(1050, fs * .38); n++) {
    let f = n * best.f, d = .3 / T, A = 0, ok = true; const f00 = f;
    for (let it = 0; it < 6; it++) {
      const p = logMag(w, fs, f - d), q = logMag(w, fs, f), r = logMag(w, fs, f + d), c = p - 2 * q + r;
      let s = c < 0 ? .5 * (p - r) / c * d : Math.sign(r - p) * d; s = Math.max(-1.5 * d, Math.min(1.5 * d, s)); f += s; A = q;
      if (Math.abs(s) < 1e-6 * f) break; if (it > 1) d = .1 / T;
    }
    if (Math.abs(f - f00) > Math.max(1.6 / T, .015 * f00)) ok = false;
    const snr = Math.exp(A) / (floorAt(f) + 1e-300); if (!ok || snr < 5) continue;
    // すぐ隣にハムなど別の音があれば、その分も誤差に入れる（窓そのものの裾は 0.03 ほど）
    let near = 0; for (let d = 2.3; d <= 5; d += .1) for (const s of [-1, 1]) near = Math.max(near, M[Math.max(0, Math.round((f + s * d / T) / hz))]);
    near /= Math.exp(A); const noise = CENT * (.45 / snr + (near > .04 ? .12 * near : 0)) / T / f; // 雑音による誤差（セント）
    let mains = 0; for (const { h, a } of hum) { const k = Math.round(f / h); if (a && k && k <= 12 && Math.abs(f - k * h) * T < 3.5) mains += CENT * (Math.abs(f - k * h) * T < 1.9 ? .25 : .06) * a / Math.exp(A) / T / f; }
    obs.push({ n, snr, c: CENT * Math.log(f / (n * best.f)), s: Math.hypot(noise, mains, n == 1 ? .01 : .3) }); // 倍音は実際の弦では理論から少しずれるので、聞こえる限り基音を優先する
  }
  if (!obs.length) return null;
  // 4. c = x + K(n²−1) を重み付き最小二乗で解く。x が基音のずれ、K が弦の硬さ
  let x = 0, K = .1, varx = 1; const u = obs.map(() => 1);
  for (let it = 0; it < 6; it++) {
    let a11 = 0, a12 = 0, a22 = 1 / .04, b1 = 0, b2 = .1 / .04; // K の事前分布 0.1±0.2
    obs.forEach((o, i) => { const g = u[i] / (o.s * o.s), m = o.n * o.n - 1; a11 += g; a12 += g * m; a22 += g * m * m; b1 += g * o.c; b2 += g * m * o.c; });
    const det = a11 * a22 - a12 * a12; x = (b1 * a22 - b2 * a12) / det; K = (a11 * b2 - a12 * b1) / det; varx = a22 / det;
    if (K < 0) { K = 0; x = b1 / a11; varx = 1 / a11; }
    obs.forEach((o, i) => { const r = Math.abs(o.c - x - K * (o.n * o.n - 1)) / o.s; u[i] = r < 2.5 ? 1 : 2.5 / r; });
  }
  const own = obs[0].n == 1 ? Math.min(1, u[0] * varx / obs[0].s ** 2) : 0; // 基音そのものから決まった割合。残りは倍音からの推定なので誤差を大きめに見る
  return { f: best.f * Math.exp(x / CENT), err: Math.hypot(Math.sqrt(varx), .6 * (1 - own)), K, score: best.score, partials: obs.map(o => o.n), T };
}

// x: マイクの波形（新しい方が末尾）
function measure(x, sr, opt) {
  const { y, fs } = decimate(x, sr), s = onset(y, fs), z = y.subarray(s), r = analyze(z, fs, opt);
  if (!r) return null;
  // ペグを回している最中は、直近0.32秒だけの値の方が今の高さに近い。前半・全体・後半が順に動いているときだけ使う
  if (r.T > .6) {
    const n = Math.round(.32 * fs), o = { ...opt, prev: r.f }, q = analyze(z.subarray(z.length - n), fs, o), c = f => CENT * Math.log(f / r.f);
    if (q && Math.abs(c(q.f)) > 2.5 && Math.abs(c(q.f)) < 150) { const p = analyze(z.subarray(0, n), fs, o); if (p && c(p.f) * c(q.f) < 0 && Math.abs(c(p.f)) > 1.5) return { ...q, moving: true }; }
  }
  return r;
}

// 続けて測った値をまとめる。pm は誤差の見積もり（±セント）、steady は値が止まっているか
class Tracker {
  constructor() { this.a = []; this.odd = 0; }
  push(r, t) {
    const a = this.a, last = a.length ? median(a.slice(-5).map(v => v.f)) : 0;
    if (last && Math.abs(CENT * Math.log(r.f / last)) > 3) { if (++this.odd < 2 && !r.moving) return this.value; a.length = 0; } // 1回だけの読み違いは捨てる
    this.odd = 0; a.push({ f: r.f, err: r.err, t, m: r.moving }); while (a[0].t < t - .5) a.shift();
    const f0 = a[0].f, c = a.map(v => CENT * Math.log(v.f / f0)), w = a.map(v => 1 / (v.err ** 2 + 1e-4)), W = w.reduce((x, y) => x + y), h = a.length >> 1;
    const mean = c.reduce((s, v, i) => s + v * w[i], 0) / W, avg = b => b.reduce((x, y) => x + y, 0) / b.length;
    const drift = h ? Math.abs(avg(c.slice(-h)) - avg(c.slice(0, h))) : 9, sd = Math.sqrt(c.reduce((s, v, i) => s + w[i] * (v - mean) ** 2, 0) / W);
    const long = a.length >= 6 && t - a[0].t > .38 && !a.some(v => v.m);
    const pm = 2 * Math.hypot(Math.sqrt(a.length / W), drift / 2, sd / 2), x = long && drift < 1 ? mean : c[c.length - 1];
    return this.value = { f: f0 * Math.exp(x / CENT), pm, steady: long && drift < .3 };
  }
}
root.BassDSP = { Tracker, measure, decimate, analyze, onset, rms, CENT };
})(globalThis);
