// 合成したベースの音で、基音の誤差が 0.1 セント未満かを確かめる: node test/accuracy.mjs
import '../dsp.js';
const { measure, Tracker, CENT } = globalThis.BassDSP;
let seed = 7; const rnd = () => (seed = (seed * 1664525 + 1013904223) >>> 0) / 2 ** 32, gauss = () => Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(2 * Math.PI * rnd());
const WIN = 32768, LEN = 76000, dB = x => 10 ** (x / 20);
// h1: 基音の大きさ(dB)。iPhone のマイクは低音ほど弱い
function bass(sr, f1, { h1 = 0, noise = -50, B = 1e-4, hum = -200, dev = 0, silent = 0, before = 0 } = {}) {
  const x = new Float32Array(LEN), P = [];
  for (let n = 1; n <= 16; n++) P.push({ f: n * f1 * Math.sqrt((1 + B * n * n) / (1 + B)) * (n > 1 ? 2 ** (dev * gauss() / 1200) : 1), a: (n == 1 ? dB(h1) : n == 2 ? dB(h1 / 3) : 1) * n ** -1.1 * (.5 + rnd()), p: 6.283 * rnd(), d: .5 + .25 * n });
  for (let i = 0; i < LEN; i++) { const t = i / sr; let v = 0; if (t >= silent) for (const q of P) v += q.a * Math.exp(-q.d * (t - silent)) * Math.sin(2 * Math.PI * q.f * t + q.p); else if (before) v = .5 * Math.sin(2 * Math.PI * before * t) + .3 * Math.sin(4 * Math.PI * before * t) + .2 * Math.sin(6 * Math.PI * before * t);
    x[i] = .05 * (v + dB(noise) * gauss() + dB(hum) * (Math.sin(314.159 * t) + .5 * Math.sin(942.478 * t))); }
  return x;
}
const S = { B0: 30.8677, E1: 41.2034, A1: 55, D2: 73.4162, G2: 97.9989, C3: 130.8128 };
const cases = {
  '静かな部屋': {}, '基音が -20dB': { h1: -20 }, '基音が -20dB + 雑音': { h1: -20, noise: -35 }, '50Hzのハム': { h1: -10, hum: -40 },
  '硬い弦': { h1: -10, B: 3e-4 }, '別の弦から弾き替え': { h1: -10, silent: .5, before: 97 }, '倍音が不規則': { h1: -10, dev: .3 }, '基音が聞こえない': { h1: -60, dev: .3 } };
// アプリと同じく 50ms ごとに測る。「±0.1」と出した値は必ず 0.1 セント未満、それ以外も表示した ± の中に収まること
let bad = 0;
for (const [name, opt] of Object.entries(cases)) {
  const row = []; let n = 0, fine = 0, over = 0, wrong = 0, none = 0;
  for (const [s, f] of Object.entries(S)) { let m = 0;
    for (let k = 0; k < 16; k++) { const sr = k % 2 ? 44100 : 48000, t = f * 2 ** ((rnd() - .5) / 12), x = bass(sr, t, opt), T = new Tracker(); let prev = 0, v = null;
      for (let e = WIN + 2000; e <= LEN; e += Math.round(sr * .05)) { const r = measure(x.subarray(e - WIN, e), sr, { prev }); if (!r) continue; prev = r.f; v = T.push(r, e / sr); if (!v?.steady) continue;
        const d = Math.abs(CENT * Math.log(v.f / t)); if (e / sr < (opt.silent || 0) + .1) continue; if (d > 30) { wrong++; continue; } n++; m = Math.max(m, v.pm <= .1 ? d : 0); fine += v.pm <= .1; over += d > Math.max(.1, v.pm); }
      if (!v?.steady) none++; }
    row.push(`${s} ${m.toFixed(3)}`); }
  const ng = wrong || over > n * .03 || row.some(r => +r.split(' ')[1] >= .1); bad += !!ng;
  console.log(`${ng ? 'NG' : 'ok'}  ${name}: ±0.1表示のときの最大誤差(¢) ${row.join('  ')} | ±0.1表示 ${(100 * fine / n).toFixed(0)}%  ±超え ${over}/${n}  読み違い ${wrong}  安定せず ${none}/96`);
}
const x = bass(48000, 41.2); let t = performance.now(); for (let i = 0; i < 40; i++) measure(x.subarray(0, WIN), 48000); console.log('1回', ((performance.now() - t) / 40).toFixed(1), 'ms');
process.exit(bad ? 1 : 0);
