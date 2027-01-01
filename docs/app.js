import { decode, at, nearest, Trace, Film, aim, stars, lights, LIGHT, THREE } from './film.js';
import { Motion, system } from './gravity.js';
import { Gallery } from './sculpture.js?v=2';

const $ = id => document.getElementById(id), root = document.documentElement;
const TEXT = {
  en: { times: 'Magnified {n} times', play: 'Play', pause: 'Pause', time: 'Time within one period', masses: 'Masses', equal: 'four equal', period: 'Time for one period, scaled', pass: 'Closest pass, relative to the system’s size', grow: 'Growth of a small error per period', fold: '{n} times', sym: 'Symmetry', none: 'none', orbit: 'Orbit {i} of 68', open: 'Open orbit {i}',
    Ti: 'Under each picture: how long one period takes, scaled so that the orbits can be compared.', d: 'Under each picture: how close two bodies get, relative to the system’s size R, a length set by the masses and the energy.', mod: 'Under each picture: roughly how many times a tiny error grows in one period. Above 1 the orbit is unstable, and all 68 are.',
    chart: 'Distance of the farthest copy from the true orbit at every stop, in orbit radii', after: 'periods', loose: 'unstable', tight: 'stable', digits: 'Coordinates of the four bodies at the start and after one period', failed: 'The 3D view could not start. Try a current version of Chrome, Edge, Firefox or Safari.', data: 'The orbit data did not load. Check the connection and reload the page.', menu: 'Menu', shut: 'Close' },
  tr: { times: '{n} kat büyütüldü', play: 'Oynat', pause: 'Durdur', time: 'Bir periyot içindeki zaman', masses: 'Kütleler', equal: 'dördü eşit', period: 'Bir periyodun süresi, ölçeklenmiş', pass: 'En yakın geçiş, sistemin boyutuna oranla', grow: 'Küçük bir hatanın bir periyotta büyümesi', fold: '{n} kat', sym: 'Simetri', none: 'yok', orbit: '68 yörüngeden {i}.', open: '{i}. yörüngeyi aç',
    Ti: 'Her görüntünün altında: bir periyodun süresi, yörüngeler karşılaştırılabilsin diye ölçeklenmiş.', d: 'Her görüntünün altında: iki cismin birbirine ne kadar yaklaştığı. Sistemin boyutu R’ye oranla verilir; R’yi kütleler ve enerji belirler.', mod: 'Her görüntünün altında: çok küçük bir hatanın bir periyotta yaklaşık kaç kat büyüdüğü. 1’in üstü kararsız demek; 68’inin hepsi öyle.',
    chart: 'Her duruşta en uzak kopyanın gerçek yörüngeden uzaklığı, yörünge yarıçapı cinsinden', after: 'periyot', loose: 'kararsız', tight: 'kararlı', digits: 'Dört cismin başlangıçtaki ve bir periyot sonraki koordinatları', failed: '3B görüntü başlatılamadı. Chrome, Edge, Firefox veya Safari’nin güncel bir sürümünü dene.', data: 'Yörünge verileri yüklenemedi. Bağlantını denetleyip sayfayı yenile.', menu: 'Menü', shut: 'Kapat' },
};
const lang = () => root.lang === 'tr' ? 'tr' : 'en';
const say = (key, o = {}) => TEXT[lang()][key].replace(/{(\w+)}/g, (_, k) => o[k]);
const number = (x, digits = 0) => x.toLocaleString(lang(), { minimumFractionDigits: digits, maximumFractionDigits: digits });
const clamp = (x, a = 0, b = 1) => Math.min(b, Math.max(a, x));
const ramp = (x, a, b) => clamp((x - a) / (b - a));
const smooth = x => x * x * (3 - 2 * x);
const calm = matchMedia('(prefers-reduced-motion: reduce)'), narrow = matchMedia('(max-width: 800px) and (max-aspect-ratio: 5/4)');

let paused = calm.matches, clock = 0, failed = false;
function message(key) { $('message').textContent = say(key); $('message').hidden = false; }

// ------------------------------------------------------------------ start

let film, hero, stable, close;
const camera = () => new THREE.PerspectiveCamera();
const cam = { hero: camera(), loose: camera(), tight: camera(), negative: camera() };
const turn = { hero: [0, 0], loose: [0, 0], tight: [0, 0], negative: [0, 0], viewer: [0, 0], models: [0, 0] };  // yaw, pitch set by dragging
const sky = stars(1500);

try { film = new Film($('sky')); } catch { failed = true; message('failed'); }
if (!failed) start();

async function load(file) {
  const answer = await fetch(file);
  if (!answer.ok) throw new Error(`${file}: ${answer.status}`);
  return answer.json();
}

let touched = false;                                   // a visitor who already moved is not moved again
for (const type of ['pointerdown', 'wheel', 'keydown']) addEventListener(type, () => { touched = true; }, { once: true, passive: true });

async function start() {
  $('sheet').innerHTML = '<i></i>'.repeat(68);         // keeps the place of the pictures while they load
  try {
    const [[a, b], digits] = await Promise.all([load('data/first.json'), load('data/digits.json')]);
    hero = new Trace(decode(a), { body: 78, sun: 27 });
    stable = new Trace(decode(b), { body: 70, sun: 30 });
    showDigits(digits);
    if (location.hash && !touched) document.getElementById(location.hash.slice(1))?.scrollIntoView();
  } catch (e) { console.error(e); message('data'); return; }
  close = closest(hero.orbit);
  $('pass').style.left = `${100 * close.t}%`;
  nudgeAll();
  requestAnimationFrame(frame);
  try {
    const orbits = await load('data/orbits.json');
    for (let i = 0; i < orbits.length; i++) {            // a few at a time, so that a slow phone keeps moving
      orbits[i] = decode(orbits[i]);
      if (i % 3 === 2) await new Promise(r => setTimeout(r));
    }
    makeSheet(orbits);
  } catch (e) { console.error(e); message('data'); }
}

function closest(o) {                                  // time, pair and midpoint of the closest pass
  const x = new Array(12);
  let best = { d: Infinity };
  for (let k = 0; k < o.n; k++) {
    for (let i = 0; i < 4; i++) for (let j = i + 1; j < 4; j++) {
      const p = 12 * k, v = [0, 1, 2].map(c => o.p[p + 3 * i + c] - o.p[p + 3 * j + c]), d = Math.hypot(...v);
      if (d < best.d * 0.9999) best = { d, t: o.t[k], i, j };
    }
  }
  at(o, best.t, x);
  best.middle = [0, 1, 2].map(c => (x[3 * best.i + c] + x[3 * best.j + c]) / 2);
  return best;
}

// ------------------------------------------------------------------ one orbit: hero loop, then time follows the scroll

const PERIOD = 26, REST = 1.6, FADE = 1.6;             // seconds
const LOOP = REST + PERIOD + FADE;

function story(s) {                                    // s: 0 ... 1 through the section; returns what to draw
  if (s < 0.055) {
    const t = clock % LOOP, still = paused && clock === 0;
    const phase = still ? 1 : clamp((t - REST) / PERIOD);
    const gain = (still ? 1 : smooth(ramp(t, 0, 1)) * (1 - smooth(ramp(t, LOOP - FADE, LOOP)))) * (1 - ramp(s, 0.025, 0.055));
    return { phase, gain, zoom: 1, title: 1 - ramp(s, 0.008, 0.035), side: 1 };
  }
  const most = 0.34 * hero.orbit.r / close.d, off0 = close.t * 0.6, offZ = z => off0 * z ** -1.5;
  const shown = { gain: smooth(ramp(s, 0.055, 0.085)), title: 0, side: 1, zoom: 1, phase: 0 };
  if (s < 0.17) return shown;
  if (s < 0.25) return { ...shown, phase: smooth(ramp(s, 0.17, 0.25)) * (close.t - off0) };
  if (s < 0.39) { const z = Math.exp(smooth(ramp(s, 0.25, 0.39)) * Math.log(most)); return { ...shown, zoom: z, phase: close.t - offZ(z) }; }
  if (s < 0.48) return { ...shown, zoom: most, phase: close.t + (2 * ramp(s, 0.39, 0.48) - 1) * offZ(most) };
  const end = 0.5 - close.t, back = ramp(s, 0.48, 0.58);
  if (s < 0.58) { const z = Math.exp((1 - smooth(back)) * Math.log(most)); return { ...shown, zoom: z, phase: close.t + Math.min(offZ(z), end) }; }
  const from = close.t + Math.min(off0, end * 0.9);
  if (s < 0.66) return { ...shown, phase: from + smooth(ramp(s, 0.58, 0.66)) * (0.5 - from) };
  if (s < 0.76) return { ...shown, phase: 0.5 };
  return { ...shown, phase: 0.5 + 0.5 * smooth(ramp(s, 0.76, 0.97)) };
}

const said = [...document.querySelectorAll('.said')].map(e => ({ e, from: +e.dataset.from, to: +e.dataset.to }));
let lastZoom = '';

const stage = document.querySelector('#orbit .stage');

function heroView(box, W, H) {                         // the height of the stage and of the canvas do not change when a phone hides its address bar
  const s = clamp(-box.top / (box.height - stage.offsetHeight)), a = story(s), small = narrow.matches, low = clamp((760 - H) / 200);
  for (const q of said) q.e.classList.toggle('on', s >= q.from && s < q.to);
  $('title').style.opacity = a.title;
  $('title').style.visibility = a.title > 0 ? 'visible' : 'hidden';
  $('clock').classList.toggle('on', s > 0.085);
  $('clock').firstElementChild.style.left = `${100 * a.phase}%`;
  const z = say('times', { n: number(a.zoom < 100 ? Math.round(a.zoom) : Math.round(a.zoom / 10) * 10) });
  if (z !== lastZoom) $('zoom').textContent = lastZoom = z;
  $('zoom').style.opacity = ramp(a.zoom, 1.3, 2);
  const deep = Math.log(a.zoom) / Math.log(0.34 * hero.orbit.r / close.d), toward = smooth(ramp(deep, 0, 0.28));
  const look = hero.orbit.c.map((c, i) => c + (close.middle[i] - c) * toward);
  const swing = s < 0.055 ? 0.16 * Math.sin(clock / 9) : 0.16 * Math.sin(clock / 9) * (1 - ramp(s, 0.055, 0.1)) + 0.5 * (s - 0.055);
  pullTitle(a, W, H);
  return {
    camera: cam.hero, scenes: [sky, hero.scene], x: 0, y: 0, w: W, h: H, to: box.bottom, width: small ? 2.6 : 3.6, scale: (small ? 0.66 : 1) * (1 + 1.25 * Math.max(0, deep)),
    prepare() {
      hero.heads.userData.time = clock + 40 * s;
      hero.set(a.phase, { gain: a.gain, base: 0.26 * (1 + 2.2 * deep), tail: Math.max(0.035 * a.zoom ** -1.5, 2e-6), onset: 0.0015 * a.zoom ** -1.6, fresh: 1.25 + deep });
      aim(cam.hero, hero.orbit, { aspect: W / H, yaw: swing + turn.hero[0], pitch: turn.hero[1], zoom: a.zoom * (small ? 1.06 - 0.28 * low : 0.95), look, x: small ? 0 : 0.36 * (1 - 0.2 * toward), y: small ? 0.34 + 0.1 * low : 0.04 });
    },
  };
}

// The letters of the title are heavy and wide near a body and light and narrow far from it. Measured in the previous frame.
const letters = [...document.querySelectorAll('#title h1 b')].map(e => ({ e, pull: 0.45, set: -1 })), spot = new THREE.Vector3();
let lettersAt = 0;
function pullTitle(a, W, H) {
  if (a.title <= 0 || performance.now() - lettersAt < 30) return;
  lettersAt = performance.now();
  const bodies = [0, 1, 2, 3].map(b => { spot.set(hero.now[3 * b], hero.now[3 * b + 1], hero.now[3 * b + 2]).project(cam.hero); return [(spot.x + 1) / 2 * W, (1 - spot.y) / 2 * H]; });
  const reach = Math.min(W, H) * 0.42, boxes = letters.map(l => l.e.offsetParent ? l.e.getBoundingClientRect() : null);
  letters.forEach((l, i) => {
    const r = boxes[i];
    if (!r) return;
    const x = (r.left + r.right) / 2, y = (r.top + r.bottom) / 2;
    const aim_ = calm.matches ? 0.6 : Math.min(1, a.gain * bodies.reduce((s, [u, v]) => s + 1 / (1 + ((u - x) ** 2 + (v - y) ** 2) / reach ** 2) ** 1.5, 0));
    l.pull += (aim_ - l.pull) * 0.16;
    if (Math.abs(l.pull - l.set) < 0.006) return;
    l.set = l.pull;
    l.e.style.fontVariationSettings = `"wdth" ${(110 + 15 * l.pull).toFixed(1)}, "wght" ${(720 + 180 * l.pull).toFixed(0)}`;
  });
}

// ------------------------------------------------------------------ models in the display case

const MODELS = ['d2_m1_T49.56357649_d0.00012', 'd2_m1_T43.32138176_d0.00023', 'c2_m1_T55.38606029_d0.01143', 'orbit_1000_51_33_4'];
const stacked = matchMedia('(max-width: 900px) and (max-aspect-ratio: 5/4)'), show = { gallery: null, index: 0, yaw: 0, phase: 0, near: false };
new IntersectionObserver(([e]) => { show.near = e.isIntersecting; }, { rootMargin: '60%' }).observe($('models'));
const modelOrbit = i => i === 0 ? hero.orbit : i === 3 ? stable.orbit : cells.find(c => c.orbit.id === MODELS[i])?.orbit;

function drawGallery(dt) {
  if (!show.near || !hero) return;
  try { show.gallery ??= new Gallery($('case')); } catch { show.near = false; message('failed'); return; }
  const o = modelOrbit(show.index), e = $('case'), W = e.clientWidth, H = e.clientHeight, phone = stacked.matches;
  if (!o) return;                                      // the catalogue is still loading
  if (show.gallery.orbit !== o) show.gallery.show(o);
  if (!paused) { show.yaw += dt * 0.16; show.phase = (show.phase + dt / 20) % 1; }
  show.gallery.render({ width: W, height: H, ratio: sharpness(), phase: show.phase, yaw: show.yaw - 1.4 * turn.models[0], pitch: clamp(-turn.models[1], -0.15, 0.9), x: phone ? 0 : 0.43, y: phone ? 0.3 : 0.0, zoom: phone ? Math.min(1, 1.5 * W / H) : Math.min(1.0, 0.56 * W / H) });
}
$('pick').onchange = e => { show.index = +e.target.value; show.phase = 0; };
$('stl').onclick = () => {
  if (!show.gallery?.model) return;
  const a = document.createElement('a');
  a.href = URL.createObjectURL(show.gallery.stl());
  a.download = `${MODELS[show.index]}_120mm.stl`;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 60000);
};

// ------------------------------------------------------------------ the same nudge, two outcomes

const COPIES = 10, LAPS = 6, LAP = 7.5, HISTORY = 0.11;  // seconds per period; trail in periods
const TRAIL_POINTS = 260, BUDGET = 6000;               // steps of one copy per frame, at most

class Swarm {
  constructor(trace, hue) {
    this.trace = trace;
    this.scene = new THREE.Scene();
    this.heads = lights(4 * COPIES, i => LIGHT[i % 4], () => 20, 0.4);
    const n = 4 * COPIES * TRAIL_POINTS * 2, g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(3 * n), 3));
    g.setAttribute('color', new THREE.BufferAttribute(new Float32Array(3 * n), 3));
    this.lines = new THREE.LineSegments(g, new THREE.LineBasicMaterial({ vertexColors: true, blending: THREE.AdditiveBlending, depthTest: false, depthWrite: false, transparent: true }));
    this.lines.frustumCulled = false;
    this.scene.add(this.lines, this.heads);
    this.hue = hue;
  }

  reset(size) {
    const { mu, x } = system(this.trace.orbit.start), r = this.trace.orbit.r;
    this.apart = [[0, size]];
    this.copies = Array.from({ length: COPIES }, () => {
      const y = [...x];
      for (let b = 0; b < 12; b += 3) {
        const u = [0, 0, 0].map(() => Math.random() + Math.random() + Math.random() - 1.5), l = Math.hypot(...u) || 1;
        for (let c = 0; c < 3; c++) y[b + c] += size * r * u[c] / l;
      }
      const motion = new Motion(mu, y);
      return { motion, past: [{ t: 0, x: Float64Array.from(y) }], now: Float64Array.from(y), lost: false };
    });
  }

  advance(t) {                                         // the distance is taken whenever the true orbit is at rest
    for (let k = this.apart.length; k / 2 <= t; k++) this.apart.push([k / 2, this.go(k / 2)]);
    this.go(t);
  }

  go(t) {
    const truth = at(this.trace.orbit, t, new Array(12)), heads = this.heads.geometry.attributes.position, r = this.trace.orbit.r;
    const pos = this.lines.geometry.attributes.position, col = this.lines.geometry.attributes.color, P = pos.array, C = col.array;
    const points = narrow.matches ? 110 : TRAIL_POINTS;
    let far = 0, k = 0;
    this.copies.forEach((c, n) => {
      const m = c.motion;
      for (let i = 0; m.t < t && !c.lost; i++) {
        const before = m.t;
        if (!m.step() || i > BUDGET) { c.lost = true; break; }
        for (let j = 1; j <= 3; j++) { const u = before + (m.t - before) * j / 3; c.past.push({ t: u, x: m.within(u, new Float64Array(12)) }); }
      }
      if (!c.lost) m.within(t, c.now);
      let drop = 0;
      while (drop < c.past.length - 2 && c.past[drop + 1].t < t - HISTORY) drop++;
      if (drop) c.past.splice(0, drop);
      const end = c.past.findIndex(p => p.t > t), list = [...(end < 0 ? c.past : c.past.slice(0, end)), { t, x: c.now }], skip = Math.max(1, Math.ceil((list.length - 1) / points));
      for (let b = 0; b < 4; b++) {
        heads.setXYZ(4 * n + b, c.now[3 * b], c.now[3 * b + 1], c.now[3 * b + 2]);
        far = Math.max(far, Math.hypot(c.now[3 * b] - truth[3 * b], c.now[3 * b + 1] - truth[3 * b + 1], c.now[3 * b + 2] - truth[3 * b + 2]) / r);
        for (let i = list.length - 1; i > 0; i -= skip) {
          const p = list[i], q = list[Math.max(0, i - skip)], f = clamp(1 - (t - p.t) / HISTORY) ** 1.5 * 0.5;
          for (let j = 0; j < 3; j++) { P[k + j] = p.x[3 * b + j]; P[k + 3 + j] = q.x[3 * b + j]; C[k + j] = C[k + 3 + j] = LIGHT[b][j] * f; }
          k += 6;
        }
      }
    });
    this.lines.geometry.setDrawRange(0, k / 3);
    heads.needsUpdate = pos.needsUpdate = col.needsUpdate = true;
    return far;
  }
}

let loose, tight, lap = 0;
function nudgeAll() {
  loose ??= new Swarm(hero, 'loose');
  tight ??= new Swarm(stable, 'tight');
  const size = +document.querySelector('[name=nudge]:checked').value;
  loose.reset(size); tight.reset(size);
  lap = 0; over = 0;
  loose.advance(0); tight.advance(0);
  drawGrowth();
}
let over = 0;
$('nudge').onchange = $('again').onclick = () => { nudgeAll(); forced = true; };
let forced = false;                                    // a click starts this experiment even while motion is paused

function fateViews(box, H, dt) {
  const running = !paused || forced;
  if (running && lap < LAPS && box.top < H * 0.5) {
    lap = Math.min(LAPS, lap + dt / LAP);
    const stops = loose.apart.length;
    loose.advance(lap); tight.advance(lap);
    if (loose.apart.length !== stops) drawGrowth();
  } else if (running && lap >= LAPS && !calm.matches && (over += dt) > 5) nudgeAll();
  return [['loose', loose, hero], ['tight', tight, stable]].map(([id, swarm, trace]) => {
    const r = $(id).getBoundingClientRect();
    return {
      camera: cam[id], scenes: [sky, trace.scene, swarm.scene], x: r.left, y: r.top, w: r.width, h: r.height, width: 2.2, scale: narrow.matches ? 0.7 : 1,
      prepare() {
        trace.heads.visible = false;
        trace.set(1, { base: 0.055, fresh: 0, ember: 0.05 });
        aim(cam[id], trace.orbit, { aspect: r.width / r.height, yaw: turn[id][0] + 0.12 * Math.sin(clock / 8), pitch: turn[id][1] + (id === 'tight' ? 0.55 : 0), zoom: 1.02 });
      },
    };
  });
}

function drawGrowth() {
  const svg = $('growth'), W = svg.clientWidth, H = svg.clientHeight;
  if (!W) return;
  const left = 62, right = narrow.matches ? 64 : 84, top = 8, bottom = 22, lo = -5, hi = 2;
  const X = t => left + (W - left - right) * t / LAPS, Y = d => top + (H - top - bottom) * (1 - (clamp(Math.log10(d), lo, hi) - lo) / (hi - lo));
  const line = s => s.apart.map(([t, d], i) => `${i ? 'L' : 'M'}${X(t).toFixed(1)} ${Y(d).toFixed(1)}`).join('');
  const dots = s => s.apart.map(([t, d]) => `<circle cx="${X(t).toFixed(1)}" cy="${Y(d).toFixed(1)}" r="3.5"/>`).join('');
  const tip = s => { const [t, d] = s.apart[s.apart.length - 1]; return [X(t) + 12, Y(d) + 5]; };
  const ticks = [[-4, number(0.0001, 4)], [-2, number(0.01, 2)], [0, '1']];
  let [ax, ay] = tip(loose), [bx, by] = tip(tight);
  if (by - ay < 17) { const m = (ay + by) / 2; ay = m - 8.5; by = m + 8.5; }
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
  svg.setAttribute('aria-label', say('chart'));
  $('charttitle').textContent = say('chart');
  svg.innerHTML = ticks.map(([e, t]) => `<path class="rule" d="M${left} ${Y(10 ** e)}H${W - right}" style="stroke-width:1"/><text x="${left - 8}" y="${Y(10 ** e) + 5}" text-anchor="end">${t}</text>`).join('')
    + Array.from({ length: LAPS + 1 }, (_, i) => `<text x="${X(i)}" y="${H - 2}" text-anchor="middle">${i}</text>`).join('') + `<text x="${X(LAPS) + 10}" y="${H - 2}">${say('after')}</text>`
    + `<g class="loose"><path d="${line(loose)}"/>${dots(loose)}</g><g class="tight"><path d="${line(tight)}"/>${dots(tight)}</g><text class="loose" x="${ax}" y="${ay}">${say('loose')}</text><text class="tight" x="${bx}" y="${by}">${say('tight')}</text>`;
}

// ------------------------------------------------------------------ the negative

function plateView(edge) {
  const r = $('negative').getBoundingClientRect(), small = narrow.matches;
  return {
    camera: cam.negative, scenes: [sky, stable.scene], x: r.left, y: r.top, w: r.width, h: r.height, from: edge, width: small ? 2.4 : 3.2, scale: small ? 0.7 : 1.1,
    prepare() {
      stable.heads.visible = true;
      const t = paused && clock === 0 ? 0 : (clock / 30) % 1;
      stable.set(1, { base: 0.5, fresh: 0, ember: 0.9 });
      stable.place(at(stable.orbit, t, stable.now));
      stable.heads.userData.time = clock;
      aim(cam.negative, stable.orbit, { aspect: r.width / r.height, yaw: turn.negative[0] + 0.25 * Math.sin(clock / 14), pitch: turn.negative[1] + 0.75, zoom: 1.0 });
    },
  };
}

function showDigits(d) {
  $('digits').innerHTML = d.start.map((a, i) => {
    const b = d.after[i].padEnd(a.length), minus = a[0] === '-', s = a.replace('-', ''), e = b.replace('-', '');
    let k = 0;
    while (k < s.length && s[k] === e[k]) k++;
    return `<p><i>${minus ? '−' : ''}</i>${s.slice(0, k).replace('.', '<span lang="en">.</span><span lang="tr">,</span>')}<ins>${e.slice(k, s.length)}</ins></p>`;
  }).join('');
  $('digits').setAttribute('aria-label', say('digits'));
}

// ------------------------------------------------------------------ catalogue: all visible orbits in one picture, cut into cells

const TURN_SECONDS = 16, BUILD = 4;                    // one period; new orbits built per frame
let cells = [], sheetFilm = null, hovered = null, sheetAt = 0;
const seen = new Set(), watcher = new IntersectionObserver(list => list.forEach(e => e.isIntersecting ? seen.add(e.target) : seen.delete(e.target)), { rootMargin: '80px' });

function makeSheet(orbits) {
  $('sheet').textContent = '';
  cells = orbits.map(orbit => {
    const e = document.createElement('button'), canvas = document.createElement('canvas'), label = document.createElement('span');
    e.type = 'button';
    e.append(canvas, label);
    const cell = { e, canvas, label, orbit, pen: canvas.getContext('2d'), trace: null, yaw: 0, aimYaw: 0, camera: camera() };
    e.onclick = () => openViewer(cells.indexOf(cell));
    e.onpointermove = ev => { if (ev.pointerType === 'mouse') { const r = e.getBoundingClientRect(); cell.aimYaw = ((ev.clientX - r.left) / r.width - 0.5) * 2.4; } };
    e.onpointerleave = () => { cell.aimYaw = 0; };
    e.cell = cell;
    watcher.observe(e);
    return cell;
  });
  try { sheetFilm = new Film(document.createElement('canvas')); } catch { message('failed'); return; }
  sortSheet(false);
}

const growth = x => {
  if (x < 1e5) return number(Math.round(x));
  const [m, e] = x.toExponential(1).split('e+');
  return `${number(+m, 1)} × 10${[...e].map(c => '⁰¹²³⁴⁵⁶⁷⁸⁹'[c]).join('')}`;
};
const small = x => number(x, x < 0.001 ? 5 : 4);

function sortSheet(move = true) {
  const key = document.querySelector('[name=sort]:checked').value, before = new Map(cells.map(c => [c, c.e.getBoundingClientRect()]));
  cells.sort((a, b) => a.orbit[key] - b.orbit[key]);
  $('sheet').append(...cells.map(c => c.e));
  cells.forEach((c, i) => {
    c.label.textContent = key === 'Ti' ? number(c.orbit.Ti, 2) : key === 'd' ? small(c.orbit.d) : growth(c.orbit.mod);
    c.e.setAttribute('aria-label', `${say('open', { i: i + 1 })}, ${c.label.textContent}`);
    if (!move || calm.matches) return;
    const a = before.get(c), b = c.e.getBoundingClientRect();
    if (Math.min(a.top, b.top) < innerHeight && Math.max(a.bottom, b.bottom) > 0)
      c.e.animate([{ transform: `translate(${a.left - b.left}px, ${a.top - b.top}px)` }, { transform: 'none' }], { duration: 650, easing: 'cubic-bezier(.2,.8,.2,1)' });
  });
  $('sortnote').textContent = say(key);
}
$('sort').onchange = () => sortSheet();

function drawSheet(now) {
  if (!seen.size || now - sheetAt < 30 || $('viewer').open) return;
  sheetAt = now;
  const list = [...seen].map(e => e.cell), ratio = Math.min(devicePixelRatio, 2), size = Math.round(list[0].e.clientWidth * ratio);
  let fresh = 0;
  for (const c of list) if (!c.trace && fresh < BUILD) { c.trace = new Trace(c.orbit, { body: 15 }); fresh++; }
  const ready = list.filter(c => c.trace), still = paused && clock === 0, t = still ? 1 : (clock % (TURN_SECONDS + 1.2)) / TURN_SECONDS;
  const columns = Math.ceil(Math.sqrt(list.length * 1.2)), rows = Math.ceil(list.length / columns), W = columns * size, H = rows * size;
  if (!sheetFilm.width || W > sheetFilm.width || H > sheetFilm.height || W * H < 0.4 * sheetFilm.width * sheetFilm.height) sheetFilm.resize(W, H, 1);
  const views = ready.map((c, i) => {
    c.yaw += (c.aimYaw - c.yaw) * 0.18;
    return {
      camera: c.camera, scenes: [c.trace.scene], x: (i % columns) * size, y: Math.floor(i / columns) * size, w: size, h: size, width: 1.5 * ratio, scale: ratio,
      prepare() {
        c.trace.set(Math.min(t, 1), { base: 0.34, fresh: 1.1, tail: 0.04, ember: 0.4, gain: still ? 1 : smooth(ramp(t, 0, 0.03)) * (1 - smooth(ramp(t, 1.01, 1.07))) });
        aim(c.camera, c.orbit, { aspect: 1, yaw: c.yaw, zoom: 0.9, y: 0.1 });
      },
    };
  });
  sheetFilm.expose(views, { bloom: 0.018, grain: 0 });
  ready.forEach((c, i) => {
    if (c.canvas.width !== size) c.canvas.width = c.canvas.height = size;
    c.pen.drawImage(sheetFilm.renderer.domElement, views[i].x, views[i].y, size, size, 0, 0, size, size);
  });
}

// ------------------------------------------------------------------ viewer: one catalogue orbit

const viewer = $('viewer');
const view = { index: 0, trace: null, phase: 0, playing: true, hold: 0, camera: camera() };

function openViewer(i) {
  view.index = (i + cells.length) % cells.length;
  const o = cells[view.index].orbit;
  view.trace = new Trace(o, { body: 74, sun: 27 });
  view.phase = 0;
  view.playing = !calm.matches;
  if (calm.matches) view.phase = 1;
  turn.viewer = [0, 0];
  $('v-canvas').append(sheetFilm.renderer.domElement);
  if (!viewer.open) { place = scrollY; history.scrollRestoration = 'manual'; history.pushState({ orbit: true }, ''); viewer.showModal(); $('v-name').focus({ preventScroll: true }); }
  describe();
}
function describe() {
  if (!cells.length) return;
  const o = cells[view.index].orbit, equal = o.m.every(m => m === 1);
  const group = g => `${g[0]}<sub>${g.slice(1)}</sub>`;
  $('v-name').textContent = say('orbit', { i: view.index + 1 });
  $('v-facts').innerHTML = [[say('masses'), equal ? say('equal') : o.m.map(m => number(m, m === 1 ? 0 : 1)).join(' : ')], [say('period'), number(o.Ti, 3)], [say('pass'), small(o.d)], [say('grow'), say('fold', { n: growth(o.mod) })], [say('sym'), o.g === 'C1' ? say('none') : group(o.g)]]
    .map(([a, b]) => `<div><dt>${a}</dt><dd>${b}</dd></div>`).join('');
  $('v-play').textContent = say(view.playing ? 'pause' : 'play');
  $('v-time').setAttribute('aria-label', say('time'));
}
function drawViewer(dt) {
  const box = $('v-canvas'), W = box.clientWidth, H = box.clientHeight;
  if (view.playing) { view.phase += dt / 22; if (view.phase > 1.04) view.phase = 0; $('v-time').value = Math.min(1, view.phase); }
  sheetFilm.resize(W, H, Math.min(devicePixelRatio, 2 * quality));
  const phone = narrow.matches, top = phone ? Math.max(0, $('v-facts').getBoundingClientRect().bottom - 12) : 0, high = phone ? $('v-time').getBoundingClientRect().top - top : H;  // on a phone between the facts and the controls
  sheetFilm.expose([{
    camera: view.camera, scenes: [sky, view.trace.scene], x: 0, y: top, w: W, h: high, width: phone ? 2.6 : 3.6, scale: phone ? 0.75 : 1,
    prepare() {
      view.trace.heads.userData.time = clock;
      view.trace.set(Math.min(1, view.phase), {});
      aim(view.camera, view.trace.orbit, { aspect: W / high, yaw: turn.viewer[0] + (view.playing ? 0.1 * Math.sin(clock / 7) : 0), pitch: turn.viewer[1], zoom: 0.95, x: phone ? 0 : H < 500 ? 0.34 : 0.1, y: phone ? 0 : 0.04 });
    },
  }]);
}
$('v-prev').onclick = () => openViewer(view.index - 1);
$('v-next').onclick = () => openViewer(view.index + 1);
$('v-close').onclick = () => viewer.close();
$('v-play').onclick = () => { view.playing = !view.playing; if (view.playing && view.phase >= 1) view.phase = 0; describe(); };
$('v-time').oninput = e => { view.playing = false; view.phase = +e.target.value; describe(); };
viewer.addEventListener('keydown', e => {
  if (e.target.id === 'v-time') return;
  if (e.key === 'ArrowLeft') openViewer(view.index - 1);
  if (e.key === 'ArrowRight') openViewer(view.index + 1);
});
if (history.state?.orbit) history.replaceState(null, '');  // after a reload
let place = 0;
addEventListener('popstate', () => {
  if (viewer.open) viewer.close();
  if (history.scrollRestoration === 'manual') {  // an address with a section name would pull the page there
    scrollTo(0, place);
    requestAnimationFrame(() => requestAnimationFrame(() => { scrollTo(0, place); history.scrollRestoration = 'auto'; }));
  }
});  // the back button closes the orbit, not the page
viewer.addEventListener('close', () => { if (history.state?.orbit) history.back(); sheetFilm.renderer.domElement.remove(); cells[view.index]?.e.focus({ preventScroll: true }); });

// ------------------------------------------------------------------ dragging, language, pause

document.querySelectorAll('[data-drag]').forEach(e => {
  const angle = () => turn[e.dataset.drag];
  let last = null;
  e.addEventListener('pointerdown', p => { if (p.button === 0 && !p.target.closest('a, button, input')) { last = [p.clientX, p.clientY]; e.setPointerCapture(p.pointerId); e.classList.add('held'); } });
  e.addEventListener('pointermove', p => {
    if (!last) return;
    angle()[0] -= (p.clientX - last[0]) * 0.006;
    if (p.pointerType !== 'touch' || e.dataset.drag === 'viewer') angle()[1] = clamp(angle()[1] - (p.clientY - last[1]) * 0.006, -1.4, 1.4);
    last = [p.clientX, p.clientY];
  });
  for (const end of ['pointerup', 'pointercancel']) e.addEventListener(end, () => { last = null; e.classList.remove('held'); });
});

function localise() {
  document.title = lang() === 'tr' ? 'Dört cisim düşüyor ve yeniden duruyor' : 'Four bodies fall, and come to rest again';
  document.querySelectorAll('.n').forEach(e => { e.dataset.n ??= e.textContent; e.textContent = number(+e.dataset.n); });
  $('digits').setAttribute('aria-label', say('digits'));
  if (cells.length) { sortSheet(false); describe(); }
  if (loose) drawGrowth();
  showMenu(menu.open);
}
$('language').onclick = () => {
  root.lang = lang() === 'tr' ? 'en' : 'tr';
  try { localStorage.setItem('lang', root.lang); } catch { /* private mode */ }
  localise();
};
const menu = { open: false };
function showMenu(open) {
  menu.open = open;
  $('menu').textContent = say(open ? 'shut' : 'menu');
  $('menu').setAttribute('aria-expanded', open);
  $('bar').classList.toggle('open', open);
}
$('menu').onclick = () => showMenu(!menu.open);
$('sections').onclick = e => { if (e.target.closest('a')) showMenu(false); };
addEventListener('keydown', e => { if (e.key === 'Escape' && menu.open) { showMenu(false); $('menu').focus(); } });
matchMedia('(max-width: 800px)').onchange = () => showMenu(false);

function showPause() {
  $('pause').setAttribute('aria-pressed', paused);
  $('pause').innerHTML = paused ? '<span lang="en">Resume motion</span><span lang="tr">Hareketi sürdür</span>' : '<span lang="en">Pause motion</span><span lang="tr">Hareketi durdur</span>';
}
$('pause').onclick = () => { paused = !paused; forced = false; showPause(); };
showPause();
localise();
addEventListener('resize', () => { if (loose) drawGrowth(); });

// ------------------------------------------------------------------ frames

let quality = 1, slow = 0, counted = 0;                // fewer pixels where most frames take longer than 36 ms
function sharpness() { return Math.max(0.8, Math.min(devicePixelRatio, narrow.matches || stacked.matches ? 2 : 1.75) * quality); }
function pace(ms) {
  if (ms > 400) return;                                // the page was in the background
  slow += ms > 36; counted++;
  if (counted < 50) return;
  if (slow > 30 && quality > 0.45) quality *= 0.8;
  slow = counted = 0;
}

let last = 0;
function frame(now) {
  pace(now - last);
  const dt = Math.min(0.05, (now - last) / 1000);
  last = now;
  if (!paused) clock += dt;
  if (viewer.open) drawViewer(dt);
  else {
    const W = $('sky').clientWidth, H = $('sky').clientHeight, view = innerHeight;
    const [orbit, catalogue, fate, models, plate] = ['orbit', 'catalogue', 'stability', 'models', 'evidence'].map(id => $(id).getBoundingClientRect());
    $('bar').className = menu.open ? 'open' : plate.top < 30 ? (plate.top < -0.1 * view ? 'ink solid' : 'ink') : catalogue.top < 30 && catalogue.bottom > 60 ? 'sheet' : models.top < -0.5 * view && models.bottom > 30 ? 'case' : '';
    const hidden = menu.open || [catalogue, models].some(r => r.top <= 0 && r.bottom >= view) || (narrow.matches && $('first').getBoundingClientRect().bottom <= 0);
    if (!hidden) {
      film.resize(W, H, sharpness());
      const views = [], edge = plate.top;
      if (orbit.bottom > 0) { hero.heads.visible = true; views.push(heroView(orbit, W, H)); }
      if (fate.bottom > 0 && fate.top < view) views.push(...fateViews(fate, view, dt).map(v => ({ ...v, to: edge })));
      if (edge < view) views.push(plateView(edge));
      film.expose(views, { edge });
    }
    drawSheet(now);
    drawGallery(dt);
  }
  requestAnimationFrame(frame);
}
