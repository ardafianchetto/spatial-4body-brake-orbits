// Scene, trails and playback follow verifier/viewer_template.html of the orbit repository.
import * as THREE from 'three';
import { OrbitControls } from './vendor/three/controls/OrbitControls.js';
import { Line2 } from './vendor/three/lines/Line2.js';
import { LineGeometry } from './vendor/three/lines/LineGeometry.js';
import { LineMaterial } from './vendor/three/lines/LineMaterial.js';

document.documentElement.dataset.started = 'yes';  // index.html checks this
const $ = id => document.getElementById(id);
const BODIES = [0, 1, 2, 3];
const PAIRS = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];
const LOOP_SECONDS = 16;   // one period at 1x
const HOLD_SECONDS = 0.8;  // pause at both rest points
const TRAIL = 0.16;        // trail length, fraction of the period
const SUB = 4;             // straight pieces drawn per stored interval
const REST_SPEED = 0.35;   // units of V: below it the tetrahedron fades in
const GAP_DEPTH = 0.06;    // depth between two paths, in orbit radii, from which the rear one shows a gap
const BODY = 8, MARKER = 16;                     // radius and size on the screen, pixels
const PATH_WIDTH = 2.2, TRAIL_WIDTH = 4.4, GAP_WIDTH = 8.5;
const still = matchMedia('(prefers-reduced-motion: reduce)');

// ---------------------------------------------------------------- panel

const group = g => `${g[0]}<sub>${g.slice(1)}</sub>`;
const scientific = x => {
  const [a, e] = x.toExponential(2).split('e');
  return `${a} × 10<sup>${e.replace('+', '').replace('-', '−')}</sup>`;
};
const multiplier = x => x === 1 ? '1' : x < 1e5 ? x.toPrecision(4) : scientific(x);
const T_INV = '<var>T</var><sub>inv</sub>';

const key = o => o.equal_masses ? `<var>T</var>* ${o.T_star.toFixed(2)}` : `${T_INV} ${o.T_inv.toFixed(3)}`;

function showList(orbits) {
  const groups = new Map();
  orbits.forEach((o, i) => {
    const title = o.equal_masses ? 'Four equal masses' : `Masses ${o.masses.join(', ')}`;
    groups.set(title, [...(groups.get(title) ?? []), `<label><input type="radio" name="orbit" value="${i}"><span>${key(o)}</span> `
      + `<span>${group(o.spatial_group)}</span> <span>${o.elliptic_pairs} of 5<b> elliptic</b></span> <span>${multiplier(o.max_mod)}</span></label>`]);
  });
  $('orbits').innerHTML = [...groups].map(([title, rows]) => `<p>${title}</p>${rows.join('')}`).join('');
}

function showFacts(o) {
  const symmetry = o.space_time_group
    ? `${group(o.spatial_group)}; ${group(o.space_time_group)} with <var>T</var>/2 shift`
    : o.spatial_group === 'C1' ? `none (${group('C1')})` : group(o.spatial_group);
  const rows = [
    ['Masses', o.masses.map((m, b) => `<span class="mass"><i style="background:var(--body${b + 1})"></i><var>m</var><sub>${b + 1}</sub> = ${m}</span>`).join(' ')],
    ['Period <var>T</var>', o.T.toPrecision(6)],
    [T_INV, o.T_inv.toPrecision(6)],
    ...(o.equal_masses ? [['<var>T</var>*', o.T_star.toPrecision(6)]] : []),
    ['Closest <var>d</var><sub>min</sub>/<var>R</var>', scientific(o.d_min_norm)],
    ['Symmetry', symmetry],
    ['Elliptic pairs', `${o.elliptic_pairs} of 5`],
    ['max |λ|', multiplier(o.max_mod)],
  ];
  $('data').innerHTML = rows.map(([a, b]) => `<dt>${a}</dt><dd>${b}</dd>`).join('');
  $('brief').innerHTML = `linearly ${o.elliptic_pairs === 5 ? 'stable' : 'unstable'}, max |λ| ${multiplier(o.max_mod)}`;
  $('file-name').textContent = o.name;
  $('file-place').textContent = o.doi ? `Zenodo archive ${o.doi}` : 'GitHub repository';
}

// Height in the chart, 0 (top) ... 100: logarithmic from 1 R down to 1e-4 R.
const height = d => Math.min(100, Math.max(0, -25 * Math.log10(d)));

function showChart(o, D) {
  let path = '';
  for (let j = 0; j < D.time.length; j++) path += `${j ? 'L' : 'M'}${(1000 * D.time[j]).toFixed(2)} ${height(D.near[j]).toFixed(2)}`;
  $('curve').setAttribute('d', path);
  $('lowest').innerHTML = scientific(o.d_min_norm);
  $('lowest').style.left = `max(2.3rem, ${100 * D.closest}%)`;  // clear of the scale
  $('lowest').style.top = `${height(o.d_min_norm)}%`;
  $('lowest').classList.toggle('below', height(o.d_min_norm) < 75);
}

function message(html) {
  $('message').innerHTML = html;
  $('message').hidden = !html;
}

const about = $('about');
$('open-about').onclick = () => { about.showModal(); about.scrollTop = 0; };
about.onclick = e => { if (e.target === about) about.close(); };
$('copy').onclick = async () => {
  const text = $('bibtex').textContent;
  try {
    await navigator.clipboard.writeText(text);
    $('copy').textContent = 'Copied';
  } catch {
    getSelection().selectAllChildren($('bibtex'));
    $('copy').textContent = 'Selected, press Ctrl+C';
  }
  setTimeout(() => { $('copy').textContent = 'Copy BibTeX'; }, 2500);
};

$('theme').onclick = () => {
  const light = document.documentElement.classList.toggle('light'), next = light ? 'Black background' : 'White background';
  $('theme').title = next;
  $('theme').setAttribute('aria-label', next);
  document.querySelector('meta[name=theme-color]').content = getComputedStyle(document.documentElement).getPropertyValue('--sheet').trim();
  stage?.recolor();
  dirty = true;
};

const phone = matchMedia('(max-width: 760px) and (min-height: 561px), (max-width: 760px) and (orientation: portrait)');
const placeFacts = () => { $('facts').open = !phone.matches; };
phone.addEventListener('change', placeFacts);
placeFacts();

// ---------------------------------------------------------------- trajectory

// The file holds [0, T/2]. All bodies rest at T/2, so r(T - t) = r(t).
function hermite(D, k, s, out) {
  const h = D.t[k + 1] - D.t[k], s2 = s * s, s3 = s2 * s;
  const a = 2 * s3 - 3 * s2 + 1, b = (s3 - 2 * s2 + s) * h, c = 3 * s2 - 2 * s3, d = (s3 - s2) * h;
  for (let i = 0, p = 12 * k; i < 12; i++, p++) out[i] = a * D.p[p] + b * D.v[p] + c * D.p[p + 12] + d * D.v[p + 12];
}

function lowerIndex(t, x) {  // last k with t[k] <= x, at most length - 2
  let lo = 0, hi = t.length - 1;
  while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (t[mid] <= x) lo = mid; else hi = mid; }
  return lo;
}

function sample(D, phase, out, speeds = []) {  // returns the largest speed in units of R / T
  const t = phase > 0.5 ? 1 - phase : phase, k = lowerIndex(D.t, t), s = (t - D.t[k]) / (D.t[k + 1] - D.t[k]);
  hermite(D, k, s, out);
  let speed = 0;
  for (let b = 0, p = 12 * k; b < 12; b += 3) {
    const v = i => (1 - s) * D.v[p + b + i] + s * D.v[p + b + i + 12];
    speed = Math.max(speed, speeds[b / 3] = Math.hypot(v(0), v(1), v(2)));
  }
  return speed;
}

function prepare(D) {
  const half = D.t.length - 1, n = half * SUB, point = new Array(12);
  D.time = new Float64Array(2 * n + 1);                                     // whole period
  D.path = BODIES.map(() => new Float32Array(3 * (2 * n + 1)));
  for (let j = 0; j <= n; j++) {
    const k = Math.min(half - 1, Math.floor(j / SUB)), s = j / SUB - k;
    hermite(D, k, s, point);
    D.time[j] = D.t[k] + s * (D.t[k + 1] - D.t[k]);
    D.time[2 * n - j] = 1 - D.time[j];
    for (let b = 0; b < 4; b++) for (let c = 0; c < 3; c++) D.path[b][3 * j + c] = D.path[b][3 * (2 * n - j) + c] = point[3 * b + c];
  }
  D.half = n;
  D.longest = 0;                                                            // most path points in a trail
  for (let i = 0, j = 0; j <= 2 * n; j++) {
    while (D.time[j] - D.time[i] > TRAIL) i++;
    D.longest = Math.max(D.longest, j - i + 1);
  }
  D.near = new Float64Array(2 * n + 1);                                     // distance of the closest pair
  let low = 0;
  for (let j = 0; j <= n; j++) {
    const at = (b, c) => D.path[b][3 * j + c];
    D.near[j] = D.near[2 * n - j] = Math.min(...PAIRS.map(([a, b]) => Math.hypot(at(a, 0) - at(b, 0), at(a, 1) - at(b, 1), at(a, 2) - at(b, 2))));
    if (D.near[j] < D.near[low]) low = j;
  }
  D.closest = D.time[low];
  const box = new THREE.Box3();
  D.points = [];                                                            // the half paths, one point every 0.01 R
  D.path.forEach((path, body) => {
    const p = new THREE.Vector3(), previous = new THREE.Vector3(Infinity, 0, 0);
    let along = 0;
    for (let i = 0; i <= n; i++) {
      p.fromArray(path, 3 * i);
      if (i < n && p.distanceTo(previous) < 0.01) continue;
      if (i) along += p.distanceTo(previous);
      previous.copy(p);
      box.expandByPoint(p);
      D.points.push({ at: p.clone(), body, along });
    }
    D.points.forEach(q => { if (q.body === body) q.left = along - q.along; });
  });
  D.center = box.getCenter(new THREE.Vector3());
  D.radius = Math.max(...D.points.map(q => q.at.distanceTo(D.center)));
  D.view = bestView(D);
  return D;
}

// Oblique view in which the eight rest positions stay clear of each other and of the paths, and in which few paths
// run along each other on the screen without being close in space. The rule is that of Figure 2 of the paper.
function bestView(D) {
  const ends = D.points.filter(q => q.along === 0 || q.left === 0);
  const pieces = [];                                                        // one point and direction every 0.03 R
  for (let i = 1; i < D.points.length - 1; i += 3) {
    const [a, b] = [D.points[i - 1], D.points[i + 1]];
    if (a.body === b.body) pieces.push({ q: D.points[i], d: b.at.clone().sub(a.at) });
  }
  let best = -Infinity, view = null;
  for (let elevation = 18; elevation < 42; elevation += 3) for (let azimuth = 274; azimuth < 358; azimuth += 4) {
    const e = THREE.MathUtils.degToRad(elevation), a = THREE.MathUtils.degToRad(azimuth);
    const right = new THREE.Vector3(-Math.sin(a), Math.cos(a), 0);
    const up = new THREE.Vector3(-Math.sin(e) * Math.cos(a), -Math.sin(e) * Math.sin(a), Math.cos(e));
    const toward = new THREE.Vector3(Math.cos(e) * Math.cos(a), Math.cos(e) * Math.sin(a), Math.sin(e));
    for (const q of D.points) { q.x = q.at.dot(right); q.y = q.at.dot(up); q.z = q.at.dot(toward); }
    for (const p of pieces) {
      const x = p.d.dot(right), y = p.d.dot(up), length = Math.hypot(x, y) || 1;
      p.x = x / length;
      p.y = y / length;
    }
    let along = 0;
    for (let i = 0; i < pieces.length; i++) for (let j = 0; j < i; j++) {
      const p = pieces[i], r = pieces[j];
      if (Math.abs(p.q.x - r.q.x) < 0.022 && Math.hypot(p.q.x - r.q.x, p.q.y - r.q.y) < 0.022 && Math.abs(p.q.z - r.q.z) > 0.03
        && Math.abs(p.x * r.y - p.y * r.x) < 0.35) along++;
    }
    let clear = Infinity;
    for (const p of ends) for (const q of D.points) {
      if (p === q) continue;
      const end = q.along === 0 || q.left === 0;
      if (!end && p.body === q.body && (p.along === 0 ? q.along : q.left) < 0.16) continue;  // own path next to the marker
      clear = Math.min(clear, Math.hypot(p.x - q.x, p.y - q.y) / (end ? 2 : 1));
    }
    const score = clear - 0.002 * along;
    if (score > best) { best = score; view = toward; }
  }
  return view;
}

// ---------------------------------------------------------------- scene

function markerTexture(hex, filled, ground) {
  const canvas = document.createElement('canvas');
  canvas.width = canvas.height = 64;
  const g = canvas.getContext('2d');
  g.beginPath();
  if (filled) g.rect(8, 8, 48, 48); else g.arc(32, 32, 24, 0, 2 * Math.PI);
  g.lineWidth = filled ? 8 : 9;
  g.strokeStyle = filled ? ground : hex;
  g.fillStyle = filled ? hex : ground;
  if (filled) { g.stroke(); g.fill(); } else { g.fill(); g.stroke(); }
  const texture = new THREE.CanvasTexture(canvas);
  texture.colorSpace = THREE.SRGBColorSpace;
  return texture;
}

function glowTexture() {
  const canvas = document.createElement('canvas');
  canvas.width = canvas.height = 128;
  const g = canvas.getContext('2d'), light = g.createRadialGradient(64, 64, 0, 64, 64, 64);
  for (let r = 0; r <= 1; r += 0.05) light.addColorStop(r, `rgb(255 255 255 / ${(1 - r) ** 2.5})`);
  g.fillStyle = light;
  g.fillRect(0, 0, 128, 128);
  return new THREE.CanvasTexture(canvas);
}

// Faint stars at random places, always the same ones: { directions, points } for the dim and for the few brighter ones.
function makeStars() {
  let seed = 4;
  const random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
  return [[2300, 1.2, 0.12, 0.3], [300, 1.9, 0.3, 0.6]].map(([count, size, dim, bright]) => {
    const directions = Array.from({ length: count }, () => {
      const z = 2 * random() - 1, a = 2 * Math.PI * random(), r = Math.sqrt(1 - z * z);
      return new THREE.Vector3(r * Math.cos(a), r * Math.sin(a), z);
    });
    const color = new Float32Array(3 * count);
    for (let i = 0; i < count; i++) color.fill(dim + (bright - dim) * random() ** 2, 3 * i, 3 * i + 3);
    const geometry = new THREE.BufferGeometry();
    geometry.setAttribute('position', new THREE.BufferAttribute(new Float32Array(3 * count), 3));
    geometry.setAttribute('color', new THREE.BufferAttribute(color, 3));
    // Not transparent, so that they are drawn before the paths and the gaps cover them.
    const points = new THREE.Points(geometry, new THREE.PointsMaterial({ size, sizeAttenuation: false, vertexColors: true, depthTest: false, depthWrite: false, fog: false }));
    points.frustumCulled = false;
    points.renderOrder = -1;
    return { directions, points };
  });
}

function createStage(canvas) {
  const renderer = new THREE.WebGLRenderer({ canvas, antialias: true });  // throws without WebGL
  renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
  const scene = new THREE.Scene();
  const ground = new THREE.Color();
  scene.background = ground;
  scene.fog = new THREE.Fog(0, 1, 2);                          // paths fade a little with depth
  // Parallel projection, as in the paper's figure. The frustum is the window in pixels, so zoom = pixels per R.
  const camera = new THREE.OrthographicCamera(-1, 1, 1, -1, 0.01, 100);
  camera.up.set(0, 0, 1);
  const lamp = new THREE.DirectionalLight('#fff', 1.7);
  lamp.position.set(-0.5, 0.8, 1);
  camera.add(lamp, lamp.target);
  scene.add(camera, new THREE.AmbientLight('#fff', 2.1));
  const controls = new OrbitControls(camera, canvas);
  const ball = new THREE.SphereGeometry(1, 32, 20);

  const glow = glowTexture(), stars = makeStars(), speeds = [0, 0, 0, 0];
  stars.forEach(s => scene.add(s.points));

  const materials = [];
  let colors = [], ink = '', markers = [], dark = true;
  let orbit = null, D = null, content = null, bodies = [], edges = null, home = true;
  const now = new Array(12), tail = new Array(12), away = new THREE.Vector3(), q = new THREE.Vector3();

  function fatLine(points, colors, options, order) {
    const geometry = new LineGeometry();
    geometry.setPositions(points);
    if (colors) geometry.setColors(colors);
    const material = new LineMaterial({ vertexColors: !!colors, fog: true, ...options });
    materials.push(material);
    const line = new Line2(geometry, material);
    line.frustumCulled = false;
    line.renderOrder = order;
    content.add(line);
    return line;
  }

  function readColors() {  // from style.css
    const css = getComputedStyle(document.documentElement), get = name => css.getPropertyValue(name).trim();
    ground.set(get('--ground'));
    scene.fog.color.copy(ground);
    dark = ground.r < 0.5;
    stars.forEach(s => { s.points.visible = dark; });
    ink = get('--ink');
    colors = BODIES.map(b => get(`--body${b + 1}`));
    markers.flat().forEach(t => t.dispose());
    markers = colors.map(hex => [false, true].map(filled => markerTexture(hex, filled, get('--ground'))));
  }

  function recolor() {
    readColors();
    if (D) build();
  }

  function show(info, data) {
    orbit = info;
    D = data;
    build();
    camera.near = D.radius;
    camera.far = D.radius * 40;
    scene.fog.near = D.radius * 9.4;
    scene.fog.far = D.radius * 15;
    home = true;
    layout();
  }

  function build() {
    if (content) {
      scene.remove(content);
      content.traverse(o => { if (o.geometry && o.geometry !== ball && !o.isSprite) o.geometry.dispose(); o.material?.dispose(); });
    }
    materials.length = 0;
    content = new THREE.Group();
    scene.add(content);
    const heaviest = Math.max(...orbit.masses);
    const disc = m => { const r = Math.cbrt(m / heaviest); return BODY * Math.max(r, 0.5 + r / 4); };  // light bodies stay visible
    bodies = colors.map((hex, b) => {
      const color = new THREE.Color(hex), pale = color.clone().lerp(ground, dark ? 0.6 : 0.32), half = D.path[b].subarray(0, 3 * (D.half + 1));
      const mesh = material => {
        const m = new THREE.Mesh(ball, material);
        content.add(m);
        return m;
      };
      const light = new THREE.Sprite(new THREE.SpriteMaterial({ map: glow, color, blending: THREE.AdditiveBlending, depthTest: false, depthWrite: false, fog: false }));
      light.visible = dark;
      content.add(light);
      return {
        color, pale, size: disc(orbit.masses[b]),
        gap: fatLine(half, null, { color: ground, linewidth: GAP_WIDTH }, 0),
        path: fatLine(half, null, { color: pale, linewidth: PATH_WIDTH }, 1),
        trail: fatLine(new Float32Array(3 * (D.longest + 3)), new Float32Array(3 * (D.longest + 3)), { linewidth: TRAIL_WIDTH }, 2),
        rest: [0, D.half].map((j, k) => {
          const sprite = new THREE.Sprite(new THREE.SpriteMaterial({ map: markers[b][k], depthWrite: false, fog: false }));
          sprite.renderOrder = 3;
          sprite.userData.at = new THREE.Vector3().fromArray(D.path[b], 3 * j);
          content.add(sprite);
          return sprite;
        }),
        rim: mesh(new THREE.MeshBasicMaterial({ color: ground, transparent: true, depthTest: false, depthWrite: false, fog: false })),
        glow: light,
        star: mesh(new THREE.MeshLambertMaterial({ color, transparent: true, depthTest: false, depthWrite: false, fog: false })),
      };
    });
    edges = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: ink, transparent: true, depthWrite: false, fog: false }));
    edges.geometry.setAttribute('position', new THREE.BufferAttribute(new Float32Array(36), 3));
    edges.frustumCulled = false;
    edges.renderOrder = 4;
    content.add(edges);
    materials.forEach(m => m.resolution.set(innerWidth, innerHeight));
  }

  function drawTrails(phase) {
    const from = phase - TRAIL, last = D.time.length - 1, list = [];  // indices of path points inside the trail, oldest first
    const collect = (a, b, shift) => {
      for (let i = lowerIndex(D.time, a); i <= last && D.time[i] < b; i++) if (D.time[i] > a) list.push([i, D.time[i] - shift]);
    };
    if (from < 0) collect(1 + from, 1, 1);
    collect(Math.max(0, from), phase, 0);
    sample(D, from < 0 ? 1 + from : from, tail);
    const n = list.length + 1;  // pieces
    bodies.forEach(({ trail, color, pale }, b) => {
      const P = trail.geometry.attributes.instanceStart.data, C = trail.geometry.attributes.instanceColorStart.data;
      const put = (i, x, y, z, t) => {
        const f = Math.min(1, 1.6 * Math.max(0, (t - from) / TRAIL)), g = 1 - f;
        for (const o of [6 * i, 6 * i - 3]) {   // start of piece i and end of piece i - 1
          if (o < 0) continue;
          P.array[o] = x; P.array[o + 1] = y; P.array[o + 2] = z;
          C.array[o] = color.r * f + pale.r * g; C.array[o + 1] = color.g * f + pale.g * g; C.array[o + 2] = color.b * f + pale.b * g;
        }
      };
      put(0, tail[3 * b], tail[3 * b + 1], tail[3 * b + 2], from);
      list.forEach(([i, t], k) => put(k + 1, D.path[b][3 * i], D.path[b][3 * i + 1], D.path[b][3 * i + 2], t));
      put(n, now[3 * b], now[3 * b + 1], now[3 * b + 2], phase);
      trail.geometry.instanceCount = n;
      P.needsUpdate = C.needsUpdate = true;
    });
  }

  // Everything that keeps its size on the screen or depends on the direction of view.
  function place() {
    const pixel = 1 / camera.zoom;
    camera.updateMatrixWorld();
    camera.getWorldDirection(away);
    const free = $('view').getBoundingClientRect();
    const page = v => { v.project(camera); return [(v.x + 1) / 2 * innerWidth - free.left, (1 - v.y) / 2 * innerHeight - free.top]; };
    const [cx, cy] = page(q.copy(D.center));
    const spots = [];  // of the body numbers
    bodies.forEach((body, b) => {
      // A parallel projection does not show shifts along the view: the copy in the ground colour lies a little behind its path
      // and hides only what is farther away. The trail lies a little in front.
      body.gap.position.copy(away).multiplyScalar(GAP_DEPTH * D.radius);
      body.trail.position.copy(away).multiplyScalar(-0.006 * D.radius);
      body.rest.forEach(sprite => {
        sprite.position.copy(sprite.userData.at).addScaledVector(away, -0.03 * D.radius);
        sprite.scale.setScalar(MARKER * pixel);
      });
      body.star.position.fromArray(now, 3 * b);
      body.star.scale.setScalar(body.size * pixel);
      body.rim.position.copy(body.star.position);
      body.rim.scale.setScalar((body.size + 2.5) * pixel);
      const fast = speeds[b] / (1 + speeds[b]);  // 0 at rest, near 1 in a close pass
      body.glow.position.copy(body.star.position);
      body.glow.scale.setScalar((44 + 60 * fast) * pixel);
      body.glow.material.opacity = 0.12 + 0.6 * fast;
      const [x, y] = page(q.fromArray(now, 3 * b)), length = Math.hypot(x - cx, y - cy) || 1;
      spots[b] = [x + 21 * (x - cx) / length, y + 21 * (y - cy) / length];
    });
    for (const [a, b] of PAIRS) {  // side by side in a close pass
      const gap = 14 - Math.hypot(spots[a][0] - spots[b][0], spots[a][1] - spots[b][1]);
      if (gap > 0) { spots[a][0] -= gap / 2; spots[b][0] += gap / 2; }
    }
    spots.forEach(([x, y], b) => { $('labels').children[b].style.transform = `translate(${x}px, ${y}px) translate(-50%, -50%)`; });
    // The discs are drawn over all paths, the nearest one last.
    [...bodies].sort((a, b) => b.star.position.dot(away) - a.star.position.dot(away)).forEach((body, k) => {
      body.rim.renderOrder = 5 + 3 * k;
      body.glow.renderOrder = 6 + 3 * k;
      body.star.renderOrder = 7 + 3 * k;
    });
    if (dark) placeStars(pixel);
    const e = camera.matrixWorld.elements, lines = $('axes').querySelectorAll('line'), names = $('axes').querySelectorAll('text');
    for (let k = 0; k < 3; k++) {
      const x = 27 * e[k], y = -27 * e[4 + k], length = Math.max(Math.hypot(x, y), 0.01);
      lines[k].setAttribute('x2', x);
      lines[k].setAttribute('y2', y);
      lines[k].style.visibility = length < 5 ? 'hidden' : '';
      names[k].setAttribute('x', x + 9 * x / length);
      names[k].setAttribute('y', y + 9 * y / length);
    }
    const longest = Math.min(150, free.width * 0.3) * pixel, unit = 10 ** Math.floor(Math.log10(longest));
    const bar = [5, 2.5, 1].find(f => f * unit <= longest) * unit;
    $('scale').style.width = `${bar * camera.zoom}px`;
    $('scale').innerHTML = `${+bar.toPrecision(2)} <var>R</var>`;
  }

  // The stars turn with the view but neither grow nor move with the zoom. Those behind the viewer go out of sight.
  function placeStars(pixel) {
    const size = 0.75 * Math.hypot(innerWidth, innerHeight) * pixel;
    for (const { directions, points } of stars) {
      const P = points.geometry.attributes.position;
      directions.forEach((s, i) => {
        const depth = s.dot(away);
        q.copy(s).addScaledVector(away, -depth).multiplyScalar(size).add(controls.target).addScaledVector(away, (depth > 0 ? 20 : -100) * D.radius);
        P.setXYZ(i, q.x, q.y, q.z);
      });
      P.needsUpdate = true;
    }
  }

  function draw(phase) {  // returns { calm: 0 ... 1, nearest pair in units of R }
    const speed = sample(D, phase, now, speeds) / orbit.T_inv;
    speeds.forEach((v, b) => { speeds[b] = v / orbit.T_inv; });
    drawTrails(phase);
    let nearest = Infinity;
    const E = edges.geometry.attributes.position;
    PAIRS.forEach(([a, b], k) => {
      E.setXYZ(2 * k, now[3 * a], now[3 * a + 1], now[3 * a + 2]);
      E.setXYZ(2 * k + 1, now[3 * b], now[3 * b + 1], now[3 * b + 2]);
      nearest = Math.min(nearest, Math.hypot(now[3 * a] - now[3 * b], now[3 * a + 1] - now[3 * b + 1], now[3 * a + 2] - now[3 * b + 2]));
    });
    E.needsUpdate = true;
    const calm = Math.max(0, 1 - speed / REST_SPEED);
    edges.material.opacity = 0.5 * calm;
    edges.visible = calm > 0;
    place();
    renderer.render(scene, camera);
    return { calm, nearest };
  }

  // The orbit is centred in #view, the part of the window that no text covers.
  function layout() {
    const w = innerWidth, h = innerHeight, free = $('view').getBoundingClientRect();
    renderer.setSize(w, h, false);
    camera.left = -w / 2; camera.right = w / 2; camera.top = h / 2; camera.bottom = -h / 2;
    camera.setViewOffset(w, h, w / 2 - (free.left + free.right) / 2, h / 2 - (free.top + free.bottom) / 2, w, h);
    materials.forEach(m => m.resolution.set(w, h));
    if (home && D) resetCamera();
  }

  function resetCamera() {
    const free = $('view').getBoundingClientRect(), margin = Math.min(48, 0.1 * Math.min(free.width, free.height));
    controls.target.copy(D.center);
    camera.position.copy(D.center).addScaledVector(D.view, 10 * D.radius);
    camera.lookAt(D.center);
    camera.updateMatrixWorld();
    let x = 0, y = 0;
    for (const { at } of D.points) {
      q.copy(at).applyMatrix4(camera.matrixWorldInverse);
      x = Math.max(x, Math.abs(q.x));
      y = Math.max(y, Math.abs(q.y));
    }
    const fit = Math.max(10, Math.min((free.width / 2 - margin) / x, (free.height / 2 - margin) / y));  // also with no room at all
    controls.minZoom = fit / 3;
    controls.maxZoom = fit * 100;
    camera.zoom = fit;
    camera.updateProjectionMatrix();
    controls.update();
    home = true;
  }

  function move(dAzimuth, dPolar, zoom) {
    const offset = camera.position.clone().sub(controls.target).applyAxisAngle(new THREE.Vector3(0, 0, 1), dAzimuth);
    const s = new THREE.Spherical().setFromVector3(new THREE.Vector3(offset.x, offset.z, -offset.y));  // z up -> y up
    s.phi = THREE.MathUtils.clamp(s.phi + dPolar, 0.02, Math.PI - 0.02);
    const v = new THREE.Vector3().setFromSpherical(s);
    camera.position.copy(controls.target).add(new THREE.Vector3(v.x, -v.z, v.y));
    camera.zoom = THREE.MathUtils.clamp(camera.zoom / zoom, controls.minZoom, controls.maxZoom);
    camera.updateProjectionMatrix();
    controls.update();
    home = false;
  }

  controls.addEventListener('start', () => { home = false; });
  readColors();
  return { renderer, controls, show, recolor, draw, layout, resetCamera, move };
}

// ---------------------------------------------------------------- playback

let stage = null, shown = null, ready = false, dirty = true, phase = 0, playing = false, hold = 0, rate = 1, last = 0;

function setPlaying(on) {
  playing = on;
  $('play').textContent = on ? 'Pause' : 'Play';
}

function seek(t) {
  phase = t;
  hold = 0;
  dirty = true;
}

function advance(dt) {
  if (hold > 0) { hold -= dt; return; }
  const next = phase + dt * rate / LOOP_SECONDS;
  if (phase < 0.5 && next >= 0.5) { phase = 0.5; hold = HOLD_SECONDS; }
  else if (next >= 1) { phase = 0; hold = HOLD_SECONDS; }
  else phase = next;
}

function frame(ms) {
  const dt = Math.min(0.1, Math.max(0, (ms - last) / 1000));
  last = ms;
  stage.controls.update();
  if (!ready) return;
  if (playing) { advance(dt); dirty = true; }
  if (!dirty) return;
  dirty = false;
  const { calm, nearest } = stage.draw(phase);
  const atStart = phase < 0.25 || phase > 0.75;
  $('time').value = phase;
  $('time').setAttribute('aria-valuetext', `t = ${phase.toFixed(3)} T${calm > 0.95 ? ', all four bodies at rest' : ''}`);
  $('now-t').innerHTML = `<var>t</var> = ${phase.toFixed(3)} <var>T</var>`;
  $('now-d').innerHTML = `${nearest.toFixed(5)} <var>R</var>`;
  $('dot').style.left = `${100 * phase}%`;
  $('dot').style.top = `${height(nearest)}%`;
  $('rest').style.opacity = Math.max(0, 2 * calm - 1);
  $('rest-time').innerHTML = atStart ? '<var>t</var> = 0' : '<var>t</var> = <var>T</var>/2';
  const here = { start: calm > 0.5 && atStart, half: calm > 0.5 && !atStart, closest: Math.min(phase, 1 - phase) === shown.closest };
  document.querySelectorAll('.jumps button').forEach(b => b.classList.toggle('on', here[b.dataset.go]));
}

const loaded = new Map();
let wanted = null;

async function select(o) {
  wanted = o;
  showFacts(o);
  if (!stage) return;
  try {
    if (!loaded.has(o.name)) {
      message('Loading orbit…');
      const response = await fetch(`data/${o.file}`);
      if (!response.ok) throw new Error(response.status);
      loaded.set(o.name, prepare(await response.json()));
    }
  } catch (error) {
    console.error(error);
    if (wanted === o) {
      message('This orbit did not load. Check your connection, then choose it again.');
      document.querySelector('#orbits input:checked').checked = false;
    }
    return;
  }
  if (wanted !== o) return;  // another orbit was chosen meanwhile
  message('');
  shown = loaded.get(o.name);
  showChart(o, shown);
  stage.show(o, shown);
  ready = true;
  $('view').classList.add('ready');
  seek(0);
  hold = HOLD_SECONDS;
}

function noWebGL() {
  stage = null;
  $('scene').hidden = $('transport').hidden = true;
  message('The 3D view needs WebGL, which is turned off or not supported in this browser. Try another browser or turn on hardware acceleration. The orbit data and the paper are still available here.');
}

try {
  stage = createStage($('scene'));
} catch {
  noWebGL();
}

if (stage) {
  setPlaying(!still.matches);
  still.addEventListener('change', () => { if (still.matches) setPlaying(false); applyMotion(); });
  const applyMotion = () => { stage.controls.enableDamping = !still.matches; };
  applyMotion();
  $('play').onclick = () => setPlaying(!playing);
  $('time').oninput = e => { setPlaying(false); seek(+e.target.value); };
  document.querySelectorAll('.jumps button').forEach(b => { b.onclick = () => {
    if (!ready) return;
    setPlaying(false);
    seek({ start: 0, half: 0.5, closest: shown.closest }[b.dataset.go]);
  }; });
  $('speed').onchange = e => { rate = +e.target.value; };
  const reset = () => { if (ready) { stage.resetCamera(); dirty = true; } };
  $('reset').onclick = reset;
  stage.controls.addEventListener('change', () => { dirty = true; });
  $('scene').addEventListener('keydown', e => {
    const step = { ArrowLeft: [-0.1, 0, 1], ArrowRight: [0.1, 0, 1], ArrowUp: [0, -0.1, 1], ArrowDown: [0, 0.1, 1],
      '+': [0, 0, 0.88], '=': [0, 0, 0.88], '-': [0, 0, 1.14] }[e.key];
    if (step && ready && !e.ctrlKey && !e.metaKey && !e.altKey) { e.preventDefault(); stage.move(...step); }
  });
  addEventListener('keydown', e => {
    if (about.open || e.ctrlKey || e.metaKey || e.altKey || e.target.closest('button, a, select, summary, pre')) return;
    if (e.code === 'Space') { e.preventDefault(); setPlaying(!playing); }
    if (e.key === 'r' || e.key === 'R') reset();
  });
  new ResizeObserver(() => { stage.layout(); dirty = true; }).observe($('view'));
  addEventListener('resize', () => { stage.layout(); dirty = true; });
  $('scene').addEventListener('webglcontextlost', () => message('The 3D view was interrupted by the browser. Reload the page if it does not come back.'));
  $('scene').addEventListener('webglcontextrestored', () => { message(''); dirty = true; });
  stage.renderer.setAnimationLoop(frame);
}

try {
  const response = await fetch('data/orbits.json');
  if (!response.ok) throw new Error(response.status);
  const orbits = await response.json();
  showList(orbits);
  const inputs = document.querySelectorAll('#orbits input');
  inputs.forEach((input, i) => { input.onchange = () => {
    input.parentElement.scrollIntoView({ block: 'nearest', inline: 'center', behavior: still.matches ? 'auto' : 'smooth' });
    select(orbits[i]);
  }; });
  inputs[0].checked = true;
  await select(orbits[0]);
} catch (error) {
  console.error(error);
  message('The orbit list did not load. Check your connection and reload the page.');
}
