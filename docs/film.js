// Long-exposure renderer. Light adds up along each path in proportion to the time a body spends there,
// as on a photographic plate, so the places where the bodies rest burn brightest.
import * as THREE from './vendor/three.module.min.js';

// Linear RGB. Star colours by temperature, from about 3000 K to 15000 K.
export const LIGHT = [[1, 0.80, 0.52], [1, 0.33, 0.09], [0.30, 0.52, 1], [0.66, 0.90, 1]];
const SUB = 4;                                         // straight pieces per stored interval
const PAIRS = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];

// ------------------------------------------------------------------ orbit data

// A record holds [0, T/2]. All bodies rest at T/2, so r(T - t) = r(t).
export function decode(rec) {
  const bytes = Uint8Array.from(atob(rec.data), c => c.charCodeAt(0)), all = new Float32Array(bytes.buffer), n = rec.n;
  rec.data = null;
  return { ...rec, t: all.subarray(0, n), p: all.subarray(n, 13 * n), v: all.subarray(13 * n, 25 * n) };
}

function hermite(o, k, s, out) {
  const h = o.t[k + 1] - o.t[k], s2 = s * s, s3 = s2 * s;
  const a = 2 * s3 - 3 * s2 + 1, b = (s3 - 2 * s2 + s) * h, c = 3 * s2 - 2 * s3, d = (s3 - s2) * h;
  for (let i = 0, j = 12 * k; i < 12; i++, j++) out[i] = a * o.p[j] + b * o.v[j] + c * o.p[j + 12] + d * o.v[j + 12];
}

export function at(o, phase, out) {                    // positions at a time in units of T
  let t = phase - Math.floor(phase);
  if (t > 0.5) t = 1 - t;
  let lo = 0, hi = o.n - 1;
  while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (o.t[mid] <= t) lo = mid; else hi = mid; }
  hermite(o, lo, (t - o.t[lo]) / (o.t[lo + 1] - o.t[lo]), out);
  return out;
}

export function nearest(x) {                           // distance of the closest pair
  return Math.min(...PAIRS.map(([i, j]) => Math.hypot(x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2])));
}

// ------------------------------------------------------------------ path as a ribbon of light

const ribbonVertex = `
uniform vec2 uHalf; uniform float uWidth;
attribute vec3 before, after; attribute float side, when, dwell;
varying float vSide, vWhen, vDwell;
void main() {
  mat4 M = projectionMatrix * modelViewMatrix;
  vec4 c = M * vec4(position, 1.), a = M * vec4(before, 1.), b = M * vec4(after, 1.);
  vec2 s = c.xy / c.w * uHalf, d1 = s - a.xy / a.w * uHalf, d2 = b.xy / b.w * uHalf - s;
  float l1 = length(d1), l2 = length(d2);
  vec2 u2 = l2 > 1e-3 ? d2 / l2 : (l1 > 1e-3 ? d1 / l1 : vec2(1., 0.)), u1 = l1 > 1e-3 ? d1 / l1 : u2;
  vec2 m = u1 + u2;
  m = length(m) > 1e-2 ? normalize(m) : u1;
  vec2 n = vec2(-m.y, m.x);
  float k = 1. / max(.5, dot(n, vec2(-u1.y, u1.x)));
  c.xy += n * side * uWidth * k / uHalf * c.w;
  vSide = side; vWhen = when; vDwell = dwell;
  gl_Position = c;
}`;
const ribbonFragment = `
precision highp float;
uniform vec3 uLight; uniform float uPhase, uBase, uFresh, uTail, uGain, uOnset;
varying float vSide, vWhen, vDwell;
float pass(float age) { return age < 0. ? 0. : smoothstep(0., uOnset, age) * (uBase * vDwell + uFresh * exp(-age / uTail)); }
void main() {
  float across = exp(-vSide * vSide * 5.) - .0067;
  float e = pass(uPhase - vWhen) + pass(uPhase - 1. + vWhen);
  gl_FragColor = vec4(uLight * across * e * uGain, 1.);
}`;

// Samples much closer together than the closest pair of bodies give only noisy directions in 32 bits.
function thin(time, path, dwell, near) {
  const keep = [0], n = time.length;
  for (let i = 1; i < n; i++) {
    const a = keep[keep.length - 1], step = Math.hypot(path[3 * i] - path[3 * a], path[3 * i + 1] - path[3 * a + 1], path[3 * i + 2] - path[3 * a + 2]);
    if (step > Math.min(0.02 * near[i], 1e-3)) keep.push(i); else if (i === n - 1) keep.length > 1 ? keep[keep.length - 1] = i : keep.push(i);
  }
  return [Float32Array.from(keep, i => time[i]), Float32Array.from(keep.flatMap(i => [path[3 * i], path[3 * i + 1], path[3 * i + 2]])), Float32Array.from(keep, i => dwell[i])];
}

function ribbon(time, path, dwell, light, shared) {
  const n = time.length, pos = new Float32Array(6 * n), before = new Float32Array(6 * n), after = new Float32Array(6 * n);
  const side = new Float32Array(2 * n), when = new Float32Array(2 * n), w = new Float32Array(2 * n), index = new Uint32Array(6 * (n - 1));
  for (let i = 0; i < n; i++) for (let k = 0; k < 2; k++) {
    const j = 2 * i + k, a = Math.max(0, i - 1), b = Math.min(n - 1, i + 1);
    for (let c = 0; c < 3; c++) {
      pos[3 * j + c] = path[3 * i + c];
      before[3 * j + c] = path[3 * a + c];
      after[3 * j + c] = path[3 * b + c];
    }
    side[j] = k ? 1 : -1; when[j] = time[i]; w[j] = dwell[i];
  }
  for (let i = 0; i < n - 1; i++) index.set([2 * i, 2 * i + 1, 2 * i + 2, 2 * i + 1, 2 * i + 3, 2 * i + 2], 6 * i);
  const g = new THREE.BufferGeometry();
  for (const [name, array, size] of [['position', pos, 3], ['before', before, 3], ['after', after, 3], ['side', side, 1], ['when', when, 1], ['dwell', w, 1]])
    g.setAttribute(name, new THREE.BufferAttribute(array, size));
  g.setIndex(new THREE.BufferAttribute(index, 1));
  const mesh = new THREE.Mesh(g, new THREE.ShaderMaterial({
    vertexShader: ribbonVertex, fragmentShader: ribbonFragment, uniforms: { ...shared, uLight: { value: new THREE.Vector3(...light) } },
    blending: THREE.CustomBlending, blendSrc: THREE.OneFactor, blendDst: THREE.OneFactor, depthTest: false, depthWrite: false, transparent: true, side: THREE.DoubleSide,
  }));
  mesh.frustumCulled = false;
  return mesh;
}

// ------------------------------------------------------------------ bodies and stars as points of light

export function lights(count, color, size, power = 1) {
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(3 * count), 3));
  g.setAttribute('tint', new THREE.BufferAttribute(new Float32Array(3 * count), 3));
  g.setAttribute('size', new THREE.BufferAttribute(new Float32Array(count), 1));
  for (let i = 0; i < count; i++) {
    g.attributes.tint.setXYZ(i, ...color(i));
    g.attributes.size.setX(i, size(i));
  }
  const points = new THREE.Points(g, new THREE.ShaderMaterial({
    uniforms: { uPixel: { value: 1 }, uPower: { value: power } },
    vertexShader: `uniform float uPixel; attribute vec3 tint; attribute float size; varying vec3 vTint;
      void main() { vTint = tint; gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.); gl_PointSize = size * uPixel; }`,
    fragmentShader: `precision highp float; uniform float uPower; varying vec3 vTint;
      void main() { float r = 2. * length(gl_PointCoord - .5); if (r > 1.) discard;
        float core = exp(-r * r * 26.), halo = pow(1. - r, 3.) * .07;
        gl_FragColor = vec4((mix(vTint, vec3(1.), .55) * core * 5. + vTint * halo) * uPower, 1.); }`,
    blending: THREE.CustomBlending, blendSrc: THREE.OneFactor, blendDst: THREE.OneFactor, depthTest: false, depthWrite: false, transparent: true,
  }));
  points.frustumCulled = false;
  return points;
}

// Bodies as spheres with a boiling surface: bright granules, darker lanes and limb, a faint corona. Their size on the screen is fixed.
export function suns(sizes) {
  const g = new THREE.BufferGeometry(), n = sizes.length, corner = [-1, -1, 1, -1, 1, 1, -1, 1];
  const fill = (size, value) => new THREE.BufferAttribute(Float32Array.from({ length: 4 * n * size }, (_, i) => value(Math.floor(i / size / 4), Math.floor(i / size) % 4, i % size)), size);
  g.setAttribute('position', fill(3, () => 0));
  g.setAttribute('corner', fill(2, (b, k, i) => corner[2 * k + i]));
  g.setAttribute('tint', fill(3, (b, k, i) => LIGHT[b][i]));
  g.setAttribute('size', fill(1, b => sizes[b]));
  g.setAttribute('seed', fill(1, b => 7.3 * b));
  g.setIndex(Array.from({ length: n }, (_, b) => [0, 1, 2, 0, 2, 3].map(i => 4 * b + i)).flat());
  const mesh = new THREE.Mesh(g, new THREE.ShaderMaterial({
    uniforms: { uPixel: { value: 1 }, uPower: { value: 1 }, uTime: { value: 0 }, uHalf: { value: new THREE.Vector2(1, 1) }, uWidth: { value: 1 } },
    vertexShader: `uniform float uPixel; uniform vec2 uHalf; attribute vec2 corner; attribute vec3 tint; attribute float size, seed; varying vec2 vAt; varying vec3 vTint; varying float vSeed;
      void main() { vAt = corner * 2.8; vTint = tint; vSeed = seed; vec4 c = projectionMatrix * modelViewMatrix * vec4(position, 1.); c.xy += vAt * size * uPixel / uHalf * c.w; gl_Position = c; }`,
    fragmentShader: `precision highp float; uniform float uPower, uTime; varying vec2 vAt; varying vec3 vTint; varying float vSeed;
      float hash(vec3 p) { p = fract(p * vec3(.1031, .1030, .0973)); p += dot(p, p.yxz + 33.33); return fract((p.x + p.y) * p.z); }
      float noise(vec3 p) { vec3 i = floor(p), u = fract(p); u = u * u * (3. - 2. * u);
        return mix(mix(mix(hash(i), hash(i + vec3(1,0,0)), u.x), mix(hash(i + vec3(0,1,0)), hash(i + vec3(1,1,0)), u.x), u.y),
                   mix(mix(hash(i + vec3(0,0,1)), hash(i + vec3(1,0,1)), u.x), mix(hash(i + vec3(0,1,1)), hash(i + 1.), u.x), u.y), u.z); }
      float cells(vec3 p) { float s = 0., a = .5; for (int i = 0; i < 4; i++) { s += a * abs(2. * noise(p) - 1.); p = p * 2.07 + 11.; a *= .5; } return s; }
      void main() {
        float r = length(vAt), edge = fwidth(r);
        float disc = 1. - smoothstep(1. - edge, 1. + edge, r);
        vec3 light = vec3(0.);
        if (r < 1.02) {
          vec3 n = vec3(vAt, sqrt(max(0., 1. - r * r)));
          float a = uTime * .11 + vSeed, t = uTime * .16;
          vec3 q = vec3(n.x * cos(a) + n.z * sin(a), n.y, n.z * cos(a) - n.x * sin(a));
          vec3 flow = vec3(noise(q * 2.3 + t), noise(q * 2.3 - t + 5.), noise(q * 2.3 + 9.)) - .5;
          float granules = 1. - cells(q * 3.4 + flow * 1.5 + vec3(0., t, vSeed));
          float spots = smoothstep(.68, .8, noise(q * 1.9 + vSeed + t * .2));
          float heat = pow(granules, 2.6) * 2.5 * (1. - .75 * spots);
          float limb = mix(.28, 1., pow(n.z, .55));
          vec3 deep = pow(vTint, vec3(2.4));
          light = mix(deep * .22, mix(deep, vTint, .6) * 1.15, clamp(heat, 0., 1.)) * limb + deep * pow(1. - n.z, 3.) * .8;
          light += mix(vTint, vec3(1.), .5) * smoothstep(.95, 1.7, heat) * .9 * limb;
        }
        float angle = atan(vAt.y, vAt.x), out_ = max(r - 1., 0.);
        float rays = .55 + .9 * noise(vec3(cos(angle) * 2.6, sin(angle) * 2.6, uTime * .25 + vSeed)) * noise(vec3(cos(angle) * 7., sin(angle) * 7., uTime * .4));
        float corona = (exp(-out_ * 5.5) * .55 * rays + exp(-out_ * 1.9) * .05) * smoothstep(2.8, 1.7, r);
        gl_FragColor = vec4((light * disc + vTint * corona * (1. - disc)) * uPower, disc * min(1., uPower));
      }`,
    blending: THREE.CustomBlending, blendSrc: THREE.OneFactor, blendDst: THREE.OneMinusSrcAlphaFactor, depthTest: false, depthWrite: false, transparent: true,
  }));
  mesh.frustumCulled = false;
  mesh.renderOrder = 5;
  const order = Array.from({ length: n }, (_, b) => b), p = new THREE.Vector3();
  mesh.onBeforeRender = (renderer, scene, camera) => {  // far bodies first
    mesh.material.uniforms.uTime.value = mesh.userData.time ?? 0;
    const depth = order.map(b => p.fromBufferAttribute(g.attributes.position, 4 * b).applyMatrix4(camera.matrixWorldInverse).z);
    [...order].sort((a, b) => depth[a] - depth[b]).forEach((b, k) => [0, 1, 2, 0, 2, 3].forEach((i, j) => g.index.setX(6 * k + j, 4 * b + i)));
    g.index.needsUpdate = true;
  };
  return mesh;
}

export function stars(count) {                         // decoration: random directions, always the same ones
  let seed = 11;
  const random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
  const bright = Array.from({ length: count }, () => random() ** 7);
  const field = lights(count, i => { const b = 0.012 + 0.11 * bright[i], k = random(); return [b * (0.8 + 0.3 * k), b * 0.92, b * (1.1 - 0.3 * k)]; }, i => 3.4 + 4 * bright[i]);
  for (let i = 0; i < count; i++) {
    const z = 2 * random() - 1, a = 2 * Math.PI * random(), r = Math.sqrt(1 - z * z);
    field.geometry.attributes.position.setXYZ(i, 60 * r * Math.cos(a), 60 * r * Math.sin(a), 60 * z);
  }
  return field;
}

// ------------------------------------------------------------------ one orbit

export class Trace {
  constructor(orbit, { body = 46, sun = 0 } = {}) {
    this.orbit = orbit;
    this.scene = new THREE.Scene();
    this.shared = { uHalf: { value: new THREE.Vector2(1, 1) }, uWidth: { value: 3 }, uPhase: { value: 0 }, uBase: { value: 0.3 }, uFresh: { value: 1.3 }, uTail: { value: 0.03 }, uGain: { value: 1 }, uOnset: { value: 0.0015 } };
    const n = (orbit.n - 1) * SUB + 1, time = new Float32Array(n), x = new Array(12);
    const paths = [0, 1, 2, 3].map(() => new Float32Array(3 * n)), dwell = paths.map(() => new Float32Array(n)), near = new Float32Array(n);
    for (let j = 0; j < n; j++) {
      const k = Math.min(orbit.n - 2, Math.floor(j / SUB)), s = j / SUB - k;
      hermite(orbit, k, s, x);
      near[j] = nearest(x);
      time[j] = orbit.t[k] + s * (orbit.t[k + 1] - orbit.t[k]);
      for (let b = 0; b < 4; b++) for (let c = 0; c < 3; c++) paths[b][3 * j + c] = x[3 * b + c];
      for (let b = 0; b < 4; b++) {
        const v = c => (1 - s) * orbit.v[12 * k + 3 * b + c] + s * orbit.v[12 * k + 12 + 3 * b + c];
        dwell[b][j] = Math.min(7, Math.max(0.3, (4.2 / Math.hypot(v(0), v(1), v(2))) ** 0.9));
      }
    }
    for (let b = 0; b < 4; b++) this.scene.add(ribbon(...thin(time, paths[b], dwell[b], near), LIGHT[b], this.shared));
    this.embers = lights(8, i => LIGHT[i % 4], () => body * 0.5);  // light collected while a body rests
    [0, 0.5].forEach((t, e) => { at(orbit, t, x); for (let b = 0; b < 4; b++) this.embers.geometry.attributes.position.setXYZ(4 * e + b, x[3 * b], x[3 * b + 1], x[3 * b + 2]); });
    this.scene.add(this.embers);
    const heaviest = Math.max(...orbit.m);
    this.copies = sun ? 4 : 1;                         // vertices per body
    this.heads = sun ? suns(orbit.m.map(m => sun * Math.max(0.42, Math.cbrt(m / heaviest)))) : lights(4, b => LIGHT[b], b => body * (0.62 + 0.38 * Math.cbrt(orbit.m[b] / heaviest)));
    this.scene.add(this.heads);
    this.emberSize = body * 0.55;
    this.now = new Array(12);
  }

  place(x) {                                           // bodies at the given positions
    const p = this.heads.geometry.attributes.position, n = this.copies;
    for (let i = 0; i < 4 * n; i++) { const b = 3 * Math.floor(i / n); p.setXYZ(i, x[b], x[b + 1], x[b + 2]); }
    p.needsUpdate = true;
  }

  set(phase, { base = 0.3, fresh = 1.3, tail = 0.03, power = 1, ember = 0.45, gain = 1, onset = 0.0015 } = {}) {
    const s = this.shared, turn = phase >= 1 ? 1 : phase;
    s.uPhase.value = turn; s.uBase.value = base; s.uFresh.value = fresh; s.uTail.value = tail; s.uGain.value = gain; s.uOnset.value = onset;
    at(this.orbit, turn, this.now);
    this.place(this.now);
    this.heads.material.uniforms.uPower.value = power * gain;
    const size = this.embers.geometry.attributes.size, lit = [Math.min(1, turn / 0.05) * (turn > 0.5 ? 1 + (turn - 0.5) * 0.6 : 1), turn >= 0.5 ? 1 : 0];
    for (let i = 0; i < 8; i++) size.setX(i, this.emberSize * lit[i >> 2]);
    size.needsUpdate = true;
    this.embers.material.uniforms.uPower.value = ember * gain;
    return this;
  }
}

// Camera on an orbit. yaw and pitch in radians from its own best view; x, y shift the picture in units of half the view.
export function aim(camera, orbit, { aspect, yaw = 0, pitch = 0, zoom = 1, x = 0, y = 0, look = null }) {
  const c = new THREE.Vector3(...(look ?? orbit.c)), up = new THREE.Vector3(...orbit.up), z = new THREE.Vector3(...orbit.z);
  const right = up.clone().cross(z);
  z.applyAxisAngle(right, -pitch); up.applyAxisAngle(right, -pitch);
  z.applyAxisAngle(new THREE.Vector3(...orbit.up), yaw); up.applyAxisAngle(new THREE.Vector3(...orbit.up), yaw);
  camera.fov = 24;
  camera.aspect = aspect;
  const fit = Math.tan(THREE.MathUtils.degToRad(12)) * Math.min(1, aspect);
  camera.position.copy(c).addScaledVector(z, orbit.r * 1.12 / fit / zoom);
  camera.up.copy(up);
  camera.lookAt(c);
  camera.near = Math.min(0.01, orbit.r / fit / zoom / 50); camera.far = 200;
  camera.updateProjectionMatrix();
  camera.projectionMatrix.elements[8] = -x;
  camera.projectionMatrix.elements[9] = -y;
  camera.projectionMatrixInverse.copy(camera.projectionMatrix).invert();
  camera.updateMatrixWorld();
  return camera;
}

// ------------------------------------------------------------------ film: HDR picture, bloom, development

const LEVELS = 6;
const quadVertex = 'varying vec2 uv_; void main() { uv_ = position.xy * .5 + .5; gl_Position = vec4(position.xy, 0., 1.); }';

export class Film {
  constructor(canvas) {
    this.renderer = new THREE.WebGLRenderer({ canvas, antialias: false, alpha: false, powerPreference: 'high-performance' });  // throws without WebGL 2
    this.renderer.outputColorSpace = THREE.LinearSRGBColorSpace;
    this.renderer.autoClear = false;
    this.flat = new THREE.Camera();
    const triangle = new THREE.BufferGeometry().setAttribute('position', new THREE.BufferAttribute(new Float32Array([-1, -1, 0, 3, -1, 0, -1, 3, 0]), 3));
    const material = (fragmentShader, uniforms, add) => new THREE.ShaderMaterial({ vertexShader: quadVertex, fragmentShader: 'precision highp float; varying vec2 uv_;' + fragmentShader,
      uniforms, depthTest: false, depthWrite: false, ...(add && { transparent: true, blending: THREE.CustomBlending, blendSrc: THREE.OneFactor, blendDst: THREE.OneFactor }) });
    this.down = material(`uniform sampler2D map; uniform vec2 px;
      void main() { vec3 c = texture2D(map, uv_).rgb * .25; for (int i = 0; i < 4; i++) { vec2 d = vec2(i < 2 ? -1. : 1., mod(float(i), 2.) < .5 ? -1. : 1.);
        c += texture2D(map, uv_ + d * px).rgb * .125 + texture2D(map, uv_ + vec2(d.x * (i == 0 || i == 3 ? 1.6 : 0.), d.y * (i == 1 || i == 2 ? 1.6 : 0.)) * px).rgb * .0625; }
        gl_FragColor = vec4(min(c, vec3(40.)), 1.); }`, { map: { value: null }, px: { value: new THREE.Vector2() } });
    this.up = material(`uniform sampler2D map; uniform vec2 px; uniform float gain;
      void main() { vec3 c = vec3(0.); for (int i = -1; i < 2; i++) for (int j = -1; j < 2; j++) { float w = (i == 0 ? 2. : 1.) * (j == 0 ? 2. : 1.); c += w * texture2D(map, uv_ + vec2(i, j) * px).rgb; }
        gl_FragColor = vec4(c / 16. * gain, 1.); }`, { map: { value: null }, px: { value: new THREE.Vector2() }, gain: { value: 0.9 } }, true);
    this.develop = material(`uniform sampler2D map, glow; uniform float exposure, bloom, seed, edge, grain; uniform vec3 plate;
      float hash(vec2 p) { vec3 q = fract(vec3(p.xyx) * .1031); q += dot(q, q.yzx + 33.33); return fract((q.x + q.y) * q.z); }
      void main() {
        vec3 h = (texture2D(map, uv_).rgb + texture2D(glow, uv_).rgb * bloom) * exposure;
        vec3 c = pow(1. - exp(-h), vec3(1. / 2.2));
        float l = dot(c, vec3(.3, .55, .15)), n = (hash(gl_FragCoord.xy + seed) - .5) * grain;
        vec3 positive = max(c - .018, 0.) * 1.018 + n * (.014 + .07 * l * (1. - l));
        float density = clamp(l * 1.08, 0., 1.);
        vec3 negative = plate * (1. - .93 * density) + n * .028;
        gl_FragColor = vec4(gl_FragCoord.y < edge ? negative : positive, 1.);
      }`, { map: { value: null }, glow: { value: null }, exposure: { value: 1 }, bloom: { value: 0.085 }, seed: { value: 0 }, grain: { value: 1 }, edge: { value: -1 }, plate: { value: new THREE.Vector3(0.855, 0.882, 0.89) } });
    this.quad = new THREE.Mesh(triangle, this.down);
    this.quad.frustumCulled = false;
    this.page = new THREE.Scene();
    this.page.add(this.quad);
    this.targets = [];
  }

  resize(width, height, ratio) {
    if (width === this.width && height === this.height && ratio === this.ratio) return;
    Object.assign(this, { width, height, ratio });
    this.renderer.setPixelRatio(ratio);
    this.renderer.setSize(width, height, false);
    this.targets.forEach(t => t.dispose());
    const W = Math.round(width * ratio), H = Math.round(height * ratio);
    this.targets = Array.from({ length: LEVELS + 1 }, (_, i) => new THREE.WebGLRenderTarget(Math.max(1, W >> i), Math.max(1, H >> i), { type: THREE.HalfFloatType, depthBuffer: false }));
  }

  pass(material, source, target, size) {
    this.quad.material = material;
    material.uniforms.map.value = source;
    if (size) material.uniforms.px.value.set(1 / size.width, 1 / size.height);
    this.renderer.setRenderTarget(target);
    this.renderer.render(this.page, this.flat);
  }

  // views: [{ camera, scenes: [..], x, y, w, h }] in CSS pixels from the top left. edge: height in CSS pixels below which the picture is a negative.
  expose(views, { exposure = 1, bloom = 0.06, edge = Infinity, grain = 1 } = {}) {
    const r = this.renderer, T = this.targets;
    r.setRenderTarget(T[0]);
    r.setScissorTest(false);
    r.setClearColor(0, 1);
    r.clear();
    for (const v of views) {
      const box = [v.x * this.ratio, (this.height - v.y - v.h) * this.ratio, v.w * this.ratio, v.h * this.ratio].map(Math.round);
      const top = Math.max(0, v.y, v.from ?? 0), bottom = Math.min(this.height, v.y + v.h, v.to ?? Infinity);  // from, to: visible strip
      if (bottom - top < 1) continue;
      T[0].viewport.set(...box); T[0].scissor.set(Math.max(0, box[0]), Math.round((this.height - bottom) * this.ratio), box[2], Math.round((bottom - top) * this.ratio)); T[0].scissorTest = true;
      v.prepare?.();
      r.setRenderTarget(T[0]);
      for (const s of v.scenes) {
        s.traverse(o => {
          const u = o.material?.uniforms;
          if (u?.uHalf) { u.uHalf.value.set(box[2] / 2, box[3] / 2); u.uWidth.value = (v.width ?? 3.2) * this.ratio; }
          if (u?.uPixel) u.uPixel.value = this.ratio * (v.scale ?? 1);
        });
        r.render(s, v.camera);
      }
    }
    T[0].viewport.set(0, 0, T[0].width, T[0].height); T[0].scissorTest = false;
    for (let i = 0; i < LEVELS; i++) this.pass(this.down, T[i].texture, T[i + 1], T[i]);
    for (let i = LEVELS; i > 1; i--) this.pass(this.up, T[i].texture, T[i - 1], T[i]);
    const u = this.develop.uniforms;
    u.glow.value = T[1].texture; u.exposure.value = exposure; u.bloom.value = bloom; u.grain.value = grain; u.seed.value = Math.floor(performance.now() / 83) % 50 * 7.3;
    u.edge.value = (this.height - edge) * this.ratio;
    this.pass(this.develop, T[0].texture, null);
  }
}
export { THREE };
