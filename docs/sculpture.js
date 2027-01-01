// Orbits as polished metal models in a display case. Every rail is the computed path of one body; the balls run on it with the computed timing.
import * as THREE from './vendor/three.module.min.js';
import { at } from './film.js';

const METAL = [[0xffc766, 0.17], [0xf08048, 0.2], [0x3d78ea, 0.2], [0xe9f1f4, 0.12]];   // brass, copper, blue titanium, steel: the colours of the light trails
const SIZE = 0.5, RAIL = 0.0115, KNOB = 0.03, BALL = 0.046;                              // model radius; rail, end and ball radii relative to it x 2

function studio(renderer) {                            // reflections: a dark room with soft boxes
  const room = new THREE.Scene(), box = (w, h, d, x, y, z, light, tint = 0xffffff) => {
    const m = new THREE.Mesh(new THREE.BoxGeometry(w, h, d), new THREE.MeshBasicMaterial({ color: new THREE.Color(tint).multiplyScalar(light) }));
    m.position.set(x, y, z); room.add(m);
  };
  room.add(new THREE.Mesh(new THREE.BoxGeometry(20, 12, 20), new THREE.MeshBasicMaterial({ color: new THREE.Color(0.055, 0.012, 0.012), side: THREE.BackSide })));
  box(7, 0.1, 4, 0, 5.8, 1, 9);
  box(0.1, 7, 1.6, -8, 1, 2, 11, 0xfff0dc);
  box(0.1, 6, 3, 8.5, 1, -1, 6, 0xdce8ff);
  box(3, 5, 0.1, 3, 1, 9.5, 2.2);
  box(1.2, 8, 0.1, -4, 0, -9.5, 7);
  box(20, 0.1, 20, 0, -5.9, 0, 0.35, 0xff6a50);
  const maker = new THREE.PMREMGenerator(renderer), map = maker.fromScene(room, 0.015).texture;
  maker.dispose();
  return map;
}

// Points of one path at equal distances, in the frame of the model (x right, y up, z to the viewer).
function rail(o, body, step = 0.012) {
  const right = new THREE.Vector3(), up = new THREE.Vector3(...o.up), z = new THREE.Vector3(...o.z), points = [];
  right.crossVectors(up, z);
  const p = new THREE.Vector3(), last = new THREE.Vector3(Infinity), x = new Array(12), N = 6000;
  for (let i = 0; i <= N; i++) {
    at(o, 0.5 * i / N, x);
    place(o, x, body, right, up, z, p);
    if (i === 0 || p.distanceTo(last) >= step * SIZE || i === N) { points.push(p.clone()); last.copy(p); }
  }
  return points;
}
function place(o, x, b, right, up, z, out) {
  const d = new THREE.Vector3(x[3 * b] - o.c[0], x[3 * b + 1] - o.c[1], x[3 * b + 2] - o.c[2]).multiplyScalar(SIZE / o.r);
  return out.set(d.dot(right), d.dot(up), d.dot(z));
}

export class Gallery {
  constructor(canvas) {
    const r = this.renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true });
    r.toneMapping = THREE.ACESFilmicToneMapping;
    r.toneMappingExposure = 1.0;
    r.shadowMap.enabled = true;
    r.shadowMap.type = THREE.PCFSoftShadowMap;
    this.scene = new THREE.Scene();
    this.scene.environment = studio(r);
    canvas.addEventListener('webglcontextrestored', () => { this.scene.environment = studio(r); });  // phones drop graphics memory in the background
    this.camera = new THREE.PerspectiveCamera(26, 1, 0.1, 30);
    const key = new THREE.SpotLight(0xfff1e0, 26, 8, 0.34, 0.7, 2);
    key.position.set(-0.9, 3.2, 1.4); key.target.position.set(0, -0.6, 0);
    key.castShadow = true; key.shadow.mapSize.set(2048, 2048); key.shadow.radius = 5; key.shadow.bias = -0.0004; key.shadow.camera.near = 1; key.shadow.camera.far = 6;
    this.scene.add(key, key.target);

    const solid = (w, h, d, y, material) => { const m = new THREE.Mesh(new THREE.BoxGeometry(w, h, d), material); m.position.y = y; m.receiveShadow = true; this.scene.add(m); return m; };
    const W = 1.36, H = 1.42, floor = -0.68;
    this.floor = floor;
    solid(W + 0.1, 3, W + 0.1, floor - 1.52, new THREE.MeshPhysicalMaterial({ color: 0x150b0a, roughness: 0.32, clearcoat: 1, clearcoatRoughness: 0.08 }));
    solid(W - 0.02, 0.02, W - 0.02, floor - 0.01, new THREE.MeshStandardMaterial({ color: 0xded6cf, roughness: 0.75 }));
    const pane = new THREE.MeshPhysicalMaterial({ color: 0, roughness: 0.02, metalness: 0, specularIntensity: 1, transparent: true, blending: THREE.CustomBlending, blendSrc: THREE.SrcAlphaFactor, blendDst: THREE.OneFactor, blendSrcAlpha: THREE.ZeroFactor, blendDstAlpha: THREE.OneFactor, depthWrite: false, side: THREE.DoubleSide, envMapIntensity: 0.9 });
    const glass = new THREE.Mesh(new THREE.BoxGeometry(W, H, W), pane);
    glass.position.y = floor + H / 2; glass.renderOrder = 3;
    this.scene.add(glass);
    const edge = new THREE.MeshPhysicalMaterial({ color: 0xbfe8e2, roughness: 0.1, metalness: 0.1, transparent: true, opacity: 0.55, envMapIntensity: 1.6 });
    const bar = (w, h, d, x, y, z) => { const m = new THREE.Mesh(new THREE.BoxGeometry(w, h, d), edge); m.position.set(x, y, z); m.renderOrder = 2; this.scene.add(m); };
    const t = 0.008, k = W / 2, top = floor + H;
    for (const a of [-k, k]) { bar(W, t, t, 0, top, a); bar(t, t, W, a, top, 0); for (const b of [-k, k]) bar(t, H, t, a, floor + H / 2, b); }

    this.table = new THREE.Group();
    this.scene.add(this.table);
    const disc = new THREE.Mesh(new THREE.CylinderGeometry(0.3, 0.3, 0.022, 96), new THREE.MeshStandardMaterial({ color: 0xdadfe2, metalness: 1, roughness: 0.24 }));
    disc.position.y = floor + 0.012; disc.receiveShadow = disc.castShadow = true;
    this.table.add(disc);
    this.steel = new THREE.MeshStandardMaterial({ color: 0xe4e9ec, metalness: 1, roughness: 0.18 });
    this.metals = METAL.map(([color, roughness]) => new THREE.MeshStandardMaterial({ color, metalness: 1, roughness }));
    this.chrome = this.metals.map((m, i) => new THREE.MeshPhysicalMaterial({ color: new THREE.Color(METAL[i][0]).lerp(new THREE.Color(0xffffff), 0.25), metalness: 1, roughness: 0.05 }));
  }

  show(o) {
    if (this.model) { this.table.remove(this.model); this.model.traverse(m => m.geometry?.dispose()); }
    this.orbit = o;
    this.model = new THREE.Group();
    this.frame = [new THREE.Vector3().crossVectors(new THREE.Vector3(...o.up), new THREE.Vector3(...o.z)), new THREE.Vector3(...o.up), new THREE.Vector3(...o.z)];
    const add = (geometry, material, p) => { const m = new THREE.Mesh(geometry, material); if (p) m.position.copy(p); m.castShadow = m.receiveShadow = true; this.model.add(m); return m; };
    const knob = new THREE.SphereGeometry(KNOB, 40, 24), heaviest = Math.max(...o.m);
    let low = new THREE.Vector3(0, Infinity, 0);
    this.rails = [0, 1, 2, 3].map(b => {
      const points = rail(o, b);
      for (const p of points) if (p.y + 0.9 * Math.hypot(p.x, p.z) < low.y + 0.9 * Math.hypot(low.x, low.z)) low = p;   // low and near the axis
      add(new THREE.TubeGeometry(new THREE.CatmullRomCurve3(points, false, 'centripetal'), points.length * 2, RAIL, 16), this.metals[b]);
      add(knob, this.metals[b], points[0]); add(knob, this.metals[b], points[points.length - 1]);
      return points;
    });
    this.balls = [0, 1, 2, 3].map(b => add(new THREE.SphereGeometry(BALL * (0.6 + 0.4 * Math.cbrt(o.m[b] / heaviest)), 48, 32), this.chrome[b]));
    const foot = this.floor + 0.02, post = new THREE.CatmullRomCurve3([new THREE.Vector3(0, foot, 0), new THREE.Vector3(low.x * 0.15, foot + (low.y - foot) * 0.45, low.z * 0.15), new THREE.Vector3(low.x, low.y, low.z)]);
    add(new THREE.TubeGeometry(post, 60, 0.0075, 12), this.steel);
    this.table.add(this.model);
    this.now = new Array(12);
  }

  render({ width, height, ratio, phase, yaw, pitch, x, y, zoom }) {
    const r = this.renderer, c = this.camera;
    if (this.size !== `${width} ${height} ${ratio}`) { r.setPixelRatio(ratio); r.setSize(width, height, false); this.size = `${width} ${height} ${ratio}`; }
    at(this.orbit, phase, this.now);
    this.balls.forEach((ball, b) => place(this.orbit, this.now, b, ...this.frame, ball.position));
    this.table.rotation.y = yaw;
    const e = 0.2 + pitch, far = 4.5 / zoom;
    c.aspect = width / height;
    c.position.set(far * Math.sin(0.42) * Math.cos(e), far * Math.sin(e) - 0.02, far * Math.cos(0.42) * Math.cos(e));
    c.lookAt(0, -0.06, 0);
    c.updateProjectionMatrix();
    c.projectionMatrix.elements[8] = -x; c.projectionMatrix.elements[9] = -y;
    c.projectionMatrixInverse.copy(c.projectionMatrix).invert();
    r.render(this.scene, c);
  }

  stl(mm = 120) {                                      // binary STL of rails and ends, z up, millimetres
    const parts = this.model.children.filter(m => this.metals.includes(m.material)).map(m => ({ g: m.geometry, p: m.position }));
    for (const q of parts) {                           // close the open ends of the tubes
      q.index = [...q.g.index.array];
      if (q.g.type !== 'TubeGeometry') continue;
      const { tubularSegments: n, radialSegments: m } = q.g.parameters, end = n * (m + 1);
      for (let i = 1; i < m - 1; i++) q.index.push(0, i, i + 1, end, end + i + 1, end + i);
    }
    const count = parts.reduce((n, { index }) => n + index.length / 3, 0), view = new DataView(new ArrayBuffer(84 + 50 * count)), k = mm / (2 * SIZE);
    view.setUint32(80, count, true);
    let at = 84;
    const v = [0, 1, 2].map(() => new THREE.Vector3()), n = new THREE.Vector3(), e = new THREE.Vector3();
    for (const { g, p, index } of parts) for (let i = 0; i < index.length; i += 3) {
      v.forEach((q, j) => { q.fromBufferAttribute(g.attributes.position, index[i + j]).add(p).multiplyScalar(k); q.set(q.x, -q.z, q.y); });
      n.subVectors(v[1], v[0]).cross(e.subVectors(v[2], v[0])).normalize();
      for (const q of [n, ...v]) for (const c of [q.x, q.y, q.z]) { view.setFloat32(at, c, true); at += 4; }
      at += 2;
    }
    return new Blob([view], { type: 'model/stl' });
  }
}
