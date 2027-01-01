// Newton's equations for four bodies, integrated in the browser.
// Stoermer's rule with extrapolation in h^2 (Hairer, Norsett, Wanner, Solving ODEs I, II.14), variable step.
// Units: length R of the orbit, time T of the orbit, so that results can be laid over the stored path.
const PAIRS = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];
const K = 8, LONGEST = 1 / 200;
const TOL = 1e-11;                                     // estimated error of a step / distance of the closest pair
const FLOOR = 1e-8;                                    // accepted after three attempts: round-off can hide a smaller error when a pair is close

function pull(mu, x, a) {                              // accelerations; returns the distance of the closest pair
  a.fill(0);
  let near = Infinity;
  for (const [i, j] of PAIRS) {
    const p = 3 * i, q = 3 * j, dx = x[q] - x[p], dy = x[q + 1] - x[p + 1], dz = x[q + 2] - x[p + 2];
    const r2 = dx * dx + dy * dy + dz * dz, r = Math.sqrt(r2), f = 1 / (r2 * r), fi = mu[j] * f, fj = mu[i] * f;
    if (r < near) near = r;
    a[p] += fi * dx; a[p + 1] += fi * dy; a[p + 2] += fi * dz;
    a[q] -= fj * dx; a[q + 1] -= fj * dy; a[q + 2] -= fj * dz;
  }
  return near;
}

export class Motion {
  constructor(mu, x) {
    this.mu = mu;
    this.t = 0;
    this.x = Float64Array.from(x);
    this.v = new Float64Array(12);
    this.a = new Float64Array(12);
    this.near = pull(mu, this.x, this.a);
    this.h = 1e-3;
    this.steps = 0;
    this.table = Array.from({ length: K }, () => [new Float64Array(12), new Float64Array(12)]);
    this.y = new Float64Array(12); this.s = new Float64Array(12); this.d = new Float64Array(12); this.b = new Float64Array(12);
  }

  step() {                                             // one accepted step; false if the step size collapses
    const { mu, x, v, a, table, y, s, d, b } = this;   // s: way since the start of the step, kept apart from x against round-off
    for (let attempt = 0; attempt < 30; attempt++) {
      const H = Math.min(this.h, LONGEST);
      let error = 0;
      for (let k = 0; k < K; k++) {
        const n = k + 1, h = H / n;
        for (let i = 0; i < 12; i++) { s[i] = d[i] = h * (v[i] + h / 2 * a[i]); y[i] = x[i] + s[i]; }
        for (let m = 1; m < n; m++) {
          pull(mu, y, b);
          for (let i = 0; i < 12; i++) { d[i] += h * h * b[i]; s[i] += d[i]; y[i] = x[i] + s[i]; }
        }
        pull(mu, y, b);
        const px = table[k][0], pv = table[k][1];
        for (let i = 0; i < 12; i++) { px[i] = s[i]; pv[i] = d[i] / h + h / 2 * b[i]; }
        for (let j = k - 1; j >= 0; j--) {             // Aitken-Neville, overwriting from the right
          const c = 1 / ((n / (j + 1)) ** 2 - 1), qx = table[j][0], qv = table[j][1];
          error = 0;
          for (let i = 0; i < 12; i++) {
            const ex = (table[j + 1][0][i] - qx[i]) * c, ev = (table[j + 1][1][i] - qv[i]) * c;
            qx[i] = table[j + 1][0][i] + ex; qv[i] = table[j + 1][1][i] + ev;
            error = Math.max(error, Math.abs(ex) / this.near, Math.abs(ev) * H / this.near);
          }
        }
      }
      const factor = Math.min(3, Math.max(0.15, 0.85 * (TOL / (error + 1e-30)) ** (1 / (2 * K - 1))));
      this.h = H * factor;
      if (error > TOL * 4 && !(attempt > 2 && error < FLOOR)) { if (this.h < 1e-13) return false; continue; }
      this.before = { t: this.t, x: x.slice(), v: v.slice(), a: a.slice() };
      for (let i = 0; i < 12; i++) { x[i] += table[0][0][i]; v[i] = table[0][1][i]; }
      this.t += H;
      this.near = pull(mu, x, a);
      this.steps++;
      return true;
    }
    return false;
  }

  within(t, out) {                                     // quintic Hermite interpolation in the last step
    const p = this.before;
    if (!p) { out.set(this.x); return out; }
    const h = this.t - p.t, s = (t - p.t) / h;
    for (let i = 0; i < 12; i++) {
      const a0 = p.x[i], a1 = h * p.v[i], a2 = h * h * p.a[i] / 2, D = this.x[i] - a0 - a1 - a2, V = h * this.v[i] - a1 - 2 * a2, A = h * h * this.a[i] - 2 * a2;
      const c3 = 10 * D - 4 * V + A / 2, c4 = -15 * D + 7 * V - A, c5 = 6 * D - 3 * V + A / 2;
      out[i] = a0 + s * (a1 + s * (a2 + s * (c3 + s * (c4 + s * c5))));
    }
    return out;
  }
}

export function system(start) {                        // masses and start of an orbit file, in units of R and T
  return { mu: start.m.map(m => m * start.T ** 2 / start.R ** 3), x: start.x.map(c => c / start.R) };
}
