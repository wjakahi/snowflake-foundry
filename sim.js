/**
 * Snowflake Foundry — simulation core.
 *
 * Implements Clifford Reiter's hexagonal cellular automaton for snow
 * crystal growth ("A local cellular model for snow crystal growth", 2005).
 *
 * Each hexagonal cell holds a water amount `s`.
 *   - A cell with s >= 1 is ice (frozen).
 *   - A cell is "receptive" if it is ice or touches ice.
 *   - Each step:
 *       receptive cells:      u = 0,  v = s + gamma   (they keep vapor and gain gamma)
 *       non-receptive cells:  u = s,  v = 0           (their vapor is free to diffuse)
 *       u diffuses:           u' = u + (alpha / 2) * (average of 6 neighbors' u - u)
 *       new water:            s = u' + v
 *   - Cells on the outer rim stay at the background vapor level `beta`.
 *
 * Parameters:
 *   alpha — vapor diffusion rate
 *   beta  — background vapor level
 *   gamma — vapor added from above to receptive cells each step
 *   noise — tiny random variation of the starting vapor (0 = perfectly symmetric)
 *
 * The grid uses axial hex coordinates (q, r) stored in a square array:
 *   index = r * size + q
 * The six neighbours of (q, r) are (q±1, r), (q, r±1), (q+1, r-1), (q-1, r+1).
 *
 * Works in the browser (window.FlakeSim) and in Node (module.exports).
 */
(function (root) {
  'use strict';

  /**
   * Small, fast seeded random number generator so a flake can be regrown exactly.
   * @param {number} seed - any 32-bit integer
   * @returns {function(): number} returns floats in [0, 1)
   */
  function mulberry32(seed) {
    let state = seed >>> 0;
    return function next() {
      state = (state + 0x6d2b79f5) >>> 0;
      let t = state;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  /**
   * Hex distance between the origin and axial offset (dq, dr).
   */
  function hexDistance(dq, dr) {
    return (Math.abs(dq) + Math.abs(dr) + Math.abs(dq + dr)) / 2;
  }

  /**
   * Checks that a parameter object is usable, throwing a clear error if not.
   */
  function validateParams(params) {
    if (!params || typeof params !== 'object') {
      throw new TypeError('Simulation parameters must be an object.');
    }
    const names = ['alpha', 'beta', 'gamma', 'noise'];
    for (const name of names) {
      const value = params[name];
      if (typeof value !== 'number' || !Number.isFinite(value) || value < 0) {
        throw new RangeError('Parameter "' + name + '" must be a finite number >= 0 (got ' + value + ').');
      }
    }
    if (params.beta >= 1) {
      throw new RangeError('Parameter "beta" must be below 1, or the whole sky freezes at once.');
    }
  }

  class Simulation {
    /**
     * @param {number} radius - hex radius of the growth area, in cells
     */
    constructor(radius) {
      if (!Number.isInteger(radius) || radius < 10 || radius > 600) {
        throw new RangeError('Radius must be an integer between 10 and 600.');
      }

      this.radius = radius;
      // Two extra rings: one fixed boundary ring, one spare so neighbour lookups never leave the array.
      this.size = 2 * radius + 5;
      this.center = radius + 2;

      const cellCount = this.size * this.size;
      this.s = new Float32Array(cellCount);
      this.u = new Float32Array(cellCount);
      this.v = new Float32Array(cellCount);
      this.frozen = new Uint8Array(cellCount);
      this.frozenAt = new Int32Array(cellCount);
      this.distance = new Int16Array(cellCount);

      // Neighbour index offsets for the six axial neighbours.
      const n = this.size;
      this.offsets = [1, -1, n, -n, 1 - n, n - 1];

      // Sort cells into the interior (simulated) and the boundary ring (held at beta).
      const interior = [];
      const boundary = [];
      for (let r = 0; r < n; r++) {
        for (let q = 0; q < n; q++) {
          const index = r * n + q;
          const d = hexDistance(q - this.center, r - this.center);
          this.distance[index] = d;
          if (d <= radius) {
            interior.push(index);
          } else if (d === radius + 1) {
            boundary.push(index);
          }
        }
      }
      this.interior = Int32Array.from(interior);
      this.boundary = Int32Array.from(boundary);

      this.params = null;
      this.stepCount = 0;
      this.maxFrozenDistance = 0;
      this.frozenCount = 0;
      this.done = false;
      // Stop once the crystal gets this close to the rim (the rim would start to distort it).
      this.stopDistance = radius - 3;
      this.maxSteps = 60000;
    }

    /**
     * Starts a new crystal.
     * @param {{alpha:number, beta:number, gamma:number, noise:number}} params
     * @param {number} seed - random seed for the starting vapor noise
     */
    reset(params, seed) {
      validateParams(params);
      this.params = {
        alpha: params.alpha,
        beta: params.beta,
        gamma: params.gamma,
        noise: params.noise,
      };
      this.seed = seed >>> 0;

      const random = mulberry32(this.seed);
      const beta = params.beta;

      this.s.fill(0);
      this.u.fill(0);
      this.v.fill(0);
      this.frozen.fill(0);
      this.frozenAt.fill(-1);

      for (let i = 0; i < this.interior.length; i++) {
        const index = this.interior[i];
        const wobble = (random() * 2 - 1) * params.noise;
        this.s[index] = beta * (1 + wobble);
      }
      for (let i = 0; i < this.boundary.length; i++) {
        const index = this.boundary[i];
        this.s[index] = beta;
        this.u[index] = beta;
      }

      // The seed crystal: one frozen cell in the middle.
      const middle = this.center * this.size + this.center;
      this.s[middle] = 1;
      this.frozen[middle] = 1;
      this.frozenAt[middle] = 0;

      this.stepCount = 0;
      this.maxFrozenDistance = 0;
      this.frozenCount = 1;
      this.done = false;
    }

    /**
     * Advances the crystal by one time step. Does nothing once growth has finished.
     */
    step() {
      if (this.done) {
        return;
      }
      if (!this.params) {
        throw new Error('Call reset() before step().');
      }

      const s = this.s;
      const u = this.u;
      const v = this.v;
      const frozen = this.frozen;
      const interior = this.interior;
      const o = this.offsets;
      const gamma = this.params.gamma;
      const halfAlpha = this.params.alpha / 2;

      // Pass 1: split each cell's water into a diffusing part (u) and a fixed part (v).
      for (let i = 0; i < interior.length; i++) {
        const k = interior[i];
        const receptive =
          frozen[k] |
          frozen[k + o[0]] |
          frozen[k + o[1]] |
          frozen[k + o[2]] |
          frozen[k + o[3]] |
          frozen[k + o[4]] |
          frozen[k + o[5]];
        if (receptive) {
          u[k] = 0;
          v[k] = s[k] + gamma;
        } else {
          u[k] = s[k];
          v[k] = 0;
        }
      }

      // Pass 2: diffuse u, recombine, and freeze any cell that reached 1.
      const nextStep = this.stepCount + 1;
      for (let i = 0; i < interior.length; i++) {
        const k = interior[i];
        const neighbourAverage =
          (u[k + o[0]] + u[k + o[1]] + u[k + o[2]] + u[k + o[3]] + u[k + o[4]] + u[k + o[5]]) / 6;
        const water = u[k] + halfAlpha * (neighbourAverage - u[k]) + v[k];
        s[k] = water;

        if (water >= 1 && frozen[k] === 0) {
          frozen[k] = 1;
          this.frozenAt[k] = nextStep;
          this.frozenCount += 1;
          const d = this.distance[k];
          if (d > this.maxFrozenDistance) {
            this.maxFrozenDistance = d;
          }
        }
      }

      this.stepCount = nextStep;
      if (this.maxFrozenDistance >= this.stopDistance || this.stepCount >= this.maxSteps) {
        this.done = true;
      }
    }

    /**
     * How far the crystal has grown toward the rim, from 0 to 1.
     */
    progress() {
      return Math.min(1, this.maxFrozenDistance / this.stopDistance);
    }
  }

  const api = {
    Simulation: Simulation,
    mulberry32: mulberry32,
    hexDistance: hexDistance,
  };

  if (typeof module !== 'undefined' && module.exports) {
    module.exports = api;
  } else {
    root.FlakeSim = api;
  }
})(typeof globalThis !== 'undefined' ? globalThis : this);
