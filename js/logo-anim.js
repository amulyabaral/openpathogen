/* logo-anim.js — Fluid openpathogen mark animation for active runs.
 *
 * Keeps the logo completely static when idle (zero timers, zero rAF).
 * When setLogoRunning(true) is active, drives:
 *   1. The inline run-status mark (#run-logo)
 *   2. The navbar brand mark (#brand-logo inside #brand-mark)
 *   3. The transparent browser-tab SVG favicon (#site-favicon, throttled ~12 fps,
 *      with a gentle background-tab interval fallback so running tabs stay alive)
 *
 * Geometry matches openpathogen_logo.png (height 240, stroke 56, pill x:240..656).
 * Rendered via an analytical signed-distance field + quadratic-smoothed
 * Marching Squares so edges stay vector-sharp with no SVG filter artifacts.
 */

export const STATIC_LOGO_PATH =
  'M0,120A120,120 0 1,0 240,120A120,120 0 1,0 0,120Z' +
  'M360,0H536A120,120 0 0,1 536,240H360A120,120 0 0,1 360,0Z' +
  'M360,56H536A64,64 0 0,1 536,184H360A64,64 0 0,1 360,56Z';

const STATIC_FAVICON_HREF = 'favicon.svg';
const CYCLE_MS = 3800; // Brisk, fluid loading tempo (full Left -> Inside -> Right -> Inside -> Left)
const START_PHASE = 0.026; // Starts right as the left dot leans into the membrane
const FAVICON_MIN_INTERVAL_MS = 84; // ~12 fps tab favicon updates
const HIDDEN_TICK_MS = 180; // ~5.5 fps fallback when tab is in the background

// ── Math helpers ──

const clamp = (x, a, b) => (x < a ? a : x > b ? b : x);
const lerp = (a, b, t) => a + (b - a) * t;

function smoothstep(e0, e1, x) {
  const t = clamp((x - e0) / (e1 - e0), 0, 1);
  return t * t * (3 - 2 * t);
}

function smootherstep(e0, e1, x) {
  const t = clamp((x - e0) / (e1 - e0), 0, 1);
  return t * t * t * (t * (t * 6 - 15) + 10);
}

function hermite(u0, u1, p0, p1, m0, m1, u) {
  const h = u1 - u0;
  const t = clamp((u - u0) / h, 0, 1);
  const t2 = t * t;
  const t3 = t2 * t;
  return (2 * t3 - 3 * t2 + 1) * p0 +
         (t3 - 2 * t2 + t) * (m0 * h) +
         (-2 * t3 + 3 * t2) * p1 +
         (t3 - t2) * (m1 * h);
}

function dampedOsc(u, u0, amp, decay, freq, phase) {
  if (u <= u0) return 0;
  const dt = u - u0;
  return amp * Math.exp(-decay * dt) * Math.cos(freq * dt + (phase || 0));
}

function smin(a, b, k) {
  if (k <= 0.001) return a < b ? a : b;
  const h = Math.max(k - Math.abs(a - b), 0) / k;
  return Math.min(a, b) - h * h * h * k * (1 / 6);
}

function smax(a, b, k) {
  return -smin(-a, -b, k);
}

// Exact area-preserving capsule radius: pi*r^2 + 4*hl*r = area
const R_EQ = 44.0;
const HL_EQ = 38.0;
const A_INNER_EQ = Math.PI * R_EQ * R_EQ + 4 * R_EQ * HL_EQ;

const R_OUT_EQ = 114.0;
const A_OUTER_EQ = Math.PI * R_OUT_EQ * R_OUT_EQ;

function radiusForArea(hl, area) {
  const h = Math.max(0, hl);
  return (-2 * h + Math.sqrt(4 * h * h + Math.PI * area)) / Math.PI;
}

// Exact C1 turnaround seam constants across u = 1.0 (right) <-> mirror u = 0.0 (left)
const X_SEAM_R = 796.0;
const X_SEAM_L = 896.0 - X_SEAM_R;
const V_SEAM_IN = 195.0;
const Q_SEAM = 0.024;
const DQ_SEAM = -0.60;

function evalHalfState(u) {
  // 1. Elastic curved cell membranes + suspension recoil
  const entryPush = Math.exp(-Math.pow((u - 0.255) / 0.058, 2));
  const entryNeckTug = 6.5 * Math.exp(-Math.pow((u - 0.382) / 0.022, 2));
  const entrySpring = dampedOsc(u, 0.402, -8.2, 17, 50, 0.18) * (1 - smoothstep(0.55, 0.62, u));
  const flexL = 17.5 * entryPush + entryNeckTug + entrySpring;

  const exitStrain = smoothstep(0.640, 0.720, u) * (1 - smoothstep(0.785, 0.855, u));
  const exitPeak = Math.exp(-Math.pow((u - 0.750) / 0.054, 2));
  const exitNeckTug = 8.5 * Math.exp(-Math.pow((u - 0.858) / 0.024, 2));
  const exitSpring = dampedOsc(u, 0.878, -11.8, 13.0, 48, 0.18) * (1 - smoothstep(0.965, 0.996, u));
  const flexR = 13.0 * exitStrain + 8.5 * exitPeak + exitNeckTug + exitSpring;

  const pillDx =
    11.0 * Math.exp(-Math.pow((u - 0.262) / 0.064, 2)) +
    dampedOsc(u, 0.404, -4.5, 17, 42, 0.25) * (1 - smoothstep(0.55, 0.62, u)) +
    12.5 * smoothstep(0.645, 0.730, u) * (1 - smoothstep(0.790, 0.862, u)) +
    3.0 * exitPeak +
    dampedOsc(u, 0.880, -6.6, 13.0, 42, 0.22) * (1 - smoothstep(0.965, 0.996, u));

  // Unbroken constant-speed viscous interior glide
  const U_GLIDE_0 = 0.415;
  const U_GLIDE_1 = 0.618;
  const CX_0 = 400;
  const CX_1 = 496;
  const V_GLIDE = (CX_1 - CX_0) / (U_GLIDE_1 - U_GLIDE_0);

  // 2. Outer left big circle: turnaround tide -> hydrodynamic lean-in -> big-round entry
  let lActive = false, lx = X_SEAM_L, lr = 114, lq = 0, la3 = 0, lk = 16;
  if (u < 0.398) {
    lActive = true;
    if (u < 0.165) {
      lx = hermite(0.0, 0.165, X_SEAM_L, 172, V_SEAM_IN, 330, u);
      lr = 114;
      lq = u < 0.082
        ? hermite(0.0, 0.082, Q_SEAM, -0.058, DQ_SEAM, 0.0, u)
        : hermite(0.082, 0.165, -0.058, 0.054, 0.0, 1.45, u);
      la3 = 0.036 * Math.sin(smoothstep(0.022, 0.160, u) * Math.PI);
      lk = lerp(14, 44, smootherstep(0.085, 0.165, u));
    } else if (u < 0.260) {
      lx = hermite(0.165, 0.260, 172, 206, 330, 290, u);
      lr = lerp(114, 111, smootherstep(0.165, 0.260, u));
      const t = (u - 0.165) / 0.095;
      lq = lerp(0.054, 0.116, Math.sin(t * Math.PI * 0.70));
      la3 = 0;
      lk = 45;
    } else {
      const t = (u - 0.260) / 0.138;
      const e = smootherstep(0, 1, t);
      lx = hermite(0.260, 0.398, 206, 360 + pillDx, 290, 760, u);
      lr = lerp(111, 93, e);
      lq = lerp(0.100, 0.0, smoothstep(0.0, 0.50, t));
      la3 = 0;
      lk = lerp(45, 0, smoothstep(0.30, 0.86, t));
    }
  }

  // 3. Inner volume-preserving pill droplet + traveling capillary ripple + heavy exit resistance
  let inActive = false, xA = 274, xB = 274, ir = 0, taper = 0, waist = 0, waveAmp = 0, wavePhase = 0, ik = 22;
  if (u > 0.262 && u < 0.850) {
    inActive = true;
    if (u < U_GLIDE_0) {
      const t = (u - 0.262) / (U_GLIDE_0 - 0.262);
      const hlAtDetach = HL_EQ + 13.0;
      const cx = hermite(0.262, U_GLIDE_0, 272, CX_0, 250, V_GLIDE, u);
      const hl = hlAtDetach * smootherstep(0.06, 0.90, t);
      const areaFrac = smootherstep(0.0, 0.68, t);
      ir = radiusForArea(hl, A_INNER_EQ) * Math.pow(areaFrac, 0.62);
      xA = cx - hl;
      xB = cx + hl;
      taper = 0.16 * Math.sin(clamp((t - 0.12) / 0.88, 0, 1) * Math.PI);
      waist = 0.095 * Math.sin(clamp((t - 0.48) / 0.52, 0, 1) * Math.PI);
      ik = lerp(34, 24, smootherstep(0.55, 1.0, t));
    } else if (u <= U_GLIDE_1) {
      const t = (u - U_GLIDE_0) / (U_GLIDE_1 - U_GLIDE_0);
      const cx = CX_0 + (CX_1 - CX_0) * t;
      const hl = HL_EQ + dampedOsc(u, U_GLIDE_0, 13.0, 21, 52, 0.0);
      ir = radiusForArea(hl, A_INNER_EQ);
      xA = cx - hl;
      xB = cx + hl;
      taper = dampedOsc(u, U_GLIDE_0, 0.065, 26, 48, 0.35);
      const dt = u - U_GLIDE_0;
      waveAmp = 0.062 * Math.exp(-30 * dt) * Math.sin(Math.min(1, dt / 0.015) * Math.PI * 0.5);
      wavePhase = dt * 54;
      ik = 20;
    } else if (u < 0.696) {
      const t = (u - U_GLIDE_1) / (0.696 - U_GLIDE_1);
      const cx = hermite(U_GLIDE_1, 0.696, CX_1, 548, V_GLIDE, 65, u);
      const hl = lerp(HL_EQ, 21.0, smootherstep(0.05, 1.0, t));
      ir = radiusForArea(hl, A_INNER_EQ);
      xA = cx - hl;
      xB = cx + hl;
      taper = 0.07 * smootherstep(0.20, 1.0, t);
      waist = -0.04 * smootherstep(0.25, 1.0, t);
      ik = lerp(22, 34, smootherstep(0.08, 0.88, t));
    } else if (u < 0.766) {
      const t = (u - 0.696) / (0.766 - 0.696);
      const cx = hermite(0.696, 0.766, 548, 563, 65, 175, u);
      const hl = lerp(21.0, 13.0, Math.sin(t * Math.PI * 0.65));
      ir = radiusForArea(hl, A_INNER_EQ);
      xA = cx - hl;
      xB = cx + hl;
      taper = lerp(0.07, 0.10, Math.sin(t * Math.PI * 0.7));
      waist = -0.06 * Math.sin(t * Math.PI * 0.7);
      ik = 36;
    } else {
      const t = (u - 0.766) / (0.850 - 0.766);
      const e = smootherstep(0, 1, t);
      const cx = hermite(0.766, 0.850, 563, 682, 175, 760, u);
      const hl = lerp(14.5, 4.0, e);
      const rBase = lerp(radiusForArea(14.5, A_INNER_EQ), 32, e);
      ir = rBase * (1 - smoothstep(0.74, 1.0, t));
      xA = cx - hl;
      xB = cx + hl;
      taper = lerp(0.08, 0.16, smoothstep(0.0, 0.50, t)) * (1 - smoothstep(0.50, 1.0, t));
      ik = lerp(36, 0, smoothstep(0.30, 0.78, t));
    }
  }

  // 4. Inner left capillary neck + retracting wall bead
  const innerLeftWallX = 296 + pillDx + flexL * 0.92;
  const inNeck = { active: false, x1: 0, x2: 0, r: 0, k: 22 };
  if (u > 0.345 && u < 0.404) {
    const t = (u - 0.345) / (0.404 - 0.345);
    inNeck.active = true;
    inNeck.x1 = innerLeftWallX - 10;
    inNeck.x2 = Math.max(inNeck.x1 + 2, xA - ir * 0.32);
    inNeck.r = 24 * Math.pow(1 - smootherstep(0.10, 1.0, t), 1.35);
    inNeck.k = lerp(24, 16, t);
  }
  const inBead = { active: false, x: 0, r: 0, k: 16 };
  if (u > 0.370 && u < 0.436) {
    const env = smoothstep(0.370, 0.400, u) * (1 - smootherstep(0.402, 0.436, u));
    inBead.active = true;
    inBead.x = innerLeftWallX + lerp(-8, 10, env);
    inBead.r = 14 * env;
    inBead.k = 16;
  }

  // 5. Outer right exiting body: oblong pill extrusion -> buoyant float -> multi-beat capillary rounding
  const rExit = { active: false, xA: X_SEAM_R, xB: X_SEAM_R, r: 114, q: 0, a3: 0, taper: 0, waist: 0, k: 14, mirrored: false };
  if (u > 0.742) {
    rExit.active = true;
    const outerRightWallX = 656 + pillDx + flexR * 0.92;
    if (u < 0.878) {
      const t = (u - 0.742) / (0.878 - 0.742);
      const areaFrac = smootherstep(0.0, 0.88, t);
      const hl = lerp(10, 50, smootherstep(0.08, 0.92, t));
      const rCur = radiusForArea(hl, A_OUTER_EQ) * Math.pow(areaFrac, 0.58);
      const cx = hermite(0.742, 0.878, outerRightWallX - 54, 805, 300, 290, u);
      rExit.xA = cx - hl;
      rExit.xB = cx + hl;
      rExit.r = rCur;
      rExit.taper = 0.055 * Math.sin(clamp((t - 0.12) / 0.88, 0, 1) * Math.PI);
      rExit.k = lerp(22, 44, smoothstep(0.08, 0.45, t)) * (1 - 0.68 * smoothstep(0.68, 1.0, t));
    } else {
      const t = (u - 0.878) / (1.0 - 0.878);
      const cx = u < 0.928
        ? hermite(0.878, 0.928, 805, 822, 290, 0, u)
        : hermite(0.928, 1.0, 822, X_SEAM_R, 0, -V_SEAM_IN, u);
      const hl = 50 * Math.pow(1 - smootherstep(0.0, 0.48, t), 1.30);
      const rCur = radiusForArea(hl, A_OUTER_EQ);
      const qWave = u < 0.930
        ? hermite(0.878, 0.930, 0.0, 0.108, 0.0, 0.0, u)
        : u < 0.968
          ? hermite(0.930, 0.968, 0.108, -0.062, 0.0, 0.0, u)
          : hermite(0.968, 1.0, -0.062, Q_SEAM, 0.0, DQ_SEAM, u);
      const slosh = dampedOsc(u, 0.878, 0.040, 30, 58, 0.25) *
        smoothstep(0.878, 0.892, u) * (1 - smoothstep(0.960, 0.990, u));
      rExit.xA = cx - hl;
      rExit.xB = cx + hl;
      rExit.r = rCur;
      rExit.q = qWave;
      rExit.a3 = slosh;
      rExit.k = 14;
    }
  }

  // 6. Outer right hourglass capillary neck + retracting wall bead
  const outerRightWallX = 656 + pillDx + flexR * 0.92;
  const outNeck = { active: false, x1: 0, x2: 0, r: 0, k: 32 };
  if (u > 0.808 && u < 0.874) {
    const t = (u - 0.808) / (0.874 - 0.808);
    outNeck.active = true;
    outNeck.x1 = outerRightWallX - 18;
    outNeck.x2 = Math.max(outNeck.x1 + 4, rExit.xA - rExit.r * 0.35);
    outNeck.r = 40 * Math.pow(1 - smootherstep(0.14, 1.0, t), 1.40);
    outNeck.k = lerp(36, 20, t);
  }
  const outBead = { active: false, x: 0, r: 0, k: 16 };
  if (u > 0.846 && u < 0.900) {
    const env = smoothstep(0.846, 0.870, u) * (1 - smootherstep(0.872, 0.900, u));
    outBead.active = true;
    outBead.x = outerRightWallX + lerp(-10, 5, env);
    outBead.r = 12 * env;
    outBead.k = 16;
  }

  return {
    pillDx, flexL, flexR,
    l: { active: lActive, x: lx, r: lr, q: lq, a3: la3, k: lk },
    in: { active: inActive, xA, xB, r: ir, taper, waist, waveAmp, wavePhase, k: ik, mirrored: false },
    inNeck, inBead,
    rExit,
    outNeck, outBead,
  };
}

function mirrorState(st) {
  return {
    pillDx: -st.pillDx,
    flexL: -st.flexR,
    flexR: -st.flexL,
    l: { active: st.l.active, x: 896 - st.l.x, r: st.l.r, q: st.l.q, a3: -st.l.a3, k: st.l.k },
    in: {
      active: st.in.active,
      xA: 896 - st.in.xB,
      xB: 896 - st.in.xA,
      r: st.in.r,
      taper: -st.in.taper,
      waist: st.in.waist,
      waveAmp: st.in.waveAmp,
      wavePhase: st.in.wavePhase,
      k: st.in.k,
      mirrored: true,
    },
    inNeck: { active: st.inNeck.active, x1: 896 - st.inNeck.x2, x2: 896 - st.inNeck.x1, r: st.inNeck.r, k: st.inNeck.k },
    inBead: { active: st.inBead.active, x: 896 - st.inBead.x, r: st.inBead.r, k: st.inBead.k },
    rExit: {
      active: st.rExit.active,
      xA: 896 - st.rExit.xB,
      xB: 896 - st.rExit.xA,
      r: st.rExit.r,
      q: st.rExit.q,
      a3: -st.rExit.a3,
      taper: -st.rExit.taper,
      waist: st.rExit.waist,
      k: st.rExit.k,
      mirrored: true,
    },
    outNeck: { active: st.outNeck.active, x1: 896 - st.outNeck.x2, x2: 896 - st.outNeck.x1, r: st.outNeck.r, k: st.outNeck.k },
    outBead: { active: st.outBead.active, x: 896 - st.outBead.x, r: st.outBead.r, k: st.outBead.k },
  };
}

function evalFullCycle(p) {
  const w = ((p % 1) + 1) % 1;
  return w < 0.5 ? evalHalfState(w * 2) : mirrorState(evalHalfState((w - 0.5) * 2));
}

// ── Signed Distance Field ──

function sdOuterBlob(px, py, cx, r0, q, a3) {
  if (r0 <= 0.5) return 1e5;
  const dx = px - cx;
  const dy = py - 120;
  const d2 = dx * dx + dy * dy;
  if (d2 < 1e-6) return -r0;
  const d = Math.sqrt(d2);
  const c = dx / d;
  const c2 = 2 * c * c - 1;
  const c3 = a3 !== 0 ? c * (4 * c * c - 3) : 0;
  return d - r0 * (1 - q * c2 + a3 * c3);
}

function sdOuterExitPill(px, py, ex) {
  const r = ex.r;
  if (r <= 0.5) return 1e5;
  const lo = ex.xA <= ex.xB ? ex.xA : ex.xB;
  const hi = ex.xA <= ex.xB ? ex.xB : ex.xA;
  const len = hi - lo;
  if (len <= 0.5) return sdOuterBlob(px, py, 0.5 * (lo + hi), r, ex.q, ex.a3 || 0);
  const cx = px < lo ? lo : (px > hi ? hi : px);
  const dx = px - cx;
  const dy = py - 120;
  const d2 = dx * dx + dy * dy;
  const d = d2 > 1e-6 ? Math.sqrt(d2) : 0;
  const s = (cx - lo) / len;
  let mod = 1 + ex.taper * (s * 2 - 1);
  if (ex.waist !== 0) mod -= ex.waist * Math.sin(s * Math.PI);
  if (d > 1e-3) {
    const c = dx / d;
    if (ex.q !== 0) mod -= ex.q * (2 * c * c - 1);
    if (ex.a3) mod += ex.a3 * c * (4 * c * c - 3);
  }
  return d - r * mod;
}

function sdCircle(px, py, cx, r) {
  if (r <= 0.5) return 1e5;
  const dx = px - cx;
  const dy = py - 120;
  return Math.sqrt(dx * dx + dy * dy) - r;
}

function sdNeckCapsule(px, py, x1, x2, r) {
  if (r <= 0.5) return 1e5;
  const lo = x1 <= x2 ? x1 : x2;
  const hi = x1 <= x2 ? x2 : x1;
  const cx = px < lo ? lo : (px > hi ? hi : px);
  const dx = px - cx;
  const dy = py - 120;
  let rLoc = r;
  const len = hi - lo;
  if (len > 4) rLoc = r * (1.22 - 0.52 * Math.sin(((cx - lo) / len) * Math.PI));
  return Math.sqrt(dx * dx + dy * dy) - rLoc;
}

function sdInnerPill(px, py, pIn) {
  const r = pIn.r;
  if (r <= 0.5) return 1e5;
  const lo = pIn.xA <= pIn.xB ? pIn.xA : pIn.xB;
  const hi = pIn.xA <= pIn.xB ? pIn.xB : pIn.xA;
  const cx = px < lo ? lo : (px > hi ? hi : px);
  const dx = px - cx;
  const dy = py - 120;
  let rLoc = r;
  const len = hi - lo;
  if (len > 1) {
    const s = (cx - lo) / len;
    let mod = 1 + pIn.taper * (s * 2 - 1);
    if (pIn.waist !== 0) mod -= pIn.waist * Math.sin(s * Math.PI);
    if (pIn.waveAmp > 0.001) {
      const sTravel = pIn.mirrored ? (1 - s) : s;
      mod += pIn.waveAmp * Math.sin(sTravel * Math.PI * 2.1 - pIn.wavePhase);
    }
    rLoc = r * mod;
  }
  return Math.sqrt(dx * dx + dy * dy) - rLoc;
}

function sdPillCapsule(px, py, radius) {
  const cx = px < 360 ? 360 : (px > 536 ? 536 : px);
  const dx = px - cx;
  const dy = py - 120;
  return Math.sqrt(dx * dx + dy * dy) - radius;
}

function evalSDF(px, py, st) {
  const lx = px - st.pillDx;
  const dyN = (py - 120) / 118;
  const vW = dyN * dyN < 1 ? (1 - dyN * dyN) * (1 - dyN * dyN) : 0;

  let warpX = 0;
  if (lx < 360 && st.flexL !== 0) {
    const u = clamp((360 - lx) / 120, 0, 1);
    warpX = st.flexL * vW * u * u * (3 - 2 * u);
  } else if (lx > 536 && st.flexR !== 0) {
    const u = clamp((lx - 536) / 120, 0, 1);
    warpX = st.flexR * vW * u * u * (3 - 2 * u);
  }

  const wx = lx - warpX;
  const dPillOuter = sdPillCapsule(wx, py, 120);
  const dLumen = sdPillCapsule(wx, py, 64);

  let dExt = dPillOuter;
  if (st.outBead.active && st.outBead.r > 0.5) {
    dExt = smin(dExt, sdCircle(px, py, st.outBead.x, st.outBead.r), st.outBead.k);
  }
  if (st.l.active && st.l.r > 0.5) {
    dExt = smin(dExt, sdOuterBlob(px, py, st.l.x, st.l.r, st.l.q, st.l.a3), st.l.k);
  }
  if (st.rExit.active && st.rExit.r > 0.5) {
    dExt = smin(dExt, sdOuterExitPill(px, py, st.rExit), st.rExit.k);
  }
  if (st.outNeck.active && st.outNeck.r > 0.5) {
    dExt = smin(dExt, sdNeckCapsule(px, py, st.outNeck.x1, st.outNeck.x2, st.outNeck.r), st.outNeck.k);
  }

  const dShell = smax(dExt, -dLumen, 2.5);

  let dFinal = dShell;
  if (st.inBead.active && st.inBead.r > 0.5) {
    const dBSafe = smax(sdCircle(px, py, st.inBead.x, st.inBead.r), dPillOuter + 12.0, 5.0);
    dFinal = smin(dFinal, dBSafe, st.inBead.k);
  }
  if (st.in.active && st.in.r > 0.5) {
    const dInSafe = smax(sdInnerPill(px, py, st.in), dPillOuter + 12.0, 5.0);
    dFinal = smin(dFinal, dInSafe, st.in.k);
  }
  if (st.inNeck.active && st.inNeck.r > 0.5) {
    const dNSafe = smax(sdNeckCapsule(px, py, st.inNeck.x1, st.inNeck.x2, st.inNeck.r), dPillOuter + 12.0, 5.0);
    dFinal = smin(dFinal, dNSafe, st.inNeck.k);
  }
  return dFinal;
}

// ── Zero-GC Marching Squares contour extractor (quadratic Bezier midpoint smoothing) ──

const X0 = -64, Y0 = -28, W = 1024, H = 296;
const NX = 192, NY = 56;
const DX = W / NX, DY = H / NY;
const STRIDE = NX + 1;
const field = new Float32Array((NX + 1) * (NY + 1));
const edgePtId = new Int32Array((NX + 1) * (NY + 1) * 2);
const nextPt = new Int32Array(3072);
const ptX = new Float32Array(3072);
const ptY = new Float32Array(3072);
const visited = new Uint8Array(3072);
const loopBuf = new Int32Array(3072);

const SEG_TABLE = [
  [], [[3, 0]], [[0, 1]], [[3, 1]], [[1, 2]], null, [[0, 2]], [[3, 2]],
  [[2, 3]], [[2, 0]], null, [[2, 1]], [[1, 3]], [[1, 0]], [[0, 3]], [],
];

export function buildLogoPath(phase) {
  const st = evalFullCycle(phase);
  let minX = 192, maxX = 704;
  if (st.l.active) {
    minX = Math.min(minX, st.l.x - st.l.r - 45);
    maxX = Math.max(maxX, st.l.x + st.l.r + 45);
  }
  if (st.rExit.active) {
    minX = Math.min(minX, Math.min(st.rExit.xA, st.rExit.xB) - st.rExit.r - 45);
    maxX = Math.max(maxX, Math.max(st.rExit.xA, st.rExit.xB) + st.rExit.r + 45);
  }
  const iMin = Math.max(0, Math.floor((minX - X0) / DX));
  const iMax = Math.min(NX, Math.ceil((maxX - X0) / DX));

  for (let j = 0; j <= NY; j++) {
    const py = Y0 + j * DY;
    const row = j * STRIDE;
    for (let i = iMin; i <= iMax; i++) {
      field[row + i] = evalSDF(X0 + i * DX, py, st);
    }
  }

  edgePtId.fill(-1);
  let ptCount = 0;

  function getEdgePt(key, x1, y1, v1, x2, y2, v2) {
    let id = edgePtId[key];
    if (id !== -1) return id;
    const denom = v1 - v2;
    const t = Math.abs(denom) > 1e-6 ? clamp(v1 / denom, 0.001, 0.999) : 0.5;
    id = ptCount++;
    ptX[id] = x1 + (x2 - x1) * t;
    ptY[id] = y1 + (y2 - y1) * t;
    nextPt[id] = -1;
    edgePtId[key] = id;
    return id;
  }

  for (let j = 0; j < NY; j++) {
    const y0 = Y0 + j * DY, y1 = y0 + DY;
    const r0 = j * STRIDE, r1 = r0 + STRIDE;
    for (let i = iMin; i < iMax; i++) {
      const vNW = field[r0 + i], vNE = field[r0 + i + 1];
      const vSW = field[r1 + i], vSE = field[r1 + i + 1];
      const idx = (vSW < 0 ? 1 : 0) | (vSE < 0 ? 2 : 0) | (vNE < 0 ? 4 : 0) | (vNW < 0 ? 8 : 0);
      if (idx === 0 || idx === 15) continue;

      let segs = SEG_TABLE[idx];
      if (!segs) {
        const vc = evalSDF(X0 + (i + 0.5) * DX, y0 + 0.5 * DY, st);
        segs = idx === 5
          ? (vc < 0 ? [[3, 2], [1, 0]] : [[3, 0], [1, 2]])
          : (vc < 0 ? [[0, 3], [2, 1]] : [[0, 1], [2, 3]]);
      }

      const x0 = X0 + i * DX, x1 = x0 + DX;
      for (let s = 0; s < segs.length; s++) {
        const eA = segs[s][0], eB = segs[s][1];
        const a = eA === 0 ? getEdgePt(((j + 1) * STRIDE + i) * 2, x0, y1, vSW, x1, y1, vSE)
                : eA === 2 ? getEdgePt((j * STRIDE + i) * 2, x0, y0, vNW, x1, y0, vNE)
                : eA === 3 ? getEdgePt((j * STRIDE + i) * 2 + 1, x0, y0, vNW, x0, y1, vSW)
                :            getEdgePt((j * STRIDE + i + 1) * 2 + 1, x1, y0, vNE, x1, y1, vSE);
        const b = eB === 0 ? getEdgePt(((j + 1) * STRIDE + i) * 2, x0, y1, vSW, x1, y1, vSE)
                : eB === 2 ? getEdgePt((j * STRIDE + i) * 2, x0, y0, vNW, x1, y0, vNE)
                : eB === 3 ? getEdgePt((j * STRIDE + i) * 2 + 1, x0, y0, vNW, x0, y1, vSW)
                :            getEdgePt((j * STRIDE + i + 1) * 2 + 1, x1, y0, vNE, x1, y1, vSE);
        nextPt[a] = b;
      }
    }
  }

  visited.fill(0, 0, ptCount);
  let out = '';
  for (let start = 0; start < ptCount; start++) {
    if (visited[start] || nextPt[start] === -1) continue;
    let n = 0;
    let cur = start;
    while (cur !== -1 && !visited[cur]) {
      visited[cur] = 1;
      loopBuf[n++] = cur;
      cur = nextPt[cur];
    }
    if (n < 3) continue;
    const last = loopBuf[n - 1], first = loopBuf[0];
    const mx0 = (ptX[last] + ptX[first]) * 0.5;
    const my0 = (ptY[last] + ptY[first]) * 0.5;
    out += 'M' + mx0.toFixed(1) + ',' + my0.toFixed(1);
    for (let k = 0; k < n; k++) {
      const c = loopBuf[k];
      const nxt = loopBuf[(k + 1) % n];
      const mx = (ptX[c] + ptX[nxt]) * 0.5;
      const my = (ptY[c] + ptY[nxt]) * 0.5;
      out += 'Q' + ptX[c].toFixed(1) + ',' + ptY[c].toFixed(1) + ' ' + mx.toFixed(1) + ',' + my.toFixed(1);
    }
    out += 'Z';
  }
  return out;
}

// ── Shared runtime controller for navbar, run-status, and live transparent favicon ──

let activeCount = 0;
let rafId = null;
let bgTimerId = null;
let phase = START_PHASE;
let lastFrameMs = null;
let lastFavMs = 0;

function reducedMotion() {
  return typeof window !== 'undefined' &&
    window.matchMedia &&
    window.matchMedia('(prefers-reduced-motion: reduce)').matches;
}

function faviconDataUri(d) {
  const svg =
    "<svg xmlns='http://www.w3.org/2000/svg' viewBox='-64 -392 1024 1024'>" +
    '<style>path{fill:%23000}@media(prefers-color-scheme:dark){path{fill:%23fff}}</style>' +
    "<path fill-rule='evenodd' d='" + d + "'/></svg>";
  return 'data:image/svg+xml;charset=utf-8,' + svg.replace(/ /g, '%20');
}

function applyFrame(d, nowMs, forceFavicon) {
  const brandPath = document.querySelector('#brand-logo path');
  const runPath = document.querySelector('#run-logo path');
  if (brandPath) brandPath.setAttribute('d', d);
  if (runPath) runPath.setAttribute('d', d);

  const fav = document.getElementById('site-favicon');
  if (fav && (forceFavicon || nowMs - lastFavMs >= FAVICON_MIN_INTERVAL_MS)) {
    lastFavMs = nowMs;
    fav.setAttribute('href', faviconDataUri(d));
  }
}

function stepAnimation(forceFavicon) {
  const nowMs = performance.now();
  if (lastFrameMs === null) lastFrameMs = nowMs;
  const dt = clamp(nowMs - lastFrameMs, 0, 220);
  lastFrameMs = nowMs;
  phase = (phase + dt / CYCLE_MS) % 1;
  applyFrame(buildLogoPath(phase), nowMs, forceFavicon);
}

function onRaf() {
  if (activeCount <= 0) return;
  stepAnimation(false);
  rafId = requestAnimationFrame(onRaf);
}

function onVisibilityChange() {
  if (activeCount <= 0) return;
  if (document.hidden) {
    if (rafId !== null) { cancelAnimationFrame(rafId); rafId = null; }
    if (bgTimerId === null) {
      lastFrameMs = performance.now();
      bgTimerId = setInterval(() => {
        if (activeCount > 0 && document.hidden) {
          stepAnimation(true);
        }
      }, HIDDEN_TICK_MS);
    }
  } else {
    if (bgTimerId !== null) { clearInterval(bgTimerId); bgTimerId = null; }
    lastFrameMs = performance.now();
    if (rafId === null) rafId = requestAnimationFrame(onRaf);
  }
}

export function setLogoRunning(on) {
  if (on) {
    activeCount++;
    if (activeCount > 1) return;

    const brandMark = document.getElementById('brand-mark');
    const runPath = document.querySelector('#run-logo path');

    if (reducedMotion()) {
      if (runPath) runPath.setAttribute('d', STATIC_LOGO_PATH);
      return;
    }

    if (brandMark) brandMark.classList.add('is-running');
    phase = START_PHASE;
    const nowMs = performance.now();
    lastFrameMs = nowMs;
    lastFavMs = 0;

    // Paint frame 0 synchronously so the run mark appears immediately on click.
    applyFrame(buildLogoPath(phase), nowMs, true);

    document.addEventListener('visibilitychange', onVisibilityChange);
    if (document.hidden) {
      onVisibilityChange();
    } else {
      rafId = requestAnimationFrame(onRaf);
    }
  } else {
    activeCount = Math.max(0, activeCount - 1);
    if (activeCount > 0) return;

    if (rafId !== null) { cancelAnimationFrame(rafId); rafId = null; }
    if (bgTimerId !== null) { clearInterval(bgTimerId); bgTimerId = null; }
    document.removeEventListener('visibilitychange', onVisibilityChange);

    const brandMark = document.getElementById('brand-mark');
    if (brandMark) brandMark.classList.remove('is-running');

    const brandPath = document.querySelector('#brand-logo path');
    if (brandPath) brandPath.setAttribute('d', STATIC_LOGO_PATH);

    const runPath = document.querySelector('#run-logo path');
    if (runPath) runPath.setAttribute('d', STATIC_LOGO_PATH);

    const fav = document.getElementById('site-favicon');
    if (fav) fav.setAttribute('href', STATIC_FAVICON_HREF);
  }
}
