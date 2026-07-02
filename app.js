/* =============================================================================
   Projective convex duality — application logic
   -----------------------------------------------------------------------------
   Coordinates everywhere are (lambda, x, t) = (scaling, base point, height).
   Plotly mapping:  plotX = lambda,  plotY = x,  plotZ = t.

   Pipeline:  f(x) -> numerical f*(p) -> three cones (unions of rays) -> Plotly
   surfaces -> reflection across t = -lambda, plus the supporting hyperplane and
   its normal (which is the polar concept made visible).

   Everything that depends on the chosen function is recomputed in rebuildAll().
   To add a preset, edit the PRESETS array. To change the domain of f, the user
   edits the two domain inputs (handled in applyDomain()).
   ============================================================================ */
'use strict';

/* ======================================================================
   0. FIXED COLOUR KEY  (must match the CSS custom properties in style.css)
   ====================================================================== */
const COLORS = {
  primal: '#2D6CDF', // blue   — K_f
  conj:   '#1FA06A', // green  — K_{f*}
  polar:  '#E08A2B', // orange — K_f^o
  plane:  '#9AA1AE', // grey   — mirror plane t = -lambda
  sep:    '#D23B3B', // red    — supporting / separating hyperplane + normal
  ink:    '#1A1C22',
  muted:  '#5B6170',
  hair:   '#E4E7EE'
};
/* translucent fills for the 2D bipolar wedges */
const FILL = {
  primal: 'rgba(45,108,223,0.16)',
  primal2:'rgba(45,108,223,0.30)',
  polar:  'rgba(224,138,43,0.16)'
};

/* ======================================================================
   1. PRESET FUNCTIONS  (isolated so editing presets is trivial)
   ====================================================================== */
const PRESETS = [
  { id: 'half_sq', tex: 'f(x)=\\tfrac{1}{2}x^{2}',        expr: '0.5*x^2',          note: 'self-dual:  f* = f' },
  { id: 'quartic', tex: 'f(x)=\\tfrac{1}{4}x^{4}',        expr: '0.25*x^4',         note: '' },
  { id: 'cosh',    tex: 'f(x)=\\cosh x',                  expr: 'cosh(x)',          note: '' },
  { id: 'exp',     tex: 'f(x)=e^{x}',                     expr: 'exp(x)',           note: 'f* is finite only for p > 0' },
  { id: 'sqabs',   tex: 'f(x)=\\tfrac{1}{2}x^{2}+|x|',    expr: '0.5*x^2+abs(x)',   note: '' }
];

/* ======================================================================
   2. GRID & GEOMETRY CONSTANTS
   ====================================================================== */
const U_MIN = -3, U_MAX = 3;       // DEFAULT base domain for f (user-adjustable)
const N_U_FINE = 401;              // dense u-grid for the supremum defining f*
const N_U_SURF = 81;               // coarser u-grid for the primal surface/slice
const P_MIN = -4, P_MAX = 4;       // slope grid for f*
const N_P = 161;                   // number of slopes
const LAM_MAX = 3;                 // scaling range [0, LAM_MAX] for the rulings
const N_LAM = 34;                  // number of scaling steps
const T_CAP = 5;                   // clip |t| <= T_CAP
const BOX = 3.3;                   // mask mesh cells whose |lambda| or |x| exceed this
const AX = { lam: [-3, 3], x: [-3, 3], t: [-5, 5] }; // scene axis ranges

/* small helper: evenly spaced array */
function linspace(a, b, n) {
  const out = new Array(n), d = (b - a) / (n - 1);
  for (let i = 0; i < n; i++) out[i] = a + d * i;
  return out;
}

/* ======================================================================
   3. FUNCTION HANDLING  (compile, evaluate, differentiate)
   ====================================================================== */

/* Compile a math.js expression into f(x). Returns {f, ok, error}. */
function compileF(expr) {
  try {
    const code = math.parse(expr).compile();
    const f = (x) => {
      const v = code.evaluate({ x });
      return (typeof v === 'number' && isFinite(v)) ? v : NaN;
    };
    if (!isFinite(f(0)) && !isFinite(f(0.5)) && !isFinite(f(-0.5))) {
      throw new Error('f is not finite on the sample domain');
    }
    return { f, ok: true, error: null };
  } catch (e) {
    return { f: null, ok: false, error: e.message };
  }
}

/* Central finite-difference derivative — works uniformly for every f. */
function deriv(f, x, h) {
  h = h || 1e-3;
  return (f(x + h) - f(x - h)) / (2 * h);
}

/* ----------------------------------------------------------------------
   NUMERICAL CONJUGATE.   f*(p) = sup_u [ p*u - f(u) ]  over u in [uMin,uMax].
   The argmax index is recorded; if it sits at the boundary of the sampled
   domain the supremum is running off the grid, so f*(p) = +infinity and the
   slope is marked invalid (skipped when building cones/slices).
   ---------------------------------------------------------------------- */
function computeConjugate(f, uFine, pGrid) {
  const fU = uFine.map(f);
  const last = uFine.length - 1;
  const out = new Array(pGrid.length);
  for (let k = 0; k < pGrid.length; k++) {
    const p = pGrid[k];
    let best = -Infinity, bi = -1;
    for (let j = 0; j <= last; j++) {
      const val = p * uFine[j] - fU[j];
      if (val > best) { best = val; bi = j; }
    }
    const boundary = (bi <= 0 || bi >= last) || !isFinite(best);
    out[k] = { p, val: best, valid: !boundary, argU: uFine[bi] };
  }
  return out;
}

/* f*(p) for a single slope (used by the contact-slope slider). Returns the
   value, validity, AND the contact point u* = argmax (used to place the
   supporting-hyperplane contact marker). */
function fStarAt(p) {
  const u = S.uFine, f = S.f;
  let best = -Infinity, bi = -1;
  for (let j = 0; j < u.length; j++) {
    const v = p * u[j] - f(u[j]);
    if (v > best) { best = v; bi = j; }
  }
  const boundary = (bi <= 0 || bi >= u.length - 1) || !isFinite(best);
  return { val: best, valid: !boundary, argU: u[bi] };
}

/* ======================================================================
   4. GLOBAL STATE
   ====================================================================== */
const S = {
  presetId: PRESETS[0].id,
  expr: PRESETS[0].expr,
  f: null, fOk: true,
  uMin: U_MIN, uMax: U_MAX,                 // adjustable domain of f
  uSurf: linspace(U_MIN, U_MAX, N_U_SURF),
  uFine: linspace(U_MIN, U_MAX, N_U_FINE),
  pGrid: linspace(P_MIN, P_MAX, N_P),
  lam: linspace(0, LAM_MAX, N_LAM),
  conj: [],
  pStar: 1.0,                               // contact slope (Diagram 1)
  projMode: 'pascal',                       // Section 1 toggle: 'pascal' | 'brianchon'
  projTh: null,                             // six conic-point angles (radians, draggable)
  projHi: 0,                                // highlighted point index in the cone diagram
  proj: null,                               // cached projective configuration
  show: { Kf: true, Kfs: true, Kpo: true, plane: true, slices: true, segment: true, hyper: true },
  animating: false,                         // Diagram-1 reflection morph
  bipolarRunning: false,                    // Section-2 bipolar animation
  cache: null                               // cached static traces for Diagram 1
};

/* trace indices for Diagram 1 (stable so restyle/animation can target them) */
const TR = {
  KF: 0, KFS: 1, KPO: 2, PLANE: 3,
  SLICE_F: 4, SLICE_G: 5, SLICE_PO: 6,      // blue lambda=1, green mu=1, orange t*=-1
  HPLANE: 7, NORMAL: 8, CONTACT: 9,         // supporting hyperplane + its normal + contact pt
  P: 10, JP: 11, SEG: 12, MID: 13           // reflection pair across the mirror plane
};

/* ======================================================================
   5. PLOTLY TRACE BUILDERS (Diagram 1)
   ====================================================================== */

/* A single-colour parametric surface (constant colorscale -> one flat colour). */
function solidSurface(X, Y, Z, color, opacity) {
  return {
    type: 'surface', x: X, y: Y, z: Z,
    colorscale: [[0, color], [1, color]], showscale: false,
    opacity: opacity, hoverinfo: 'skip',
    lighting: { ambient: 0.82, diffuse: 0.55, specular: 0.06, roughness: 0.95, fresnel: 0.1 },
    lightposition: { x: 120, y: 120, z: 280 },
    contours: { x: { highlight: false }, y: { highlight: false }, z: { highlight: false } }
  };
}

/* Mask t-value to NaN when a mesh cell wanders outside the display box. */
function maskT(px, py, pz) {
  if (!isFinite(pz)) return NaN;
  if (Math.abs(px) > BOX || Math.abs(py) > BOX || Math.abs(pz) > T_CAP + 0.2) return NaN;
  return pz;
}

/* PRIMAL CONE  K_f (blue): rays through (1, u, f(u)). */
function buildPrimalSurface() {
  const u = S.uSurf, lam = S.lam, f = S.f;
  const X = [], Y = [], Z = [];
  for (let i = 0; i < lam.length; i++) {
    const L = lam[i], rx = [], ry = [], rz = [];
    for (let j = 0; j < u.length; j++) {
      const px = L, py = L * u[j], pz = L * f(u[j]);
      rx.push(px); ry.push(py); rz.push(maskT(px, py, pz));
    }
    X.push(rx); Y.push(ry); Z.push(rz);
  }
  return solidSurface(X, Y, Z, COLORS.primal, 0.50);
}

/* Valid conjugate samples (finite f*, interior argmax). */
function validConj() { return S.conj.filter(c => c.valid && isFinite(c.val)); }

/* CONJUGATE CONE K_{f*} (green) and POLAR CONE K_f^o (orange).
   green vertex      = ( mu , mu*p , mu*f*(p) )
   orange = J(green) = ( -mu*f*(p) , mu*p , -mu )    [ J(l,x,t) = (-t,x,-l) ] */
function buildDualSurfaces() {
  const vc = validConj(), lam = S.lam;
  const GX = [], GY = [], GZ = [], OX = [], OY = [], OZ = [];
  for (let i = 0; i < lam.length; i++) {
    const M = lam[i];
    const gx = [], gy = [], gz = [], ox = [], oy = [], oz = [];
    for (let k = 0; k < vc.length; k++) {
      const p = vc[k].p, fs = vc[k].val;
      const Gx = M, Gy = M * p, Gz = M * fs;       // green
      const Ox = -Gz, Oy = Gy, Oz = -Gx;           // orange = J(green)
      gx.push(Gx); gy.push(Gy); gz.push(maskT(Gx, Gy, Gz));
      ox.push(Ox); oy.push(Oy); oz.push(maskT(Ox, Oy, Oz));
    }
    GX.push(gx); GY.push(gy); GZ.push(gz);
    OX.push(ox); OY.push(oy); OZ.push(oz);
  }
  return {
    green: solidSurface(GX, GY, GZ, COLORS.conj, 0.52),
    polar: solidSurface(OX, OY, OZ, COLORS.polar, 0.46)
  };
}

/* MIRROR PLANE M = { t = -lambda } : translucent grey, contains the x-axis. */
function buildMirrorPlane() {
  const g = linspace(-3, 3, 2);
  const X = [], Y = [], Z = [];
  for (let i = 0; i < g.length; i++) {
    const rx = [], ry = [], rz = [];
    for (let j = 0; j < g.length; j++) { rx.push(g[i]); ry.push(g[j]); rz.push(-g[i]); }
    X.push(rx); Y.push(ry); Z.push(rz);
  }
  return solidSurface(X, Y, Z, COLORS.plane, 0.22);
}

/* SLICE CURVES (boundaries of the epigraphs, sitting on each cone).
   blue  : lambda = 1 slice of K_f       -> (1, u, f(u))      = boundary of epi f
   green : mu     = 1 slice of K_{f*}     -> (1, p, f*(p))     = boundary of epi f*  (the curve ON K_{f*})
   orange: t*     = -1 slice of K_f^o     -> (-f*(p), p, -1)   = a copy of epi f*    */
function buildSliceF() {
  const u = S.uSurf, f = S.f;
  const x = [], y = [], z = [];
  for (let j = 0; j < u.length; j++) { x.push(1); y.push(u[j]); z.push(f(u[j])); }
  return { type: 'scatter3d', mode: 'lines', x, y, z,
           line: { color: COLORS.primal, width: 6 }, hoverinfo: 'skip' };
}
function buildSliceG() {                       // <-- the curve on K_{f*}
  const vc = validConj();
  const x = [], y = [], z = [];
  for (let k = 0; k < vc.length; k++) { x.push(1); y.push(vc[k].p); z.push(vc[k].val); }
  return { type: 'scatter3d', mode: 'lines', x, y, z,
           line: { color: COLORS.conj, width: 6 }, hoverinfo: 'skip' };
}
function buildSlicePO() {
  const vc = validConj();
  const x = [], y = [], z = [];
  for (let k = 0; k < vc.length; k++) { x.push(-vc[k].val); y.push(vc[k].p); z.push(-1); }
  return { type: 'scatter3d', mode: 'lines', x, y, z,
           line: { color: COLORS.polar, width: 6 }, hoverinfo: 'skip' };
}

/* ----------------------------------------------------------------------
   SUPPORTING HYPERPLANE + NORMAL  (the polar concept, made visible).

   At contact slope p* the supremum touches f at u* = argmax. The vector
       n = (-f*(p*), p*, -1)
   is a NORMAL: the hyperplane { z : <n,z> = 0 } supports K_f (touches it
   along the contact ray through (1,u*,f(u*)), with all of K_f on the
   <n,.> <= 0 side). That same n is exactly a generating ray of the polar
   cone K_f^o (orange) — so the orange cone literally IS the set of normals
   to the supporting hyperplanes of the blue cone.

   The plane equation, with n=(-f*,p*,-1):  -f*.lam + p*.x - t = 0
        =>  t = -f* * lambda + p* * x.
   ---------------------------------------------------------------------- */
function buildSupportPlane(p, fs) {
  const L = linspace(0, 3, 7), Xr = linspace(-3, 3, 13);
  const X = [], Y = [], Z = [];
  for (let i = 0; i < L.length; i++) {
    const lam = L[i], rx = [], ry = [], rz = [];
    for (let j = 0; j < Xr.length; j++) {
      const xx = Xr[j], t = -fs * lam + p * xx;
      rx.push(lam); ry.push(xx);
      rz.push(Math.abs(t) > T_CAP + 0.6 ? NaN : t);  // soft clip so it stays in the box
    }
    X.push(rx); Y.push(ry); Z.push(rz);
  }
  return solidSurface(X, Y, Z, COLORS.sep, 0.16);
}
function emptySurface() {
  return solidSurface([[0, 0], [0, 0]], [[0, 0], [0, 0]], [[NaN, NaN], [NaN, NaN]], COLORS.sep, 0.16);
}
function buildNormalArrow(p, fs) {            // origin -> n = (-f*, p*, -1)
  return { type: 'scatter3d', mode: 'lines+markers',
           x: [0, -fs], y: [0, p], z: [0, -1],
           line: { color: COLORS.sep, width: 5 },
           marker: { size: [0, 5], color: COLORS.sep }, hoverinfo: 'skip' };
}
function buildContact(uStar, f) {             // where the plane touches K_f
  return { type: 'scatter3d', mode: 'markers',
           x: [1], y: [uStar], z: [f(uStar)],
           marker: { size: 5, color: COLORS.sep, symbol: 'x' }, hoverinfo: 'skip' };
}

/* ----------------------------------------------------------------------
   p*-DEPENDENT TRACES (reflection pair + supporting plane/normal/contact).
   Bundled so the slider can restyle them all in one place.
       P    = (1, p*, f*(p*))         green, on K_{f*}
       J(P) = (-f*(p*), p*, -1)       orange, on K_f^o  (= the normal tip n)
   ---------------------------------------------------------------------- */
function buildPStarTraces() {
  const r = fStarAt(S.pStar), f = S.f, p = S.pStar;
  const note = document.getElementById('pStarNote');
  const e3 = () => ({ type: 'scatter3d', mode: 'markers', x: [], y: [], z: [], hoverinfo: 'skip' });
  if (!r.valid || Math.abs(r.val) > T_CAP) {
    note.textContent = 'f*(p*) = +∞ here (sup runs off the domain) — pick a slope with an interior argmax.';
    return { P: e3(), JP: e3(), SEG: e3(), MID: e3(), HPLANE: emptySurface(), NORMAL: e3(), CONTACT: e3() };
  }
  const fs = r.val, uStar = r.argU;
  note.innerHTML = `f*(p*) = ${fs.toFixed(3)}.  Normal n = (−f*, p*, −1) is a ray of K_f° (orange); the red plane supports K_f.`;
  const P  = { type: 'scatter3d', mode: 'markers', x: [1], y: [p], z: [fs],
               marker: { size: 6, color: COLORS.conj, line: { color: '#fff', width: 1 } }, hoverinfo: 'skip' };
  const JP = { type: 'scatter3d', mode: 'markers', x: [-fs], y: [p], z: [-1],
               marker: { size: 6, color: COLORS.polar, line: { color: '#fff', width: 1 } }, hoverinfo: 'skip' };
  const SEG = { type: 'scatter3d', mode: 'lines', x: [1, -fs], y: [p, p], z: [fs, -1],
                line: { color: COLORS.ink, width: 4 }, hoverinfo: 'skip' };
  const MID = { type: 'scatter3d', mode: 'markers', x: [(1 - fs) / 2], y: [p], z: [(fs - 1) / 2],
                marker: { size: 4, color: COLORS.plane }, hoverinfo: 'skip' };
  return { P, JP, SEG, MID, HPLANE: buildSupportPlane(p, fs), NORMAL: buildNormalArrow(p, fs), CONTACT: buildContact(uStar, f) };
}

/* ======================================================================
   6. DIAGRAM 1 — assemble, draw, update
   ====================================================================== */
function scene3DLayout() {
  const axBase = {
    backgroundcolor: 'rgba(250,250,253,1)', gridcolor: '#E4E7EE',
    zerolinecolor: '#C7CCD8', showspikes: false,
    titlefont: { family: 'IBM Plex Mono', size: 14, color: COLORS.muted },
    tickfont: { family: 'IBM Plex Mono', size: 10, color: COLORS.muted }
  };
  return {
    margin: { l: 0, r: 0, t: 0, b: 0 },
    paper_bgcolor: 'rgba(0,0,0,0)',
    showlegend: false,
    scene: {
      xaxis: Object.assign({ title: 'λ', range: AX.lam }, axBase),
      yaxis: Object.assign({ title: 'x', range: AX.x }, axBase),
      zaxis: Object.assign({ title: 't', range: AX.t }, axBase),
      aspectmode: 'cube',
      camera: { eye: { x: 1.85, y: 1.5, z: 1.0 }, center: { x: 0, y: 0, z: -0.05 } }
    }
  };
}

/* Rebuild only the static (function-dependent) traces and cache them. */
function rebuildCache() {
  const dual = buildDualSurfaces();
  S.cache = {
    KF: buildPrimalSurface(),
    KFS: dual.green,
    KPO: dual.polar,
    PLANE: buildMirrorPlane(),
    SLICE_F: buildSliceF(),
    SLICE_G: buildSliceG(),
    SLICE_PO: buildSlicePO()
  };
}

/* Compose the full trace list (order must match TR). */
function assembleTraces() {
  const c = S.cache, q = buildPStarTraces();
  const t = [c.KF, c.KFS, c.KPO, c.PLANE, c.SLICE_F, c.SLICE_G, c.SLICE_PO,
             q.HPLANE, q.NORMAL, q.CONTACT, q.P, q.JP, q.SEG, q.MID];
  t[TR.KF].visible       = S.show.Kf;
  t[TR.KFS].visible      = S.show.Kfs;
  t[TR.KPO].visible      = S.show.Kpo;
  t[TR.PLANE].visible    = S.show.plane;
  t[TR.SLICE_F].visible  = S.show.slices;
  t[TR.SLICE_G].visible  = S.show.slices;
  t[TR.SLICE_PO].visible = S.show.slices;
  t[TR.HPLANE].visible   = S.show.hyper;
  t[TR.NORMAL].visible   = S.show.hyper;
  t[TR.CONTACT].visible  = S.show.hyper;
  t[TR.P].visible        = S.show.segment;
  t[TR.JP].visible       = S.show.segment;
  t[TR.SEG].visible      = S.show.segment;
  t[TR.MID].visible      = S.show.segment;
  return t;
}

function drawDiagram1(firstTime) {
  const div = document.getElementById('plot3d');
  const traces = assembleTraces();
  if (firstTime) {
    Plotly.newPlot(div, traces, scene3DLayout(),
      { responsive: true, displaylogo: false,
        modeBarButtonsToRemove: ['toImage', 'resetCameraLastSave3d'] });
  } else {
    Plotly.react(div, traces, scene3DLayout(), { responsive: true, displaylogo: false });
  }
}

/* Update only the p*-dependent traces (cheap: contact-slope slider). */
function updatePStar() {
  const q = buildPStarTraces();
  const div = document.getElementById('plot3d');
  Plotly.restyle(div, {
    x: [q.NORMAL.x, q.CONTACT.x, q.P.x, q.JP.x, q.SEG.x, q.MID.x],
    y: [q.NORMAL.y, q.CONTACT.y, q.P.y, q.JP.y, q.SEG.y, q.MID.y],
    z: [q.NORMAL.z, q.CONTACT.z, q.P.z, q.JP.z, q.SEG.z, q.MID.z]
  }, [TR.NORMAL, TR.CONTACT, TR.P, TR.JP, TR.SEG, TR.MID]);
  Plotly.restyle(div, { x: [q.HPLANE.x], y: [q.HPLANE.y], z: [q.HPLANE.z] }, [TR.HPLANE]);
}

/* ----------------------------------------------------------------------
   ANIMATE REFLECTION: slide the green cone through the plane M onto the
   orange cone. Each vertex travels straight along the plane's normal,
   crossing M at the half-way point — a literal reflection.
   ---------------------------------------------------------------------- */
function animateReflection() {
  if (S.animating || !S.show.Kfs) return;
  S.animating = true;
  const div = document.getElementById('plot3d');
  const vc = validConj(), lam = S.lam;
  const dur = 1700, start = performance.now();
  Plotly.restyle(div, { visible: false }, [TR.KPO]); // hide static orange during morph

  function frame(now) {
    let r = (now - start) / dur;
    const ping = r < 1 ? r : (r < 2 ? 2 - r : 0);
    const e = 0.5 - 0.5 * Math.cos(Math.PI * Math.min(Math.max(ping, 0), 1));
    const X = [], Y = [], Z = [];
    for (let i = 0; i < lam.length; i++) {
      const M = lam[i], rx = [], ry = [], rz = [];
      for (let k = 0; k < vc.length; k++) {
        const p = vc[k].p, fs = vc[k].val;
        const Gx = M, Gy = M * p, Gz = M * fs;
        const Jx = -Gz, Jy = Gy, Jz = -Gx;
        const vx = (1 - e) * Gx + e * Jx;
        const vy = (1 - e) * Gy + e * Jy;
        const vz = (1 - e) * Gz + e * Jz;
        rx.push(vx); ry.push(vy); rz.push(maskT(vx, vy, vz));
      }
      X.push(rx); Y.push(ry); Z.push(rz);
    }
    Plotly.restyle(div, { x: [X], y: [Y], z: [Z] }, [TR.KFS]);
    if (r < 2) {
      requestAnimationFrame(frame);
    } else {
      Plotly.restyle(div, { x: [S.cache.KFS.x], y: [S.cache.KFS.y], z: [S.cache.KFS.z] }, [TR.KFS]);
      Plotly.restyle(div, { visible: S.show.Kpo }, [TR.KPO]);
      S.animating = false;
    }
  }
  requestAnimationFrame(frame);
}

/* ======================================================================
   7. SECTION 2 — BIPOLAR ANIMATION   K  ->  K°  ->  K°° = K
   ----------------------------------------------------------------------
   A 2D cone K = wedge of half-angle ALPHA about +x. Taking the polar twice
   returns K (the bipolar / Fenchel–Moreau theorem = strong duality). The
   animation shows the supporting hyperplanes and their normals sweeping out
   each polar, and that the SECOND polar's normals land exactly on K's edges.

   Angles:  K   = [-a, a]                          (a = ALPHA)
            K°  = [90°+a, 270°-a]   half-width 90-a  (edges ⟂ to K's edges)
            K°° = [-a, a] = K
   ====================================================================== */
const DEG = Math.PI / 180, ALPHA = 35 * DEG;
const ANG = {
  Klo: -ALPHA, Khi: ALPHA,
  Kolo: Math.PI / 2 + ALPHA, Kohi: 3 * Math.PI / 2 - ALPHA
};

function wedgeTrace(aLo, aHi, fill, lw, lc) {
  const R = 30, n = Math.max(2, Math.round(Math.abs(aHi - aLo) / (2 * DEG)));
  const x = [0], y = [0];
  for (let i = 0; i <= n; i++) { const a = aLo + (aHi - aLo) * i / n; x.push(R * Math.cos(a)); y.push(R * Math.sin(a)); }
  x.push(0); y.push(0);
  return { type: 'scatter', mode: 'lines', fill: 'toself', x, y,
           fillcolor: fill, line: { width: lw || 0, color: lc || 'rgba(0,0,0,0)' },
           hoverinfo: 'skip', showlegend: false };
}
function rayTrace(a, color, w) {
  const R = 30;
  return { type: 'scatter', mode: 'lines', x: [0, R * Math.cos(a)], y: [0, R * Math.sin(a)],
           line: { color, width: w || 2.5 }, hoverinfo: 'skip', showlegend: false };
}
function supportLineTrace(phi, color) {       // line through O ⟂ normal n_phi
  const d = phi + Math.PI / 2, L = 16;
  return { type: 'scatter', mode: 'lines',
           x: [-L * Math.cos(d), L * Math.cos(d)], y: [-L * Math.sin(d), L * Math.sin(d)],
           line: { color, width: 2, dash: 'dash' }, hoverinfo: 'skip', showlegend: false };
}
function normalTrace(phi, color, R) {         // normal arrow O -> R*dir(phi)
  R = R || 3.4; const c = Math.cos(phi), s = Math.sin(phi);
  return { type: 'scatter', mode: 'lines+markers', x: [0, R * c], y: [0, R * s],
           line: { color, width: 3 }, marker: { size: [0, 8], color }, hoverinfo: 'skip', showlegend: false };
}
const originDot = () => ({ type: 'scatter', mode: 'markers', x: [0], y: [0],
  marker: { size: 6, color: COLORS.ink }, hoverinfo: 'skip', showlegend: false });

/* phase durations (ms) */
const BP = { A: 900, B: 2200, C: 1100, D: 2200, E: 1700 };
const BP_TOTAL = BP.A + BP.B + BP.C + BP.D + BP.E;

function bipolarFrame(ms) {
  const A = ANG, tr = [];
  let status = '';
  // K is always present (blue)
  tr.push(wedgeTrace(A.Klo, A.Khi, FILL.primal, 2, COLORS.primal));
  tr.push(rayTrace(A.Klo, COLORS.primal)); tr.push(rayTrace(A.Khi, COLORS.primal));

  if (ms <= BP.A) {
    status = 'K — a closed convex cone (blue) with edges $a_1,a_2$.';
  } else if (ms <= BP.A + BP.B) {
    const q = (ms - BP.A) / BP.B, phi = A.Kolo + q * (A.Kohi - A.Kolo);
    tr.push(wedgeTrace(A.Kolo, phi, FILL.polar, 2, COLORS.polar));
    tr.push(supportLineTrace(phi, COLORS.sep));
    tr.push(normalTrace(phi, COLORS.sep));
    status = 'Polar step: each supporting hyperplane of K has a normal $n$ with $\\langle n,x\\rangle\\le0$ on K. These normals sweep out $K^{\\circ}$ (orange).';
  } else if (ms <= BP.A + BP.B + BP.C) {
    tr.push(wedgeTrace(A.Kolo, A.Kohi, FILL.polar, 2, COLORS.polar));
    tr.push(rayTrace(A.Kolo, COLORS.polar)); tr.push(rayTrace(A.Kohi, COLORS.polar));
    status = '$K^{\\circ}$ = polar of K (orange). Its edges are perpendicular to the edges of K.';
  } else if (ms <= BP.A + BP.B + BP.C + BP.D) {
    tr.push(wedgeTrace(A.Kolo, A.Kohi, FILL.polar, 2, COLORS.polar));
    tr.push(rayTrace(A.Kolo, COLORS.polar)); tr.push(rayTrace(A.Kohi, COLORS.polar));
    const q = (ms - (BP.A + BP.B + BP.C)) / BP.D, psi = A.Klo + q * (A.Khi - A.Klo);
    tr.push(wedgeTrace(A.Klo, psi, FILL.primal2, 2, COLORS.primal));
    tr.push(supportLineTrace(psi, COLORS.sep));
    tr.push(normalTrace(psi, COLORS.sep));
    status = 'Polar again: supporting hyperplanes of $K^{\\circ}$ give normals that sweep $K^{\\circ\\circ}$ — watch them land back on K.';
  } else {
    tr.push(wedgeTrace(A.Kolo, A.Kohi, FILL.polar, 2, COLORS.polar));
    tr.push(rayTrace(A.Kolo, COLORS.polar)); tr.push(rayTrace(A.Kohi, COLORS.polar));
    tr.push(wedgeTrace(A.Klo, A.Khi, FILL.primal2, 3, COLORS.primal));
    tr.push(normalTrace(A.Klo, COLORS.sep)); tr.push(normalTrace(A.Khi, COLORS.sep));
    status = '$K^{\\circ\\circ}=K$. The returned normals coincide with K’s own edges — the bipolar theorem, i.e. strong duality.';
  }
  tr.push(originDot());
  return { traces: tr, status };
}

function bipolarLayout() {
  const lay = layout2D('bp', [-5, 5], [-5, 5]);
  lay.margin = { l: 30, r: 30, t: 14, b: 30 };
  lay.xaxis.showticklabels = false; lay.yaxis.showticklabels = false;
  return lay;
}

function drawBipolarFrame(ms, firstTime) {
  const div = document.getElementById('plotBipolar');
  const { traces, status } = bipolarFrame(ms);
  const cfg = { responsive: true, displayModeBar: false };
  if (firstTime) Plotly.newPlot(div, traces, bipolarLayout(), cfg);
  else Plotly.react(div, traces, bipolarLayout(), cfg);
  const st = document.getElementById('bipolarStatus');
  if (st) { st.innerHTML = status; typeset(st); }
}

/* static default before the user presses play: show K and K° together */
function drawBipolarInit() {
  const div = document.getElementById('plotBipolar');
  const A = ANG;
  const tr = [
    wedgeTrace(A.Klo, A.Khi, FILL.primal, 2, COLORS.primal),
    wedgeTrace(A.Kolo, A.Kohi, FILL.polar, 2, COLORS.polar),
    rayTrace(A.Klo, COLORS.primal), rayTrace(A.Khi, COLORS.primal),
    rayTrace(A.Kolo, COLORS.polar), rayTrace(A.Kohi, COLORS.polar),
    originDot()
  ];
  Plotly.newPlot(div, tr, bipolarLayout(), { responsive: true, displayModeBar: false });
  const st = document.getElementById('bipolarStatus');
  st.innerHTML = 'K (blue) and its polar $K^{\\circ}$ (orange). Press play to build $K^{\\circ}$ from K, then $K^{\\circ\\circ}$ from $K^{\\circ}$.';
  typeset(st);
}

function runBipolar() {
  if (S.bipolarRunning) return;
  S.bipolarRunning = true;
  const start = performance.now();
  function step(now) {
    const ms = now - start;
    drawBipolarFrame(Math.min(ms, BP_TOTAL), false);
    if (ms < BP_TOTAL) requestAnimationFrame(step);
    else S.bipolarRunning = false;
  }
  requestAnimationFrame(step);
}

/* ======================================================================
   8. SHARED 2D LAYOUT
   ====================================================================== */
function layout2D(tag, xr, yr) {
  return {
    margin: { l: 42, r: 14, t: 8, b: 36 },
    paper_bgcolor: 'rgba(0,0,0,0)', plot_bgcolor: 'rgba(0,0,0,0)',
    showlegend: false, dragmode: false,
    xaxis: { range: xr, fixedrange: true, zeroline: true, zerolinecolor: '#C7CCD8',
             gridcolor: '#EDEFF4', tickfont: { family: 'IBM Plex Mono', size: 10, color: COLORS.muted } },
    yaxis: { range: yr, fixedrange: true, zeroline: true, zerolinecolor: '#C7CCD8',
             gridcolor: '#EDEFF4', tickfont: { family: 'IBM Plex Mono', size: 10, color: COLORS.muted } }
  };
}

/* ======================================================================
   9. MATHJAX + FUNCTION READOUT
   ====================================================================== */
function typeset(el) {
  if (window.MathJax && MathJax.typesetPromise) MathJax.typesetPromise(el ? [el] : undefined).catch(() => {});
}
function updateFnDisplay(preset, customExpr, note) {
  const disp = document.getElementById('fnDisplay');
  const noteEl = document.getElementById('fnNote');
  if (preset) disp.innerHTML = '$' + preset.tex + '$';
  else disp.innerHTML = '$f(x)=' + '\\texttt{' + customExpr.replace(/[$\\{}]/g, '') + '}$  (custom — f* is numerical)';
  noteEl.textContent = note || '';
  typeset(disp);
}

/* ======================================================================
   10. MASTER REBUILD — recompute everything from S.expr over [uMin,uMax]
   ====================================================================== */
function rebuildAll() {
  const r = compileF(S.expr);
  const errEl = document.getElementById('fnError');
  if (!r.ok) { errEl.textContent = 'Could not parse f(x): ' + r.error; S.fOk = false; return false; }
  errEl.textContent = '';
  S.f = r.f; S.fOk = true;
  S.conj = computeConjugate(S.f, S.uFine, S.pGrid);
  rebuildCache();
  drawDiagram1(false);
  // Section 2 (bipolar) is f-independent — no redraw needed.
  return true;
}

/* ======================================================================
   11. CONTROL WIRING
   ====================================================================== */
function wireControls() {
  // --- function dropdown ---
  const sel = document.getElementById('fnSelect');
  PRESETS.forEach(p => {
    const o = document.createElement('option');
    o.value = p.id; o.textContent = p.expr;
    sel.appendChild(o);
  });
  const custom = document.createElement('option');
  custom.value = 'custom'; custom.textContent = 'custom…'; custom.disabled = true;
  sel.appendChild(custom);
  sel.value = S.presetId;
  sel.addEventListener('change', () => {
    const p = PRESETS.find(q => q.id === sel.value);
    if (!p) return;
    S.presetId = p.id; S.expr = p.expr;
    document.getElementById('customExpr').value = '';
    updateFnDisplay(p, null, p.note);
    rebuildAll();
  });

  // --- custom expression ---
  const box = document.getElementById('customExpr');
  function applyCustom() {
    const expr = box.value.trim();
    if (!expr) return;
    S.expr = expr; S.presetId = 'custom'; sel.value = 'custom';
    updateFnDisplay(null, expr, '');
    rebuildAll();
  }
  document.getElementById('plotBtn').addEventListener('click', applyCustom);
  box.addEventListener('keydown', e => { if (e.key === 'Enter') applyCustom(); });

  // --- adjustable DOMAIN of f ---
  const dMin = document.getElementById('domMin'), dMax = document.getElementById('domMax');
  const dNote = document.getElementById('domNote');
  function applyDomain() {
    let lo = parseFloat(dMin.value), hi = parseFloat(dMax.value);
    if (!isFinite(lo) || !isFinite(hi) || hi - lo < 0.5) {
      dNote.textContent = 'need max − min ≥ 0.5';
      dMin.value = S.uMin; dMax.value = S.uMax;
      return;
    }
    dNote.textContent = '';
    S.uMin = lo; S.uMax = hi;
    S.uSurf = linspace(lo, hi, N_U_SURF);
    S.uFine = linspace(lo, hi, N_U_FINE);
    rebuildAll();
  }
  dMin.addEventListener('change', applyDomain);
  dMax.addEventListener('change', applyDomain);

  // --- contact-slope slider p* ---
  const ps = document.getElementById('pStar');
  ps.addEventListener('input', () => {
    S.pStar = parseFloat(ps.value);
    document.getElementById('pStarVal').textContent = S.pStar.toFixed(2);
    if (!S.animating) updatePStar();
  });

  // --- visibility checkboxes ---
  const map = [
    ['ckKf', 'Kf'], ['ckKfs', 'Kfs'], ['ckKpo', 'Kpo'],
    ['ckPlane', 'plane'], ['ckSlices', 'slices'], ['ckSeg', 'segment'], ['ckHyp', 'hyper']
  ];
  map.forEach(([id, key]) => {
    document.getElementById(id).addEventListener('change', e => {
      S.show[key] = e.target.checked;
      drawDiagram1(false);
    });
  });

  // --- animate reflection (Diagram 1) ---
  document.getElementById('animBtn').addEventListener('click', animateReflection);

  // --- bipolar animation (Section 2) ---
  document.getElementById('bipolarPlay').addEventListener('click', runBipolar);

  // --- projective-duality toggle (Section 3) ---
  document.getElementById('projPascal').addEventListener('click', () => setProjMode('pascal'));
  document.getElementById('projBrianchon').addEventListener('click', () => setProjMode('brianchon'));
}

/* ======================================================================
   11.5  SECTION 3 — PROJECTIVE DUALITY  (Pascal  <->  Brianchon)
   ----------------------------------------------------------------------
   A conic (the unit circle) with six points on it. Pascal: opposite sides
   of the inscribed hexagon meet in three collinear points (the Pascal
   line). Brianchon is its exact polar dual: the six tangent lines form a
   circumscribed hexagon whose three main diagonals concur (the Brianchon
   point). The toggle applies the polarity, swapping every point with a
   line. Diagram (ii) lifts one dual pair to R^3: a point is a ray, its
   dual line is the plane through O whose normal is the dual point.
   ====================================================================== */
const PROJ_DEG = [21, 52, 82, 121, 163, 256];   // default six angles (degrees)
const PROJ_R = 1;
const PROJ_BOX = 2.35;

/* line as [a,b,c] meaning a*x + b*y = c */
function lineThrough(P, Q) { const a = Q[1] - P[1], b = P[0] - Q[0]; return [a, b, a * P[0] + b * P[1]]; }
function meet(L, M) { const d = L[0] * M[1] - M[0] * L[1];
  return [(L[2] * M[1] - M[2] * L[1]) / d, (L[0] * M[2] - M[0] * L[2]) / d]; }
function clipLine(L, B) {
  const [a, b, c] = L, pts = [];
  if (Math.abs(b) > 1e-12) for (const X of [-B, B]) { const y = (c - a * X) / b; if (y >= -B - 1e-9 && y <= B + 1e-9) pts.push([X, y]); }
  if (Math.abs(a) > 1e-12) for (const Y of [-B, B]) { const x = (c - b * Y) / a; if (x >= -B - 1e-9 && x <= B + 1e-9) pts.push([x, Y]); }
  const uniq = [];
  for (const p of pts) if (!uniq.some(q => Math.hypot(q[0] - p[0], q[1] - p[1]) < 1e-6)) uniq.push(p);
  return uniq.slice(0, 2);
}

/* Build the full Pascal + Brianchon configuration from six angles (radians). */
function buildProjGeometry(th) {
  const r = PROJ_R;
  const A = th.map(t => [r * Math.cos(t), r * Math.sin(t)]);
  const s = []; for (let k = 0; k < 6; k++) s.push(lineThrough(A[k], A[(k + 1) % 6]));
  const X = [meet(s[0], s[3]), meet(s[1], s[4]), meet(s[2], s[5])];     // Pascal points
  const pascalLine = lineThrough(X[0], X[1]);
  const t = th.map(a => [Math.cos(a), Math.sin(a), r]);                 // tangent lines
  const V = []; for (let k = 0; k < 6; k++) V.push(meet(t[k], t[(k + 1) % 6])); // Brianchon vertices
  const D = [lineThrough(V[0], V[3]), lineThrough(V[1], V[4]), lineThrough(V[2], V[5])]; // diagonals
  return { r, th, A, s, X, pascalLine, t, V, D, B: meet(D[0], D[1]) };
}
/* Recompute the configuration from the current angles and redraw both diagrams. */
function rebuildProj() {
  S.proj = buildProjGeometry(S.projTh);
  drawProj2d(false);
  drawProjCone(false);
}

/* ---- 2D drawing ---- */
function projConic() {
  const N = 120, x = [], y = [];
  for (let i = 0; i <= N; i++) { const a = 2 * Math.PI * i / N; x.push(Math.cos(a)); y.push(Math.sin(a)); }
  return { type: 'scatter', mode: 'lines', x, y, line: { color: COLORS.ink, width: 1.4 }, hoverinfo: 'skip', showlegend: false };
}
function pascalTraces() {
  const g = S.proj, tr = [projConic()];
  // inscribed hexagon edges (grey = the "lines" dual to Brianchon vertices)
  const hx = [], hy = []; for (let k = 0; k <= 6; k++) { hx.push(g.A[k % 6][0]); hy.push(g.A[k % 6][1]); }
  tr.push({ type: 'scatter', mode: 'lines', x: hx, y: hy, line: { color: COLORS.muted, width: 1.5 }, hoverinfo: 'skip', showlegend: false });
  // dashed extensions of each opposite-side pair out to its meeting point X_j
  const pairs = [[0, 3], [1, 4], [2, 5]];
  for (let j = 0; j < 3; j++) for (const k of pairs[j]) {
    const e0 = g.A[k], e1 = g.A[(k + 1) % 6], Xp = g.X[j];
    const near = Math.hypot(e0[0] - Xp[0], e0[1] - Xp[1]) < Math.hypot(e1[0] - Xp[0], e1[1] - Xp[1]) ? e0 : e1;
    tr.push({ type: 'scatter', mode: 'lines', x: [near[0], Xp[0]], y: [near[1], Xp[1]],
              line: { color: COLORS.muted, width: 1, dash: 'dot' }, hoverinfo: 'skip', showlegend: false });
  }
  // Pascal line (red)
  const pl = clipLine(g.pascalLine, PROJ_BOX);
  if (pl.length === 2) tr.push({ type: 'scatter', mode: 'lines', x: [pl[0][0], pl[1][0]], y: [pl[0][1], pl[1][1]],
    line: { color: COLORS.sep, width: 2.4 }, hoverinfo: 'skip', showlegend: false });
  // three collinear Pascal points (red)
  tr.push({ type: 'scatter', mode: 'markers', x: g.X.map(p => p[0]), y: g.X.map(p => p[1]),
    marker: { size: 9, color: COLORS.sep, symbol: 'diamond', line: { color: '#fff', width: 1 } }, hoverinfo: 'skip', showlegend: false });
  // six points on the conic (blue) + labels
  tr.push({ type: 'scatter', mode: 'markers+text', x: g.A.map(p => p[0]), y: g.A.map(p => p[1]),
    marker: { size: 8, color: COLORS.primal, line: { color: '#fff', width: 1 } },
    text: ['1', '2', '3', '4', '5', '6'], textposition: 'top center',
    textfont: { family: 'IBM Plex Mono', size: 11, color: COLORS.primal }, hoverinfo: 'skip', showlegend: false });
  return tr;
}
function brianchonTraces() {
  const g = S.proj, tr = [projConic()];
  // circumscribed hexagon edges along the six tangent lines (blue = the "points'" duals)
  const vx = [], vy = []; for (let k = 0; k <= 6; k++) { vx.push(g.V[k % 6][0]); vy.push(g.V[k % 6][1]); }
  tr.push({ type: 'scatter', mode: 'lines', x: vx, y: vy, line: { color: COLORS.primal, width: 2 }, hoverinfo: 'skip', showlegend: false });
  // three concurrent diagonals (red)
  for (const [p, q] of [[0, 3], [1, 4], [2, 5]]) tr.push({ type: 'scatter', mode: 'lines',
    x: [g.V[p][0], g.V[q][0]], y: [g.V[p][1], g.V[q][1]], line: { color: COLORS.sep, width: 2.2 }, hoverinfo: 'skip', showlegend: false });
  // Brianchon point (red)
  tr.push({ type: 'scatter', mode: 'markers', x: [g.B[0]], y: [g.B[1]],
    marker: { size: 10, color: COLORS.sep, line: { color: '#fff', width: 1 } }, hoverinfo: 'skip', showlegend: false });
  // hexagon vertices (grey = dual to Pascal sides)
  tr.push({ type: 'scatter', mode: 'markers', x: g.V.map(p => p[0]), y: g.V.map(p => p[1]),
    marker: { size: 7, color: COLORS.muted, line: { color: '#fff', width: 1 } }, hoverinfo: 'skip', showlegend: false });
  // tangency points on the conic (blue) + labels
  tr.push({ type: 'scatter', mode: 'markers+text', x: g.A.map(p => p[0]), y: g.A.map(p => p[1]),
    marker: { size: 6, color: COLORS.primal }, text: ['1', '2', '3', '4', '5', '6'], textposition: 'top center',
    textfont: { family: 'IBM Plex Mono', size: 10, color: COLORS.primal }, hoverinfo: 'skip', showlegend: false });
  return tr;
}
function drawProj2d(firstTime) {
  const div = document.getElementById('plotProj2d');
  const tr = S.projMode === 'pascal' ? pascalTraces() : brianchonTraces();
  const lay = layout2D('pj', [-PROJ_BOX, PROJ_BOX], [-PROJ_BOX, PROJ_BOX]);
  lay.margin = { l: 22, r: 22, t: 8, b: 22 };
  lay.xaxis.showticklabels = false; lay.yaxis.showticklabels = false;
  lay.xaxis.scaleanchor = 'y'; lay.xaxis.scaleratio = 1;
  const cfg = { responsive: true, displayModeBar: false };
  if (firstTime) Plotly.newPlot(div, tr, lay, cfg); else Plotly.react(div, tr, lay, cfg);
  const cap = document.getElementById('proj2dCaption');
  cap.innerHTML = S.projMode === 'pascal'
    ? 'Six points $A_1,\\dots,A_6$ (blue) on a conic; opposite sides of the hexagon (grey) meet in three points (red) that are <strong>collinear</strong> on the Pascal line (red).'
    : 'Six tangent lines (blue) at $A_1,\\dots,A_6$ form a hexagon; the three diagonals joining opposite vertices (grey) are <strong>concurrent</strong> at the Brianchon point (red).';
  typeset(cap);
}

/* ---- 3D drawing: one dual pair lifted to the cone ---- */
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const vnorm = a => Math.hypot(a[0], a[1], a[2]);
const vunit = a => { const n = vnorm(a); return [a[0] / n, a[1] / n, a[2] / n]; };

function projConeSurface() {
  const nz = 28, nt = 48, X = [], Y = [], Z = [];
  for (let i = 0; i < nz; i++) {
    const z = -1.7 + 3.4 * i / (nz - 1), rx = [], ry = [], rz = [];
    for (let j = 0; j < nt; j++) { const a = 2 * Math.PI * j / (nt - 1); rx.push(Math.abs(z) * Math.cos(a)); ry.push(Math.abs(z) * Math.sin(a)); rz.push(z); }
    X.push(rx); Y.push(ry); Z.push(rz);
  }
  return solidSurface(X, Y, Z, COLORS.plane, 0.12);
}
function projSlicePlane() {
  const g = linspace(-1.7, 1.7, 2), X = [], Y = [], Z = [];
  for (let i = 0; i < 2; i++) { const rx = [], ry = [], rz = []; for (let j = 0; j < 2; j++) { rx.push(g[i]); ry.push(g[j]); rz.push(1); } X.push(rx); Y.push(ry); Z.push(rz); }
  return solidSurface(X, Y, Z, COLORS.plane, 0.10);
}
function projSliceCircle() {
  const N = 80, x = [], y = [], z = [];
  for (let i = 0; i <= N; i++) { const a = 2 * Math.PI * i / N; x.push(Math.cos(a)); y.push(Math.sin(a)); z.push(1); }
  return { type: 'scatter3d', mode: 'lines', x, y, z, line: { color: COLORS.ink, width: 3 }, hoverinfo: 'skip' };
}
function projDualPlane(m, color, opacity) {
  let e1 = cross(m, [0, 0, 1]); if (vnorm(e1) < 1e-6) e1 = cross(m, [0, 1, 0]); e1 = vunit(e1);
  const e2 = vunit(cross(m, e1)), L = 1.5, X = [], Y = [], Z = [];
  for (let i = 0; i < 2; i++) {
    const s = -L + 2 * L * i, rx = [], ry = [], rz = [];
    for (let j = 0; j < 2; j++) { const t = -L + 2 * L * j;
      rx.push(s * e1[0] + t * e2[0]); ry.push(s * e1[1] + t * e2[1]); rz.push(s * e1[2] + t * e2[2]); }
    X.push(rx); Y.push(ry); Z.push(rz);
  }
  return solidSurface(X, Y, Z, color, opacity);
}
function projNormalArrow(m, color) {
  const k = 1.3;
  return { type: 'scatter3d', mode: 'lines+markers', x: [0, k * m[0]], y: [0, k * m[1]], z: [0, k * m[2]],
           line: { color, width: 5 }, marker: { size: [0, 4], color }, hoverinfo: 'skip' };
}
function projConeLayout() {
  const axBase = { backgroundcolor: 'rgba(250,250,253,1)', gridcolor: '#E4E7EE', zerolinecolor: '#C7CCD8',
    showspikes: false, range: [-2, 2],
    titlefont: { family: 'IBM Plex Mono', size: 13, color: COLORS.muted },
    tickfont: { family: 'IBM Plex Mono', size: 9, color: COLORS.muted } };
  return {
    margin: { l: 0, r: 0, t: 0, b: 0 }, paper_bgcolor: 'rgba(0,0,0,0)', showlegend: false,
    scene: {
      xaxis: Object.assign({ title: 'x' }, axBase), yaxis: Object.assign({ title: 'y' }, axBase),
      zaxis: Object.assign({ title: 'z' }, axBase), aspectmode: 'cube',
      camera: { eye: { x: 1.7, y: 1.5, z: 0.9 } }
    }
  };
}
function drawProjCone(firstTime) {
  const div = document.getElementById('plotProjCone');
  const g = S.proj, hi = ((S.projHi % 6) + 6) % 6, pascal = (S.projMode === 'pascal');
  const tr = [projConeSurface(), projSlicePlane(), projSliceCircle()];

  // (a) each blue point's dual line lifts to a supporting hyperplane through O
  //     with normal n = (a, b, -1)  — exactly Rockafellar's (slope, -1).
  for (let i = 0; i < 6; i++) {
    const A = g.A[i], m = [A[0], A[1], -1], isHi = (i === hi);
    tr.push(projDualPlane(m, isHi ? COLORS.sep : COLORS.plane, isHi ? 0.20 : 0.05));
  }

  // family colours swap with the toggle: the PRIMAL family is blue + prominent,
  // its DUAL family is orange.  (matches the 2D diagram's colour logic)
  const ptColor = pascal ? COLORS.primal : COLORS.polar;
  const lnColor = pascal ? COLORS.polar  : COLORS.primal;
  const ptBase = pascal ? 7 : 5, ptHi = pascal ? 11 : 8;
  const lnBase = pascal ? 2 : 3, lnHi = pascal ? 4 : 6;

  // (b) the six DUAL LINES  a*x + b*y = 1  (the hyperplane ∩ {z=1}) on the slice
  for (let i = 0; i < 6; i++) {
    const A = g.A[i], d = [-A[1], A[0]], L = 1.9, isHi = (i === hi);
    tr.push({ type: 'scatter3d', mode: 'lines',
      x: [A[0] - L * d[0], A[0] + L * d[0]], y: [A[1] - L * d[1], A[1] + L * d[1]], z: [1, 1],
      line: { color: isHi ? COLORS.sep : lnColor, width: isHi ? lnHi : lnBase }, hoverinfo: 'skip' });
  }

  // (c) the six points A_i on the slice z=1 (+ labels)
  const Px = [], Py = [], Pz = [], pSize = [];
  for (let i = 0; i < 6; i++) { const A = g.A[i]; Px.push(A[0]); Py.push(A[1]); Pz.push(1); pSize.push(i === hi ? ptHi : ptBase); }
  tr.push({ type: 'scatter3d', mode: 'markers+text', x: Px, y: Py, z: Pz,
            marker: { size: pSize, color: ptColor, line: { color: '#fff', width: 1 } },
            text: ['1', '2', '3', '4', '5', '6'], textposition: 'top center',
            textfont: { family: 'IBM Plex Mono', size: 10, color: ptColor }, hoverinfo: 'skip' });

  // (d) the Rockafellar normal n = (a, b, -1) of the active supporting hyperplane
  { const A = g.A[hi]; tr.push(projNormalArrow([A[0], A[1], -1], COLORS.sep)); }
  tr.push({ type: 'scatter3d', mode: 'markers', x: [0], y: [0], z: [0], marker: { size: 3, color: COLORS.ink }, hoverinfo: 'skip' });

  const cfg = { responsive: true, displaylogo: false, modeBarButtonsToRemove: ['toImage', 'resetCameraLastSave3d'] };
  if (firstTime) Plotly.newPlot(div, tr, projConeLayout(), cfg); else Plotly.react(div, tr, projConeLayout(), cfg);

  const st = document.getElementById('projStatus');
  st.innerHTML = pascal
    ? 'Point $\\mapsto$ line: point $A_{' + (hi + 1) + '}$ (blue) lifts to a ray; its dual line $a x+b y=1$ (red) is the supporting hyperplane $\\cap\\,\\{z=1\\}$, normal $n=(a,b,-1)$.'
    : 'Line $\\mapsto$ point: the dual line $a x+b y=1$ (blue) is primal; its pole is the contact point $A_{' + (hi + 1) + '}$ (orange). Normal $n=(a,b,-1)$.';
  typeset(st);
}
function setProjMode(mode) {
  if (S.projMode === mode) return;
  S.projMode = mode;
  document.getElementById('projPascal').classList.toggle('active', mode === 'pascal');
  document.getElementById('projBrianchon').classList.toggle('active', mode === 'brianchon');
  drawProj2d(false);
  drawProjCone(false);
}

/* ---- dragging the six conic points (constrained to the circle) ---- */
function projPixToData(div, clientX, clientY) {
  const fl = div._fullLayout; if (!fl || !fl.xaxis || fl.xaxis._offset == null) return null;
  const bb = div.getBoundingClientRect();
  return [fl.xaxis.p2d(clientX - bb.left - fl.xaxis._offset),
          fl.yaxis.p2d(clientY - bb.top - fl.yaxis._offset)];
}
function wireProjDrag() {
  const div = document.getElementById('plotProj2d');
  let dragIdx = -1, pending = null, raf = 0, lastCone = 0;

  function nearestPoint(dx, dy) {
    let best = -1, bd = 0.42;                       // pick radius in data units
    for (let i = 0; i < 6; i++) {
      const d = Math.hypot(S.proj.A[i][0] - dx, S.proj.A[i][1] - dy);
      if (d < bd) { bd = d; best = i; }
    }
    return best;
  }
  function apply() {
    raf = 0;
    if (dragIdx < 0 || !pending) return;
    S.projTh[dragIdx] = Math.atan2(pending[1], pending[0]);   // snap onto the circle
    S.projHi = dragIdx;
    S.proj = buildProjGeometry(S.projTh);
    drawProj2d(false);
    const now = performance.now();
    if (now - lastCone > 70) { drawProjCone(false); lastCone = now; }  // throttle the 3D redraw
  }
  function onDown(e) {
    const d = projPixToData(div, e.clientX, e.clientY); if (!d) return;
    const i = nearestPoint(d[0], d[1]); if (i < 0) return;
    dragIdx = i; S.projHi = i;
    div.classList.add('grabbing');
    e.preventDefault();
  }
  function onMove(e) {
    if (dragIdx < 0) return;
    const d = projPixToData(div, e.clientX, e.clientY); if (!d) return;
    pending = d;
    if (!raf) raf = requestAnimationFrame(apply);
    e.preventDefault();
  }
  function onUp() {
    if (dragIdx < 0) return;
    dragIdx = -1; div.classList.remove('grabbing');
    drawProjCone(false);                              // final, un-throttled cone redraw
  }
  div.addEventListener('pointerdown', onDown);
  window.addEventListener('pointermove', onMove, { passive: false });
  window.addEventListener('pointerup', onUp);
  window.addEventListener('pointercancel', onUp);
}


function init() {
  wireControls();
  document.getElementById('domMin').value = S.uMin;
  document.getElementById('domMax').value = S.uMax;

  const p0 = PRESETS.find(q => q.id === S.presetId);
  updateFnDisplay(p0, null, p0.note);

  S.f = compileF(S.expr).f;
  S.conj = computeConjugate(S.f, S.uFine, S.pGrid);
  rebuildCache();

  drawDiagram1(true);
  drawBipolarInit();

  S.projTh = PROJ_DEG.map(d => d * Math.PI / 180);
  S.proj = buildProjGeometry(S.projTh);
  drawProj2d(true);
  drawProjCone(true);
  wireProjDrag();

  window.addEventListener('resize', () => {
    ['plot3d', 'plotBipolar', 'plotProj2d', 'plotProjCone'].forEach(id => {
      const d = document.getElementById(id);
      if (d && d.data) Plotly.Plots.resize(d);
    });
  });

  if (window.MathJax && MathJax.startup && MathJax.startup.promise) {
    MathJax.startup.promise.then(() => typeset());
  } else {
    setTimeout(() => typeset(), 400);
  }
}

if (document.readyState === 'loading') {
  document.addEventListener('DOMContentLoaded', init);
} else {
  init();
}
