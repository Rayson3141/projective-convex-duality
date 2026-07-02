# Projective convex duality

An interactive, single-page visualization of **Legendre–Fenchel conjugation seen
through projective (homogenized) convex geometry**. It shows, for an *arbitrary*
convex function `f : ℝ → ℝ`, how the conjugate `f*` is the *same* perspective cone
read in a mirror — and why that mirror **is** strong duality (the bipolar /
Fenchel–Moreau theorem).

Everything is static: open `index.html` in a browser and it runs. No build step,
no server, no npm.

## What it shows

- **Section 1 (projective duality) — Pascal ↔ Brianchon.** Where the homogenized,
  normal-vector picture comes from. A toggle applies the polarity with respect to a conic,
  swapping every point with a line: **Pascal** (six points on the conic; opposite sides of
  the hexagon meet in three *collinear* points on the Pascal line) becomes **Brianchon**
  (six tangent lines; the three diagonals joining opposite vertices are *concurrent* at the
  Brianchon point). The six conic points are **draggable** — drag any of them around the
  conic and the whole configuration, plus the cone diagram, update live (the theorems hold
  for every arrangement). A second 3D diagram lifts the picture to the cone `x² + y² = z²`:
  each point lifts to a ray, and its dual line `ax + by = 1` is the supporting hyperplane
  through the origin with normal `n = (a, b, −1)` — the same `(slope, −1)` normal Rockafellar
  uses for the epigraph — meeting the slice `z = 1` in that dual line, drawn for all six
  points. Toggling swaps the primal family (blue) with its duals (orange) and highlights the
  active point, its hyperplane, and its dual line in red. This is the same point↔hyperplane
  correspondence the polar cone uses below.
- **Section 2 (3D).** The primal perspective cone `K_f` (blue), the conjugate cone
  `K_{f*}` (green), and the polar cone `K_f^∘` (orange) in one scene. The `μ = 1`
  slice of the green cone draws the curve `epi f*` sitting on `K_{f*}` itself. The map
  `J(λ,x,t) = (−t, x, −λ)` is the reflection across the plane `t = −λ` (translucent
  grey), and it carries the green cone exactly onto the orange one. A contact-slope
  slider draws a point `P` on the green cone, its mirror image `J(P)` on the orange
  cone, the connecting segment (perpendicular to the plane and bisected by it), and a
  **supporting hyperplane** of `K_f` (red) whose normal `n = (−f*, p*, −1)` is exactly
  the polar ray `J(P)` — making "the polar cone = the set of normals to supporting
  hyperplanes" literal. The domain of `f` is adjustable, and an "animate reflection"
  button slides the green cone through the plane.
- **Section 3 (2D) — the bipolar theorem `K → K° → K°° = K`.** An animation builds the
  polar `K°` from `K` as the swept normals of `K`'s supporting hyperplanes, then builds
  the polar of `K°` the same way: the resulting `K°°` lands back exactly on `K`, with the
  returned normals coinciding with `K`'s own edges. Because the polar operation is its own
  inverse, no duality gap can appear — this *is* strong duality `f = f**`.

## Choosing a function

Pick a preset from the dropdown — `½x²` (self-dual), `¼x⁴`, `cosh x`, `eˣ`,
`½x² + |x|` — or type any convex expression in `x` into the custom box and press
**Plot**. Adjust the **domain of f** with the min/max fields. The conjugate is computed
*numerically* as `f*(p) = supᵤ [p·u − f(u)]` over a dense grid on that domain, so no
closed form is needed. Slopes whose supremum runs off the sampled domain are treated as
`f*(p) = +∞` and skipped (this is why `eˣ` only produces a dual cone for `p > 0`).
Convexity of a custom `f` is your responsibility.

## Files

| file | purpose |
|------|---------|
| `index.html` | page structure, CDN libraries, captions |
| `style.css`  | layout and the fixed colour key |
| `app.js`     | all math and Plotly rendering (heavily commented; presets are isolated at the top) |

Libraries are loaded from CDNs at runtime: **Plotly.js** (all plots),
**math.js** (parsing custom `f`), and **MathJax** (typeset captions).

## Run locally

Just open `index.html` in any modern browser. (A network connection is needed the
first time so the CDN libraries load.)

## Deploy on GitHub Pages

1. Create a **public** repository, e.g. `projective-duality`.
2. Put `index.html`, `style.css`, and `app.js` in the repository **root**.
3. Commit and push to the `main` branch.
4. In the repo, go to **Settings → Pages**. Under **Source** choose
   **"Deploy from a branch"**, set **Branch = `main`** and **folder = `/ (root)`**,
   then **Save**.
5. After ~1–2 minutes the site is live at
   `https://<username>.github.io/projective-duality/`.

> A repository named `<username>.github.io` is served at the root
> (`https://<username>.github.io/`) instead of under a subpath.

## Colour key

| colour | meaning |
|--------|---------|
| blue   | `K_f` — primal perspective cone |
| green  | `K_{f*}` — conjugate cone |
| orange | `K_f^∘` — polar (dual) cone |
| grey   | mirror plane `t = −λ` |
| red    | supporting / separating hyperplane and its normal |

Colour is used *only* where it carries mathematical meaning; the rest of the page is
deliberately achromatic so the key stays informative.
