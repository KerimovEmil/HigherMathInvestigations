"""
Generate two self-contained interactive HTML explorers in
`lagrange_markov_spectrum/interactive/`:
  1. lagrange_spectrum_explorer.html  — Zoomable full spectrum + Perron CF sandbox + K(N)xK(N) slicer
  2. markov_tree_explorer.html        — Interactive Markov tree + SL_2(Z) & quadratic form inspector

Zero external server or CDN required: all precomputed mathematical datasets and
Canvas/JS rendering logic are embedded directly into each standalone HTML file.

Run from the repository root:
    python3 -m lagrange_markov_spectrum.src.generate_interactive
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List

from .lagrange_spectrum import (
    FREIMAN_CONSTANT,
    cantor_sumset_intervals,
    compute_periodic_spectrum,
)
from .markov_tree import (
    format_cf_compact,
    generate_markov_tree,
    markov_numbers_up_to,
)

INTERACTIVE_DIR = Path(__file__).resolve().parent.parent / "interactive"


def _build_spectrum_payload() -> Dict[str, Any]:
    """Precompute spectrum points and Cantor sets for embedding in HTML."""
    pts = compute_periodic_spectrum(
        specs=(((1, 2), 13), ((1, 2, 3), 8), ((1, 2, 3, 4), 6)),
        max_value=5.25,
    )
    # Deduplicate near-identical values slightly only for compact payload while preserving exactness
    markov_ms = markov_numbers_up_to(50000)
    markov_entries = [
        {
            "v": round(math.sqrt(9 * m * m - 4) / m, 10),
            "w": f"Markov m={m}",
            "d": 2 if m > 1 else 1,
            "m": m,
        }
        for m in markov_ms
    ]

    periodic_entries = [
        {
            "v": round(p.value, 10),
            "w": "[" + ",".join(str(x) for x in p.period) + "]",
            "d": p.max_digit,
            "m": None,
        }
        for p in pts
        if p.value >= 3.0
    ]

    cantor_data = {}
    for N, depth in [(2, 5), (3, 4), (4, 3)]:
        info = cantor_sumset_intervals(N, depth)
        cantor_data[str(N)] = {
            "N": N,
            "depth": depth,
            "intervals": [[round(a, 7), round(b, 7)] for a, b in info["cantor_intervals"]],
            "sumset": [[round(a, 7), round(b, 7)] for a, b in info["sumset_intervals"]],
            "gaps": [[round(a, 7), round(b, 7)] for a, b in info["gaps"]],
            "bounds": [round(info["bounds"][0], 7), round(info["bounds"][1], 7)],
            "coverage": round(info["coverage_fraction"] * 100.0, 2),
        }

    return {
        "freiman": round(FREIMAN_CONSTANT, 10),
        "markov": markov_entries,
        "periodic": periodic_entries,
        "cantor": cantor_data,
    }


def _build_markov_tree_payload(max_depth: int = 6) -> Dict[str, Any]:
    """Precompute Markov tree nodes with SL_2(Z) matrices and quadratic forms."""
    nodes = generate_markov_tree(max_depth=max_depth)
    children_map: Dict[int, List[int]] = {n.node_id: [] for n in nodes}
    for n in nodes:
        if n.parent_id is not None:
            children_map[n.parent_id].append(n.node_id)

    serialized = []
    for n in nodes:
        k, ell, A_c, B_c, C_c = n.quadratic_form
        serialized.append(
            {
                "id": n.node_id,
                "parent": n.parent_id,
                "children": children_map[n.node_id],
                "depth": n.depth,
                "path": n.path,
                "triple": list(n.triple),
                "m": n.m,
                "farey": f"{n.farey.numerator}/{n.farey.denominator}",
                "spine": n.spine,
                "L": round(n.lagrange_number, 10),
                "L_sq": f"{n.lagrange_sq.numerator}/{n.lagrange_sq.denominator}",
                "disc": n.discriminant,
                "matrix": [list(n.matrix[0]), list(n.matrix[1])],
                "trace": 3 * n.m,
                "quad_form": {"k": k, "l": ell, "A": A_c, "B": B_c, "C": C_c},
                "alpha_formula": n.alpha_formula_str,
                "alpha_val": round(n.canonical_alpha, 10),
                "cf_word": list(n.cf_word),
                "cf_compact": format_cf_compact(n.cf_word),
            }
        )
    return {"max_depth": max_depth, "nodes": serialized}


SPECTRUM_HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>Lagrange–Markov Spectrum Interactive Explorer</title>
<style>
  :root {
    --bg: #0b1120;
    --panel: #111827;
    --card: #172033;
    --border: #263449;
    --text: #f1f5f9;
    --muted: #94a3b8;
    --gold: #f59e0b;
    --amber: #fb923c;
    --cyan: #38bdf8;
    --violet: #a855f7;
    --emerald: #10b981;
    --coral: #f43f5e;
  }
  * { box-sizing: border-box; }
  body {
    margin: 0;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Inter, sans-serif;
    background: var(--bg);
    color: var(--text);
    line-height: 1.5;
  }
  header {
    padding: 20px 28px 14px;
    border-bottom: 1px solid var(--border);
    background: linear-gradient(180deg, #0f172a 0%, #0b1120 100%);
  }
  header h1 {
    margin: 0 0 4px;
    font-size: 1.45rem;
    letter-spacing: -0.01em;
  }
  header p {
    margin: 0;
    color: var(--muted);
    font-size: 0.92rem;
  }
  .tabs {
    display: flex;
    gap: 8px;
    padding: 12px 28px;
    background: #0d1526;
    border-bottom: 1px solid var(--border);
    flex-wrap: wrap;
  }
  .tab-btn {
    background: var(--card);
    color: var(--muted);
    border: 1px solid var(--border);
    padding: 8px 16px;
    border-radius: 8px;
    cursor: pointer;
    font-weight: 600;
    font-size: 0.9rem;
    transition: all 0.15s ease;
  }
  .tab-btn:hover { color: var(--text); border-color: var(--cyan); }
  .tab-btn.active {
    background: rgba(56, 189, 248, 0.15);
    color: var(--cyan);
    border-color: var(--cyan);
  }
  main { padding: 20px 28px 40px; max-width: 1400px; margin: 0 auto; }
  .panel { display: none; }
  .panel.active { display: block; }
  .card {
    background: var(--panel);
    border: 1px solid var(--border);
    border-radius: 12px;
    padding: 18px 20px;
    margin-bottom: 18px;
  }
  .controls {
    display: flex;
    gap: 8px;
    flex-wrap: wrap;
    align-items: center;
    margin-bottom: 12px;
  }
  button.btn {
    background: var(--card);
    color: var(--text);
    border: 1px solid var(--border);
    padding: 6px 12px;
    border-radius: 7px;
    cursor: pointer;
    font-size: 0.84rem;
    font-weight: 500;
  }
  button.btn:hover { border-color: var(--cyan); color: var(--cyan); }
  button.btn.primary { background: rgba(56, 189, 248, 0.18); border-color: var(--cyan); color: var(--cyan); }
  input[type="text"] {
    background: #0b1120;
    color: var(--text);
    border: 1px solid var(--border);
    border-radius: 7px;
    padding: 7px 12px;
    font-family: ui-monospace, SFMono-Regular, Menlo, monospace;
    font-size: 0.92rem;
    min-width: 240px;
  }
  canvas {
    width: 100%;
    display: block;
    border-radius: 8px;
    background: #0b1120;
    border: 1px solid var(--border);
  }
  .readout {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(210px, 1fr));
    gap: 10px;
    margin-top: 12px;
  }
  .metric {
    background: var(--card);
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 10px 14px;
  }
  .metric .label { font-size: 0.76rem; color: var(--muted); text-transform: uppercase; letter-spacing: 0.04em; }
  .metric .val { font-size: 1.08rem; font-weight: 700; font-family: ui-monospace, monospace; margin-top: 2px; }
  .badge {
    display: inline-block;
    padding: 3px 10px;
    border-radius: 999px;
    font-size: 0.8rem;
    font-weight: 700;
  }
  .badge.hit { background: rgba(16, 185, 129, 0.18); color: var(--emerald); border: 1px solid var(--emerald); }
  .badge.gap { background: rgba(244, 63, 94, 0.18); color: var(--coral); border: 1px solid var(--coral); }
  .so-what {
    border-left: 3px solid var(--cyan);
    padding: 10px 14px;
    background: rgba(56, 189, 248, 0.06);
    border-radius: 0 8px 8px 0;
    color: #cbd5e1;
    font-size: 0.9rem;
    margin-top: 12px;
  }
  .two-col {
    display: grid;
    grid-template-columns: 1.15fr 1fr;
    gap: 18px;
  }
  @media (max-width: 900px) { .two-col { grid-template-columns: 1fr; } }
  table { width: 100%; border-collapse: collapse; font-size: 0.86rem; font-family: ui-monospace, monospace; }
  th, td { padding: 6px 10px; border-bottom: 1px solid var(--border); text-align: left; }
  th { color: var(--muted); font-family: inherit; }
  tr.peak { background: rgba(245, 158, 11, 0.14); color: var(--gold); font-weight: 700; }
</style>
</head>
<body>
<header>
  <h1>Lagrange–Markov Spectrum Interactive Explorer</h1>
  <p>Explore the discrete Markov staircase (&lt; 3), the fractal Cantor transition [3, F], Perron's continued-fraction formula, and the 2D K(N) &times; K(N) geometry behind Hall's Ray.</p>
</header>

<div class="tabs">
  <button class="tab-btn active" data-tab="spectrum">1. Full Lagrange Spectrum</button>
  <button class="tab-btn" data-tab="perron">2. Perron Continued-Fraction Sandbox</button>
  <button class="tab-btn" data-tab="cantor">3. Hall's Ray: K(N) &times; K(N) Slicer</button>
</div>

<main>
  <!-- TAB 1: FULL SPECTRUM -->
  <section id="tab-spectrum" class="panel active">
    <div class="card">
      <div class="controls">
        <span style="color:var(--muted);font-size:0.85rem;margin-right:4px;">Jump to:</span>
        <button class="btn primary" onclick="setRange(2.18, 5.22)">Full [&radic;5, 5.2]</button>
        <button class="btn" onclick="setRange(2.20, 3.02)">Markov Staircase (&lt; 3)</button>
        <button class="btn" onclick="setRange(3.00, 3.36)">Early Cantor Dust [3.0, 3.36]</button>
        <button class="btn" onclick="setRange(3.40, 3.68)">&radic;12 &rarr; &radic;13 Transition</button>
        <button class="btn" onclick="setRange(4.35, 4.65)">Freiman's F &approx; 4.528</button>
        <span style="color:var(--muted);font-size:0.82rem;margin-left:auto;">Scroll to zoom &bull; Drag to pan &bull; Hover points</span>
      </div>
      <canvas id="specCanvas" height="370"></canvas>
      <div class="readout">
        <div class="metric"><div class="label">Visible Window</div><div class="val" id="mWindow">—</div></div>
        <div class="metric"><div class="label">Nearest Computed Point L(&alpha;)</div><div class="val" id="mNearest" style="color:var(--gold)">Hover spectrum</div></div>
        <div class="metric"><div class="label">Periodic Continued Fraction</div><div class="val" id="mWord" style="color:var(--cyan)">—</div></div>
        <div class="metric"><div class="label">Regime</div><div class="val" id="mRegime">—</div></div>
      </div>
      <div class="so-what">
        <strong>What to look for:</strong> Zoom into <code>[3.00, 3.36]</code> to see authentic Cantor dust and wide open gaps where no irrational can have its Lagrange number. Then zoom into <code>[3.40, 3.68]</code>: the <code>{1, 2}</code> alphabet terminates sharply at <code>&radic;12 &approx; 3.4641</code>, and <code>{1, 2, 3}</code> takes over until gaps finally vanish at Freiman's constant <code>F &approx; 4.52783</code>.
      </div>
    </div>
  </section>

  <!-- TAB 2: PERRON SANDBOX -->
  <section id="tab-perron" class="panel">
    <div class="card">
      <div class="controls">
        <label for="cfInput" style="font-size:0.88rem;color:var(--muted);">Periodic CF period:</label>
        <input type="text" id="cfInput" value="2, 2, 1, 1" />
        <button class="btn primary" onclick="runPerron()">Compute Perron Sums</button>
      </div>
      <div class="controls">
        <span style="color:var(--muted);font-size:0.84rem;">Presets:</span>
        <button class="btn" onclick="setCF('1')">&varphi; = [1]</button>
        <button class="btn" onclick="setCF('2')">1+&radic;2 = [2]</button>
        <button class="btn" onclick="setCF('2, 2, 1, 1')">&alpha;&#8325; = [2,2,1,1]</button>
        <button class="btn" onclick="setCF('2, 2, 1, 1, 1, 1')">&alpha;&#8321;&#8323; = [2,2,1&#8308;]</button>
        <button class="btn" onclick="setCF('2, 2, 2, 2, 1, 1')">&alpha;&#8322;&#8329; = [2&#8308;,1&sup2;]</button>
        <button class="btn" onclick="setCF('2, 1')">[2, 1] (&radic;12)</button>
        <button class="btn" onclick="setCF('3')">[3] (&radic;13)</button>
        <button class="btn" onclick="setCF('3, 1, 2')">[3, 1, 2]</button>
        <button class="btn" onclick="setCF('4, 1, 2, 1')">[4, 1, 2, 1]</button>
      </div>
      <div class="two-col">
        <div>
          <canvas id="perronCanvas" height="320"></canvas>
        </div>
        <div>
          <div class="readout" style="margin-top:0;margin-bottom:12px;">
            <div class="metric"><div class="label">Lagrange Number L(&alpha;)</div><div class="val" id="pLagrange" style="color:var(--gold)">—</div></div>
            <div class="metric"><div class="label">Classification</div><div class="val" id="pClass">—</div></div>
          </div>
          <div style="max-height:240px;overflow-y:auto;border:1px solid var(--border);border-radius:8px;">
            <table>
              <thead><tr><th>Shift</th><th>Forward Tail</th><th>Rev. Prefix</th><th>Sum &lambda;</th></tr></thead>
              <tbody id="perronTable"></tbody>
            </table>
          </div>
        </div>
      </div>
      <div class="so-what">
        <strong>What to look for:</strong> Compare <code>[2, 2, 1, 1]</code> (Markov <em>m</em> = 5, <em>L</em> &approx; 2.973 &lt; 3) against <code>[2, 1]</code> (<em>L</em> = &radic;12 &approx; 3.464 &gt; 3). An isolated <code>1</code> between <code>2</code>s makes the reversed prefix <code>[0; 1, 2, ...]</code> large right before a <code>2</code>, pushing the sum past 3!
      </div>
    </div>
  </section>

  <!-- TAB 3: CANTOR SUMSET SLICER -->
  <section id="tab-cantor" class="panel">
    <div class="card">
      <div class="so-what" style="margin-top:0;margin-bottom:14px;">
        <strong>Gauss–Cantor Set Definition:</strong> <code>K(N) = {[0; a₁, a₂, …] &isin; [0, 1] : 1 &le; aᵢ &le; N}</code>.
        For a central digit <code>a₀</code>, future tail <code>x &isin; K(N)</code>, and past tail <code>y &isin; K(N)</code>, Perron's cut is <code>&lambda;₀ = a₀ + x + y</code>.
        Sweeping the 45&deg; diagonal <code>x + y = s</code> across the 2D dust <code>K(N) &times; K(N)</code> tests whether <code>s &isin; S_N = K(N) + K(N)</code>.
        Once <code>S_N</code> is a solid interval of <strong>span &ge; 1</strong> (as for <strong>N = 4</strong>, span &approx; 1.243), integer shifts <code>a₀ + S₄</code> (for <code>a₀ &ge; 5</code>) overlap seamlessly to tile <strong>Hall's Ray</strong>!
      </div>
      <div class="controls">
        <span style="color:var(--muted);font-size:0.88rem;">Alphabet K(N):</span>
        <button class="btn primary" id="btnN2" onclick="selectN(2)">N = 2 (Cantor Dust)</button>
        <button class="btn" id="btnN3" onclick="selectN(3)">N = 3 (Transition)</button>
        <button class="btn" id="btnN4" onclick="selectN(4)">N = 4 (Hall's Ray!)</button>
        <button class="btn" onclick="jumpToGap()" style="margin-left:8px;">Jump to Biggest Gap</button>
      </div>
      <div class="controls">
        <label for="tSlider" style="font-size:0.88rem;color:var(--muted);">Slice value <code>s = x + y</code>:</label>
        <input type="range" id="tSlider" min="0" max="1000" value="500" style="flex:1;min-width:220px;" oninput="drawCantor()" />
        <span id="tValLabel" style="font-family:ui-monospace,monospace;font-weight:700;min-width:74px;">—</span>
        <span id="hitBadge" class="badge hit">—</span>
      </div>
      <div class="two-col">
        <div>
          <canvas id="cantor2dCanvas" height="420"></canvas>
        </div>
        <div>
          <canvas id="cantor1dCanvas" height="170"></canvas>
          <div class="readout" style="margin-top:14px;">
            <div class="metric"><div class="label">Sumset Coverage</div><div class="val" id="cCov">—</div></div>
            <div class="metric"><div class="label">Open Gaps Detected</div><div class="val" id="cGaps">—</div></div>
            <div class="metric"><div class="label">Squares Hit by Ray</div><div class="val" id="cHits">—</div></div>
            <div class="metric"><div class="label">Exact Range &amp; Span</div><div class="val" id="cBounds">—</div></div>
          </div>
          <div class="so-what">
            <strong>Newhouse Thickness &amp; Hall's 1947 Insight:</strong> Drag the slider for <strong>N = 2</strong> and watch the 45&deg; line escape cleanly through empty corridors (<em>GAP!</em>). For <strong>N = 3</strong>, the span exceeds 1 (<code>1.055</code>), yet the dust is slightly too thin so 11 thin corridors still slip through. Switch to <strong>N = 4</strong>: every vertical gap is caught by adjacent horizontal bridges, giving <strong>0 gaps</strong> and <strong>span 1.243 &gt; 1</strong>—guaranteeing Hall's Ray!
          </div>
        </div>
      </div>
    </div>
  </section>
</main>

<script>
const DATA = __PAYLOAD_JSON__;

// Tab switching
document.querySelectorAll('.tab-btn').forEach(btn => {
  btn.addEventListener('click', () => {
    document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
    document.querySelectorAll('.panel').forEach(p => p.classList.remove('active'));
    btn.classList.add('active');
    document.getElementById('tab-' + btn.dataset.tab).classList.add('active');
    if (btn.dataset.tab === 'spectrum') drawSpectrum();
    if (btn.dataset.tab === 'perron') runPerron();
    if (btn.dataset.tab === 'cantor') drawCantor();
  });
});

// ============================================================
// TAB 1: FULL SPECTRUM ZOOM & PAN
// ============================================================
const allPts = [...DATA.markov, ...DATA.periodic].sort((a, b) => a.v - b.v);
let viewMin = 2.18, viewMax = 5.22;
let hoverPt = null;
let isDragging = false, dragStartX = 0, dragStartMin = 0, dragStartMax = 0;

function setRange(lo, hi) {
  viewMin = lo; viewMax = hi;
  drawSpectrum();
}

function resizeCanvas(canvas) {
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  if (rect.width === 0) return null;
  canvas.width = Math.round(rect.width * dpr);
  canvas.height = Math.round(rect.height * dpr);
  const ctx = canvas.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w: rect.width, h: rect.height };
}

function drawSpectrum() {
  const canvas = document.getElementById('specCanvas');
  const r = resizeCanvas(canvas);
  if (!r) return;
  const { ctx, w, h } = r;
  const padL = 92, padR = 20, padT = 34, padB = 42;
  const plotW = w - padL - padR;
  const xOf = v => padL + ((v - viewMin) / (viewMax - viewMin)) * plotW;

  ctx.clearRect(0, 0, w, h);

  // Regime shading
  const shade = (a, b, col) => {
    const x1 = Math.max(padL, xOf(a)), x2 = Math.min(w - padR, xOf(b));
    if (x2 > x1) { ctx.fillStyle = col; ctx.fillRect(x1, padT, x2 - x1, h - padT - padB); }
  };
  shade(2.0, 3.0, 'rgba(245, 158, 11, 0.06)');
  shade(3.0, DATA.freiman, 'rgba(168, 85, 247, 0.06)');
  shade(DATA.freiman, 6.0, 'rgba(16, 185, 129, 0.08)');

  // Bands: Markov (<3), max=2, max=3, max=4
  const bandH = (h - padT - padB) / 4;
  const labels = ['Markov (<3)', 'max a_i <= 2', 'max a_i = 3', 'max a_i = 4'];
  const colors = ['#f59e0b', '#fb923c', '#a855f7', '#10b981'];

  ctx.font = '12px ui-monospace, monospace';
  ctx.fillStyle = '#94a3b8';
  ctx.textAlign = 'right';
  for (let i = 0; i < 4; i++) {
    const yMid = padT + (i + 0.5) * bandH;
    ctx.fillText(labels[i], padL - 10, yMid + 4);
    ctx.strokeStyle = '#1e293b';
    ctx.beginPath(); ctx.moveTo(padL, padT + i * bandH); ctx.lineTo(w - padR, padT + i * bandH); ctx.stroke();
  }

  // Solid continuum base for Hall's Ray [F, inf) on the max a_i = 4 band
  const xF = Math.max(padL, xOf(DATA.freiman));
  const xEnd = w - padR;
  if (xEnd > xF) {
    ctx.fillStyle = 'rgba(16, 185, 129, 0.45)';
    ctx.fillRect(xF, padT + 3 * bandH + 8, xEnd - xF, bandH - 16);
  }

  // Draw ticks
  for (const pt of allPts) {
    if (pt.v < viewMin || pt.v > viewMax) continue;
    const x = xOf(pt.v);
    let band = 0;
    if (pt.m !== null) band = 0;
    else if (pt.d <= 2) band = 1;
    else if (pt.d === 3) band = 2;
    else band = 3;
    const y0 = padT + band * bandH + 8;
    const y1 = padT + (band + 1) * bandH - 8;
    ctx.strokeStyle = colors[band];
    ctx.globalAlpha = pt.m !== null ? 0.92 : 0.65;
    ctx.lineWidth = pt.m !== null ? 1.5 : 1.0;
    ctx.beginPath(); ctx.moveTo(x, y0); ctx.lineTo(x, y1); ctx.stroke();
  }
  ctx.globalAlpha = 1.0;

  // Landmarks
  const marks = [
    [Math.sqrt(5), '√5', '#f59e0b'],
    [Math.sqrt(8), '√8', '#fb923c'],
    [3.0, '3', '#38bdf8'],
    [Math.sqrt(12), '√12', '#e879f9'],
    [Math.sqrt(13), '√13', '#a855f7'],
    [DATA.freiman, 'F ≈ 4.528', '#10b981'],
  ];
  ctx.font = 'bold 11px sans-serif';
  ctx.textAlign = 'center';
  for (const [val, lbl, col] of marks) {
    if (val < viewMin || val > viewMax) continue;
    const x = xOf(val);
    ctx.strokeStyle = col;
    ctx.setLineDash([4, 4]);
    ctx.lineWidth = 1.2;
    ctx.beginPath(); ctx.moveTo(x, padT); ctx.lineTo(x, h - padB); ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = col;
    ctx.fillText(lbl, x, padT - 10);
  }

  // X-axis ticks
  const span = viewMax - viewMin;
  const step = Math.pow(10, Math.floor(Math.log10(span / 6)));
  const niceStep = span / step > 12 ? step * 2 : (span / step < 4 ? step / 2 : step);
  const firstTick = Math.ceil(viewMin / niceStep) * niceStep;
  ctx.fillStyle = '#94a3b8';
  ctx.font = '11px ui-monospace, monospace';
  ctx.textAlign = 'center';
  for (let t = firstTick; t <= viewMax + 1e-9; t += niceStep) {
    const x = xOf(t);
    ctx.strokeStyle = '#334155';
    ctx.beginPath(); ctx.moveTo(x, h - padB); ctx.lineTo(x, h - padB + 5); ctx.stroke();
    const dec = niceStep < 0.005 ? 4 : (niceStep < 0.05 ? 3 : 2);
    ctx.fillText(t.toFixed(dec), x, h - padB + 20);
  }

  // Hover highlight
  if (hoverPt && hoverPt.v >= viewMin && hoverPt.v <= viewMax) {
    const x = xOf(hoverPt.v);
    ctx.strokeStyle = '#ffffff';
    ctx.lineWidth = 1.6;
    ctx.beginPath(); ctx.moveTo(x, padT); ctx.lineTo(x, h - padB); ctx.stroke();
  }

  document.getElementById('mWindow').textContent = `[${viewMin.toFixed(4)}, ${viewMax.toFixed(4)}]`;
}

const specCanvas = document.getElementById('specCanvas');
specCanvas.addEventListener('wheel', e => {
  e.preventDefault();
  const rect = specCanvas.getBoundingClientRect();
  const padL = 92, padR = 20;
  const frac = Math.min(1, Math.max(0, (e.clientX - rect.left - padL) / (rect.width - padL - padR)));
  const center = viewMin + frac * (viewMax - viewMin);
  const zoom = e.deltaY < 0 ? 0.78 : 1.28;
  const newSpan = Math.min(3.5, Math.max(1e-4, (viewMax - viewMin) * zoom));
  viewMin = Math.max(2.1, center - frac * newSpan);
  viewMax = Math.min(5.3, viewMin + newSpan);
  drawSpectrum();
}, { passive: false });

specCanvas.addEventListener('mousedown', e => {
  isDragging = true; dragStartX = e.clientX; dragStartMin = viewMin; dragStartMax = viewMax;
});
window.addEventListener('mouseup', () => { isDragging = false; });
specCanvas.addEventListener('mousemove', e => {
  const rect = specCanvas.getBoundingClientRect();
  const padL = 92, padR = 20, plotW = rect.width - padL - padR;
  if (isDragging) {
    const dx = e.clientX - dragStartX;
    const shift = -(dx / plotW) * (dragStartMax - dragStartMin);
    const span = dragStartMax - dragStartMin;
    viewMin = Math.max(2.1, Math.min(5.3 - span, dragStartMin + shift));
    viewMax = viewMin + span;
    drawSpectrum();
    return;
  }
  const frac = (e.clientX - rect.left - padL) / plotW;
  if (frac < 0 || frac > 1) return;
  const target = viewMin + frac * (viewMax - viewMin);
  // Binary search nearest point
  let lo = 0, hi = allPts.length - 1;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (allPts[mid].v < target) lo = mid + 1; else hi = mid;
  }
  let best = allPts[lo];
  if (lo > 0 && Math.abs(allPts[lo - 1].v - target) < Math.abs(best.v - target)) best = allPts[lo - 1];
  hoverPt = best;
  document.getElementById('mNearest').textContent = best.v.toFixed(8);
  document.getElementById('mWord').textContent = best.w;
  const reg = best.v < 3.0 ? 'Discrete Markov (< 3)' : (best.v < DATA.freiman ? 'Fractal Transition [3, F]' : "Hall's Ray [F, ∞)");
  document.getElementById('mRegime').textContent = reg;
  drawSpectrum();
});

// ============================================================
// TAB 2: PERRON SANDBOX
// ============================================================
function setCF(s) {
  document.getElementById('cfInput').value = s;
  runPerron();
}

function evalPeriodicCF(w) {
  // Multiply [[a, 1], [1, 0]]
  let p = 1, q = 0, r = 0, s = 1;
  for (const a of w) {
    const np = p * a + q, nq = p, nr = r * a + s, ns = r;
    p = np; q = nq; r = nr; s = ns;
  }
  const tr = p + s;
  const det = (w.length % 2 === 1) ? -1 : 1;
  const sd = Math.sqrt(tr * tr - 4 * det);
  return { alpha: ((p - s) + sd) / (2 * r), beta: ((s - p) + sd) / (2 * r) };
}

function runPerron() {
  const raw = document.getElementById('cfInput').value;
  const w = raw.split(/[\s,;]+/).map(x => parseInt(x, 10)).filter(x => Number.isFinite(x) && x >= 1);
  if (!w.length) return;
  const shifts = [];
  let maxL = -1;
  for (let j = 0; j < w.length; j++) {
    const rot = w.slice(j).concat(w.slice(0, j));
    const { alpha, beta } = evalPeriodicCF(rot);
    const sum = alpha + beta;
    if (sum > maxL) maxL = sum;
    shifts.push({ j, rot, alpha, beta, sum });
  }

  document.getElementById('pLagrange').textContent = maxL.toFixed(8);
  const cls = maxL < 3.0 - 1e-9 ? 'Markov Staircase (< 3)' : (maxL < DATA.freiman ? 'Fractal Transition [3, F]' : "Hall's Ray [F, ∞)");
  document.getElementById('pClass').textContent = cls;

  const tbody = document.getElementById('perronTable');
  tbody.innerHTML = shifts.map(s => {
    const isPeak = Math.abs(s.sum - maxL) < 1e-9;
    return `<tr class="${isPeak ? 'peak' : ''}"><td>[${s.rot.join(',')}]</td><td>${s.alpha.toFixed(5)}</td><td>${s.beta.toFixed(5)}</td><td>${s.sum.toFixed(6)}</td></tr>`;
  }).join('');

  // Draw stacked bar chart
  const canvas = document.getElementById('perronCanvas');
  const r = resizeCanvas(canvas);
  if (!r) return;
  const { ctx, w: cw, h: ch } = r;
  ctx.clearRect(0, 0, cw, ch);
  const padL = 46, padR = 18, padT = 28, padB = 40;
  const maxY = Math.max(3.4, maxL * 1.15);
  const yOf = v => ch - padB - (v / maxY) * (ch - padT - padB);

  // Reference lines
  const refLine = (v, lbl, col) => {
    const y = yOf(v);
    ctx.strokeStyle = col; ctx.setLineDash([4, 4]); ctx.lineWidth = 1.2;
    ctx.beginPath(); ctx.moveTo(padL, y); ctx.lineTo(cw - padR, y); ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = col; ctx.font = '11px sans-serif'; ctx.textAlign = 'right';
    ctx.fillText(lbl, cw - padR - 4, y - 4);
  };
  refLine(Math.sqrt(5), '√5', '#f59e0b');
  refLine(3.0, 'L = 3', '#38bdf8');
  if (maxY > DATA.freiman) refLine(DATA.freiman, 'F', '#10b981');

  const n = shifts.length;
  const barSlot = (cw - padL - padR) / n;
  const barW = Math.min(54, barSlot * 0.62);
  for (let i = 0; i < n; i++) {
    const s = shifts[i];
    const cx = padL + (i + 0.5) * barSlot;
    const x0 = cx - barW / 2;
    const isPeak = Math.abs(s.sum - maxL) < 1e-9;

    // Forward tail (bottom)
    const yBase = yOf(0), yMid = yOf(s.alpha), yTop = yOf(s.sum);
    ctx.fillStyle = isPeak ? '#f59e0b' : '#3b82f6';
    ctx.fillRect(x0, yMid, barW, yBase - yMid);
    // Reversed prefix (top)
    ctx.fillStyle = isPeak ? '#fb923c' : '#a855f7';
    ctx.fillRect(x0, yTop, barW, yMid - yTop);

    ctx.fillStyle = isPeak ? '#f59e0b' : '#cbd5e1';
    ctx.font = isPeak ? 'bold 11px ui-monospace, monospace' : '10px ui-monospace, monospace';
    ctx.textAlign = 'center';
    ctx.fillText(s.sum.toFixed(3), cx, yTop - 6);
    ctx.fillStyle = '#94a3b8';
    ctx.fillText(`s${i} (${s.rot[0]})`, cx, ch - padB + 16);
  }
}

// ============================================================
// TAB 3: K(N) x K(N) CANTOR SUMSET SLICER
// ============================================================
let curN = 2;

function selectN(N) {
  curN = N;
  [2, 3, 4].forEach(k => document.getElementById('btnN' + k).classList.toggle('primary', k === N));
  drawCantor();
}

function jumpToGap() {
  const cd = DATA.cantor[String(curN)];
  if (!cd.gaps.length) return;
  let best = cd.gaps[0];
  for (const g of cd.gaps) if (g[1] - g[0] > best[1] - best[0]) best = g;
  const mid = 0.5 * (best[0] + best[1]);
  const [lo, hi] = cd.bounds;
  document.getElementById('tSlider').value = Math.round(((mid - lo) / (hi - lo)) * 1000);
  drawCantor();
}

function drawCantor() {
  const cd = DATA.cantor[String(curN)];
  const [loS, hiS] = cd.bounds;
  const frac = parseInt(document.getElementById('tSlider').value, 10) / 1000;
  const t = loS + frac * (hiS - loS);
  document.getElementById('tValLabel').textContent = t.toFixed(4);

  const ivs = cd.intervals;
  const loC = ivs[0][0], hiC = ivs[ivs.length - 1][1];
  const colorMap = { 2: '#fb923c', 3: '#a855f7', 4: '#10b981' };
  const col = colorMap[curN];

  // 2D Canvas
  const c2 = document.getElementById('cantor2dCanvas');
  const r2 = resizeCanvas(c2);
  if (!r2) return;
  const { ctx, w, h } = r2;
  ctx.clearRect(0, 0, w, h);
  const pad = 38;
  const side = Math.min(w - 2 * pad, h - 2 * pad);
  const ox = (w - side) / 2, oy = (h - side) / 2;
  const mapX = x => ox + ((x - loC) / (hiC - loC)) * side;
  const mapY = y => oy + side - ((y - loC) / (hiC - loC)) * side;

  let hits = 0;
  for (let i = 0; i < ivs.length; i++) {
    const [x0, x1] = ivs[i];
    const px = mapX(x0), pw = Math.max(1.2, mapX(x1) - px);
    for (let j = 0; j < ivs.length; j++) {
      const [y0, y1] = ivs[j];
      const isHit = (x0 + y0 <= t && t <= x1 + y1);
      if (isHit) hits++;
      const py = mapY(y1), ph = Math.max(1.2, mapY(y0) - py);
      ctx.fillStyle = isHit ? '#38bdf8' : col;
      ctx.globalAlpha = isHit ? 1.0 : 0.72;
      ctx.fillRect(px, py, pw, ph);
    }
  }
  ctx.globalAlpha = 1.0;

  // Draw bounding square
  ctx.strokeStyle = '#334155';
  ctx.strokeRect(ox, oy, side, side);

  // Draw diagonal x + y = t clipped to square
  ctx.save();
  ctx.beginPath(); ctx.rect(ox, oy, side, side); ctx.clip();
  ctx.strokeStyle = hits > 0 ? '#38bdf8' : '#f43f5e';
  ctx.lineWidth = 2.2;
  ctx.setLineDash([6, 4]);
  ctx.beginPath();
  ctx.moveTo(mapX(loC), mapY(t - loC));
  ctx.lineTo(mapX(hiC), mapY(t - hiC));
  ctx.stroke();
  ctx.restore();

  // 1D Sumset Canvas
  const c1 = document.getElementById('cantor1dCanvas');
  const r1 = resizeCanvas(c1);
  if (r1) {
    const { ctx: x1, w: w1, h: h1 } = r1;
    x1.clearRect(0, 0, w1, h1);
    const pL = 24, pR = 24;
    const sx = v => pL + ((v - loS) / (hiS - loS)) * (w1 - pL - pR);
    x1.fillStyle = '#94a3b8'; x1.font = '12px sans-serif';
    x1.fillText(`1D Projected Sumset K(${curN}) + K(${curN})`, pL, 26);

    for (const [a, b] of cd.sumset) {
      x1.fillStyle = col;
      x1.fillRect(sx(a), 54, Math.max(1.2, sx(b) - sx(a)), 54);
    }
    for (const [ga, gb] of cd.gaps) {
      x1.fillStyle = 'rgba(244, 63, 94, 0.38)';
      x1.fillRect(sx(ga), 44, Math.max(1.5, sx(gb) - sx(ga)), 74);
    }
    // Current t cursor
    const tx = sx(t);
    x1.strokeStyle = hits > 0 ? '#38bdf8' : '#f43f5e';
    x1.lineWidth = 2.5;
    x1.beginPath(); x1.moveTo(tx, 36); x1.lineTo(tx, 128); x1.stroke();

    x1.fillStyle = '#94a3b8'; x1.font = '11px ui-monospace, monospace';
    x1.fillText(loS.toFixed(3), pL, 148);
    x1.textAlign = 'right';
    x1.fillText(hiS.toFixed(3), w1 - pR, 148);
  }

  const badge = document.getElementById('hitBadge');
  if (hits > 0) {
    badge.className = 'badge hit';
    badge.textContent = `HIT (${hits} squares)`;
  } else {
    badge.className = 'badge gap';
    badge.textContent = 'GAP! Ray misses dust';
  }
  document.getElementById('cCov').textContent = cd.coverage.toFixed(2) + '%';
  document.getElementById('cGaps').textContent = String(cd.gaps.length);
  document.getElementById('cHits').textContent = String(hits);
  document.getElementById('cBounds').textContent = `[${loS.toFixed(3)}, ${hiS.toFixed(3)}] (span ${(hiS - loS).toFixed(3)})`;
}

window.addEventListener('resize', () => {
  drawSpectrum(); runPerron(); drawCantor();
});
drawSpectrum();
</script>
</body>
</html>
"""


MARKOV_TREE_HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>Markov Spanning Tree &amp; SL₂(ℤ) Inspector</title>
<style>
  :root {
    --bg: #0b1120;
    --panel: #111827;
    --card: #172033;
    --border: #263449;
    --text: #f1f5f9;
    --muted: #94a3b8;
    --gold: #f59e0b;
    --cyan: #38bdf8;
    --violet: #a855f7;
    --emerald: #10b981;
  }
  * { box-sizing: border-box; }
  body {
    margin: 0;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Inter, sans-serif;
    background: var(--bg);
    color: var(--text);
    line-height: 1.5;
  }
  header {
    padding: 18px 26px 14px;
    border-bottom: 1px solid var(--border);
    background: linear-gradient(180deg, #0f172a 0%, #0b1120 100%);
  }
  header h1 { margin: 0 0 4px; font-size: 1.4rem; }
  header p { margin: 0; color: var(--muted); font-size: 0.9rem; }
  .layout {
    display: grid;
    grid-template-columns: 1.55fr 1fr;
    gap: 18px;
    padding: 18px 26px 32px;
    max-width: 1460px;
    margin: 0 auto;
  }
  @media (max-width: 980px) { .layout { grid-template-columns: 1fr; } }
  .card {
    background: var(--panel);
    border: 1px solid var(--border);
    border-radius: 12px;
    padding: 16px 18px;
  }
  .toolbar { display: flex; gap: 8px; flex-wrap: wrap; align-items: center; margin-bottom: 12px; }
  button.btn {
    background: var(--card);
    color: var(--text);
    border: 1px solid var(--border);
    padding: 6px 12px;
    border-radius: 7px;
    cursor: pointer;
    font-size: 0.83rem;
    font-weight: 600;
  }
  button.btn:hover, button.btn.active { border-color: var(--cyan); color: var(--cyan); background: rgba(56, 189, 248, 0.14); }
  canvas {
    width: 100%;
    display: block;
    border-radius: 8px;
    background: #0b1120;
    border: 1px solid var(--border);
    cursor: pointer;
  }
  .section-title {
    font-size: 0.76rem;
    color: var(--muted);
    text-transform: uppercase;
    letter-spacing: 0.06em;
    margin: 14px 0 6px;
  }
  .big-m { font-size: 2rem; font-weight: 800; color: var(--gold); font-family: ui-monospace, monospace; }
  .pill {
    display: inline-block;
    padding: 2px 10px;
    border-radius: 999px;
    font-size: 0.78rem;
    font-weight: 700;
    margin-left: 8px;
    vertical-align: middle;
  }
  .math-box {
    background: var(--card);
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 10px 14px;
    font-family: ui-monospace, SFMono-Regular, Menlo, monospace;
    font-size: 0.88rem;
    overflow-x: auto;
  }
  .matrix-grid {
    display: inline-grid;
    grid-template-columns: auto auto;
    gap: 4px 16px;
    border-left: 2px solid var(--cyan);
    border-right: 2px solid var(--cyan);
    padding: 4px 12px;
    border-radius: 4px;
    font-weight: 700;
    color: var(--cyan);
  }
  .stair-bar {
    position: relative;
    height: 18px;
    background: #0b1120;
    border: 1px solid var(--border);
    border-radius: 999px;
    margin: 8px 0 4px;
  }
  .stair-fill {
    height: 100%;
    background: linear-gradient(90deg, var(--gold), var(--cyan));
    border-radius: 999px;
  }
  .jump-btns { display: flex; gap: 8px; flex-wrap: wrap; margin-top: 8px; }
</style>
</head>
<body>
<header>
  <h1>Markov Spanning Tree &amp; SL<sub>2</sub>(&Zopf;) Trace Bridge Inspector</h1>
  <p>Click any Markov triple (a, b, m) to inspect its Vieta jumps, Farey fraction, SL<sub>2</sub>(&Zopf;) matrix with tr(M) = 3m, Markov quadratic form, and canonical continued fraction.</p>
</header>

<div class="layout">
  <div class="card">
    <div class="toolbar">
      <button class="btn active" id="fAll" onclick="setFilter('all')">All Branches</button>
      <button class="btn" id="fFib" onclick="setFilter('fibonacci')">Highlight Fibonacci Spine</button>
      <button class="btn" id="fPell" onclick="setFilter('pell')">Highlight Pell Spine</button>
      <span style="color:var(--muted);font-size:0.8rem;margin-left:auto;">Click any node to inspect</span>
    </div>
    <canvas id="treeCanvas" height="620"></canvas>
  </div>

  <div class="card" id="inspector">
    <div>
      <span class="big-m" id="iM">m = 5</span>
      <span class="pill" id="iSpine">—</span>
    </div>
    <div style="color:var(--muted);font-size:0.88rem;margin-top:2px;" id="iTriple">Triple (1, 2, 5) &bull; Farey 1/2</div>

    <div class="section-title">Lagrange Number L<sub>m</sub> = &radic;(9 &minus; 4/m&sup2;)</div>
    <div class="math-box" id="iLagrange">—</div>
    <div class="stair-bar"><div class="stair-fill" id="iStairFill" style="width:50%"></div></div>
    <div style="display:flex;justify-content:space-between;font-size:0.75rem;color:var(--muted);font-family:ui-monospace,monospace;">
      <span>&radic;5 &approx; 2.236</span><span>3.000 (threshold)</span>
    </div>

    <div class="section-title">SL<sub>2</sub>(&Zopf;) Unimodular Matrix (det = 1, tr = 3m)</div>
    <div class="math-box" id="iMatrix" style="display:flex;align-items:center;gap:16px;flex-wrap:wrap;">—</div>

    <div class="section-title">Markov Quadratic Form &amp; Canonical Irrational &alpha;<sub>m</sub></div>
    <div class="math-box" id="iForm">—</div>

    <div class="section-title">Purely Periodic Continued Fraction</div>
    <div class="math-box" id="iCF" style="color:var(--emerald)">—</div>

    <div class="section-title">Vieta Jump Neighbors (x, y, z) &mapsto; (x, y, 3xy &minus; z)</div>
    <div class="jump-btns" id="iJumps"></div>
  </div>
</div>

<script>
const TREE = __TREE_JSON__;
const byId = Object.fromEntries(TREE.nodes.map(n => [n.id, n]));
let selectedId = 2; // Start at (1, 2, 5)
let filterMode = 'all';

const spineColors = {
  root: '#e2e8f0',
  fibonacci: '#f59e0b',
  pell: '#38bdf8',
  interior: '#a855f7',
};

function setFilter(mode) {
  filterMode = mode;
  ['All', 'Fib', 'Pell'].forEach(k => document.getElementById('f' + k).classList.remove('active'));
  document.getElementById(mode === 'all' ? 'fAll' : (mode === 'fibonacci' ? 'fFib' : 'fPell')).classList.add('active');
  drawTree();
}

function layoutNodes(w, h) {
  const pos = {};
  const topPad = 42, botPad = 36;
  const maxD = TREE.max_depth;
  const dy = (h - topPad - botPad) / maxD;
  pos[0] = { x: w / 2, y: topPad };
  pos[1] = { x: w / 2, y: topPad + dy };
  pos[2] = { x: w / 2, y: topPad + 2 * dy };

  for (const n of TREE.nodes) {
    if (n.depth >= 3) {
      const bits = n.path.slice(2);
      const k = bits.length;
      let idx = 0;
      for (const ch of bits) idx = (idx << 1) + (ch === 'R' ? 1 : 0);
      const frac = (idx + 0.5) / Math.pow(2, k);
      pos[n.id] = { x: 26 + frac * (w - 52), y: topPad + n.depth * dy };
    }
  }
  return pos;
}

let cachedPos = {};

function drawTree() {
  const canvas = document.getElementById('treeCanvas');
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  if (!rect.width) return;
  canvas.width = Math.round(rect.width * dpr);
  canvas.height = Math.round(rect.height * dpr);
  const ctx = canvas.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  const w = rect.width, h = rect.height;

  ctx.clearRect(0, 0, w, h);
  cachedPos = layoutNodes(w, h);

  // Edges
  for (const n of TREE.nodes) {
    if (n.parent === null) continue;
    const p0 = cachedPos[n.parent], p1 = cachedPos[n.id];
    const match = filterMode === 'all' || n.spine === filterMode || n.spine === 'root';
    ctx.strokeStyle = match ? (n.spine === 'interior' ? '#475569' : spineColors[n.spine]) : '#1e293b';
    ctx.lineWidth = match && n.spine !== 'interior' ? 2.2 : 1.1;
    ctx.beginPath(); ctx.moveTo(p0.x, p0.y); ctx.lineTo(p1.x, p1.y); ctx.stroke();
  }

  // Nodes
  for (const n of TREE.nodes) {
    const { x, y } = cachedPos[n.id];
    const isSel = n.id === selectedId;
    const match = filterMode === 'all' || n.spine === filterMode || n.spine === 'root';
    const r = n.depth <= 3 ? 19 : (n.depth === 4 ? 15 : (n.depth === 5 ? 11 : 7.5));
    const col = spineColors[n.spine];

    ctx.beginPath();
    ctx.arc(x, y, isSel ? r + 3 : r, 0, Math.PI * 2);
    ctx.fillStyle = isSel ? col : '#111827';
    ctx.fill();
    ctx.lineWidth = isSel ? 3 : 1.8;
    ctx.strokeStyle = match ? col : '#334155';
    ctx.stroke();

    if (n.depth <= 5 || isSel) {
      ctx.fillStyle = isSel ? '#0b1120' : (match ? col : '#475569');
      ctx.font = `bold ${n.depth <= 3 ? 11 : (n.depth === 4 ? 9.5 : 8)}px ui-monospace, monospace`;
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';
      ctx.fillText(String(n.m), x, y);
    }
  }
}

function selectNode(id) {
  selectedId = id;
  const n = byId[id];
  document.getElementById('iM').textContent = `m = ${n.m}`;
  const sp = document.getElementById('iSpine');
  sp.textContent = n.spine.toUpperCase();
  sp.style.background = spineColors[n.spine] + '22';
  sp.style.color = spineColors[n.spine];
  sp.style.border = `1px solid ${spineColors[n.spine]}`;

  document.getElementById('iTriple').textContent =
    `Triple (${n.triple.join(', ')})  •  Farey ${n.farey}  •  Depth ${n.depth}`;

  document.getElementById('iLagrange').innerHTML =
    `L<sub>${n.m}</sub> = &radic;(${n.L_sq}) = <strong>${n.L.toFixed(8)}</strong><br>` +
    `<span style="color:var(--muted)">Distance to 3: 3 &minus; L<sub>m</sub> = ${(3 - n.L).toExponential(3)}</span>`;

  const pct = Math.min(100, Math.max(2, ((n.L - Math.sqrt(5)) / (3 - Math.sqrt(5))) * 100));
  document.getElementById('iStairFill').style.width = pct.toFixed(2) + '%';

  const [[p, q], [c, s]] = n.matrix;
  document.getElementById('iMatrix').innerHTML =
    `<div class="matrix-grid"><span>${p}</span><span>${q}</span><span>${c}</span><span>${s}</span></div>` +
    `<div>tr(M) = ${p} + ${s} = <strong>${n.trace}</strong> = 3&middot;${n.m}<br>` +
    `<span style="color:var(--muted)">det(M) = ${p * s - q * c}, &Delta; = 9m&sup2;&minus;4 = ${n.disc}</span></div>`;

  const qf = n.quad_form;
  const bSign = qf.B >= 0 ? '+' : '−';
  const cSign = qf.C >= 0 ? '+' : '−';
  document.getElementById('iForm').innerHTML =
    `f<sub>${n.m}</sub>(u,v) = ${qf.A}u&sup2; ${bSign} ${Math.abs(qf.B)}uv ${cSign} ${Math.abs(qf.C)}v&sup2;  (k=${qf.k}, &ell;=${qf.l})<br>` +
    `&alpha;<sub>${n.m}</sub> = <strong>${n.alpha_formula}</strong> &approx; ${n.alpha_val.toFixed(8)}`;

  document.getElementById('iCF').textContent =
    `${n.cf_compact}   (period length ${n.cf_word.length})`;

  const jumps = document.getElementById('iJumps');
  const btns = [];
  if (n.parent !== null) {
    const par = byId[n.parent];
    btns.push(`<button class="btn" onclick="selectNode(${par.id})">&uarr; Parent: m = ${par.m}</button>`);
  }
  for (const cid of n.children) {
    const ch = byId[cid];
    btns.push(`<button class="btn" onclick="selectNode(${ch.id})">&darr; Child: m = ${ch.m}</button>`);
  }
  jumps.innerHTML = btns.join('');
  drawTree();
}

document.getElementById('treeCanvas').addEventListener('click', e => {
  const rect = e.target.getBoundingClientRect();
  const mx = e.clientX - rect.left, my = e.clientY - rect.top;
  let bestId = selectedId, bestD = 1e9;
  for (const n of TREE.nodes) {
    const p = cachedPos[n.id];
    const d = Math.hypot(p.x - mx, p.y - my);
    if (d < bestD && d < 26) { bestD = d; bestId = n.id; }
  }
  selectNode(bestId);
});

window.addEventListener('resize', drawTree);
selectNode(2);
</script>
</body>
</html>
"""


def generate_all() -> None:
    INTERACTIVE_DIR.mkdir(parents=True, exist_ok=True)

    print("Building Lagrange spectrum interactive payload ...")
    spec_payload = _build_spectrum_payload()
    spec_html = SPECTRUM_HTML_TEMPLATE.replace(
        "__PAYLOAD_JSON__", json.dumps(spec_payload, separators=(",", ":"))
    )
    out_spec = INTERACTIVE_DIR / "lagrange_spectrum_explorer.html"
    out_spec.write_text(spec_html, encoding="utf-8")
    print(f"Wrote {out_spec.name} ({out_spec.stat().st_size / 1024:.1f} KB)")

    print("Building Markov tree interactive payload ...")
    tree_payload = _build_markov_tree_payload(max_depth=6)
    tree_html = MARKOV_TREE_HTML_TEMPLATE.replace(
        "__TREE_JSON__", json.dumps(tree_payload, separators=(",", ":"))
    )
    out_tree = INTERACTIVE_DIR / "markov_tree_explorer.html"
    out_tree.write_text(tree_html, encoding="utf-8")
    print(f"Wrote {out_tree.name} ({out_tree.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    generate_all()
