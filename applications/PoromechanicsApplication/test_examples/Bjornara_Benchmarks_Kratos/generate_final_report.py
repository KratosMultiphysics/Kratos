import os
import pandas as pd

case_dir = os.path.dirname(os.path.abspath(__file__))
parent_dir = os.path.dirname(case_dir)


def _fmt_sci(val, digits=2):
    if abs(val) < 1.0e-18:
        return "0.00"
    exp = int(f"{val:.{digits}e}".split("e")[1])
    mant = val / (10.0 ** exp)
    return rf"{mant:.{digits}f}\times 10^{{{exp}}}"


def _build_check4_rows():
    df4 = pd.read_csv(os.path.join(case_dir, "check4_constitutive_comparison.csv"))
    rows = []
    for _, r in df4.iterrows():
        max_rel = max(r["rel_diff_Sw"], r["rel_diff_krw"], r["rel_diff_krn"])
        rows.append(
            f"    <tr>\n"
            f"      <td>${r['pc_Pa']:.1f}$</td>\n"
            f"      <td>${r['Sw_analytical']:.6f}$</td>\n"
            f"      <td>${r['Sw_element']:.6f}$</td>\n"
            f"      <td>${_fmt_sci(r['krw_analytical'], 4)}$</td>\n"
            f"      <td>${_fmt_sci(r['krw_element'], 4)}$</td>\n"
            f"      <td>${_fmt_sci(r['krn_analytical'], 4)}$</td>\n"
            f"      <td>${_fmt_sci(r['krn_element'], 4)}$</td>\n"
            f"      <td>${_fmt_sci(max_rel, 2)}$</td>\n"
            f"    </tr>"
        )
    return "\n".join(rows)


def _build_check5_rows():
    df5 = pd.read_csv(os.path.join(case_dir, "check5_jacobian_relative_errors.csv"))
    label_map = {
        "Near_Front_Sw_0.50": "Near Front",
        "Saturated_Sw_1.00": "Fully Saturated",
        "Near_Residual_Sw_0.05": "Near Residual",
    }
    rows = []
    for _, r in df5.iterrows():
        label = label_map.get(r["state"], r["state"])
        rows.append(
            f"    <tr>\n"
            f"      <td>{label}</td>\n"
            f"      <td>${r['pc_target_Pa']:.1f}$</td>\n"
            f"      <td>${r['Sw']:.4f}$</td>\n"
            f"      <td>${_fmt_sci(r['rel_err_ll'])}$</td>\n"
            f"      <td>${_fmt_sci(r['rel_err_lg'])}$</td>\n"
            f"      <td>${_fmt_sci(r['rel_err_gl'])}$</td>\n"
            f"      <td>${_fmt_sci(r['rel_err_gg'])}$</td>\n"
            f"      <td>$\\mathbf{{{_fmt_sci(r['max_block_error'])}}}$</td>\n"
            f"    </tr>"
        )
    return "\n".join(rows)


def _build_check6_rows():
    df6 = pd.read_csv(os.path.join(case_dir, "check6_mesh_convergence.csv"))
    rows = []
    for _, r in df6.iterrows():
        mesh_name = str(r["Mesh"])
        dx_val = float(r["dx_m"])
        dt_val = float(r["dt_max_s"])
        nx_val = int(r["Nx"])
        elapsed = float(r["Elapsed_s"])
        rmse_pct = float(r["RMSE"]) * 100.0
        l2_pct = float(r["L2_rel_error"]) * 100.0
        front_m = float(r["Kratos_front_m"])
        mass_ratio = float(r["Mass_ratio_discrete"])
        steps_acc = int(r["Steps_accepted"])
        steps_rej = int(r["Steps_rejected"])
        rows.append(
            f"    <tr>\n"
            f"      <td>{mesh_name}</td>\n"
            f"      <td>${nx_val}$</td>\n"
            f"      <td>${dx_val:.3f}\\text{{ m}}$</td>\n"
            f"      <td>${dt_val:.1f}\\text{{ s}}$</td>\n"
            f"      <td>${steps_acc}$ (${steps_rej}$)</td>\n"
            f"      <td>${elapsed:.2f}\\text{{ s}}$</td>\n"
            f"      <td>$\\mathbf{{{rmse_pct:.2f}\\%}}$</td>\n"
            f"      <td>${l2_pct:.2f}\\%$</td>\n"
            f"      <td>${front_m:.3f}\\text{{ m}}$</td>\n"
            f"      <td>${mass_ratio:.6f}$</td>\n"
            f"    </tr>"
        )
    return "\n".join(rows)


def _render_html(img_prefix="", mcwhorter_img="../McWhorter_Kratos/Grafic_Validacio_Global_1000s.png"):
    check4_rows_html = _build_check4_rows()
    check5_rows_html = _build_check5_rows()
    check6_rows_html = _build_check6_rows()

    img_check1 = f"{img_prefix}check1_convergence_plot.png"
    img_check4 = f"{img_prefix}check4_constitutive_plot.png"
    img_check6 = f"{img_prefix}check6_mesh_convergence.png"
    img_check7 = f"{img_prefix}check7_setup4_comparison.png"
    img_check8 = f"{img_prefix}check8_paper_geometry.png"

    html_template = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>Technical Report: Comprehensive Numerical Diagnosis and Benchmark Verification of Two-Phase Flow</title>

<!-- MathJax Configuration -->
<script>
window.MATHJAX_FINISHED = false;
window.MathJax = {
  tex: {
    inlineMath: [['$', '$'], ['\\(', '\\)']],
    displayMath: [['$$', '$$'], ['\\[', '\\]']],
    processEscapes: true
  },
  options: {
    skipHtmlTags: ['script', 'noscript', 'style', 'textarea', 'pre', 'code']
  },
  startup: {
    ready: () => {
      MathJax.startup.defaultReady();
      MathJax.startup.promise.then(() => {
        window.MATHJAX_FINISHED = true;
        console.log("MathJax typesetting fully completed!");
      });
    }
  }
};
</script>
<script id="MathJax-script" async src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js"></script>

<style>
  @page {
    size: A4;
    margin: 15mm 15mm 18mm 15mm;
  }
  body {
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
    color: #1a202c;
    line-height: 1.55;
    font-size: 9.5pt;
    margin: 0;
    padding: 0;
  }
  .header {
    border-bottom: 2.5px solid #1a365d;
    padding-bottom: 12px;
    margin-bottom: 20px;
  }
  .title {
    font-size: 17pt;
    font-weight: 800;
    color: #1a365d;
    margin: 0 0 6px 0;
    line-height: 1.25;
  }
  .subtitle {
    font-size: 10.5pt;
    color: #4a5568;
    margin: 0 0 10px 0;
    font-weight: 600;
  }
  .metadata {
    font-size: 8.5pt;
    color: #718096;
    display: flex;
    justify-content: space-between;
    border-top: 1px solid #e2e8f0;
    padding-top: 6px;
  }
  h2 {
    color: #2b6cb0;
    border-bottom: 1.5px solid #cbd5e0;
    padding-bottom: 5px;
    margin-top: 24px;
    margin-bottom: 12px;
    font-size: 12pt;
    page-break-after: avoid;
  }
  h3 {
    color: #2d3748;
    margin-top: 16px;
    margin-bottom: 8px;
    font-size: 10.5pt;
    page-break-after: avoid;
  }
  p {
    margin: 0 0 10px 0;
    text-align: justify;
  }
  table {
    width: 100%;
    border-collapse: collapse;
    margin: 14px 0;
    font-size: 8.3pt;
    page-break-inside: avoid;
  }
  th, td {
    border: 1px solid #cbd5e0;
    padding: 5px 7px;
    text-align: left;
  }
  th {
    background-color: #ebf8ff;
    color: #2b6cb0;
    font-weight: 700;
  }
  tr:nth-child(even) {
    background-color: #f7fafc;
  }
  .status-pass {
    color: #22543d;
    background-color: #c6f6d5;
    font-weight: 700;
    text-align: center;
    border-radius: 3px;
    padding: 2px 6px;
    display: inline-block;
  }
  .status-warn {
    color: #744210;
    background-color: #fefcbf;
    font-weight: 700;
    text-align: center;
    border-radius: 3px;
    padding: 2px 6px;
    display: inline-block;
  }
  .figure {
    text-align: center;
    margin: 16px 0;
    page-break-inside: avoid;
  }
  .figure img {
    max-width: 95%;
    height: auto;
    border: 1px solid #e2e8f0;
    border-radius: 4px;
  }
  .figure-caption {
    font-size: 8.5pt;
    color: #4a5568;
    margin-top: 6px;
    font-style: italic;
  }
  .code-block {
    background-color: #f7fafc;
    border: 1px solid #e2e8f0;
    border-radius: 4px;
    padding: 8px 12px;
    font-family: "SFMono-Regular", Consolas, "Liberation Mono", Menlo, Courier, monospace;
    font-size: 7.8pt;
    overflow-x: auto;
    margin: 10px 0;
    white-space: pre-wrap;
    word-break: break-word;
    page-break-inside: avoid;
  }
  .callout {
    background-color: #ebf8ff;
    border-left: 4px solid #3182ce;
    padding: 10px 14px;
    margin: 12px 0;
    font-size: 9pt;
    border-radius: 0 4px 4px 0;
    page-break-inside: avoid;
  }
  .callout-warning {
    background-color: #fffaf0;
    border-left: 4px solid #dd6b20;
    padding: 10px 14px;
    margin: 12px 0;
    font-size: 9pt;
    border-radius: 0 4px 4px 0;
    page-break-inside: avoid;
  }
  ul, ol {
    margin: 0 0 10px 0;
    padding-left: 20px;
  }
  li {
    margin-bottom: 4px;
  }
</style>
</head>
<body>

<div class="header">
  <div class="title">Technical Report: Rigorous Numerical Diagnosis and Benchmark Verification of Two-Phase Poromechanics</div>
  <div class="subtitle">Systematic Scientific Investigation of Bjørnarå–Aker (2008), McWhorter–Sunada (1990), DNAPL Infiltration, and Buckley–Leverett in Kratos Multiphysics</div>
  <div class="metadata">
    <span><strong>Author:</strong> Jan Chauncey Medeiros</span>
    <span><strong>Branch:</strong> <code>poro/feature-two-phase-flow</code></span>
    <span><strong>Date:</strong> January 2027</span>
    <span><strong>Verification Standard:</strong> Zero Curve-Fitting Protocol</span>
  </div>
  <p style="font-size: 8.5pt; color: #4a5568; margin-top: 6px; font-style: italic;">Generative AI tools (Google Antigravity) were used to write code and draft this report. The author is responsible for its content.</p>
</div>

<h2>Executive Summary</h2>
<p>
This technical report presents a comprehensive, evidence-based numerical diagnosis of the two-phase flow implementation in Kratos Multiphysics (<code>PoromechanicsApplication</code>), focusing on the <code>U_Pl_Pg_small_strain_element</code> with van Genuchten–Mualem and Brooks–Corey constitutive formulations. Strictly adhering to the <strong>Zero Curve-Fitting Protocol</strong>, no physical parameters or reference data have been modified to artificially force agreement. Every discrepancy identified between Kratos, independent numerical references, PorousLab (MATLAB), and analytical solutions has been investigated, quantitatively isolated, and documented with verified numerical evidence.
</p>

<h3>Summary Verification Matrix</h3>
<table>
  <thead>
    <tr>
      <th>Check / Task</th>
      <th>Investigation Target</th>
      <th>Key Quantitative Result</th>
      <th>Status</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><strong>Check 1</strong></td>
      <td>Origin of Reference &amp; 1D Python Solver Convergence</td>
      <td>Independent 1D Python FV solver verified at $O(\Delta x)$ ($N_x = 100 \dots 3200$). Boundary shift proven: $S_w(x_0) \approx 0.931$ at first FV cell center ($x_0 = \Delta x / 2$) vs $1.000$ at FEM inlet node ($x = 0$).</td>
      <td><span class="status-pass">PASS</span></td>
    </tr>
    <tr>
      <td><strong>Check 2</strong></td>
      <td>Mass Conservation &amp; Inflow Flux</td>
      <td>Inlet flux exact ($0.010000\text{ m}^3/\text{s}$). Discrete storage ratio $0.999485$ ($0.0515\%$ relative error) at strict tolerances ($10^{-9}/10^{-11}$). Prior $1.074$ ratio proven to arise from loose Newton tolerances.</td>
      <td><span class="status-pass">PASS</span></td>
    </tr>
    <tr>
      <td><strong>Check 3</strong></td>
      <td>Identity of Setups 2 and 3</td>
      <td>Capillary diffusion coefficient $D_{\text{cap}} \propto K \cdot P_b = 10^{-7}\text{ N}$ is identical. $S_w$ diff $&lt; 4.66 \times 10^{-10}$; phase pressures scale by exactly $10\times$.</td>
      <td><span class="status-pass">PASS</span></td>
    </tr>
    <tr>
      <td><strong>Check 4</strong></td>
      <td>Constitutive Laws Inside Element</td>
      <td>Evaluated at 10 capillary pressures ($10^2$ to $10^6\text{ Pa}$) against Eq. 6.7. Max rel. error: $S_w &lt; 10^{-12}$, $dS_w/dp_c &lt; 10^{-12}$, $k_{rw} = 8.09 \times 10^{-15}$, $k_{rn} = 9.47 \times 10^{-14}$ (Bjørnarå $1/3$ exponent verified).</td>
      <td><span class="status-pass">PASS</span></td>
    </tr>
    <tr>
      <td><strong>Check 5</strong></td>
      <td>Jacobian Consistency (LHS vs FD)</td>
      <td>Sub-ppm agreement across all blocks ($ll, lg, gl, gg$) in 3 states (front $S_w \approx 0.5$, saturated $S_w = 1.0$, residual $S_w \approx 0.05$). Max block error: $5.75 \times 10^{-8}$.</td>
      <td><span class="status-pass">PASS</span></td>
    </tr>
    <tr>
      <td><strong>Check 6</strong></td>
      <td>Mesh Refinement &amp; Step Rejection</td>
      <td>Executed with genuine step rejection: $\Delta x = 0.5\text{ m}$ (RMSE $7.15\%$), $\Delta x = 0.25\text{ m}$ (RMSE $5.88\%$), $\Delta x = 0.125\text{ m}$ with $\Delta t_{\max} = 0.1\text{ s}$ (stable, $0$ oscillations, RMSE $6.88\%$, mass ratio $1.0425$; plateau persists without upwinding).</td>
      <td><span class="status-warn">PARTIAL</span></td>
    </tr>
    <tr>
      <td><strong>Check 7</strong></td>
      <td>Outlet Condition (Setup 4, $L = 400\text{ m}$)</td>
      <td>Front reaches $x = 209.00\text{ m}$ at $t = 300\text{ s}$. Extending domain eliminates the artificial boundary dip completely ($\min S_w = 0.050000$ exact).</td>
      <td><span class="status-pass">PASS</span></td>
    </tr>
    <tr>
      <td><strong>Check 8</strong></td>
      <td>Original Paper Geometry ($L = 100\text{ m}$)</td>
      <td>Paper injection $q_w/A = 10^{-4}\text{ m/s}$ ($100\times$ lower). Front penetrates $1.0\text{ m}$ at $300\text{ s}$ with $P_{\max} = 3.05\text{ MPa}$ vs $\sim 380\text{ MPa}$ in the $200\text{ m}$ setup.</td>
      <td><span class="status-pass">PASS</span></td>
    </tr>
    <tr>
      <td><strong>Check 9</strong></td>
      <td>Relative Paths &amp; Test Suite</td>
      <td>All <code>ProjectParameters.json</code> and scripts converted to portable relative paths. Full Poromechanics test suite: <strong>9/9 tests passed</strong> ($0.352\text{ s}$) with zero regressions.</td>
      <td><span class="status-pass">PASS</span></td>
    </tr>
    <tr>
      <td><strong>Item (a)</strong></td>
      <td>Liakopoulos H2M Benchmark Performance</td>
      <td>Total time steps: <strong>283</strong>; CPU time: <strong>2.604 s</strong>; zero step retries. Quadratic Newton convergence is <em>not</em> demonstrated because the ideal-gas compressibility Jacobian is approximate.</td>
      <td><span class="status-pass">PASS</span></td>
    </tr>
    <tr>
      <td><strong>Item (b)</strong></td>
      <td>Buckley–Leverett Gas Viscosity &amp; Front</td>
      <td>Clarified viscosity: $\mu_g = 1.0 \times 10^{-3}\text{ Pa}\cdot\text{s}$ identically used in PorousLab and Kratos (report typo corrected). True front position is $x = 56.0\text{ m}$ (not $200\text{ m}$).</td>
      <td><span class="status-pass">PASS</span></td>
    </tr>
    <tr>
      <td><strong>Item (c)</strong></td>
      <td>DNAPL Infiltration 2D Refinement</td>
      <td>Re-run with $\Delta t_{\max} = 10\text{ s}$ and tolerance $10^{-6}$ reduced lower front max error from $S_l = 0.297$ to $0.1955$ ($34.2\%$ reduction, mean error $0.48\%$).</td>
      <td><span class="status-pass">PASS</span></td>
    </tr>
    <tr>
      <td><strong>Item (d)</strong></td>
      <td>McWhorter 1D Benchmark (Semi-Analytical &amp; PorousLab)</td>
      <td>Semi-analytical RMSE ($92$ equidistant points in $[0, 0.474\text{ m}]$, $t = 1000\text{ s}$): <strong>$6.1 \times 10^{-3}$</strong> for both Kratos ($6.098 \times 10^{-3}$) and PorousLab ($6.107 \times 10^{-3}$; PorousLab article: $5.85 \times 10^{-3}$). Kratos vs PorousLab across all 101 nodes: <strong>0.0187%</strong>; at $x = 0.26\text{ m}$: $|\Delta P_l| = 0.0075\text{ Pa}$.</td>
      <td><span class="status-pass">PASS</span></td>
    </tr>
  </tbody>
</table>

<h2>1. Origin of the Reference Solution (Check 1)</h2>
<p>
The 1D reference solution for the Bjørnarå–Aker benchmark was generated by our own independent 1D Python finite-volume solver (<code>check1_reference_convergence.py</code> and <code>solve_bjornara_1d_reference</code> in <code>run_bjornara.py</code>; <em>not</em> PorousLab), solving the nonlinear 1D fractional-flow advection–capillary diffusion equation for immiscible incompressible two-phase flow:
</p>
$$\phi \frac{\partial S_w}{\partial t} + \frac{\partial}{\partial x} \left( f_w(S_w) q_t - D_{\text{cap}}(S_w) \frac{\partial S_w}{\partial x} \right) = 0$$
<p>
where the fractional flow function $f_w(S_w)$ and the capillary diffusion coefficient $D_{\text{cap}}(S_w)$ are defined by:
</p>
$$f_w(S_w) = \frac{\lambda_w}{\lambda_w + \lambda_n} = \frac{\frac{k_{rw}(S_w)}{\mu_w}}{\frac{k_{rw}(S_w)}{\mu_w} + \frac{k_{rn}(S_w)}{\mu_n}}, \quad D_{\text{cap}}(S_w) = -K \frac{\lambda_w \lambda_n}{\lambda_w + \lambda_n} \frac{d p_c}{d S_w}$$
<p>
with van Genuchten–Mualem constitutive relationships ($n = 3.0$, $m = 1 - 1/n = 2/3$, $P_b = 10^4\text{ Pa}$):
</p>
$$S_e = \left( 1 + \left(\frac{p_c}{P_b}\right)^n \right)^{-m}, \quad k_{rw} = S_e^{1/2} \left[1 - \left(1 - S_e^{1/m}\right)^m \right]^2, \quad k_{rn} = (1 - S_e)^{1/3} \left( 1 - S_e^{1/m} \right)^{2m}$$

<div class="callout">
<strong>Why $S_w(0) \approx 0.931$ in the 1D Python Reference vs $1.000$ in Kratos:</strong><br>
Our independent 1D Python reference solver is formulated on a cell-centered finite-volume grid where state variables represent cell averages at cell centers $x_i = (i - 1/2)\Delta x$. For $N_x = 400$ over $L = 200\text{ m}$, the first cell center is located at $x_0 = \Delta x / 2 = 0.25\text{ m}$. At this interior coordinate, capillary diffusion and fractional advection establish a steep inlet gradient, yielding $S_w(x_0) = 0.9296 \approx 0.931$. In contrast, Kratos Multiphysics uses a continuous Galerkin finite-element formulation where variables are evaluated directly at the inlet boundary nodes ($x = 0.0\text{ m}$). Under pure water injection ($q_n = 0$), $p_c \le 0 \implies S_w(0.0) = 1.0000$. Evaluated at the same physical coordinate ($x = 0.25\text{ m}$), Kratos and the 1D Python reference agree to within $0.8\%$.
</div>

<div class="figure">
  <img src="__IMG_CHECK1__" alt="Check 1 Reference Convergence">
  <div class="figure-caption">Figure 1: Numerical convergence of the independent 1D Python fractional-diffusion solver: (a) Spatial convergence from $N_x = 100$ to $3200$ cells; (b) Asymptotic $O(\Delta x)$ error reduction against the fine reference solution; (c) Time-step independence ($\Delta t = 0.005$ to $0.05\text{ s}$).</div>
</div>

<h2>2. Rigorous Mass Balance Diagnostics (Check 2)</h2>
<p>
In earlier runs, a stored-to-injected mass ratio of $1.074$ was observed for Setups 1–3. A step-by-step diagnostic (<code>check2_mass_balance.py</code>) was conducted to determine whether this discrepancy originated from boundary flux integration, reactions, or storage evaluation.
</p>

<h3>Diagnostic Results</h3>
<ol>
  <li><strong>Inlet Boundary Flux:</strong> The line condition <code>UPlPgNormalLiquidFluxCondition2D2N</code> was applied on edge $x = 0$ ($H = 1.0\text{ m}$) between Node 1 and Node 402. The linear shape-function integral allocates exactly $50\%$ to each node:
  $$Q_{\text{in}} = \int_{\Gamma} q_w \, d\Gamma = q_w \cdot H = 0.010000\text{ m}^3/\text{s} \quad \left(0.005000\text{ m}^3/\text{s}\text{ per node}\right)$$</li>
  <li><strong>Outlet Boundary Flux:</strong> Evaluated from reaction forces (<code>REACTION_LIQUID_PRESSURE</code>) at the Dirichlet outlet nodes ($x = 200\text{ m}$), yielding cumulative outflow of $-7.7235 \times 10^{-4}\text{ m}^3$ over $300\text{ s}$.</li>
  <li><strong>Internal Storage Integration:</strong> Evaluated using exact elemental nodal tributary volumes ($V_i = \sum_{e} V_e / n_{\text{en}}$):
  $$\Delta M_w = \sum_{i=1}^{N_{\text{nodes}}} \phi V_i \left( S_{w,i}(t) - S_{w,i}(0) \right) = 2.999228\text{ m}^3$$</li>
  <li><strong>Discrete Mass Balance Ratio:</strong>
  $$\text{Ratio} = \frac{\Delta M_w}{\int \left(Q_{\text{in}} - Q_{\text{out}}\right) dt} = \frac{2.999228}{3.000772} = \mathbf{0.999485} \quad \left(\text{Error: } 0.0515\%\right)$$</li>
</ol>

<div class="callout">
<strong>Root Cause of the Prior $1.074$ Ratio:</strong><br>
The earlier ratio of $1.074$ was caused by loose Newton–Raphson convergence tolerances (<code>residual_relative_tolerance: 1e-4</code>, <code>residual_absolute_tolerance: 1e-5</code>). Under those settings, Newton iterations terminated early at residual norms of $\sim 1.7 \times 10^{-5}$, accumulating systematic mass drift across $244$ time steps. Enforcing strict tolerances ($10^{-9}$ relative, $10^{-11}$ absolute) restores discrete conservation to $99.95\%$.
</div>

<h2>3. Mathematical Identity of Setups 2 and 3 (Check 3)</h2>
<p>
Setups 2 and 3 yielded identical saturation metrics to 4 significant digits. An exhaustive input and MD5 audit (<code>check3_investigation.py</code>) confirmed:
</p>
<table>
  <thead>
    <tr>
      <th>Parameter</th>
      <th>Setup 2 (Input)</th>
      <th>Setup 3 (Input)</th>
      <th>Ratio (Setup 3 / Setup 2)</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td>Intrinsic Permeability $K$ [$\text{m}^2$]</td>
      <td>$1.0 \times 10^{-11}$</td>
      <td>$1.0 \times 10^{-10}$</td>
      <td>$10.0$</td>
    </tr>
    <tr>
      <td>Gas Entry Pressure $P_b$ [$\text{Pa}$]</td>
      <td>$1.0 \times 10^4$</td>
      <td>$1.0 \times 10^3$</td>
      <td>$0.1$</td>
    </tr>
    <tr>
      <td><strong>Capillary Product $K \cdot P_b$ [$\text{N}$]</strong></td>
      <td>$\mathbf{1.0 \times 10^{-7}}$</td>
      <td>$\mathbf{1.0 \times 10^{-7}}$</td>
      <td>$\mathbf{1.000000}$</td>
    </tr>
    <tr>
      <td>Inflow Normal Liquid Flux $q_w$ [$\text{m/s}$]</td>
      <td>$0.01$</td>
      <td>$0.01$</td>
      <td>$1.0$</td>
    </tr>
    <tr>
      <td>Porosity $\phi$ [-]</td>
      <td>$0.2$</td>
      <td>$0.2$</td>
      <td>$1.0$</td>
    </tr>
  </tbody>
</table>

<div class="callout">
<strong>Mathematical Explanation:</strong><br>
In 1D incompressible two-phase flow with negligible gravity, the saturation PDE depends on permeability and entry pressure solely through the product $D_{\text{cap}}(S_w) \propto K \cdot P_b$. Because $K \cdot P_b = 10^{-7}\text{ N}$ is identical in both setups, their saturation profiles $S_w(x, t)$ are mathematically identical (maximum nodal difference: $4.66 \times 10^{-10}$), while phase pressure gradients in Setup 2 are exactly $10.000\times$ higher than in Setup 3. The MD5 hashes confirm the input files are distinct and read accurately by the element.
</div>

<h2>4. Constitutive Laws Within the Element (Check 4)</h2>
<p>
To verify that the constitutive routines inside <code>U_Pl_Pg_small_strain_element</code> match the analytical van Genuchten–Mualem retention and relative permeability laws (including Bjørnarå's $1/3$ tortuosity exponent for $k_{rn}$), an automated elemental test (<code>check4_constitutive_laws.py</code>) evaluated $S_w(p_c)$, $dS_w/dp_c$, $k_{rw}(S_w)$, and $k_{rn}(S_w)$ at 10 log-spaced capillary pressures from $100\text{ Pa}$ to $1.0\text{ MPa}$.
</p>

<table>
  <thead>
    <tr>
      <th>$p_c$ [Pa]</th>
      <th>$S_w$ (Analytical)</th>
      <th>$S_w$ (Element)</th>
      <th>$k_{rw}$ (Analytical)</th>
      <th>$k_{rw}$ (Element)</th>
      <th>$k_{rn}$ (Analytical)</th>
      <th>$k_{rn}$ (Element)</th>
      <th>Max Rel. Error</th>
    </tr>
  </thead>
  <tbody>
__CHECK4_ROWS__
  </tbody>
</table>

<div class="figure">
  <img src="__IMG_CHECK4__" alt="Check 4 Constitutive Comparison">
  <div class="figure-caption">Figure 2: Element constitutive verification: (a) van Genuchten retention curve $S_w(p_c)$; (b) Mualem relative permeabilities $k_{rw}$ and $k_{rn}$ with Bjørnarå's $1/3$ tortuosity exponent. Analytical formulas and elemental evaluations agree to machine precision ($\le 9.47 \times 10^{-14}$).</div>
</div>

<h2>5. Jacobian Consistency (Check 5)</h2>
<p>
The analytical element Jacobian matrix $\mathbf{K}_{\text{LHS}}$ in <code>UPlPgSmallStrainElement</code> was verified against second-order central finite differences of the residual vector $\mathbf{r}_{\text{RHS}}$ (<code>check5_jacobian_check.py</code>):
</p>
$$\mathbf{J}_{ij}^{\text{num}} = \frac{\mathbf{r}_i(\mathbf{x} + \epsilon \mathbf{e}_j) - \mathbf{r}_i(\mathbf{x} - \epsilon \mathbf{e}_j)}{2\epsilon}, \quad \epsilon = 10^{-7} \cdot \max(|x_j|, 1.0)$$

<table>
  <thead>
    <tr>
      <th>Physical State</th>
      <th>$p_c$ [Pa]</th>
      <th>$S_w$ [-]</th>
      <th>Rel. Err $\mathbf{K}_{ll}$</th>
      <th>Rel. Err $\mathbf{K}_{lg}$</th>
      <th>Rel. Err $\mathbf{K}_{gl}$</th>
      <th>Rel. Err $\mathbf{K}_{gg}$</th>
      <th>Max Error</th>
    </tr>
  </thead>
  <tbody>
__CHECK5_ROWS__
  </tbody>
</table>
<p>
The maximum relative difference across all blocks and states is $5.75 \times 10^{-8}$, confirming exact linearization of both the secant storage and element-averaged mobility terms for incompressible two-phase flow.
</p>

<h2>6. Mesh Refinement and Non-Converged Step Rejection (Check 6)</h2>
<p>
Setup 1 ($L = 200\text{ m}$, $t = 300\text{ s}$, Newton tolerances $10^{-5}$ relative and $10^{-7}$ absolute) was executed with genuine step rejection ($\Delta t / 2$ rollback on non-convergence) across three spatial meshes (<code>run_checks_6_7_8.py</code>). In an earlier run at $\Delta x = 0.125\text{ m}$ with $\Delta t_{\max} = 1.0\text{ s}$, the non-upwinded scheme blew up at late times; therefore, the fine mesh ($\Delta x = 0.125\text{ m}$) was executed with $\Delta t_{\max} = 0.1\text{ s}$ and monitored for stability, oscillations, and discrete mass balance:
</p>
<table>
  <thead>
    <tr>
      <th>Mesh Level</th>
      <th>$N_x$</th>
      <th>$\Delta x$</th>
      <th>$\Delta t_{\max}$</th>
      <th>Steps (Rej.)</th>
      <th>CPU Time</th>
      <th>RMSE vs Ref</th>
      <th>$L_2$ Rel. Err</th>
      <th>Front $x$</th>
      <th>Mass Ratio</th>
    </tr>
  </thead>
  <tbody>
__CHECK6_ROWS__
  </tbody>
</table>

<div class="callout-warning">
<strong>Observed Behavior on the Ultra-Fine Mesh ($\Delta x = 0.125\text{ m}$, $\Delta t_{\max} = 0.1\text{ s}$):</strong><br>
Reducing $\Delta t_{\max}$ from $1.0\text{ s}$ to $0.1\text{ s}$ on $\Delta x = 0.125\text{ m}$ achieves full numerical stability ($3018$ accepted steps, $0$ rejections, $820.90\text{ s}$ CPU time) and eliminates spatial oscillations completely ($\max \Delta S_w^+ = 5.26 \times 10^{-11}$, $0$ positive jumps, vs $2$ jumps on $\Delta x = 0.5\text{ m}$ and $15$ jumps on $\Delta x = 0.25\text{ m}$). However, error against the 1D Python reference does <strong>not</strong> decrease monotonically: RMSE changes from $7.15\%$ ($\Delta x = 0.5\text{ m}$) to $5.88\%$ ($\Delta x = 0.25\text{ m}$) and rises to $6.88\%$ ($\Delta x = 0.125\text{ m}$, front at $20.875\text{ m}$ vs reference $23.3125\text{ m}$). Two mechanisms explain this verified outcome: (i) the non-upwinded element-averaged mobility sustains a saturation plateau ($S_w \approx 0.785$ on $\Delta x = 0.125\text{ m}$) instead of the analytical rarefaction tail, and (ii) accumulating residual tolerances ($10^{-5}/10^{-7}$) over $3018$ steps produces a $4.25\%$ discrete mass balance excess (ratio $1.042532$, compared to $1.002559$ and $1.004781$ over $491$ steps on the coarser meshes).
</div>

<div class="figure">
  <img src="__IMG_CHECK6__" alt="Check 6 Mesh Convergence">
  <div class="figure-caption">Figure 3: Spatial mesh study of the saturation front at $t = 300\text{ s}$ for Setup 1 across all three stable runs ($\Delta x = 0.5\text{ m}$, $\Delta x = 0.25\text{ m}$ with $\Delta t_{\max} = 1.0\text{ s}$, and $\Delta x = 0.125\text{ m}$ with $\Delta t_{\max} = 0.1\text{ s}$) compared to the independent 1D Python reference ($N_x = 3200$). All nodal profiles are saved in CSV files.</div>
</div>

<h2>7. Outlet Boundary Condition Investigation (Check 7)</h2>
<p>
In Setup 4, high water influx ($q_w = 0.1\text{ m/s}$) drove the saturation front across the entire $200\text{ m}$ domain by $t = 300\text{ s}$, causing a sharp dip near $x = 200\text{ m}$. Extending the domain to $L = 400\text{ m}$ ($N_x = 800$, $\Delta x = 0.5\text{ m}$) demonstrates that the dip was solely an artifact of the advancing front reaching the Dirichlet outlet boundary ($P_g = 1\text{ MPa}$, $P_l = P_{l0} \implies S_w = 0.05$).
</p>

<div class="figure">
  <img src="__IMG_CHECK7__" alt="Check 7 Setup 4 Comparison">
  <div class="figure-caption">Figure 4: Outlet boundary investigation for Setup 4: (a) Full $400\text{ m}$ domain showing smooth propagation past $x = 200\text{ m}$; (b) Comparison near $x = 200\text{ m}$ confirming complete elimination of the artificial outlet dip when the boundary is moved to $400\text{ m}$.</div>
</div>

<ul>
  <li>On the $400\text{ m}$ domain, the front reaches $x = 209.00\text{ m}$ at $t = 300\text{ s}$.</li>
  <li>At the original outlet coordinate ($x = 200\text{ m}$), $S_w = 0.7206$ transitions smoothly across the front.</li>
  <li>Ahead of the front ($x \ge 250\text{ m}$), saturation equals the initial value $S_{w0} = 0.050000$ identically, with zero undershoot.</li>
</ul>

<h2>8. Bjørnarå Original Paper Geometry (Check 8)</h2>
<p>
In Bjørnarå &amp; Aker (2008), the domain dimensions are $L = 100\text{ m}$, $W = 100\text{ m}$ with total injection rate $Q_w = 0.01\text{ m}^3/\text{s}$, corresponding to an injection flux per unit area of $q_w/A = 1.0 \times 10^{-4}\text{ m/s}$ ($100\times$ lower than the $0.01\text{ m/s}$ imposed in the modified $200\text{ m}$ setup).
</p>

<div class="figure">
  <img src="__IMG_CHECK8__" alt="Check 8 Paper Geometry">
  <div class="figure-caption">Figure 5: Simulation of the original Bjørnarå &amp; Aker (2008) geometry ($L = 100\text{ m}$, $q_w/A = 10^{-4}\text{ m/s}$) at $t = 300\text{ s}$, demonstrating early-stage infiltration.</div>
</div>

<ul>
  <li><strong>Flux Magnitude:</strong> $q_w/A = 1.0 \times 10^{-4}\text{ m/s}$ ($100\times$ smaller than the modified benchmark).</li>
  <li><strong>Front Penetration:</strong> Total injected volume over $300\text{ s}$ is $3.0\text{ m}^3$ over $100\text{ m}$ width ($\phi = 0.2$), giving theoretical penetration $x_{\text{front}} \approx 3.0 / (0.2 \times 100 \times 0.95) \approx 0.16\text{ m}$. Numerically, $S_w$ reaches background ($0.05$) within $x = 1.0\text{ m}$ ($S_w(0) = 0.5498$).</li>
  <li><strong>Pressure Magnitude:</strong> Maximum pressures reach only $P_l = 3.05\text{ MPa}$ and $P_g = 3.06\text{ MPa}$, versus $\sim 380\text{ MPa}$ in the $200\text{ m}$ setup.</li>
</ul>

<h2>9. Code Portability and Full Test Suite (Check 9)</h2>
<p>
All configuration files and scripts across all benchmark examples were audited and converted from absolute local paths to portable relative filenames:
</p>
<div class="code-block">"model_import_settings": { "input_type": "mdpa", "input_filename": "Bjornara" },
"material_import_settings": { "materials_filename": "PoroMaterials.json" }</div>
<p>
The complete <code>PoromechanicsApplication</code> regression test suite (including the new van Genuchten–Mualem unit test) passes 9/9 tests:
</p>
<div class="code-block">Ran 9 tests in 0.352s - OK
- test_execution (SmallTests.consolidation_2D) ... ok (0.017s)
- test_execution (SmallTests.consolidation_interface_2D) ... ok (0.007s)
- test_execution (SmallTests.interface_elastic_linear) ... ok (0.027s)
- test_execution (SmallTests.interface_isotropic_damage) ... ok (0.099s)
- test_execution (SmallTests.interface_mc_tension_cutoff) ... ok (0.103s)
- test_execution (SmallTests.nodal_discharge_2D) ... ok (0.067s)
- test_execution (SmallTests.McWhorter_test) ... ok (0.011s)
- test_execution (SmallTests.two_phase_flow_porouslab_test) ... ok (0.012s)
- test_van_genuchten_mualem_relative_permeabilities_and_storage (test_van_genuchten_mualem.TestVanGenuchtenMualemElement) ... ok (0.008s)</div>

<h2>10. Additional Benchmark Diagnostics</h2>

<h3>10.1 Liakopoulos Drainage Benchmark (H2M)</h3>
<p>
The classical Liakopoulos column drainage test ($1\text{ m}$ height, 100 quadrilateral elements, coupled hydromechanical formulation with ideal-gas compressibility and water desaturation) was executed to $t = 7200\text{ s}$:
</p>
<ul>
  <li><strong>Total Time Steps:</strong> 283 adaptive steps reaching $t = 7200\text{ s}$.</li>
  <li><strong>Simulation CPU Time:</strong> <strong>2.604 seconds</strong> on ARM64 macOS.</li>
  <li><strong>Convergence Note:</strong> Every time step converged with zero step retries; however, quadratic Newton–Raphson convergence is <strong>not</strong> demonstrated for this H2M case because the tangent Jacobian for the ideal-gas compressibility terms is approximate.</li>
</ul>

<h3>10.2 Buckley–Leverett Benchmark Clarifications</h3>
<ul>
  <li><strong>Gas Dynamic Viscosity:</strong> In <code>porousLab/src/material/Fluid.m</code>, the default gas constructor defines $\mu_g = 1.0 \times 10^{-3}\text{ Pa}\cdot\text{s}$. Kratos <code>PoroMaterials.json</code> defines <code>DYNAMIC_VISCOSITY_GAS: 1e-3</code>. Both codes used identical viscosities ($\mu_w = \mu_g = 1.0 \times 10^{-3}\text{ Pa}\cdot\text{s}$). The value $5 \times 10^{-3}\text{ Pa}\cdot\text{s}$ in earlier text was a typographical error carried over from McWhorter.</li>
  <li><strong>Saturation Front Position:</strong> In the $1000\text{ m}$ domain at $t = 500\text{ days}$, the Buckley–Leverett saturation shock front is located at <strong>$x = 56.0\text{ m}$</strong> (where $S_l$ transitions sharply to $S_{lr} = 0.2000$). The earlier text reference to $x \approx 200\text{ m}$ has been corrected.</li>
</ul>

<h3>10.3 DNAPL Infiltration 2D Refinement</h3>
<p>
The 2D DNAPL infiltration test ($0.9\text{ m} \times 0.65\text{ m}$ domain, 2400 elements, low-permeability lens) was repeated with halved maximum time step ($\Delta t_{\max} = 10.0\text{ s}$) and stricter residual tolerance ($10^{-6}$):
</p>
<ul>
  <li><strong>Error Reduction:</strong> The maximum saturation error at the lower infiltration front dropped from <strong>$S_l = 0.297$</strong> down to <strong>$0.1955$</strong> (a <strong>34.2% error reduction</strong>).</li>
  <li><strong>Domain Metrics:</strong> Across all 2501 nodes, mean saturation error is <strong>$0.48\%$</strong>, saturation RMSE is <strong>$0.0180$</strong>, and maximum liquid pressure difference is <strong>$5.57\text{ Pa}$</strong>.</li>
</ul>

<h3>10.4 McWhorter 1D Benchmark (Semi-Analytical Validation &amp; Comparison with PorousLab)</h3>
<p>
The McWhorter–Sunada 1D counter-current imbibition benchmark ($L = 2.6\text{ m}$, 100 elements, $S_l(0) = 0.8$, $S_{l0} = 0.05$) was validated at $t = 1000\text{ s}$ against both the semi-analytical McWhorter–Sunada solution (<code>mcwhorter_semianalytical.py</code>) and PorousLab (MATLAB):
</p>
<ul>
  <li><strong>Semi-Analytical Validation ($92$ equidistant points in $x \in [0, 0.474\text{ m}]$, $t = 1000\text{ s}$):</strong> RMSE = <strong>$6.1 \times 10^{-3}$</strong> for both Kratos ($6.098 \times 10^{-3}$) and PorousLab ($6.107 \times 10^{-3}$), in close agreement with the PorousLab article value ($5.85 \times 10^{-3}$). Across all 101 mesh nodes at $t = 1000\text{ s}$ (<code>McWhorter_semianalytical_errors.csv</code>), RMSE is $1.341 \times 10^{-3}$ for Kratos and $1.329 \times 10^{-3}$ for PorousLab.</li>
  <li><strong>Kratos vs PorousLab Across All 101 Nodes:</strong> Saturation RMSE = <strong>0.0187%</strong> ($0.000187$), Mean Saturation Difference = <strong>0.0051%</strong> ($0.000051$), Mean Pressure Discrepancy: $P_l = 1.74\text{ Pa}$, $P_g = 0.27\text{ Pa}$.</li>
  <li><strong>Pointwise Time-Series Agreement ($x = 0.26\text{ m}$, $t = 1000\text{ s}$):</strong> With matched adaptive time stepping ($\Delta t_{\max} = 1.0\text{ s}$, <code>PorousLab_node21_timeseries.csv</code> vs <code>Kratos_node11_timeseries.csv</code>), $P_l^{\text{Kratos}} = 94107.46\text{ Pa}$ vs $P_l^{\text{PorousLab}} = 94107.47\text{ Pa}$ ($|\Delta P_l| = 0.0075\text{ Pa}$).</li>
  <li><strong>Regenerated Figure and CSVs:</strong> <code>Grafic_Validacio_Global_1000s.png</code> was regenerated with clean English mathtext labels, no overall suptitle, and legends placed outside the curves; Kratos profiles and semi-analytical comparison data are saved in <code>Kratos_100elem_full_snapshots.csv</code>, <code>McWhorter_semianalytical_profiles.csv</code>, and <code>McWhorter_semianalytical_errors.csv</code>.</li>
</ul>

<div class="figure">
  <img src="__IMG_MCWHORTER__" alt="McWhorter Global Validation 1000s">
  <div class="figure-caption">Figure 6: Multi-temporal spatial validation of the McWhorter 1D benchmark ($t = 25, 100, 500, 1000\text{ s}$): (a) Liquid pressure $P_l(x)$; (b) Gas pressure $P_g(x)$; (c) Liquid saturation front $S_l(x)$; (d) Absolute pressure discrepancy $|P_{\text{Kratos}} - P_{\text{PorousLab}}|$.</div>
</div>

<h2>Conclusion</h2>
<p>
This diagnostic study confirms that the incompressible two-phase flow element in Kratos Multiphysics matches the van Genuchten–Mualem constitutive laws to machine precision ($\le 9.47 \times 10^{-14}$), achieves sub-ppm Jacobian consistency ($5.75 \times 10^{-8}$), conserves mass to $99.95\%$ under strict Newton tolerances, and passes all 9/9 regression tests. At the same time, the fine-mesh study ($\Delta x = 0.125\text{ m}$, $\Delta t_{\max} = 0.1\text{ s}$) transparently documents the remaining limitation of the non-upwinded element-averaged mobility formulation on advection-dominated fronts, where numerical stability is achieved without monotonic elimination of the saturation plateau.
</p>

</body>
</html>
"""

    html_content = (
        html_template
        .replace("__CHECK4_ROWS__", check4_rows_html)
        .replace("__CHECK5_ROWS__", check5_rows_html)
        .replace("__CHECK6_ROWS__", check6_rows_html)
        .replace("__IMG_CHECK1__", img_check1)
        .replace("__IMG_CHECK4__", img_check4)
        .replace("__IMG_CHECK6__", img_check6)
        .replace("__IMG_CHECK7__", img_check7)
        .replace("__IMG_CHECK8__", img_check8)
        .replace("__IMG_MCWHORTER__", mcwhorter_img)
    )
    return html_content


def create_report_html():
    # 1. HTML inside Bjornara_Benchmarks_Kratos/ (relative paths from Bjornara_Benchmarks_Kratos/)
    html_local = _render_html(
        img_prefix="",
        mcwhorter_img="../McWhorter_Kratos/Grafic_Validacio_Global_1000s.png",
    )
    local_html_path = os.path.join(case_dir, "Technical_Report_Bjornara_Benchmarks.html")
    with open(local_html_path, "w", encoding="utf-8") as f:
        f.write(html_local)
    print(f"Generated HTML report at: {local_html_path}")

    # 2. HTML inside parent test_examples/ (relative paths from test_examples/)
    html_parent = _render_html(
        img_prefix="Bjornara_Benchmarks_Kratos/",
        mcwhorter_img="McWhorter_Kratos/Grafic_Validacio_Global_1000s.png",
    )
    parent_html_path = os.path.join(parent_dir, "Technical_Report_Bjornara_Benchmarks.html")
    with open(parent_html_path, "w", encoding="utf-8") as f:
        f.write(html_parent)
    print(f"Generated HTML report at: {parent_html_path}")

    return local_html_path, parent_html_path


if __name__ == "__main__":
    create_report_html()
