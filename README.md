<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>SomaScan Proteomics Analysis Plan — iPD / GBA-PD / LRRK2-PD</title>
<style>
  :root {
    --fg: #1f2328;
    --muted: #57606a;
    --accent: #0969da;
    --bg: #ffffff;
    --bg-soft: #f6f8fa;
    --border: #d0d7de;
    --code-bg: #f6f8fa;
  }
  * { box-sizing: border-box; }
  body {
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif;
    color: var(--fg);
    background: var(--bg);
    max-width: 920px;
    margin: 0 auto;
    padding: 40px 24px 80px;
    line-height: 1.6;
  }
  h1 {
    font-size: 2rem;
    border-bottom: 2px solid var(--border);
    padding-bottom: 0.4em;
    margin-bottom: 0.2em;
  }
  h2 {
    font-size: 1.4rem;
    margin-top: 2em;
    border-bottom: 1px solid var(--border);
    padding-bottom: 0.3em;
    color: var(--accent);
  }
  h3 {
    font-size: 1.1rem;
    margin-top: 1.4em;
  }
  .subtitle {
    color: var(--muted);
    font-size: 0.95rem;
    margin-top: 0;
  }
  ul, ol { padding-left: 1.4em; }
  li { margin: 0.3em 0; }
  code {
    background: var(--code-bg);
    padding: 1px 6px;
    border-radius: 4px;
    font-family: "SF Mono", Menlo, Consolas, monospace;
    font-size: 0.9em;
  }
  pre {
    background: var(--code-bg);
    padding: 12px 16px;
    border-radius: 6px;
    overflow-x: auto;
    border: 1px solid var(--border);
  }
  pre code { background: none; padding: 0; }
  .callout {
    background: #fff8c5;
    border-left: 4px solid #d4a72c;
    padding: 12px 16px;
    margin: 16px 0;
    border-radius: 4px;
  }
  .toc {
    background: var(--bg-soft);
    border: 1px solid var(--border);
    border-radius: 6px;
    padding: 16px 24px;
    margin: 24px 0;
  }
  .toc h3 { margin-top: 0; }
  .toc ol { margin: 0; }
  a { color: var(--accent); text-decoration: none; }
  a:hover { text-decoration: underline; }
  table {
    border-collapse: collapse;
    width: 100%;
    margin: 14px 0;
  }
  th, td {
    border: 1px solid var(--border);
    padding: 8px 12px;
    text-align: left;
  }
  th { background: var(--bg-soft); }
  footer {
    margin-top: 60px;
    padding-top: 16px;
    border-top: 1px solid var(--border);
    color: var(--muted);
    font-size: 0.85rem;
  }
</style>
</head>
<body>

<h1>SomaScan Proteomics Analysis Plan</h1>
<p class="subtitle">2 plates · 170 samples · iPD / GBA-PD / LRRK2-PD</p>

<div class="toc">
  <h3>Contents</h3>
  <ol>
    <li><a href="#setup">Project setup</a></li>
    <li><a href="#import">Data import</a></li>
    <li><a href="#qc">Sample- and SOMAmer-level QC</a></li>
    <li><a href="#normalization">Normalization</a></li>
    <li><a href="#batch">Batch / plate correction</a></li>
    <li><a href="#eda">Exploratory analysis</a></li>
    <li><a href="#de">Differential abundance</a></li>
    <li><a href="#viz">Visualization of results</a></li>
    <li><a href="#pathways">Functional / pathway analysis</a></li>
    <li><a href="#report">Reporting &amp; reproducibility</a></li>
    <li><a href="#watchouts">Design-specific watch-outs</a></li>
  </ol>
</div>

<h2 id="setup">1. Project setup</h2>
<ul>
  <li>Clean repo structure: <code>data/raw/</code> (the two <code>.adat</code> files), <code>data/processed/</code>, <code>metadata/</code>, <code>scripts/</code> (numbered: <code>01_qc.R</code>, <code>02_normalize.R</code>, …), <code>results/</code>, <code>figures/</code>, <code>reports/</code>.</li>
  <li>Pin versions: R ≥ 4.3, <code>SomaDataIO</code>, <code>SomaScan.db</code> (annotation), <code>limma</code>, <code>sva</code> (ComBat), <code>DEP</code> or <code>MSstats</code> optional, <code>clusterProfiler</code>/<code>fgsea</code> for enrichment, <code>ggplot2</code>, <code>pheatmap</code>, <code>PCAtools</code>.</li>
  <li>Build a master <code>metadata.csv</code> keyed by <code>SampleId</code> with columns: <code>Plate</code> (1/2), <code>Well</code>, <code>Group</code> (iPD/GBA_PD/LRRK2_PD), <code>Sex</code>, <code>Age</code>, <code>Disease_duration</code>, <code>LEDD</code>, plus any technical covariates.</li>
</ul>
<div class="callout">
  <strong>Confirm group counts per plate first.</strong> Plate confounding with group is the single biggest risk in a 2-plate design — if one plate is mostly LRRK2_PD, correction will struggle.
</div>

<h2 id="import">2. Data import</h2>
<ul>
  <li>Read both <code>.adat</code> files with <code>SomaDataIO::read_adat()</code>; keep them as separate objects first.</li>
  <li><code>rbind</code> only after confirming SOMAmer column sets match exactly (same menu version).</li>
  <li>Filter to human protein SOMAmers: keep <code>Type == "Protein"</code> and <code>Organism == "Human"</code>; drop hybridization controls, calibrators, spuriomers, and non-human SOMAmers from the analytical matrix (keep them for QC).</li>
</ul>

<h2 id="qc">3. Sample- and SOMAmer-level QC</h2>
<ul>
  <li>SomaLogic row flags: <code>RowCheck</code> should be <code>PASS</code>; review <code>NormScale_*</code> values — flag samples where any scale factor is outside 0.4–2.5.</li>
  <li>Compute median signal per sample, plot per plate; drop or flag outliers (&gt; 3 MAD).</li>
  <li>Check buffer/QC control samples and calibrators on each plate — they should cluster tightly.</li>
  <li>SOMAmer filtering: keep those above LOD in a reasonable fraction of samples (e.g. ≥ 50% per group), or filter by CV in pooled controls.</li>
</ul>

<h2 id="normalization">4. Normalization</h2>
<p>SomaLogic's recommended pipeline is partly applied in the <code>.adat</code>; verify and complete it:</p>
<ol>
  <li>Hybridization normalization (within-plate, uses control SOMAmers).</li>
  <li>Plate scaling (median signal per plate).</li>
  <li>Calibration (uses calibrator samples to harmonize SOMAmer-level signal between runs).</li>
  <li>ANML (Adaptive Normalization by Maximum Likelihood) — per-sample step, applied to non-dilution-mix samples.</li>
  <li><code>log2</code>-transform RFU values for downstream stats.</li>
</ol>

<h2 id="batch">5. Batch / plate correction</h2>
<ul>
  <li>PCA and hierarchical clustering colored by <code>Plate</code> and by <code>Group</code> — if PC1/PC2 separate by plate, you have a batch effect.</li>
  <li>Apply <code>sva::ComBat()</code> (or <code>limma::removeBatchEffect</code>) with <code>Plate</code> as the batch and <code>Group</code> plus key covariates protected in the model.</li>
  <li>Re-run PCA after correction to confirm plate separation is reduced without erasing biological signal.</li>
</ul>

<h2 id="eda">6. Exploratory analysis</h2>
<ul>
  <li>PCA, UMAP, and correlation heatmap colored by Group, Sex, Age.</li>
  <li>Sample-sample correlation to detect leftover outliers.</li>
  <li>Variance partitioning (<code>variancePartition</code>) — quantify how much variance each covariate explains; informs your DE model.</li>
</ul>

<h2 id="de">7. Differential abundance</h2>
<p>Fit <code>limma</code> linear models on log2-RFU. Recommended contrasts:</p>
<ul>
  <li>GBA_PD vs iPD</li>
  <li>LRRK2_PD vs iPD</li>
  <li>GBA_PD vs LRRK2_PD</li>
  <li>(If you have controls: each PD group vs controls)</li>
</ul>
<p>Model: <code>~ 0 + Group + Sex + Age + Plate</code> (drop <code>Plate</code> if you fully corrected; otherwise keep it).</p>
<ul>
  <li>Adjust p-values with BH/FDR.</li>
  <li>Report log2FC, AveExpr, t, P, adj.P, plus the SOMAmer's UniProt/Entrez/Target name.</li>
  <li>Sensitivity: rerun without ComBat (Plate as covariate only) and confirm top hits are stable.</li>
</ul>

<h2 id="viz">8. Visualization of results</h2>
<ul>
  <li>Volcano plot per contrast.</li>
  <li>Heatmap of top differentially abundant proteins, scaled by row, annotated by Group/Plate.</li>
  <li>Boxplots for the top 10–20 proteins per contrast.</li>
  <li>Venn / UpSet of overlapping hits across contrasts.</li>
</ul>

<h2 id="pathways">9. Functional / pathway analysis</h2>
<ul>
  <li>Map SOMAmer targets to UniProt → Entrez via <code>SomaScan.db</code> or <code>AnnotationDbi</code>.</li>
  <li>Over-representation analysis (<code>clusterProfiler::enrichGO</code>, KEGG, Reactome) on significant hits.</li>
  <li>GSEA (<code>fgsea</code>) on the full ranked t-statistic — more robust than ORA for proteomics.</li>
  <li>Optional: STRING / network analysis on top hits.</li>
</ul>

<h2 id="report">10. Reporting &amp; reproducibility</h2>
<ul>
  <li>Wrap everything in an Rmd/Quarto report rendered to HTML; commit the rendered version.</li>
  <li>Lock the environment with <code>renv</code> (or a Conda <code>environment.yml</code> if you go Python).</li>
  <li>Final outputs to track in GitHub: <code>results/DE_&lt;contrast&gt;.csv</code>, <code>results/pathways_&lt;contrast&gt;.csv</code>, the QC report, and the final HTML.</li>
</ul>

<h2 id="watchouts">11. Design-specific watch-outs</h2>
<table>
  <thead>
    <tr><th>Risk</th><th>Mitigation</th></tr>
  </thead>
  <tbody>
    <tr>
      <td>Plate confounded with Group</td>
      <td>Cross-tabulate Group × Plate before correction; if imbalanced, rely on Plate as a covariate rather than ComBat.</td>
    </tr>
    <tr>
      <td>Age / Sex differ between genetic vs idiopathic groups</td>
      <td>Always include Sex and Age as covariates in the design matrix.</td>
    </tr>
    <tr>
      <td>Disease duration and LEDD as confounders</td>
      <td>Include as covariates or stratify; check effect with variance partitioning.</td>
    </tr>
    <tr>
      <td>Multiple testing across ~7k SOMAmers</td>
      <td>BH/FDR per contrast; report q-values, not raw p.</td>
    </tr>
    <tr>
      <td>Few hits surviving FDR</td>
      <td>Use GSEA on ranked statistics — does not require individual significance.</td>
    </tr>
  </tbody>
</table>

<footer>
  Drafted for the Somalogic Proteomics project · plan v1
</footer>

</body>
</html>
