let DATA = null;
let replayRaf = null;
let chartRaf = null;
let loadedTsvRows = null;
let mrBarRects = [];
let winChartMeta = null;
let toastTimer = null;
let hasAnimatedKpis = false;

const prefersReducedMotion = () =>
  window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches;

const fmtNum = (n) => Number(n).toLocaleString("en-US");

const PAGE_META = {
  cluster: {
    title: "Cluster & MapReduce Telemetry",
    subtitle: "Adaptive genomic partitioning & exact BAM profiling verified on Apache Hadoop 3.3.6 YARN",
    jumps: [
      { id: "sec-kpis", label: "KPIs" },
      { id: "sec-nodes", label: "Cluster" },
      { id: "sec-benchmark", label: "A/B Benchmark" },
      { id: "sec-replay", label: "YARN Replay" },
      { id: "sec-reducers", label: "HDFS Bytes" }
    ]
  },
  partitioning: {
    title: "Sampling & Partitioning (Stages 1.1–1.4)",
    subtitle: "Index metadata probing, greedy LPT balance, Cochran sample sizing, and HLPT what-if explorer",
    jumps: [
      { id: "sec-lpt", label: "Stage 1.3 LPT" },
      { id: "sec-idxstats", label: "BAM Index Probe" },
      { id: "sec-calculators", label: "Calculators" }
    ]
  },
  baseprofiler: {
    title: "Base Profiler & Columnar Storage",
    subtitle: "Verified 18-column per-base schema, Snappy Parquet compression, JP bins, and 10-kb window analytics",
    jumps: [
      { id: "sec-schema", label: "18-Col Schema" },
      { id: "sec-storage", label: "Parquet Repo" },
      { id: "sec-windows", label: "10-kb Viewer" }
    ]
  },
  architecture: {
    title: "Research Gap & Publication Roadmap",
    subtitle: "Final Year Group Project methodology bridging distributed NGS profiling, sampling, and YARN scheduling",
    jumps: [
      { id: "sec-motivation", label: "Research Goal" },
      { id: "sec-pipeline", label: "Pipeline" },
      { id: "sec-gap-matrix", label: "Gap Matrix" }
    ]
  }
};

function escapeHtml(val) {
  return String(val)
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

function toFiniteNumber(val, fallback = 0) {
  const n = Number(val);
  return Number.isFinite(n) ? n : fallback;
}

function showToast(message, isError = false) {
  const el = document.getElementById("toast");
  if (!el) return;
  el.textContent = message;
  el.classList.toggle("error", isError);
  el.hidden = false;
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => {
    el.hidden = true;
  }, 3200);
}

function setStatus(message, isError = false) {
  const textEl = document.getElementById("status-text");
  const dotEl = document.querySelector("#status-pill .dot");
  if (textEl) textEl.textContent = message;
  if (dotEl) {
    dotEl.classList.toggle("ok", !isError);
    dotEl.classList.toggle("error", isError);
  }
}

function formatChromLabel(chrom) {
  const c = String(chrom || "").trim();
  if (!c) return "unknown";
  if (/^(chr|MT|GL|NC_|hs)/i.test(c)) return c;
  return `chr${c}`;
}

function animateNumber(el, target, formatter, durationMs = 620) {
  if (!el) return;
  if (prefersReducedMotion()) {
    el.textContent = formatter(target);
    return;
  }
  const start = performance.now();
  const step = (now) => {
    const t = Math.min(1, (now - start) / durationMs);
    const eased = 1 - Math.pow(1 - t, 3);
    el.textContent = formatter(target * eased);
    if (t < 1) requestAnimationFrame(step);
    else el.textContent = formatter(target);
  };
  requestAnimationFrame(step);
}

function renderTopbarForTab(tabName) {
  const meta = PAGE_META[tabName] || PAGE_META.cluster;
  document.getElementById("page-title").textContent = meta.title;
  document.getElementById("page-subtitle").textContent = meta.subtitle;

  const jumps = document.getElementById("section-jumps");
  jumps.textContent = "";
  meta.jumps.forEach((j) => {
    const a = document.createElement("a");
    a.className = "jump-pill";
    a.href = `#${j.id}`;
    a.textContent = j.label;
    jumps.appendChild(a);
  });
}

async function init() {
  renderTopbarForTab("cluster");
  setupControls();
  try {
    const res = await fetch("data/phase1_verified.json");
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    DATA = await res.json();
    renderAll(true);
    startReplay("adaptive");
  } catch (err) {
    setStatus(`Load error: ${err.message}`, true);
    showToast(`Failed to load verified telemetry: ${err.message}`, true);
  }
}

function renderAll(animate = false) {
  if (!DATA) return;
  renderKPIs(animate && !hasAnimatedKpis);
  if (animate) hasAnimatedKpis = true;
  renderClusterNodes();
  renderABTable();
  animateStage15Chart(animate);
  renderStage13Buckets();
  renderDatasetTables();
  renderProfileSchema();
  renderStorageBars();
  renderWindowChart();
  updateCochranCalc();
  updateHlptWhatIf();
  updateJpCalc();
}

function renderKPIs(animate = false) {
  const f = DATA.stage15Experiments.contiguousFinalRun;
  const v = DATA.stage16Verification;
  const p = DATA.stage13Partitioning;
  const s = DATA.storage;

  if (animate) {
    animateNumber(document.getElementById("kpi-speedup"), f.speedup, (x) => `${x.toFixed(4)}x`);
    animateNumber(document.getElementById("kpi-concordance"), v.samtoolsConcordancePct, (x) => `${x.toFixed(1)}%`);
    animateNumber(document.getElementById("kpi-imbalance"), p.imbalanceReductionPct, (x) => `${x.toFixed(1)}%`);
    animateNumber(document.getElementById("kpi-snappy"), s.snappyCompressionRatio, (x) => `${x.toFixed(2)}x`);
  } else {
    document.getElementById("kpi-speedup").textContent = `${f.speedup}x`;
    document.getElementById("kpi-concordance").textContent = `${v.samtoolsConcordancePct.toFixed(1)}%`;
    document.getElementById("kpi-imbalance").textContent = `${p.imbalanceReductionPct}%`;
    document.getElementById("kpi-snappy").textContent = `${s.snappyCompressionRatio}x`;
  }

  document.getElementById("kpi-speedup-sub").textContent = `${f.staticWallClockSec}s Static -> ${f.adaptiveWallClockSec}s Adaptive`;
  document.getElementById("kpi-concordance-sub").textContent = `${fmtNum(v.samtoolsConcordanceCount)} bases | ${v.maxCoverageDiscrepancyReads} reads diff`;
  document.getElementById("kpi-imbalance-sub").textContent = `Stage 1.3 SF ${p.staticStragglerFactor} -> ${p.adaptiveStragglerFactor}`;
  document.getElementById("kpi-snappy-sub").textContent = `${s.rawTsvMb.toFixed(1)} MB TSV -> ${s.parquetSnappyMb.toFixed(2)} MB Parquet`;

  const statBtn = document.getElementById("btn-play-stat");
  const adapBtn = document.getElementById("btn-play-adap");
  if (statBtn) statBtn.textContent = `Replay Static (${Number(f.staticWallClockSec).toFixed(2)}s)`;
  if (adapBtn) adapBtn.textContent = `Replay Adaptive (${Number(f.adaptiveWallClockSec).toFixed(2)}s)`;

  document.getElementById("mm-makespan").textContent = `-${Number(f.makespanReductionPct).toFixed(2)}%`;
  document.getElementById("mm-maps").textContent = `-${Number(f.mapTimeReductionPct).toFixed(2)}%`;
  document.getElementById("mm-reduces").textContent = `-${Number(f.reduceTimeReductionPct).toFixed(2)}%`;
}

function renderClusterNodes() {
  const wrap = document.getElementById("cluster-nodes");
  wrap.innerHTML = DATA.cluster.nodes.map((n) => `
    <div class="node-card">
      <div class="node-top">
        <span class="node-name">${escapeHtml(n.name)}</span>
        <span class="pill pill-verified">Score ${escapeHtml(n.speedScore)}</span>
      </div>
      <div class="node-role">${escapeHtml(n.role)}</div>
      <div class="node-specs">
        <span class="node-spec-item">${escapeHtml(n.cores)} vCPU</span>
        <span class="node-spec-item">${escapeHtml(n.ramMb)} MB RAM</span>
        <span class="node-spec-item">${escapeHtml(n.diskGb)} GB Disk</span>
      </div>
      <div class="node-hlpt">
        Stage 1.4 HLPT: <strong>${escapeHtml(n.hlptPartitions.join(", "))}</strong> (${fmtNum(n.hlptReads)} reads)
      </div>
    </div>
  `).join("");
}

function renderABTable() {
  const c = DATA.stage15Experiments.contiguousFinalRun;
  const frag = DATA.stage15Experiments.fragmentedInitialRun;
  const v = DATA.stage16Verification;

  document.getElementById("ab-tbody").innerHTML = `
    <tr>
      <td>Wall-Clock Makespan (Contiguous)</td>
      <td class="num">${escapeHtml(c.staticWallClockSec)} s</td>
      <td class="num"><strong>${escapeHtml(c.adaptiveWallClockSec)} s</strong></td>
      <td class="num impact-col impact-pos">${escapeHtml(c.speedup)}x (-${escapeHtml(c.makespanReductionPct)}%)</td>
    </tr>
    <tr>
      <td>All-Maps Occupied Slot Time</td>
      <td class="num">${fmtNum(c.staticMapMs)} ms</td>
      <td class="num"><strong>${fmtNum(c.adaptiveMapMs)} ms</strong></td>
      <td class="num impact-col impact-pos">-${escapeHtml(c.mapTimeReductionPct)}% slot time</td>
    </tr>
    <tr>
      <td>All-Reduces Occupied Slot Time</td>
      <td class="num">${fmtNum(c.staticReduceMs)} ms</td>
      <td class="num"><strong>${fmtNum(c.adaptiveReduceMs)} ms</strong></td>
      <td class="num impact-col impact-pos">-${escapeHtml(c.reduceTimeReductionPct)}% slot time</td>
    </tr>
    <tr>
      <td>Exact Base-Profile Output Rows</td>
      <td class="num">${fmtNum(v.staticRows)}</td>
      <td class="num">${fmtNum(v.adaptiveRows)}</td>
      <td class="num impact-col impact-teal">100% (SHA-256=${escapeHtml(v.sha256Identical)})</td>
    </tr>
    <tr>
      <td>samtools mpileup Ground Truth</td>
      <td class="num">—</td>
      <td class="num">${fmtNum(v.samtoolsConcordanceCount)}</td>
      <td class="num impact-col impact-pos">${v.samtoolsConcordancePct.toFixed(1)}% (${escapeHtml(v.maxCoverageDiscrepancyReads)} diff)</td>
    </tr>
    <tr>
      <td>Earlier Fragmented Test (100kb/1kb)</td>
      <td class="num">${escapeHtml(frag.staticWallClockSec)} s (CV ${escapeHtml(frag.staticReducerCvPct)}%)</td>
      <td class="num">${escapeHtml(frag.adaptiveWallClockSec)} s (CV ${escapeHtml(frag.adaptiveReducerCvPct)}%)</td>
      <td class="num impact-col impact-warn">${escapeHtml(frag.speedup)}x (fixed in p15a)</td>
    </tr>
  `;

  document.getElementById("hdr-red-static").textContent = `Static (SF ${c.staticReducerSf}, CV ${Number(c.staticReducerCvPct).toFixed(1)}%)`;
  document.getElementById("hdr-red-adap").textContent = `Adaptive (${Number(c.reduceTimeReductionPct).toFixed(1)}% Faster Reduce)`;

  const maxB = Math.max(1, ...c.staticReducerBytes, ...c.adaptiveReducerBytes);
  const renderByteList = (arr, cls) => arr.map((b, i) => `
    <div class="bar-row">
      <div class="bar-meta">
        <span>part-0000${i}</span>
        <span>${(b / (1024 * 1024)).toFixed(2)} MiB</span>
      </div>
      <div class="bar-track">
        <div class="bar-fill ${cls}" data-target-w="${(b / maxB * 100).toFixed(1)}" style="width:0%"></div>
      </div>
    </div>
  `).join("");

  document.getElementById("reducer-bytes-static").innerHTML = renderByteList(c.staticReducerBytes, "fill-amber");
  document.getElementById("reducer-bytes-adap").innerHTML = renderByteList(c.adaptiveReducerBytes, "fill-accent");
  animateBarsIn(document.getElementById("sec-reducers"));
}

function animateBarsIn(container) {
  if (!container) return;
  const fills = container.querySelectorAll(".bar-fill[data-target-w]");
  if (prefersReducedMotion()) {
    fills.forEach((el) => { el.style.width = `${el.dataset.targetW}%`; });
    return;
  }
  fills.forEach((el) => { el.style.width = "0%"; });
  requestAnimationFrame(() => {
    requestAnimationFrame(() => {
      fills.forEach((el) => { el.style.width = `${el.dataset.targetW}%`; });
    });
  });
}

function setupHiDpiCanvas(canvas) {
  const rect = canvas.getBoundingClientRect();
  if (rect.width < 10 || rect.height < 10) return null;
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const cssW = Math.round(rect.width);
  const cssH = Math.round(rect.height);
  if (canvas.width !== Math.round(cssW * dpr) || canvas.height !== Math.round(cssH * dpr)) {
    canvas.width = Math.round(cssW * dpr);
    canvas.height = Math.round(cssH * dpr);
  }
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, W: cssW, H: cssH };
}

function drawRoundedTopRect(ctx, x, y, w, h, r) {
  if (h <= 0) return;
  const rad = Math.min(r, w / 2, h);
  ctx.beginPath();
  ctx.moveTo(x, y + h);
  ctx.lineTo(x, y + rad);
  ctx.quadraticCurveTo(x, y, x + rad, y);
  ctx.lineTo(x + w - rad, y);
  ctx.quadraticCurveTo(x + w, y, x + w, y + rad);
  ctx.lineTo(x + w, y + h);
  ctx.closePath();
  ctx.fill();
}

function animateStage15Chart(animate = true) {
  if (chartRaf) cancelAnimationFrame(chartRaf);
  if (!animate || prefersReducedMotion()) {
    renderStage15Chart(1, -1);
    return;
  }
  const start = performance.now();
  const dur = 520;
  const step = (now) => {
    const t = Math.min(1, (now - start) / dur);
    const eased = 1 - Math.pow(1 - t, 3);
    renderStage15Chart(eased, -1);
    if (t < 1) chartRaf = requestAnimationFrame(step);
    else chartRaf = null;
  };
  chartRaf = requestAnimationFrame(step);
}

function renderStage15Chart(progress = 1, hoverIdx = -1) {
  if (!DATA) return;
  const canvas = document.getElementById("mr-chart");
  const setup = setupHiDpiCanvas(canvas);
  if (!setup) return;
  const { ctx, W, H } = setup;
  ctx.clearRect(0, 0, W, H);

  const c = DATA.stage15Experiments.contiguousFinalRun;
  const f = DATA.stage15Experiments.fragmentedInitialRun;
  const compact = W < 430;
  const groups = [
    { name: "Contiguous Makespan", lines: compact ? ["Contig.", "Total"] : ["Contiguous", "Makespan"], stat: c.staticWallClockSec, adap: c.adaptiveWallClockSec },
    { name: "Maps Slot Time", lines: compact ? ["Maps", "Slot"] : ["Maps", "Slot Time"], stat: +(c.staticMapMs / 1000).toFixed(1), adap: +(c.adaptiveMapMs / 1000).toFixed(1) },
    { name: "Reduces Slot Time", lines: compact ? ["Reduces", "Slot"] : ["Reduces", "Slot Time"], stat: +(c.staticReduceMs / 1000).toFixed(1), adap: +(c.adaptiveReduceMs / 1000).toFixed(1) },
    { name: "Fragmented Makespan", lines: compact ? ["Fragm.", "Test"] : ["Fragmented", "Makespan"], stat: f.staticWallClockSec, adap: f.adaptiveWallClockSec }
  ];

  const maxV = Math.max(1, ...groups.flatMap((g) => [g.stat, g.adap])) * 1.18;
  const padL = compact ? 38 : 46;
  const padR = compact ? 10 : 16;
  const padT = 36;
  const padB = 42;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;

  ctx.strokeStyle = "#e2e8f0";
  ctx.lineWidth = 1;
  ctx.font = `${compact ? 10 : 11}px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif`;
  for (let i = 0; i <= 4; i++) {
    const y = Math.round(padT + (plotH * i) / 4) + 0.5;
    ctx.beginPath();
    ctx.moveTo(padL, y);
    ctx.lineTo(W - padR, y);
    ctx.stroke();

    ctx.fillStyle = "#64748b";
    ctx.textAlign = "right";
    ctx.fillText(`${Math.round(maxV * (1 - i / 4))}s`, padL - 6, y + 4);
  }

  const gW = plotW / groups.length;
  const barW = Math.min(38, Math.max(13, gW * (compact ? 0.28 : 0.27)));
  const gap = compact ? 6 : 8;
  mrBarRects = [];

  groups.forEach((g, idx) => {
    const gx = padL + gW * idx;
    const cx = gx + gW / 2;

    if (idx === hoverIdx) {
      ctx.fillStyle = "rgba(15, 118, 110, 0.06)";
      ctx.fillRect(gx + 4, padT, gW - 8, plotH);
    }

    const hS = (g.stat / maxV) * plotH * progress;
    const hA = (g.adap / maxV) * plotH * progress;
    const xS = cx - barW - gap / 2;
    const xA = cx + gap / 2;

    ctx.fillStyle = idx === hoverIdx ? "#64748b" : "#94a3b8";
    drawRoundedTopRect(ctx, xS, padT + plotH - hS, barW, hS, 4);

    ctx.fillStyle = idx === 3 ? (idx === hoverIdx ? "#b45309" : "#d97706") : (idx === hoverIdx ? "#115e59" : "#0f766e");
    drawRoundedTopRect(ctx, xA, padT + plotH - hA, barW, hA, 4);

    if (progress > 0.85) {
      ctx.textAlign = "center";
      ctx.font = `600 ${compact ? 9 : 10.5}px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif`;
      const fmtVal = (v) => compact ? `${Math.round(v)}s` : `${Number(v).toFixed(1)}s`;
      ctx.fillStyle = "#475569";
      ctx.fillText(fmtVal(g.stat), xS + barW / 2, padT + plotH - hS - 5);
      ctx.fillStyle = idx === 3 ? "#b45309" : "#0f766e";
      ctx.fillText(fmtVal(g.adap), xA + barW / 2, padT + plotH - hA - 5);
    }

    ctx.textAlign = "center";
    ctx.font = `500 ${compact ? 10 : 11}px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif`;
    ctx.fillStyle = idx === hoverIdx ? "#0f172a" : "#334155";
    g.lines.forEach((line, li) => {
      ctx.fillText(line, cx, padT + plotH + 15 + li * 13);
    });

    mrBarRects.push({ idx, x1: gx + 2, x2: gx + gW - 2, cx, group: g });
  });

  // Responsive Legend
  ctx.textAlign = "left";
  ctx.font = `600 ${compact ? 10 : 11}px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif`;
  const legItems = compact
    ? [
        { color: "#94a3b8", text: "Static" },
        { color: "#0f766e", text: "Adaptive" },
        { color: "#d97706", text: "Fragm." }
      ]
    : [
        { color: "#94a3b8", text: "Static Baseline" },
        { color: "#0f766e", text: "Adaptive + HLPT" },
        { color: "#d97706", text: "Fragmented Test" }
      ];
  let lx = padL;
  legItems.forEach((item) => {
    ctx.fillStyle = item.color;
    ctx.fillRect(lx, 10, 10, 10);
    ctx.fillStyle = "#334155";
    ctx.fillText(item.text, lx + 14, 19);
    lx += ctx.measureText(item.text).width + (compact ? 26 : 36);
  });
}

function renderStage13Buckets() {
  const p = DATA.stage13Partitioning;
  const maxR = Math.max(1, ...p.buckets.map((b) => b.reads));
  document.getElementById("s13-bars").innerHTML = p.buckets.map((b) => `
    <div class="bar-row">
      <div class="bar-meta">
        <span><strong>${escapeHtml(b.mapper)}</strong> <span class="sub-chrom">(${escapeHtml(b.chroms)})</span></span>
        <span>${fmtNum(b.reads)} reads (<strong>${escapeHtml(b.loadPct)}%</strong>)</span>
      </div>
      <div class="bar-track">
        <div class="bar-fill fill-accent" data-target-w="${(b.reads / maxR * 100).toFixed(1)}" style="width:0%"></div>
      </div>
    </div>
  `).join("");
  animateBarsIn(document.getElementById("s13-bars"));
}

function renderDatasetTables() {
  document.getElementById("chrom-tbody").innerHTML = DATA.dataset.topChromosomes.map((c) => `
    <tr>
      <td><code>${escapeHtml(formatChromLabel(c.chrom))}</code></td>
      <td class="num">${fmtNum(c.lengthBp)} bp</td>
      <td class="num">${fmtNum(c.mappedReads)}</td>
      <td class="num">${fmtNum(c.unmappedReads)}</td>
    </tr>
  `).join("");
}

function renderProfileSchema() {
  const rows = DATA.profileSchema || DATA.samaddarSchema || [];
  document.getElementById("schema-tbody").innerHTML = rows.map((s) => `
    <tr>
      <td><code>${escapeHtml(s.col)}</code></td>
      <td><span class="pill pill-neutral">${escapeHtml(s.group)}</span></td>
      <td>${escapeHtml(s.desc)}</td>
    </tr>
  `).join("");
}

function renderStorageBars() {
  const s = DATA.storage;
  const items = [
    { name: "Raw Base Profile TSV (18 cols, 5.94M rows)", mb: s.rawTsvMb, ratio: "1.00x baseline", cls: "fill-baseline" },
    { name: "Columnar Parquet + Snappy (Phase 2/3 Repo)", mb: s.parquetSnappyMb, ratio: `${s.snappyCompressionRatio}x smaller`, cls: "fill-accent" },
    { name: "GZIP Compressed TSV (.tsv.gz)", mb: s.tsvGzMb, ratio: `${(s.rawTsvMb / s.tsvGzMb).toFixed(2)}x smaller`, cls: "fill-positive" }
  ];
  document.getElementById("storage-bars").innerHTML = items.map((it) => `
    <div class="bar-row">
      <div class="bar-meta">
        <span>${escapeHtml(it.name)}</span>
        <span><strong>${it.mb.toFixed(2)} MB</strong> (${escapeHtml(it.ratio)})</span>
      </div>
      <div class="bar-track">
        <div class="bar-fill ${it.cls}" data-target-w="${(it.mb / s.rawTsvMb * 100).toFixed(1)}" style="width:0%"></div>
      </div>
    </div>
  `).join("");
  animateBarsIn(document.getElementById("storage-bars"));
}

function buildDemoBenchmarkProfile() {
  const rows = [];
  // Representative 10-kb profile preview reflecting verified benchmark regions (chr1 CNV, chr1 centromere, chr20, chr22, MT)
  for (let i = 0; i < 60; i++) {
    const start = 2000001 + i * 10000;
    const cnvSpike = (i >= 18 && i <= 32) ? 6.5 * Math.sin(((i - 18) / 14) * Math.PI) : 0;
    rows.push({ chrom: "1", start, depth: +(4.2 + cnvSpike + Math.sin(i * 0.5) * 0.9).toFixed(2), gc: +(44 + Math.cos(i * 0.35) * 6).toFixed(1) });
  }
  for (let i = 0; i < 35; i++) {
    const start = 121000001 + i * 10000;
    const centGap = (i >= 8 && i <= 24) ? 0.35 : 3.8;
    rows.push({ chrom: "1", start, depth: +(centGap + Math.abs(Math.sin(i * 0.6)) * 0.5).toFixed(2), gc: +(38 + Math.sin(i * 0.4) * 4).toFixed(1) });
  }
  for (let i = 0; i < 40; i++) {
    const start = 1000001 + i * 10000;
    rows.push({ chrom: "20", start, depth: +(4.5 + Math.sin(i * 0.45) * 1.1).toFixed(2), gc: +(46 + Math.cos(i * 0.3) * 5).toFixed(1) });
  }
  for (let i = 0; i < 40; i++) {
    const start = 16000001 + i * 10000;
    rows.push({ chrom: "22", start, depth: +(4.8 + Math.cos(i * 0.4) * 1.3).toFixed(2), gc: +(48 + Math.sin(i * 0.5) * 5).toFixed(1) });
  }
  for (let i = 0; i < 2; i++) {
    rows.push({ chrom: "MT", start: 1 + i * 10000, depth: i === 0 ? 1042.5 : 986.2, gc: 44.4 });
  }
  return rows;
}

function populateWindowSelector(rows, sourceLabel) {
  loadedTsvRows = rows;
  const chroms = Array.from(new Set(rows.map((r) => r.chrom)));
  const sel = document.getElementById("chrom-select");
  sel.textContent = "";
  const allOpt = document.createElement("option");
  allOpt.value = "ALL";
  allOpt.textContent = `All (${fmtNum(rows.length)} windows)`;
  sel.appendChild(allOpt);
  chroms.forEach((ch) => {
    const opt = document.createElement("option");
    opt.value = ch;
    opt.textContent = formatChromLabel(ch);
    sel.appendChild(opt);
  });
  const pill = document.getElementById("window-source-pill");
  if (pill) pill.textContent = sourceLabel;
  renderWindowChart();
}

function renderWindowChart(hoverIndex = -1) {
  const canvas = document.getElementById("window-canvas");
  const setup = setupHiDpiCanvas(canvas);
  if (!setup) return;
  const { ctx, W, H } = setup;
  ctx.clearRect(0, 0, W, H);

  if (!loadedTsvRows || loadedTsvRows.length === 0) {
    winChartMeta = null;
    const compact = W < 440;
    ctx.textAlign = "center";
    ctx.fillStyle = "#334155";
    ctx.font = `600 ${compact ? 11.5 : 13}px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif`;
    ctx.fillText(compact ? "Tap 'Preview Benchmark Profile' above" : "Upload window_analytics_10kb.tsv or click 'Preview Benchmark Profile' above", W / 2, H / 2 - 8);
    ctx.fillStyle = "#64748b";
    ctx.font = `${compact ? 10.5 : 12}px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif`;
    ctx.fillText(compact ? "or load window_analytics_10kb.tsv from sidebar" : "Interactive dual-axis viewer for per-10kb mean read depth and GC% across chr1, chr20, chr22, and MT", W / 2, H / 2 + 12);
    return;
  }

  const sel = document.getElementById("chrom-select").value;
  const rows = loadedTsvRows.filter((r) => (sel === "ALL" || r.chrom === sel) && Number.isFinite(r.depth) && Number.isFinite(r.gc));
  if (!rows.length) {
    winChartMeta = null;
    return;
  }

  const compact = W < 440;
  const padL = compact ? 44 : 58;
  const padR = compact ? 38 : 52;
  const padT = 32;
  const padB = 30;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;

  let maxD = 1;
  for (let i = 0; i < rows.length; i++) {
    if (rows[i].depth > maxD) maxD = rows[i].depth;
  }

  ctx.strokeStyle = "#e2e8f0";
  ctx.lineWidth = 1;
  ctx.font = "10.5px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif";
  for (let i = 0; i <= 4; i++) {
    const y = Math.round(padT + (plotH * i) / 4) + 0.5;
    ctx.beginPath();
    ctx.moveTo(padL, y);
    ctx.lineTo(W - padR, y);
    ctx.stroke();

    ctx.fillStyle = "#0f766e";
    ctx.textAlign = "right";
    ctx.fillText(`${(maxD * (1 - i / 4)).toFixed(1)}x`, padL - 8, y + 3);

    ctx.fillStyle = "#b45309";
    ctx.textAlign = "left";
    ctx.fillText(`${Math.round(100 * (1 - i / 4))}%`, W - padR + 8, y + 3);
  }

  const xAt = (i) => rows.length === 1 ? padL + plotW / 2 : padL + (i / (rows.length - 1)) * plotW;

  // Subtle depth area fill
  ctx.beginPath();
  rows.forEach((r, i) => {
    const x = xAt(i);
    const y = padT + plotH - (r.depth / maxD) * plotH;
    if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
  });
  ctx.lineTo(xAt(rows.length - 1), padT + plotH);
  ctx.lineTo(xAt(0), padT + plotH);
  ctx.closePath();
  ctx.fillStyle = "rgba(15, 118, 110, 0.08)";
  ctx.fill();

  // Depth line
  ctx.beginPath();
  ctx.strokeStyle = "#0f766e";
  ctx.lineWidth = 2;
  rows.forEach((r, i) => {
    const x = xAt(i);
    const y = padT + plotH - (r.depth / maxD) * plotH;
    if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
  });
  ctx.stroke();

  // GC% line
  ctx.beginPath();
  ctx.strokeStyle = "#d97706";
  ctx.lineWidth = 1.4;
  rows.forEach((r, i) => {
    const x = xAt(i);
    const y = padT + plotH - (Math.min(100, Math.max(0, r.gc)) / 100) * plotH;
    if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
  });
  ctx.stroke();

  if (rows.length === 1 || (hoverIndex >= 0 && hoverIndex < rows.length)) {
    const hi = rows.length === 1 ? 0 : hoverIndex;
    const hr = rows[hi];
    const hx = xAt(hi);
    const hyD = padT + plotH - (hr.depth / maxD) * plotH;
    const hyG = padT + plotH - (Math.min(100, Math.max(0, hr.gc)) / 100) * plotH;

    ctx.strokeStyle = "#94a3b8";
    ctx.setLineDash([4, 3]);
    ctx.beginPath();
    ctx.moveTo(hx, padT);
    ctx.lineTo(hx, padT + plotH);
    ctx.stroke();
    ctx.setLineDash([]);

    ctx.fillStyle = "#0f766e";
    ctx.beginPath(); ctx.arc(hx, hyD, 4.2, 0, Math.PI * 2); ctx.fill();
    ctx.fillStyle = "#d97706";
    ctx.beginPath(); ctx.arc(hx, hyG, 3.8, 0, Math.PI * 2); ctx.fill();
  }

  ctx.textAlign = "left";
  ctx.font = `600 ${compact ? 10 : 11}px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif`;
  ctx.fillStyle = "#0f766e";
  ctx.fillText(`Depth (max ${maxD.toFixed(1)}x)`, padL, 18);
  ctx.textAlign = "right";
  ctx.fillStyle = "#b45309";
  ctx.fillText(`GC% (${fmtNum(rows.length)} win)`, W - padR, 18);

  winChartMeta = { rows, padL, plotW, W, H };
}

function stopReplay() {
  if (replayRaf) {
    cancelAnimationFrame(replayRaf);
    replayRaf = null;
  }
}

function startReplay(mode) {
  if (!DATA) return;
  stopReplay();

  const c = DATA.stage15Experiments.contiguousFinalRun;
  const raceBanner = document.getElementById("race-banner");
  const statePill = document.getElementById("replay-state-pill");

  if (mode === "race") {
    raceBanner.hidden = false;
    raceBanner.innerHTML = `
      <div class="race-row">
        <div class="race-row-head"><span>Static Baseline (p15s.sh)</span><span id="race-stat-lbl">0.00 s / ${c.staticWallClockSec} s</span></div>
        <div class="bar-track"><div class="bar-fill fill-amber instant" id="race-stat-bar" style="width:0%"></div></div>
      </div>
      <div class="race-row">
        <div class="race-row-head"><span>Adaptive + HLPT (p15a.sh)</span><span id="race-adap-lbl">0.00 s / ${c.adaptiveWallClockSec} s</span></div>
        <div class="bar-track"><div class="bar-fill fill-accent instant" id="race-adap-bar" style="width:0%"></div></div>
      </div>
    `;
    mode = "adaptive";
    runReplayTimeline("race", c, statePill);
    return;
  }

  raceBanner.hidden = true;
  runReplayTimeline(mode, c, statePill);
}

function runReplayTimeline(mode, c, statePill) {
  const isRace = mode === "race";
  const displayMode = isRace ? "adaptive" : mode;
  const targetClock = isRace ? c.staticWallClockSec : (displayMode === "static" ? c.staticWallClockSec : c.adaptiveWallClockSec);
  const maxClock = Math.max(c.staticWallClockSec, c.adaptiveWallClockSec, 1);
  const mapTarget = displayMode === "static" ? c.staticMapMs : c.adaptiveMapMs;
  const redTarget = displayMode === "static" ? c.staticReduceMs : c.adaptiveReduceMs;
  const redBytes = displayMode === "static" ? c.staticReducerBytes : c.adaptiveReducerBytes;
  const modeMaxBytes = Math.max(1, ...redBytes);

  const slotsWrap = document.getElementById("replay-slots");
  const fillCls = displayMode === "static" ? "fill-amber" : "fill-accent";

  const reducerCards = redBytes.map((b, i) => {
    const host = i % 2 === 0 ? "slave1" : "slave2";
    return `
      <div class="slot-box">
        <div class="slot-head"><span>Reducer ${i} (${host})</span><span id="rp-red-pct-${i}">0%</span></div>
        <div class="bar-track"><div class="bar-fill ${fillCls} instant" id="rp-red-bar-${i}" style="width:0%"></div></div>
        <div class="slot-sub">Output: ${(b / (1024 * 1024)).toFixed(2)} MiB</div>
      </div>
    `;
  }).join("");

  slotsWrap.innerHTML = `
    <div class="slot-box">
      <div class="slot-head"><span>8 Map Tasks (workers)</span><span id="rp-map-pct">0%</span></div>
      <div class="bar-track"><div class="bar-fill fill-baseline instant" id="rp-map-bar" style="width:0%"></div></div>
      <div class="slot-sub" id="rp-map-sum">Slot Sum: 0 ms</div>
    </div>
    ${reducerCards}
  `;

  const durationMs = prefersReducedMotion() ? 1 : Math.round(2400 * (targetClock / maxClock));
  const t0 = performance.now();
  if (statePill) statePill.textContent = isRace ? "Racing A/B..." : "Replaying...";

  const frame = (now) => {
    const rawFrac = Math.min(1, (now - t0) / durationMs);
    const curSec = targetClock * rawFrac;

    if (isRace) {
      const sPct = Math.min(100, (curSec / c.staticWallClockSec) * 100);
      const aPct = Math.min(100, (curSec / c.adaptiveWallClockSec) * 100);
      const sBar = document.getElementById("race-stat-bar");
      const aBar = document.getElementById("race-adap-bar");
      const sLbl = document.getElementById("race-stat-lbl");
      const aLbl = document.getElementById("race-adap-lbl");
      if (sBar) sBar.style.width = `${sPct.toFixed(1)}%`;
      if (aBar) aBar.style.width = `${aPct.toFixed(1)}%`;
      if (sLbl) sLbl.textContent = `${Math.min(curSec, c.staticWallClockSec).toFixed(2)} s / ${c.staticWallClockSec} s`;
      if (aLbl) {
        const doneTag = aPct >= 100 ? " · Done (-14.05s)" : "";
        aLbl.textContent = `${Math.min(curSec, c.adaptiveWallClockSec).toFixed(2)} s / ${c.adaptiveWallClockSec} s${doneTag}`;
      }
    }

    const slotFrac = isRace ? Math.min(1, curSec / c.adaptiveWallClockSec) : rawFrac;
    const shownClock = isRace ? Math.min(curSec, c.staticWallClockSec) : curSec;
    document.getElementById("replay-clock").textContent = `${shownClock.toFixed(2)} s / ${targetClock} s`;

    const mapPct = Math.min(100, Math.round((slotFrac / 0.58) * 100));
    const redBaseFrac = Math.max(0, (slotFrac - 0.35) / 0.65);

    document.getElementById("rp-map-pct").textContent = `${mapPct}%`;
    document.getElementById("rp-map-bar").style.width = `${mapPct}%`;
    document.getElementById("rp-map-sum").textContent = `Slot Sum: ${fmtNum(Math.round(mapTarget * (mapPct / 100)))} ms`;

    redBytes.forEach((b, i) => {
      const weight = displayMode === "static" ? (0.45 + 0.55 * (b / modeMaxBytes)) : 0.96;
      const pct = Math.min(100, Math.round((redBaseFrac / weight) * 100));
      const pctEl = document.getElementById(`rp-red-pct-${i}`);
      const barEl = document.getElementById(`rp-red-bar-${i}`);
      if (pctEl) pctEl.textContent = `${pct}%`;
      if (barEl) barEl.style.width = `${pct}%`;
    });

    document.getElementById("replay-red-sum").textContent = `${fmtNum(Math.round(redTarget * Math.min(1, redBaseFrac)))} ms`;

    if (rawFrac < 1) {
      replayRaf = requestAnimationFrame(frame);
    } else {
      replayRaf = null;
      if (statePill) statePill.textContent = isRace ? "Adaptive Won (-14.05s)" : "Complete";
    }
  };

  replayRaf = requestAnimationFrame(frame);
}

function updateCochranCalc() {
  const z = parseFloat(document.getElementById("sl-z").value);
  const e = parseFloat(document.getElementById("sl-err").value);
  const n0 = Math.ceil((z * z * 0.25) / (e * e));
  const totalReads = DATA
    ? DATA.stage13Partitioning.buckets.reduce((acc, b) => acc + b.reads, 0)
    : 171503169;
  const strata = 200;
  const totalSampled = n0 * strata;
  const pct = Math.min(100, (totalSampled / totalReads) * 100);

  document.getElementById("val-err").textContent = `${(e * 100).toFixed(1)}%`;
  document.getElementById("cochran-n0").textContent = fmtNum(n0);
  document.getElementById("cochran-pct").textContent = `${pct.toFixed(2)}% (${fmtNum(totalSampled)} reads)`;
}

function updateHlptWhatIf() {
  if (!DATA) return;
  const s1 = parseFloat(document.getElementById("sl-n1").value);
  const s2 = parseFloat(document.getElementById("sl-n2").value);
  const s3 = parseFloat(document.getElementById("sl-n3").value);
  document.getElementById("val-n1").textContent = `${s1.toFixed(1)}x`;
  document.getElementById("val-n2").textContent = `${s2.toFixed(1)}x`;
  document.getElementById("val-n3").textContent = `${s3.toFixed(1)}x`;

  const baseScores = DATA.cluster.nodes.map((n) => toFiniteNumber(n.speedScore, 7.83) * 1000);
  const mults = [s1, s2, s3];
  const nodes = DATA.cluster.nodes.map((n, idx) => ({
    label: idx === 0 ? "Master" : `Slave ${idx}`,
    mult: mults[idx],
    effSpeed: baseScores[idx] * mults[idx],
    hlptLoad: 0,
    rrLoad: 0,
    assigned: []
  }));

  const sortedNodes = nodes.slice().sort((a, b) => b.effSpeed - a.effSpeed);
  const buckets = DATA.stage13Partitioning.buckets.slice().sort((a, b) => b.reads - a.reads);

  buckets.forEach((bk, idx) => {
    const rrNode = sortedNodes[idx % sortedNodes.length];
    rrNode.rrLoad += bk.reads / rrNode.effSpeed;

    let best = sortedNodes[0];
    let bestFin = Infinity;
    for (const nd of sortedNodes) {
      const fin = nd.hlptLoad + bk.reads / nd.effSpeed;
      if (fin < bestFin) {
        bestFin = fin;
        best = nd;
      }
    }
    best.hlptLoad = bestFin;
    best.assigned.push(bk.mapper);
  });

  const rrMax = Math.max(...nodes.map((n) => n.rrLoad));
  const hlptMax = Math.max(...nodes.map((n) => n.hlptLoad));
  const sp = (rrMax / hlptMax).toFixed(3);
  const summary = nodes
    .map((n) => `${escapeHtml(n.label)} (${n.mult.toFixed(1)}x): ${escapeHtml(n.assigned.join(", ") || "—")}`)
    .join(" · ");

  document.getElementById("hlpt-whatif-out").innerHTML = `
    <div>Round-Robin: <strong>${rrMax.toFixed(1)} u</strong> · HLPT Makespan: <strong class="impact-pos">${hlptMax.toFixed(1)} u</strong> · Speedup: <strong class="impact-teal">${sp}x</strong></div>
    <div style="font-size:0.79rem;color:var(--muted);margin-top:6px">${summary}</div>
  `;
}

function updateJpCalc() {
  const sq = parseInt(document.getElementById("sl-sq").value, 10);
  const mq = parseInt(document.getElementById("sl-mq").value, 10);
  document.getElementById("val-sq").textContent = sq;
  document.getElementById("val-mq").textContent = mq;

  const jp = Math.pow(10, -sq / 10) * Math.pow(10, -mq / 10);
  const qSum = sq + mq;
  const bin = qSum <= 10 ? 0 : qSum <= 20 ? 1 : qSum <= 30 ? 2 : 3;
  document.getElementById("jp-out").innerHTML = `
    JP = <code>${jp.toExponential(2)}</code> · Integrated Phred Q = <code>${qSum}</code> → Discrete Bin: <strong class="impact-teal">qual${bin}</strong>
  `;
}

function closeMobileSidebar() {
  document.getElementById("sidebar").classList.remove("open");
  document.getElementById("sidebar-backdrop").classList.remove("open");
  document.body.classList.remove("drawer-open");
  document.getElementById("menu-toggle").setAttribute("aria-expanded", "false");
}

function activateTab(tabName) {
  const tabs = document.querySelectorAll(".side-link");
  const mobileTabs = document.querySelectorAll(".mnav-btn");
  const panels = document.querySelectorAll(".panel");
  tabs.forEach((b) => {
    const isActive = b.dataset.tab === tabName;
    b.classList.toggle("active", isActive);
    b.setAttribute("aria-selected", String(isActive));
    b.setAttribute("tabindex", isActive ? "0" : "-1");
  });
  mobileTabs.forEach((b) => {
    b.classList.toggle("active", b.dataset.tab === tabName);
  });
  panels.forEach((p) => p.classList.toggle("active", p.id === `tab-${tabName}`));
  renderTopbarForTab(tabName);
  closeMobileSidebar();
  window.scrollTo({ top: 0, behavior: "smooth" });

  if (tabName === "cluster") {
    requestAnimationFrame(() => animateStage15Chart(true));
    animateBarsIn(document.getElementById("sec-reducers"));
  }
  if (tabName === "partitioning") {
    animateBarsIn(document.getElementById("s13-bars"));
  }
  if (tabName === "baseprofiler") {
    animateBarsIn(document.getElementById("storage-bars"));
    requestAnimationFrame(() => renderWindowChart());
  }
}

function setupCanvasTooltips() {
  const mrCanvas = document.getElementById("mr-chart");
  const mrTip = document.getElementById("mr-tooltip");
  const inspectMrAt = (clientX, clientY) => {
    const rect = mrCanvas.getBoundingClientRect();
    const x = clientX - rect.left;
    const hit = mrBarRects.find((b) => x >= b.x1 && x <= b.x2);
    if (!hit) {
      mrTip.hidden = true;
      renderStage15Chart(1, -1);
      return;
    }
    renderStage15Chart(1, hit.idx);
    const g = hit.group;
    const deltaPct = (((g.adap - g.stat) / Math.max(0.01, g.stat)) * 100).toFixed(1);
    const sign = Number(deltaPct) > 0 ? "+" : "";
    mrTip.innerHTML = `
      <strong>${escapeHtml(g.name)}</strong>
      Static: ${Number(g.stat).toFixed(2)} s<br />
      Adaptive: ${Number(g.adap).toFixed(2)} s (${sign}${deltaPct}%)
    `;
    mrTip.hidden = false;
    const left = Math.min(rect.width - mrTip.offsetWidth - 8, Math.max(8, x + 10));
    const top = Math.max(8, clientY - rect.top - 56);
    mrTip.style.left = `${left}px`;
    mrTip.style.top = `${top}px`;
  };
  mrCanvas.addEventListener("mousemove", (e) => inspectMrAt(e.clientX, e.clientY));
  mrCanvas.addEventListener("touchstart", (e) => {
    if (e.touches[0]) inspectMrAt(e.touches[0].clientX, e.touches[0].clientY);
  }, { passive: true });
  mrCanvas.addEventListener("mouseleave", () => {
    mrTip.hidden = true;
    renderStage15Chart(1, -1);
  });

  const winCanvas = document.getElementById("window-canvas");
  const winTip = document.getElementById("win-tooltip");
  const inspectWinAt = (clientX, clientY) => {
    if (!winChartMeta || !winChartMeta.rows.length) {
      winTip.hidden = true;
      return;
    }
    const rect = winCanvas.getBoundingClientRect();
    const x = clientX - rect.left;
    const { rows, padL, plotW } = winChartMeta;
    const frac = Math.min(1, Math.max(0, (x - padL) / Math.max(1, plotW)));
    const idx = Math.round(frac * (rows.length - 1));
    const r = rows[idx];
    renderWindowChart(idx);
    winTip.innerHTML = `
      <strong>${escapeHtml(formatChromLabel(r.chrom))}:${fmtNum(r.start)}–${fmtNum(r.start + 9999)}</strong>
      Mean Depth: ${r.depth.toFixed(2)}x<br />
      GC Content: ${r.gc.toFixed(1)}%
    `;
    winTip.hidden = false;
    const left = Math.min(rect.width - winTip.offsetWidth - 8, Math.max(8, x + 10));
    const top = Math.max(8, clientY - rect.top - 58);
    winTip.style.left = `${left}px`;
    winTip.style.top = `${top}px`;
  };
  winCanvas.addEventListener("mousemove", (e) => inspectWinAt(e.clientX, e.clientY));
  winCanvas.addEventListener("touchmove", (e) => {
    if (e.touches[0]) inspectWinAt(e.touches[0].clientX, e.touches[0].clientY);
  }, { passive: true });
  winCanvas.addEventListener("touchstart", (e) => {
    if (e.touches[0]) inspectWinAt(e.touches[0].clientX, e.touches[0].clientY);
  }, { passive: true });
  winCanvas.addEventListener("mouseleave", () => {
    winTip.hidden = true;
    renderWindowChart(-1);
  });
}

function setupControls() {
  const tabButtons = Array.from(document.querySelectorAll(".side-link"));
  tabButtons.forEach((btn, idx) => {
    btn.addEventListener("click", () => activateTab(btn.dataset.tab));
    btn.addEventListener("keydown", (e) => {
      if (e.key === "ArrowDown" || e.key === "ArrowUp") {
        e.preventDefault();
        const nextIdx = (idx + (e.key === "ArrowDown" ? 1 : -1) + tabButtons.length) % tabButtons.length;
        tabButtons[nextIdx].focus();
        activateTab(tabButtons[nextIdx].dataset.tab);
      }
    });
  });

  document.querySelectorAll(".mnav-btn").forEach((btn) => {
    btn.addEventListener("click", () => activateTab(btn.dataset.tab));
  });

  document.getElementById("menu-toggle").addEventListener("click", () => {
    const sb = document.getElementById("sidebar");
    const bd = document.getElementById("sidebar-backdrop");
    const open = !sb.classList.contains("open");
    sb.classList.toggle("open", open);
    bd.classList.toggle("open", open);
    document.body.classList.toggle("drawer-open", open);
    document.getElementById("menu-toggle").setAttribute("aria-expanded", String(open));
  });
  document.getElementById("sidebar-close").addEventListener("click", closeMobileSidebar);
  document.getElementById("sidebar-backdrop").addEventListener("click", closeMobileSidebar);
  document.addEventListener("keydown", (e) => {
    if (e.key === "Escape") closeMobileSidebar();
  });

  document.getElementById("btn-play-stat").addEventListener("click", () => startReplay("static"));
  document.getElementById("btn-play-adap").addEventListener("click", () => startReplay("adaptive"));
  document.getElementById("btn-play-race").addEventListener("click", () => startReplay("race"));
  document.getElementById("btn-demo-tsv").addEventListener("click", () => {
    populateWindowSelector(buildDemoBenchmarkProfile(), "Benchmark Preview");
    showToast("Loaded 177-window benchmark region preview (hover chart to inspect)");
  });

  document.getElementById("sl-z").addEventListener("change", updateCochranCalc);
  document.getElementById("sl-err").addEventListener("input", updateCochranCalc);
  ["sl-n1", "sl-n2", "sl-n3"].forEach((id) => document.getElementById(id).addEventListener("input", updateHlptWhatIf));
  ["sl-sq", "sl-mq"].forEach((id) => document.getElementById(id).addEventListener("input", updateJpCalc));
  document.getElementById("chrom-select").addEventListener("change", () => renderWindowChart(-1));

  setupCanvasTooltips();

  let resizeTimer = null;
  const scheduleChartReflow = () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => {
      renderStage15Chart(1, -1);
      renderWindowChart(-1);
    }, 80);
  };
  window.addEventListener("resize", scheduleChartReflow);
  if (typeof ResizeObserver === "function") {
    const ro = new ResizeObserver(scheduleChartReflow);
    document.querySelectorAll(".chart-box").forEach((box) => ro.observe(box));
  }

  document.getElementById("cluster-file-input").addEventListener("change", (e) => {
    const file = e.target.files[0];
    if (!file) return;
    const reader = new FileReader();
    reader.onload = (ev) => {
      const txt = String(ev.target.result || "");
      if (file.name.toLowerCase().endsWith(".json")) {
        try {
          const obj = JSON.parse(txt);
          const mr = obj.stage_1_5_hadoop_mapreduce;
          const ver = obj.stage_1_6_verification;
          if (!mr || !mr.static_samaddar || !mr.adaptive_proposed || !ver) {
            setStatus("Unsupported JSON schema", true);
            showToast(`Unsupported JSON schema in ${file.name}`, true);
            return;
          }
          const c = DATA.stage15Experiments.contiguousFinalRun;
          c.staticWallClockSec = toFiniteNumber(mr.static_samaddar.wall_clock_sec, c.staticWallClockSec);
          c.adaptiveWallClockSec = toFiniteNumber(mr.adaptive_proposed.wall_clock_sec, c.adaptiveWallClockSec);
          c.speedup = toFiniteNumber(mr.speedup, +(c.staticWallClockSec / Math.max(0.01, c.adaptiveWallClockSec)).toFixed(4));
          c.makespanReductionPct = +(((c.staticWallClockSec - c.adaptiveWallClockSec) / Math.max(0.01, c.staticWallClockSec)) * 100).toFixed(2);
          if (mr.static_samaddar.counters && mr.adaptive_proposed.counters) {
            c.staticMapMs = toFiniteNumber(mr.static_samaddar.counters.map_time_ms, c.staticMapMs);
            c.adaptiveMapMs = toFiniteNumber(mr.adaptive_proposed.counters.map_time_ms, c.adaptiveMapMs);
            c.staticReduceMs = toFiniteNumber(mr.static_samaddar.counters.reduce_time_ms, c.staticReduceMs);
            c.adaptiveReduceMs = toFiniteNumber(mr.adaptive_proposed.counters.reduce_time_ms, c.adaptiveReduceMs);
            c.mapTimeReductionPct = +(((c.staticMapMs - c.adaptiveMapMs) / Math.max(1, c.staticMapMs)) * 100).toFixed(2);
            c.reduceTimeReductionPct = +(((c.staticReduceMs - c.adaptiveReduceMs) / Math.max(1, c.staticReduceMs)) * 100).toFixed(2);
          }
          if (Array.isArray(mr.static_samaddar.reducer_part_bytes)) {
            c.staticReducerBytes = mr.static_samaddar.reducer_part_bytes.map((x) => toFiniteNumber(x, 0));
          }
          if (Array.isArray(mr.adaptive_proposed.reducer_part_bytes)) {
            c.adaptiveReducerBytes = mr.adaptive_proposed.reducer_part_bytes.map((x) => toFiniteNumber(x, 0));
          }
          if (ver.static_vs_adaptive) {
            DATA.stage16Verification.staticRows = toFiniteNumber(ver.static_vs_adaptive.static_rows, DATA.stage16Verification.staticRows);
            DATA.stage16Verification.adaptiveRows = toFiniteNumber(ver.static_vs_adaptive.adaptive_rows, DATA.stage16Verification.adaptiveRows);
            if (typeof ver.static_vs_adaptive.sha256_identical === "boolean") {
              DATA.stage16Verification.sha256Identical = ver.static_vs_adaptive.sha256_identical;
            }
          }
          if (ver.samtools_mpileup_ground_truth) {
            DATA.stage16Verification.samtoolsConcordanceCount = toFiniteNumber(ver.samtools_mpileup_ground_truth.exact_coverage_matches, DATA.stage16Verification.samtoolsConcordanceCount);
            DATA.stage16Verification.samtoolsConcordancePct = toFiniteNumber(ver.samtools_mpileup_ground_truth.concordance_pct, DATA.stage16Verification.samtoolsConcordancePct);
            DATA.stage16Verification.maxCoverageDiscrepancyReads = toFiniteNumber(ver.samtools_mpileup_ground_truth.max_abs_diff, DATA.stage16Verification.maxCoverageDiscrepancyReads);
          }
          renderAll(false);
          startReplay("adaptive");
          setStatus(`Loaded ${file.name}`);
          showToast(`Loaded live cluster telemetry from ${file.name}`);
        } catch (err) {
          setStatus("Invalid JSON", true);
          showToast(`Could not parse JSON: ${err.message}`, true);
        }
      } else {
        const lines = txt.trim().split(/\r?\n/);
        const rows = [];
        for (let i = 0; i < lines.length; i++) {
          const cols = lines[i].split("\t");
          if (cols.length < 6) continue;
          const start = Number(cols[1]);
          const depth = Number(cols[4]);
          const gc = Number(cols[5]);
          if (i === 0 && (!Number.isFinite(start) || !Number.isFinite(depth))) continue;
          if (!Number.isFinite(depth) || !Number.isFinite(gc)) continue;
          rows.push({ chrom: cols[0], start, depth, gc });
        }
        if (rows.length === 0) {
          setStatus("Empty TSV", true);
          showToast(`No valid 10-kb window rows found in ${file.name}`, true);
          return;
        }
        populateWindowSelector(rows, `HDFS TSV (${file.name})`);
        setStatus(`Loaded ${fmtNum(rows.length)} windows`);
        showToast(`Loaded ${fmtNum(rows.length)} real 10-kb windows from ${file.name}`);
        activateTab("baseprofiler");
      }
      e.target.value = "";
    };
    reader.readAsText(file);
  });
}

window.addEventListener("DOMContentLoaded", init);
