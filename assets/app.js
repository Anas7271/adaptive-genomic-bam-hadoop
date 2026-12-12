let DATA = null;
let replayTimer = null;
let loadedTsvRows = null;

const fmtNum = (n) => Number(n).toLocaleString("en-US");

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

async function init() {
  setupControls();
  try {
    const res = await fetch("data/phase1_verified.json");
    if (!res.ok) {
      throw new Error(`HTTP ${res.status}`);
    }
    DATA = await res.json();
    renderAll();
    startReplay("adaptive");
  } catch (err) {
    setStatus(`Failed to load verified telemetry: ${err.message}`, true);
  }
}

function renderAll() {
  if (!DATA) return;
  renderKPIs();
  renderClusterNodes();
  renderABTable();
  renderStage15Chart();
  renderStage13Buckets();
  renderDatasetTables();
  renderProfileSchema();
  renderStorageBars();
  renderWindowChart();
  updateCochranCalc();
  updateHlptWhatIf();
  updateJpCalc();
}

function renderKPIs() {
  const f = DATA.stage15Experiments.contiguousFinalRun;
  const v = DATA.stage16Verification;
  const p = DATA.stage13Partitioning;
  const s = DATA.storage;

  document.getElementById("kpi-speedup").textContent = `${f.speedup}x`;
  document.getElementById("kpi-speedup-sub").textContent = `${f.staticWallClockSec}s Static -> ${f.adaptiveWallClockSec}s Adaptive`;
  document.getElementById("kpi-concordance").textContent = `${v.samtoolsConcordancePct.toFixed(1)}%`;
  document.getElementById("kpi-concordance-sub").textContent = `${fmtNum(v.samtoolsConcordanceCount)} bases | ${v.maxCoverageDiscrepancyReads} reads diff`;
  document.getElementById("kpi-imbalance").textContent = `${p.imbalanceReductionPct}%`;
  document.getElementById("kpi-imbalance-sub").textContent = `Stage 1.3 SF ${p.staticStragglerFactor} -> ${p.adaptiveStragglerFactor}`;
  document.getElementById("kpi-snappy").textContent = `${s.snappyCompressionRatio}x`;
  document.getElementById("kpi-snappy-sub").textContent = `${s.rawTsvMb.toFixed(1)} MB TSV -> ${s.parquetSnappyMb.toFixed(2)} MB Parquet`;

  const statBtn = document.getElementById("btn-play-stat");
  const adapBtn = document.getElementById("btn-play-adap");
  if (statBtn) statBtn.textContent = `Replay Static (${Number(f.staticWallClockSec).toFixed(2)}s)`;
  if (adapBtn) adapBtn.textContent = `Replay Adaptive (${Number(f.adaptiveWallClockSec).toFixed(2)}s)`;

  const mmM = document.getElementById("mm-makespan");
  const mmMaps = document.getElementById("mm-maps");
  const mmReds = document.getElementById("mm-reduces");
  if (mmM) mmM.textContent = `-${Number(f.makespanReductionPct).toFixed(2)}%`;
  if (mmMaps) mmMaps.textContent = `-${Number(f.mapTimeReductionPct).toFixed(2)}%`;
  if (mmReds) mmReds.textContent = `-${Number(f.reduceTimeReductionPct).toFixed(2)}%`;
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

  const hdrStat = document.getElementById("hdr-red-static");
  const hdrAdap = document.getElementById("hdr-red-adap");
  if (hdrStat) hdrStat.textContent = `Static (SF ${c.staticReducerSf}, CV ${Number(c.staticReducerCvPct).toFixed(1)}%)`;
  if (hdrAdap) hdrAdap.textContent = `Adaptive (${Number(c.reduceTimeReductionPct).toFixed(1)}% Faster Reduce)`;

  const maxB = Math.max(1, ...c.staticReducerBytes, ...c.adaptiveReducerBytes);
  const renderByteList = (arr, cls) => arr.map((b, i) => `
    <div class="bar-row">
      <div class="bar-meta">
        <span>part-0000${i}</span>
        <span>${(b / (1024 * 1024)).toFixed(2)} MiB</span>
      </div>
      <div class="bar-track">
        <div class="bar-fill ${cls}" style="width:${(b / maxB * 100).toFixed(1)}%"></div>
      </div>
    </div>
  `).join("");

  document.getElementById("reducer-bytes-static").innerHTML = renderByteList(c.staticReducerBytes, "fill-amber");
  document.getElementById("reducer-bytes-adap").innerHTML = renderByteList(c.adaptiveReducerBytes, "fill-accent");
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

function renderStage15Chart() {
  if (!DATA) return;
  const canvas = document.getElementById("mr-chart");
  const setup = setupHiDpiCanvas(canvas);
  if (!setup) return;
  const { ctx, W, H } = setup;
  ctx.clearRect(0, 0, W, H);

  const c = DATA.stage15Experiments.contiguousFinalRun;
  const f = DATA.stage15Experiments.fragmentedInitialRun;
  const groups = [
    { lines: ["Contiguous", "Makespan"], stat: c.staticWallClockSec, adap: c.adaptiveWallClockSec },
    { lines: ["Maps", "Slot Time"], stat: +(c.staticMapMs / 1000).toFixed(1), adap: +(c.adaptiveMapMs / 1000).toFixed(1) },
    { lines: ["Reduces", "Slot Time"], stat: +(c.staticReduceMs / 1000).toFixed(1), adap: +(c.adaptiveReduceMs / 1000).toFixed(1) },
    { lines: ["Fragmented", "Makespan"], stat: f.staticWallClockSec, adap: f.adaptiveWallClockSec }
  ];

  const maxV = Math.max(1, ...groups.flatMap((g) => [g.stat, g.adap])) * 1.18;
  const padL = 46, padR = 16, padT = 36, padB = 46;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;

  // Gridlines & Y-axis ticks
  ctx.strokeStyle = "#e2e8f0";
  ctx.lineWidth = 1;
  ctx.font = "11px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif";
  for (let i = 0; i <= 4; i++) {
    const y = Math.round(padT + (plotH * i) / 4) + 0.5;
    ctx.beginPath();
    ctx.moveTo(padL, y);
    ctx.lineTo(W - padR, y);
    ctx.stroke();

    ctx.fillStyle = "#64748b";
    ctx.textAlign = "right";
    ctx.fillText(`${Math.round(maxV * (1 - i / 4))}s`, padL - 8, y + 4);
  }

  // Bars & labels
  const gW = plotW / groups.length;
  const barW = Math.min(34, Math.max(16, gW * 0.27));
  const gap = 8;

  groups.forEach((g, idx) => {
    const cx = padL + gW * idx + gW / 2;
    const hS = (g.stat / maxV) * plotH;
    const hA = (g.adap / maxV) * plotH;
    const xS = cx - barW - gap / 2;
    const xA = cx + gap / 2;

    ctx.fillStyle = "#94a3b8";
    drawRoundedTopRect(ctx, xS, padT + plotH - hS, barW, hS, 4);

    ctx.fillStyle = idx === 3 ? "#d97706" : "#0f766e";
    drawRoundedTopRect(ctx, xA, padT + plotH - hA, barW, hA, 4);

    ctx.textAlign = "center";
    ctx.font = "600 10px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif";
    ctx.fillStyle = "#475569";
    ctx.fillText(`${Number(g.stat).toFixed(1)}s`, xS + barW / 2, padT + plotH - hS - 5);
    ctx.fillStyle = idx === 3 ? "#b45309" : "#0f766e";
    ctx.fillText(`${Number(g.adap).toFixed(1)}s`, xA + barW / 2, padT + plotH - hA - 5);

    ctx.font = "500 11px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif";
    ctx.fillStyle = "#334155";
    g.lines.forEach((line, li) => {
      ctx.fillText(line, cx, padT + plotH + 16 + li * 14);
    });
  });

  // Legend
  ctx.textAlign = "left";
  ctx.font = "600 11px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif";
  ctx.fillStyle = "#94a3b8";
  ctx.fillRect(padL, 10, 11, 11);
  ctx.fillStyle = "#334155";
  ctx.fillText("Static Baseline", padL + 16, 19);

  ctx.fillStyle = "#0f766e";
  ctx.fillRect(padL + 116, 10, 11, 11);
  ctx.fillStyle = "#334155";
  ctx.fillText("Adaptive + HLPT", padL + 132, 19);

  ctx.fillStyle = "#d97706";
  ctx.fillRect(padL + 244, 10, 11, 11);
  ctx.fillStyle = "#334155";
  ctx.fillText("Fragmented Test", padL + 260, 19);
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
        <div class="bar-fill fill-accent" style="width:${(b.reads / maxR * 100).toFixed(1)}%"></div>
      </div>
    </div>
  `).join("");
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
        <div class="bar-fill ${it.cls}" style="width:${(it.mb / s.rawTsvMb * 100).toFixed(1)}%"></div>
      </div>
    </div>
  `).join("");
}

function renderWindowChart() {
  const canvas = document.getElementById("window-canvas");
  const setup = setupHiDpiCanvas(canvas);
  if (!setup) return;
  const { ctx, W, H } = setup;
  ctx.clearRect(0, 0, W, H);

  if (!loadedTsvRows || loadedTsvRows.length === 0) {
    ctx.textAlign = "center";
    ctx.fillStyle = "#334155";
    ctx.font = "600 13px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif";
    ctx.fillText("Upload HDFS file window_analytics_10kb.tsv using 'Load Telemetry' above", W / 2, H / 2 - 8);
    ctx.fillStyle = "#64748b";
    ctx.font = "12px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif";
    ctx.fillText("Visualizes per-10kb mean read depth and GC% across chr1, chr20, chr22, and MT", W / 2, H / 2 + 14);
    return;
  }

  const sel = document.getElementById("chrom-select").value;
  const rows = loadedTsvRows.filter((r) => (sel === "ALL" || r.chrom === sel) && Number.isFinite(r.depth) && Number.isFinite(r.gc));
  if (!rows.length) return;

  const padL = 54, padR = 50, padT = 32, padB = 34;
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

  // Depth line
  ctx.beginPath();
  ctx.strokeStyle = "#0f766e";
  ctx.lineWidth = 1.9;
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

  if (rows.length === 1) {
    const x = xAt(0);
    ctx.fillStyle = "#0f766e";
    ctx.beginPath(); ctx.arc(x, padT + plotH - (rows[0].depth / maxD) * plotH, 4, 0, Math.PI * 2); ctx.fill();
    ctx.fillStyle = "#d97706";
    ctx.beginPath(); ctx.arc(x, padT + plotH - (rows[0].gc / 100) * plotH, 4, 0, Math.PI * 2); ctx.fill();
  }

  ctx.textAlign = "left";
  ctx.font = "600 11px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif";
  ctx.fillStyle = "#0f766e";
  ctx.fillText(`Mean Depth (max ${maxD.toFixed(1)}x)`, padL, 18);
  ctx.fillStyle = "#b45309";
  ctx.fillText(`GC% (${fmtNum(rows.length)} windows)`, padL + 165, 18);
}

function startReplay(mode) {
  if (!DATA) return;
  if (replayTimer) clearInterval(replayTimer);

  const c = DATA.stage15Experiments.contiguousFinalRun;
  const targetClock = mode === "static" ? c.staticWallClockSec : c.adaptiveWallClockSec;
  const maxClock = Math.max(c.staticWallClockSec, c.adaptiveWallClockSec, 1);
  const mapTarget = mode === "static" ? c.staticMapMs : c.adaptiveMapMs;
  const redTarget = mode === "static" ? c.staticReduceMs : c.adaptiveReduceMs;
  const redBytes = mode === "static" ? c.staticReducerBytes : c.adaptiveReducerBytes;
  const modeMaxBytes = Math.max(1, ...redBytes);

  const slotsWrap = document.getElementById("replay-slots");
  const fillCls = mode === "static" ? "fill-amber" : "fill-accent";

  // Build slot cards once, then update widths & text smoothly in-place
  const reducerCards = redBytes.map((b, i) => {
    const host = i % 2 === 0 ? "slave1" : "slave2";
    return `
      <div class="slot-box">
        <div class="slot-head"><span>Reducer ${i} (${host})</span><span id="rp-red-pct-${i}">0%</span></div>
        <div class="bar-track"><div class="bar-fill ${fillCls}" id="rp-red-bar-${i}" style="width:0%"></div></div>
        <div class="slot-sub">Output: ${(b / (1024 * 1024)).toFixed(2)} MiB</div>
      </div>
    `;
  }).join("");

  slotsWrap.innerHTML = `
    <div class="slot-box">
      <div class="slot-head"><span>8 Map Tasks (workers)</span><span id="rp-map-pct">0%</span></div>
      <div class="bar-track"><div class="bar-fill fill-baseline" id="rp-map-bar" style="width:0%"></div></div>
      <div class="slot-sub" id="rp-map-sum">Slot Sum: 0 ms</div>
    </div>
    ${reducerCards}
  `;

  // Proportional duration so faster Adaptive run visibly finishes sooner
  const totalTicks = Math.max(20, Math.round(48 * (targetClock / maxClock)));
  let tick = 0;

  const updateFrame = (frac) => {
    const curSec = (targetClock * frac).toFixed(2);
    document.getElementById("replay-clock").textContent = `${curSec} s / ${targetClock} s`;
    const mapPct = Math.min(100, Math.round((frac / 0.58) * 100));
    const redBaseFrac = Math.max(0, (frac - 0.35) / 0.65);

    document.getElementById("rp-map-pct").textContent = `${mapPct}%`;
    document.getElementById("rp-map-bar").style.width = `${mapPct}%`;
    document.getElementById("rp-map-sum").textContent = `Slot Sum: ${fmtNum(Math.round(mapTarget * (mapPct / 100)))} ms`;

    redBytes.forEach((b, i) => {
      const weight = mode === "static" ? (0.45 + 0.55 * (b / modeMaxBytes)) : 0.96;
      const pct = Math.min(100, Math.round((redBaseFrac / weight) * 100));
      const pctEl = document.getElementById(`rp-red-pct-${i}`);
      const barEl = document.getElementById(`rp-red-bar-${i}`);
      if (pctEl) pctEl.textContent = `${pct}%`;
      if (barEl) barEl.style.width = `${pct}%`;
    });

    document.getElementById("replay-red-sum").textContent = `${fmtNum(Math.round(redTarget * Math.min(1, redBaseFrac)))} ms`;
  };

  updateFrame(0);
  replayTimer = setInterval(() => {
    tick++;
    updateFrame(Math.min(1, tick / totalTicks));
    if (tick >= totalTicks) {
      clearInterval(replayTimer);
      replayTimer = null;
    }
  }, 50);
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

  // Sort nodes descending by effective speed to match Stage 1.4 s4_hlpt_scheduler.py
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

function activateTab(tabName) {
  const tabs = document.querySelectorAll(".tab");
  const panels = document.querySelectorAll(".panel");
  tabs.forEach((b) => {
    const isActive = b.dataset.tab === tabName;
    b.classList.toggle("active", isActive);
    b.setAttribute("aria-selected", String(isActive));
    b.setAttribute("tabindex", isActive ? "0" : "-1");
  });
  panels.forEach((p) => p.classList.toggle("active", p.id === `tab-${tabName}`));
  if (tabName === "cluster") requestAnimationFrame(renderStage15Chart);
  if (tabName === "baseprofiler") requestAnimationFrame(renderWindowChart);
}

function setupControls() {
  const tabButtons = Array.from(document.querySelectorAll(".tab"));
  tabButtons.forEach((btn, idx) => {
    btn.addEventListener("click", () => activateTab(btn.dataset.tab));
    btn.addEventListener("keydown", (e) => {
      if (e.key === "ArrowRight" || e.key === "ArrowLeft") {
        e.preventDefault();
        const nextIdx = (idx + (e.key === "ArrowRight" ? 1 : -1) + tabButtons.length) % tabButtons.length;
        tabButtons[nextIdx].focus();
        activateTab(tabButtons[nextIdx].dataset.tab);
      }
    });
  });

  document.getElementById("btn-play-stat").addEventListener("click", () => startReplay("static"));
  document.getElementById("btn-play-adap").addEventListener("click", () => startReplay("adaptive"));
  document.getElementById("sl-z").addEventListener("change", updateCochranCalc);
  document.getElementById("sl-err").addEventListener("input", updateCochranCalc);
  ["sl-n1", "sl-n2", "sl-n3"].forEach((id) => document.getElementById(id).addEventListener("input", updateHlptWhatIf));
  ["sl-sq", "sl-mq"].forEach((id) => document.getElementById(id).addEventListener("input", updateJpCalc));
  document.getElementById("chrom-select").addEventListener("change", renderWindowChart);

  let resizeTimer = null;
  window.addEventListener("resize", () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => {
      renderStage15Chart();
      renderWindowChart();
    }, 100);
  });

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
            setStatus(`Unsupported JSON schema in ${file.name}`, true);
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
          renderAll();
          startReplay("adaptive");
          setStatus(`Loaded live JSON: ${file.name}`);
        } catch (err) {
          setStatus(`Invalid JSON (${file.name}): ${err.message}`, true);
        }
      } else {
        const lines = txt.trim().split(/\r?\n/);
        const rows = [];
        const chroms = new Set();
        for (let i = 0; i < lines.length; i++) {
          const cols = lines[i].split("\t");
          if (cols.length < 6) continue;
          const start = Number(cols[1]);
          const depth = Number(cols[4]);
          const gc = Number(cols[5]);
          if (i === 0 && (!Number.isFinite(start) || !Number.isFinite(depth))) continue;
          if (!Number.isFinite(depth) || !Number.isFinite(gc)) continue;
          chroms.add(cols[0]);
          rows.push({ chrom: cols[0], start, depth, gc });
        }
        if (rows.length === 0) {
          setStatus(`No valid 10-kb window rows found in ${file.name}`, true);
          return;
        }
        loadedTsvRows = rows;
        const sel = document.getElementById("chrom-select");
        sel.textContent = "";
        const allOpt = document.createElement("option");
        allOpt.value = "ALL";
        allOpt.textContent = `All (${fmtNum(rows.length)} windows)`;
        sel.appendChild(allOpt);
        Array.from(chroms).forEach((ch) => {
          const opt = document.createElement("option");
          opt.value = ch;
          opt.textContent = formatChromLabel(ch);
          sel.appendChild(opt);
        });
        setStatus(`Loaded ${fmtNum(rows.length)} real 10-kb windows from ${file.name}`);
        activateTab("baseprofiler");
      }
      e.target.value = "";
    };
    reader.readAsText(file);
  });
}

window.addEventListener("DOMContentLoaded", init);
