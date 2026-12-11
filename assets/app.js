let DATA = null;
let replayTimer = null;
let loadedTsvRows = null;

const fmtNum = (n) => Number(n).toLocaleString("en-US");

async function init() {
  try {
    const res = await fetch("data/phase1_verified.json");
    DATA = await res.json();
    renderAll();
    setupControls();
  } catch (err) {
    document.getElementById("status-pill").textContent = "Failed to load JSON: " + err.message;
  }
}

function renderAll() {
  renderKPIs();
  renderClusterNodes();
  renderABTable();
  renderStage15Chart();
  renderStage13Buckets();
  renderDatasetTables();
  renderSamaddarSchema();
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
  document.getElementById("kpi-snappy-sub").textContent = `${s.rawTsvMb} MB TSV -> ${s.parquetSnappyMb} MB Parquet+Snappy`;
}

function renderClusterNodes() {
  const wrap = document.getElementById("cluster-nodes");
  wrap.innerHTML = DATA.cluster.nodes.map((n) => `
    <div class="card" style="margin-bottom:0">
      <div style="display:flex;justify-content:space-between;align-items:center">
        <strong>${n.name}</strong>
        <span class="tag real">Score ${n.speedScore}</span>
      </div>
      <div style="font-size:0.8rem;color:var(--muted);margin:4px 0 10px">${n.role}</div>
      <div style="font-size:0.84rem">CPU: <code>${n.cores} vCPU</code> | RAM: <code>${n.ramMb} MB</code> | Disk: <code>${n.diskGb} GB</code></div>
      <div style="font-size:0.82rem;color:var(--muted);margin-top:8px">
        Stage 1.4 HLPT: <strong>${n.hlptPartitions.join(", ")}</strong> (${fmtNum(n.hlptReads)} reads)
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
      <td>Wall-Clock Makespan (Contiguous p15s vs p15a)</td>
      <td class="num">${c.staticWallClockSec} s</td>
      <td class="num"><strong>${c.adaptiveWallClockSec} s</strong></td>
      <td class="num" style="color:var(--emerald)"><strong>${c.speedup}x (${c.makespanReductionPct}% faster)</strong></td>
    </tr>
    <tr>
      <td>All-Maps Occupied Slot Time</td>
      <td class="num">${fmtNum(c.staticMapMs)} ms</td>
      <td class="num"><strong>${fmtNum(c.adaptiveMapMs)} ms</strong></td>
      <td class="num" style="color:var(--emerald)">-${c.mapTimeReductionPct}% CPU slot time</td>
    </tr>
    <tr>
      <td>All-Reduces Occupied Slot Time</td>
      <td class="num">${fmtNum(c.staticReduceMs)} ms</td>
      <td class="num"><strong>${fmtNum(c.adaptiveReduceMs)} ms</strong></td>
      <td class="num" style="color:var(--emerald)">-${c.reduceTimeReductionPct}% CPU slot time</td>
    </tr>
    <tr>
      <td>Exact &lt;K1R, V1R&gt; Output Rows</td>
      <td class="num">${fmtNum(v.staticRows)}</td>
      <td class="num">${fmtNum(v.adaptiveRows)}</td>
      <td class="num" style="color:var(--cyan)">100.0% Match (SHA-256=${v.sha256Identical})</td>
    </tr>
    <tr>
      <td>samtools mpileup Ground Truth Match</td>
      <td class="num">—</td>
      <td class="num">${fmtNum(v.samtoolsConcordanceCount)}</td>
      <td class="num" style="color:var(--emerald)">100.0% (${v.maxCoverageDiscrepancyReads} discrepancy)</td>
    </tr>
    <tr>
      <td>Earlier Fragmented Test (100kb/1kb p15.sh)</td>
      <td class="num">${frag.staticWallClockSec} s (CV ${frag.staticReducerCvPct}%)</td>
      <td class="num">${frag.adaptiveWallClockSec} s (CV ${frag.adaptiveReducerCvPct}%)</td>
      <td class="num" style="color:var(--amber)">${frag.speedup}x (spawn overhead -> fixed in p15a)</td>
    </tr>
  `;

  // Reducer bytes vs CPU explanation bars
  const maxB = Math.max(...c.staticReducerBytes, ...c.adaptiveReducerBytes);
  const renderByteList = (arr, color) => arr.map((b, i) => `
    <div class="bar-row">
      <div class="bar-meta"><span>part-0000${i}</span><span>${(b / (1024*1024)).toFixed(2)} MB</span></div>
      <div class="bar-track"><div class="bar-fill" style="width:${(b/maxB*100).toFixed(1)}%;background:${color}"></div></div>
    </div>
  `).join("");
  document.getElementById("reducer-bytes-static").innerHTML = renderByteList(c.staticReducerBytes, "var(--amber)");
  document.getElementById("reducer-bytes-adap").innerHTML = renderByteList(c.adaptiveReducerBytes, "var(--cyan)");
}

function renderStage15Chart() {
  const canvas = document.getElementById("mr-chart");
  const ctx = canvas.getContext("2d");
  const W = canvas.width, H = canvas.height;
  ctx.clearRect(0, 0, W, H);

  const c = DATA.stage15Experiments.contiguousFinalRun;
  const f = DATA.stage15Experiments.fragmentedInitialRun;
  const groups = [
    { label: "Contiguous Makespan (s)", stat: c.staticWallClockSec, adap: c.adaptiveWallClockSec, unit: "s" },
    { label: "Maps Slot Time (s)", stat: +(c.staticMapMs/1000).toFixed(1), adap: +(c.adaptiveMapMs/1000).toFixed(1), unit: "s" },
    { label: "Reduces Slot Time (s)", stat: +(c.staticReduceMs/1000).toFixed(1), adap: +(c.adaptiveReduceMs/1000).toFixed(1), unit: "s" },
    { label: "Fragmented p15 Makespan (s)", stat: f.staticWallClockSec, adap: f.adaptiveWallClockSec, unit: "s" }
  ];
  const maxV = Math.max(...groups.flatMap((g) => [g.stat, g.adap])) * 1.15;

  const padL = 54, padR = 20, padT = 32, padB = 46;
  const plotW = W - padL - padR, plotH = H - padT - padB;
  ctx.strokeStyle = "#24314a";
  ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {
    const y = padT + (plotH * i) / 4;
    ctx.beginPath(); ctx.moveTo(padL, y); ctx.lineTo(W - padR, y); ctx.stroke();
    ctx.fillStyle = "#93a4bf"; ctx.font = "11px sans-serif";
    ctx.fillText(Math.round(maxV * (1 - i / 4)) + "s", 8, y + 4);
  }

  const gW = plotW / groups.length;
  const barW = Math.min(44, gW * 0.28);
  groups.forEach((g, idx) => {
    const cx = padL + gW * idx + gW / 2;
    const hS = (g.stat / maxV) * plotH;
    const hA = (g.adap / maxV) * plotH;

    ctx.fillStyle = "#f59e0b";
    ctx.fillRect(cx - barW - 4, padT + plotH - hS, barW, hS);
    ctx.fillStyle = "#22d3ee";
    ctx.fillRect(cx + 4, padT + plotH - hA, barW, hA);

    ctx.fillStyle = "#e6edf7"; ctx.font = "bold 11px sans-serif"; ctx.textAlign = "center";
    ctx.fillText(g.stat + g.unit, cx - barW/2 - 4, padT + plotH - hS - 6);
    ctx.fillText(g.adap + g.unit, cx + barW/2 + 4, padT + plotH - hA - 6);

    ctx.fillStyle = "#93a4bf"; ctx.font = "11px sans-serif";
    ctx.fillText(g.label, cx, H - 16);
  });

  // Legend
  ctx.textAlign = "left";
  ctx.fillStyle = "#f59e0b"; ctx.fillRect(padL, 8, 12, 12);
  ctx.fillStyle = "#e6edf7"; ctx.fillText("Static (Samaddar Alg 2)", padL + 18, 18);
  ctx.fillStyle = "#22d3ee"; ctx.fillRect(padL + 190, 8, 12, 12);
  ctx.fillStyle = "#e6edf7"; ctx.fillText("Adaptive + HLPT (Ours)", padL + 208, 18);
}

function renderStage13Buckets() {
  const p = DATA.stage13Partitioning;
  const maxR = Math.max(...p.buckets.map((b) => b.reads));
  document.getElementById("s13-bars").innerHTML = p.buckets.map((b) => `
    <div class="bar-row">
      <div class="bar-meta">
        <span><strong>${b.mapper}</strong> <span style="color:var(--muted)">(${b.chroms})</span></span>
        <span>${fmtNum(b.reads)} reads (<strong>${b.loadPct}%</strong>)</span>
      </div>
      <div class="bar-track"><div class="bar-fill" style="width:${(b.reads/maxR*100).toFixed(1)}%;background:linear-gradient(90deg,var(--cyan),var(--emerald))"></div></div>
    </div>
  `).join("");
}

function renderDatasetTables() {
  document.getElementById("chrom-tbody").innerHTML = DATA.dataset.topChromosomes.map((c) => `
    <tr>
      <td><code>chr${c.chrom}</code></td>
      <td class="num">${fmtNum(c.lengthBp)} bp</td>
      <td class="num">${fmtNum(c.mappedReads)}</td>
      <td class="num">${fmtNum(c.unmappedReads)}</td>
    </tr>
  `).join("");
}

function renderSamaddarSchema() {
  document.getElementById("schema-tbody").innerHTML = DATA.samaddarSchema.map((s) => `
    <tr>
      <td><code>${s.col}</code></td>
      <td><span class="tag real">${s.group}</span></td>
      <td>${s.desc}</td>
    </tr>
  `).join("");
}

function renderStorageBars() {
  const s = DATA.storage;
  const items = [
    { name: "Raw BaseProfiler TSV (18 cols, 5.94M rows)", mb: s.rawTsvMb, ratio: "1.00x (baseline)", color: "var(--muted)" },
    { name: "Columnar Parquet + Snappy (Phase 2/3 Repo)", mb: s.parquetSnappyMb, ratio: `${s.snappyCompressionRatio}x smaller`, color: "var(--cyan)" },
    { name: "GZIP Compressed TSV (.tsv.gz)", mb: s.tsvGzMb, ratio: `${(s.rawTsvMb/s.tsvGzMb).toFixed(2)}x smaller`, color: "var(--emerald)" }
  ];
  document.getElementById("storage-bars").innerHTML = items.map((it) => `
    <div class="bar-row">
      <div class="bar-meta"><span>${it.name}</span><span><strong>${it.mb.toFixed(2)} MB</strong> (${it.ratio})</span></div>
      <div class="bar-track"><div class="bar-fill" style="width:${(it.mb/s.rawTsvMb*100).toFixed(1)}%;background:${it.color}"></div></div>
    </div>
  `).join("");
}

function renderWindowChart() {
  const canvas = document.getElementById("window-canvas");
  const ctx = canvas.getContext("2d");
  const W = canvas.width, H = canvas.height;
  ctx.clearRect(0, 0, W, H);

  if (!loadedTsvRows || loadedTsvRows.length === 0) {
    ctx.fillStyle = "#93a4bf";
    ctx.font = "13px sans-serif";
    ctx.textAlign = "center";
    ctx.fillText("Load your real HDFS file `window_analytics_10kb.tsv` (670 windows) using the button above", W / 2, H / 2 - 10);
    ctx.font = "12px sans-serif";
    ctx.fillStyle = "#67e8f9";
    ctx.fillText("Plots real per-10kb Mean Depth & GC% across chr1:2M-3.5M, chr1 centromere, chr20, chr22, MT", W / 2, H / 2 + 16);
    return;
  }

  const sel = document.getElementById("chrom-select").value;
  const rows = loadedTsvRows.filter((r) => sel === "ALL" || r.chrom === sel);
  if (!rows.length) return;

  const padL = 52, padR = 48, padT = 28, padB = 34;
  const plotW = W - padL - padR, plotH = H - padT - padB;
  const maxD = Math.max(1, ...rows.map((r) => r.depth));

  ctx.strokeStyle = "#24314a"; ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {
    const y = padT + (plotH * i) / 4;
    ctx.beginPath(); ctx.moveTo(padL, y); ctx.lineTo(W - padR, y); ctx.stroke();
    ctx.fillStyle = "#93a4bf"; ctx.font = "10px sans-serif"; ctx.textAlign = "right";
    ctx.fillText((maxD * (1 - i / 4)).toFixed(1) + "x", padL - 6, y + 3);
    ctx.textAlign = "left";
    ctx.fillText(Math.round(100 * (1 - i / 4)) + "%", W - padR + 6, y + 3);
  }

  // Depth line
  ctx.beginPath();
  ctx.strokeStyle = "#22d3ee"; ctx.lineWidth = 1.8;
  rows.forEach((r, i) => {
    const x = padL + (i / Math.max(1, rows.length - 1)) * plotW;
    const y = padT + plotH - (r.depth / maxD) * plotH;
    if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
  });
  ctx.stroke();

  // GC% line
  ctx.beginPath();
  ctx.strokeStyle = "#f59e0b"; ctx.lineWidth = 1.3;
  rows.forEach((r, i) => {
    const x = padL + (i / Math.max(1, rows.length - 1)) * plotW;
    const y = padT + plotH - (r.gc / 100) * plotH;
    if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
  });
  ctx.stroke();

  ctx.textAlign = "left";
  ctx.fillStyle = "#22d3ee"; ctx.fillText(`Depth (max ${maxD.toFixed(1)}x)`, padL, 16);
  ctx.fillStyle = "#f59e0b"; ctx.fillText(`GC% (${rows.length} windows)`, padL + 150, 16);
}

function startReplay(mode) {
  if (replayTimer) clearInterval(replayTimer);
  const c = DATA.stage15Experiments.contiguousFinalRun;
  const targetClock = mode === "static" ? c.staticWallClockSec : c.adaptiveWallClockSec;
  const mapTarget = mode === "static" ? c.staticMapMs : c.adaptiveMapMs;
  const redTarget = mode === "static" ? c.staticReduceMs : c.adaptiveReduceMs;
  const redBytes = mode === "static" ? c.staticReducerBytes : c.adaptiveReducerBytes;
  const maxBytes = Math.max(...c.staticReducerBytes, ...c.adaptiveReducerBytes);

  // Scale reducer slot finish fractions proportionally (adaptive reduces earlier & faster)
  const slotsWrap = document.getElementById("replay-slots");
  let tick = 0;
  const totalTicks = 45;

  const renderFrame = (frac) => {
    const curSec = (targetClock * frac).toFixed(2);
    document.getElementById("replay-clock").textContent = `${curSec} s / ${targetClock} s`;
    const mapPct = Math.min(100, Math.round((frac / 0.58) * 100));
    const redBaseFrac = Math.max(0, (frac - 0.35) / 0.65);

    const redHtml = redBytes.map((b, i) => {
      // Simulate realistic straggler lag in Static based on actual uneven bytes
      const weight = mode === "static" ? (0.45 + 0.55 * (b / maxBytes)) : 0.96;
      const pct = Math.min(100, Math.round((redBaseFrac / weight) * 100));
      return `
        <div class="slot-box">
          <div class="stitle"><span>Reducer ${i} (${i < 2 ? "slave1" : "slave2"})</span><span>${pct}%</span></div>
          <div class="bar-track" style="margin-top:6px"><div class="bar-fill" style="width:${pct}%;background:${mode === "static" ? "var(--amber)" : "var(--cyan)"}"></div></div>
          <div style="font-size:0.74rem;color:var(--muted);margin-top:5px">Out: ${(b/(1024*1024)).toFixed(2)} MB</div>
        </div>
      `;
    }).join("");

    slotsWrap.innerHTML = `
      <div class="slot-box">
        <div class="stitle"><span>8 Map Tasks (slaves)</span><span>${mapPct}%</span></div>
        <div class="bar-track" style="margin-top:6px"><div class="bar-fill" style="width:${mapPct}%;background:var(--indigo)"></div></div>
        <div style="font-size:0.74rem;color:var(--muted);margin-top:5px">Slot Sum: ${fmtNum(Math.round(mapTarget * (mapPct/100)))} ms</div>
      </div>
      ${redHtml}
    `;
    document.getElementById("replay-red-sum").textContent = `${fmtNum(Math.round(redTarget * Math.min(1, redBaseFrac)))} ms`;
  };

  renderFrame(0);
  replayTimer = setInterval(() => {
    tick++;
    renderFrame(tick / totalTicks);
    if (tick >= totalTicks) clearInterval(replayTimer);
  }, 55);
}

function updateCochranCalc() {
  const z = parseFloat(document.getElementById("sl-z").value);
  const e = parseFloat(document.getElementById("sl-err").value);
  const n0 = Math.ceil((z * z * 0.25) / (e * e));
  const windows = 30000;
  const totalReads = 55000000;
  const needed = windows * 40;
  const pct = (needed / totalReads) * 100;

  document.getElementById("val-err").textContent = (e * 100).toFixed(1) + "%";
  document.getElementById("cochran-n0").textContent = fmtNum(n0);
  document.getElementById("cochran-pct").textContent = `${pct.toFixed(2)}% (~2% target)`;
}

function updateHlptWhatIf() {
  const s1 = parseFloat(document.getElementById("sl-n1").value);
  const s2 = parseFloat(document.getElementById("sl-n2").value);
  const s3 = parseFloat(document.getElementById("sl-n3").value);
  document.getElementById("val-n1").textContent = s1.toFixed(1) + "x";
  document.getElementById("val-n2").textContent = s2.toFixed(1) + "x";
  document.getElementById("val-n3").textContent = s3.toFixed(1) + "x";

  const buckets = DATA.stage13Partitioning.buckets.slice().sort((a, b) => b.reads - a.reads);
  const speeds = [s1, s2, s3];
  const hlptLoads = [0, 0, 0], rrLoads = [0, 0, 0];
  const hlptAssign = [[], [], []];

  buckets.forEach((bk, idx) => {
    // Round-robin ignores node speed
    rrLoads[idx % 3] += bk.reads / (speeds[idx % 3] * 7830);
    // HLPT picks node minimizing finish time = load + reads / speed
    let best = 0, bestFin = Infinity;
    for (let m = 0; m < 3; m++) {
      const fin = hlptLoads[m] + bk.reads / (speeds[m] * 7830);
      if (fin < bestFin) { bestFin = fin; best = m; }
    }
    hlptLoads[best] = bestFin;
    hlptAssign[best].push(bk.mapper);
  });

  const rrMax = Math.max(...rrLoads), hlptMax = Math.max(...hlptLoads);
  const sp = (rrMax / hlptMax).toFixed(3);
  document.getElementById("hlpt-whatif-out").innerHTML = `
    <div>Round-Robin Makespan: <strong>${rrMax.toFixed(1)}</strong> | HLPT Makespan: <strong style="color:var(--emerald)">${hlptMax.toFixed(1)}</strong> | Speedup: <strong style="color:var(--cyan)">${sp}x</strong></div>
    <div style="font-size:0.8rem;color:var(--muted);margin-top:6px">
      Master (${s1}x): ${hlptAssign[0].join(", ") || "—"} | Slave1 (${s2}x): ${hlptAssign[1].join(", ") || "—"} | Slave2 (${s3}x): ${hlptAssign[2].join(", ") || "—"}
    </div>
  `;
}

function updateJpCalc() {
  const sq = parseInt(document.getElementById("sl-sq").value, 10);
  const mq = parseInt(document.getElementById("sl-mq").value, 10);
  document.getElementById("val-sq").textContent = sq;
  document.getElementById("val-mq").textContent = mq;

  const jp = Math.pow(10, -sq / 10) * Math.pow(10, -mq / 10);
  const qInt = Math.min(sq + mq, 40);
  const bin = qInt <= 10 ? 0 : qInt <= 20 ? 1 : qInt <= 30 ? 2 : 3;
  document.getElementById("jp-out").innerHTML = `
    JP = <code>${jp.toExponential(2)}</code> | Phred Q<sub>int</sub> = <code>${sq + mq}</code> (capped ${qInt}) → Discrete Category: <strong style="color:var(--cyan)">qual${bin}</strong>
  `;
}

function setupControls() {
  document.querySelectorAll(".tab").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll(".tab").forEach((b) => b.classList.remove("active"));
      document.querySelectorAll(".panel").forEach((p) => p.classList.remove("active"));
      btn.classList.add("active");
      document.getElementById("tab-" + btn.dataset.tab).classList.add("active");
      if (btn.dataset.tab === "cluster") renderStage15Chart();
      if (btn.dataset.tab === "baseprofiler") renderWindowChart();
    });
  });

  document.getElementById("btn-play-stat").addEventListener("click", () => startReplay("static"));
  document.getElementById("btn-play-adap").addEventListener("click", () => startReplay("adaptive"));
  document.getElementById("sl-z").addEventListener("change", updateCochranCalc);
  document.getElementById("sl-err").addEventListener("input", updateCochranCalc);
  ["sl-n1", "sl-n2", "sl-n3"].forEach((id) => document.getElementById(id).addEventListener("input", updateHlptWhatIf));
  ["sl-sq", "sl-mq"].forEach((id) => document.getElementById(id).addEventListener("input", updateJpCalc));
  document.getElementById("chrom-select").addEventListener("change", renderWindowChart);

  document.getElementById("cluster-file-input").addEventListener("change", (e) => {
    const file = e.target.files[0];
    if (!file) return;
    const reader = new FileReader();
    reader.onload = (ev) => {
      const txt = ev.target.result;
      if (file.name.endsWith(".json")) {
        try {
          const obj = JSON.parse(txt);
          if (obj.stage_1_5_hadoop_mapreduce && obj.stage_1_6_verification) {
            const mr = obj.stage_1_5_hadoop_mapreduce;
            const ver = obj.stage_1_6_verification;
            const c = DATA.stage15Experiments.contiguousFinalRun;
            c.staticWallClockSec = mr.static_samaddar.wall_clock_sec;
            c.adaptiveWallClockSec = mr.adaptive_proposed.wall_clock_sec;
            c.speedup = mr.speedup;
            c.staticMapMs = mr.static_samaddar.counters.map_time_ms;
            c.adaptiveMapMs = mr.adaptive_proposed.counters.map_time_ms;
            c.staticReduceMs = mr.static_samaddar.counters.reduce_time_ms;
            c.adaptiveReduceMs = mr.adaptive_proposed.counters.reduce_time_ms;
            c.staticReducerBytes = mr.static_samaddar.reducer_part_bytes;
            c.adaptiveReducerBytes = mr.adaptive_proposed.reducer_part_bytes;
            DATA.stage16Verification.staticRows = ver.static_vs_adaptive.static_rows;
            DATA.stage16Verification.adaptiveRows = ver.static_vs_adaptive.adaptive_rows;
            DATA.stage16Verification.samtoolsConcordanceCount = ver.samtools_mpileup_ground_truth.exact_coverage_matches;
            renderAll();
            document.getElementById("status-pill").textContent = `Loaded live JSON: ${file.name}`;
          }
        } catch (err) {
          alert("Could not parse JSON: " + err.message);
        }
      } else {
        // Parse window_analytics_10kb.tsv
        const lines = txt.trim().split(/\r?\n/);
        const rows = [];
        const chroms = new Set();
        for (let i = 1; i < lines.length; i++) {
          const cols = lines[i].split("\t");
          if (cols.length >= 6) {
            chroms.add(cols[0]);
            rows.push({ chrom: cols[0], start: +cols[1], depth: +cols[4], gc: +cols[5] });
          }
        }
        loadedTsvRows = rows;
        const sel = document.getElementById("chrom-select");
        sel.innerHTML = `<option value="ALL">All (${rows.length} windows)</option>` +
          Array.from(chroms).map((ch) => `<option value="${ch}">chr${ch}</option>`).join("");
        document.getElementById("status-pill").textContent = `Loaded ${rows.length} real 10-kb windows from ${file.name}`;
        document.querySelector('[data-tab="baseprofiler"]').click();
        renderWindowChart();
      }
    };
    reader.readAsText(file);
  });

  startReplay("adaptive");
}

window.addEventListener("DOMContentLoaded", init);
