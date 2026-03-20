const VALID = new Set(["A", "T", "C", "G"]);
const COMPLEMENT = { A: "T", T: "A", C: "G", G: "C" };
const STOP_CODONS = new Set(["TAA", "TAG", "TGA"]);
const MOTIFS = {
  TATA_box_like: "TATAAA",
  Kozak_like: "GCCACCATG",
  PolyA_signal: "AATAAA",
  CpG: "CG",
};
const RESTRICTION = {
  EcoRI: "GAATTC",
  BamHI: "GGATCC",
  HindIII: "AAGCTT",
  NotI: "GCGGCCGC",
  XhoI: "CTCGAG",
};
const CODON_TABLE = {
  TTT: "F", TTC: "F", TTA: "L", TTG: "L", TCT: "S", TCC: "S", TCA: "S", TCG: "S",
  TAT: "Y", TAC: "Y", TAA: "*", TAG: "*", TGT: "C", TGC: "C", TGA: "*", TGG: "W",
  CTT: "L", CTC: "L", CTA: "L", CTG: "L", CCT: "P", CCC: "P", CCA: "P", CCG: "P",
  CAT: "H", CAC: "H", CAA: "Q", CAG: "Q", CGT: "R", CGC: "R", CGA: "R", CGG: "R",
  ATT: "I", ATC: "I", ATA: "I", ATG: "M", ACT: "T", ACC: "T", ACA: "T", ACG: "T",
  AAT: "N", AAC: "N", AAA: "K", AAG: "K", AGT: "S", AGC: "S", AGA: "R", AGG: "R",
  GTT: "V", GTC: "V", GTA: "V", GTG: "V", GCT: "A", GCC: "A", GCA: "A", GCG: "A",
  GAT: "D", GAC: "D", GAA: "E", GAG: "E", GGT: "G", GGC: "G", GGA: "G", GGG: "G",
};
const BASE_COLORS = { A: "#2b79c2", T: "#ef8d2f", C: "#31a660", G: "#ca3737" };

let input;
let analyzeBtn;
let demoBtn;
let validationMessage;
let primaryMetrics;
let complexityMetrics;
let signalMetrics;
let orfOutput;
let canvas;
let ctx;
let speedRange;
let labelDensity;
let showSignals;
let lastSequence = "";
let animationAngle = 0;
let animationFrame = null;
let signalPositions = { start: [], stop: [], motifs: [], protein: [] };

function cleanSequence(raw) {
  return raw.replace(/\s+/g, "").toUpperCase();
}

function validateDNA(sequence) {
  if (!sequence.length) return { ok: false, invalid: ["(empty)"] };
  const invalid = [...new Set(sequence.split("").filter((x) => !VALID.has(x)))];
  return { ok: invalid.length === 0, invalid };
}

function gcContent(sequence) {
  const gc = [...sequence].filter((b) => b === "G" || b === "C").length;
  return (gc / sequence.length) * 100;
}

function reverseComplement(sequence) {
  return [...sequence].reverse().map((b) => COMPLEMENT[b]).join("");
}

function codons(sequence) {
  const out = [];
  for (let i = 0; i + 2 < sequence.length; i += 3) out.push(sequence.slice(i, i + 3));
  return out;
}

function translate(sequence, frame = 0) {
  const out = [];
  for (let i = frame; i + 2 < sequence.length; i += 3) {
    out.push(CODON_TABLE[sequence.slice(i, i + 3)] || "X");
  }
  return out.join("");
}

function sixFrames(sequence) {
  const rev = reverseComplement(sequence);
  return {
    "+1": translate(sequence, 0),
    "+2": translate(sequence, 1),
    "+3": translate(sequence, 2),
    "-1": translate(rev, 0),
    "-2": translate(rev, 1),
    "-3": translate(rev, 2),
  };
}

function shannonEntropy(sequence) {
  const counts = nucleotideCounts(sequence);
  let e = 0;
  for (const b of ["A", "T", "C", "G"]) {
    const p = counts[b] / sequence.length;
    if (p > 0) e -= p * Math.log2(p);
  }
  return e;
}

function nucleotideCounts(sequence) {
  const c = { A: 0, T: 0, C: 0, G: 0 };
  for (const b of sequence) c[b] += 1;
  return c;
}

function kmerFreq(sequence, k) {
  const m = new Map();
  for (let i = 0; i + k <= sequence.length; i++) {
    const s = sequence.slice(i, i + k);
    m.set(s, (m.get(s) || 0) + 1);
  }
  return [...m.entries()].sort((a, b) => b[1] - a[1]).slice(0, 8);
}

function codonUsage(sequence) {
  const m = new Map();
  for (const c of codons(sequence)) m.set(c, (m.get(c) || 0) + 1);
  return [...m.entries()].sort((a, b) => b[1] - a[1]).slice(0, 10);
}

function motifHits(sequence, patterns) {
  const out = {};
  for (const [name, motif] of Object.entries(patterns)) {
    const pos = [];
    for (let i = 0; i + motif.length <= sequence.length; i++) {
      if (sequence.slice(i, i + motif.length) === motif) pos.push(i);
    }
    if (pos.length) out[name] = pos;
  }
  return out;
}

function findCodonPositions(sequence) {
  const start = [];
  const stop = [];
  for (let i = 0; i + 2 < sequence.length; i++) {
    const c = sequence.slice(i, i + 3);
    if (c === "ATG") start.push(i);
    if (STOP_CODONS.has(c)) stop.push(i);
  }
  return { start, stop };
}

function buildSignalPositions(sequence, motifs, orfs) {
  const codon = findCodonPositions(sequence);
  const motifStarts = Object.values(motifs).flat().map((x) => x);
  const proteinStarts = orfs.map((o) => o.aaStart * 3).filter((x) => Number.isFinite(x));
  return {
    start: codon.start,
    stop: codon.stop,
    motifs: motifStarts,
    protein: proteinStarts,
  };
}

function findORFs(protein, frameLabel, minAA = 8) {
  const out = [];
  let i = 0;
  while (i < protein.length) {
    if (protein[i] === "M") {
      let j = i + 1;
      while (j < protein.length && protein[j] !== "*") j += 1;
      if (j < protein.length && j - i >= minAA) {
        out.push({
          frame: frameLabel,
          aaStart: i,
          aaStop: j,
          aaLength: j - i,
          peptide: protein.slice(i, j),
        });
      }
      i = j + 1;
    } else {
      i += 1;
    }
  }
  return out;
}

function allORFs(sequence) {
  const frames = sixFrames(sequence);
  const all = [];
  for (const [f, p] of Object.entries(frames)) all.push(...findORFs(p, f));
  return all.sort((a, b) => b.aaLength - a.aaLength).slice(0, 12);
}

function renderMetricGrid(target, metrics) {
  target.innerHTML = "";
  for (const [k, v] of metrics) {
    const d = document.createElement("div");
    d.className = "metric";
    d.innerHTML = `<div class="k">${k}</div><div class="v">${v}</div>`;
    target.appendChild(d);
  }
}

function renderHelix(sequence) {
  const w = canvas.width;
  const h = canvas.height;
  ctx.clearRect(0, 0, w, h);

  const n = Math.min(sequence.length, 220);
  const centerX = w / 2;
  const topPad = 34;
  const step = (h - 2 * topPad) / Math.max(n, 1);
  const radius = 120 + Math.sin(animationAngle * 0.6) * 6;
  const turn = (Math.PI * 2) / 11.0;
  const rotate = animationAngle * 0.9;

  const left = [];
  const right = [];
  for (let i = 0; i < n; i++) {
    const t = i * turn + rotate;
    const y = topPad + i * step;
    const x1 = centerX + Math.cos(t) * radius;
    const x2 = centerX + Math.cos(t + Math.PI) * radius;
    left.push({ x: x1, y, z: Math.sin(t), base: sequence[i] });
    right.push({ x: x2, y, z: Math.sin(t + Math.PI), base: COMPLEMENT[sequence[i]] });
  }

  function drawStrand(points, alpha, width) {
    ctx.strokeStyle = `rgba(18, 122, 78, ${alpha})`;
    ctx.lineWidth = width;
    ctx.beginPath();
    points.forEach((p, i) => (i ? ctx.lineTo(p.x, p.y) : ctx.moveTo(p.x, p.y)));
    ctx.stroke();
  }

  drawStrand(left, 0.9, 3);
  drawStrand(right, 0.65, 2.2);

  for (let i = 0; i < n; i++) {
    const l = left[i];
    const r = right[i];
    const depth = (l.z + 1) / 2;
    ctx.strokeStyle = `rgba(90,120,105,${0.2 + 0.55 * depth})`;
    ctx.lineWidth = 1.1;
    ctx.beginPath();
    ctx.moveTo(l.x, l.y);
    ctx.lineTo(r.x, r.y);
    ctx.stroke();

    const s = 4 + depth * 2.4;
    ctx.fillStyle = BASE_COLORS[l.base];
    ctx.beginPath();
    ctx.arc(l.x, l.y, s, 0, Math.PI * 2);
    ctx.fill();

    ctx.fillStyle = BASE_COLORS[r.base];
    ctx.beginPath();
    ctx.arc(r.x, r.y, Math.max(2.2, s - 0.7), 0, Math.PI * 2);
    ctx.fill();

    const densityValue = labelDensity ? labelDensity.value : "medium";
    const labelStep = densityValue === "high" ? 4 : densityValue === "low" ? 16 : 9;
    if (i % Math.max(1, Math.floor(n / labelStep)) === 0) {
      ctx.fillStyle = "#21503d";
      ctx.font = "11px ui-monospace, SFMono-Regular, Menlo, Consolas, monospace";
      ctx.fillText(`${i + 1}:${l.base}-${r.base}`, (l.x + r.x) / 2 - 20, l.y - 4);
    }
  }

  if (showSignals && showSignals.checked) {
    const overlays = [
      { key: "start", color: "#7e57c2", label: "START" },
      { key: "stop", color: "#00acc1", label: "STOP" },
      { key: "motifs", color: "#fb8c00", label: "MOTIF" },
      { key: "protein", color: "#d81b60", label: "ORF" },
    ];
    overlays.forEach((layer) => {
      signalPositions[layer.key].forEach((pos) => {
        if (pos < n) {
          const p = left[pos];
          ctx.strokeStyle = layer.color;
          ctx.lineWidth = 1.3;
          ctx.beginPath();
          ctx.arc(p.x, p.y, 8, 0, Math.PI * 2);
          ctx.stroke();
          ctx.fillStyle = layer.color;
          ctx.font = "10px ui-monospace, SFMono-Regular, Menlo, Consolas, monospace";
          ctx.fillText(layer.label, p.x + 9, p.y - 3);
        }
      });
    });
  }
}

function startAnimation() {
  if (animationFrame) cancelAnimationFrame(animationFrame);
  const speed = speedRange ? Number(speedRange.value) / 2500 : 0.015;
  function loop() {
    if (lastSequence) {
      animationAngle += speed;
      renderHelix(lastSequence);
    }
    animationFrame = requestAnimationFrame(loop);
  }
  loop();
}

function analyze() {
  const seq = cleanSequence(input.value);
  input.value = seq;
  const valid = validateDNA(seq);
  if (!valid.ok) {
    validationMessage.textContent = `Invalid sequence: ${valid.invalid.join(", ")}`;
    validationMessage.style.color = "#b53b3b";
    return;
  }

  validationMessage.textContent = `Valid sequence loaded (${seq.length} nt)`;
  validationMessage.style.color = "#178357";

  const counts = nucleotideCounts(seq);
  const gc = gcContent(seq);
  const entropy = shannonEntropy(seq);
  const cc = findCodonPositions(seq);
  const codonTop = codonUsage(seq).map(([c, n]) => `${c}:${n}`).join(" | ") || "N/A";
  const k2 = kmerFreq(seq, 2).map(([k, n]) => `${k}:${n}`).join(" | ") || "N/A";
  const k3 = kmerFreq(seq, 3).map(([k, n]) => `${k}:${n}`).join(" | ") || "N/A";
  const motif = motifHits(seq, MOTIFS);
  const restrict = motifHits(seq, RESTRICTION);
  const motifCount = Object.values(motif).reduce((a, b) => a + b.length, 0);
  const restrictCount = Object.values(restrict).reduce((a, b) => a + b.length, 0);

  renderMetricGrid(primaryMetrics, [
    ["Length (nt)", seq.length],
    ["GC Content", `${gc.toFixed(2)}%`],
    ["A/T/C/G", `${counts.A}/${counts.T}/${counts.C}/${counts.G}`],
    ["Start codons", cc.start.length],
    ["Stop codons", cc.stop.length],
    ["Rev-comp length", reverseComplement(seq).length],
  ]);

  renderMetricGrid(complexityMetrics, [
    ["Shannon entropy", `${entropy.toFixed(4)} bits/base`],
    ["Top 2-mers", k2],
    ["Top 3-mers", k3],
    ["Top codons", codonTop],
    ["Motif hits", motifCount],
    ["Restriction hits", restrictCount],
  ]);

  const motifLines = Object.entries(motif)
    .map(([name, pos]) => `${name}: ${pos.slice(0, 12).join(", ")}`)
    .join(" | ") || "None";
  const restrictionLines = Object.entries(restrict)
    .map(([name, pos]) => `${name}: ${pos.slice(0, 12).join(", ")}`)
    .join(" | ") || "None";
  renderMetricGrid(signalMetrics, [
    ["Motif map", motifLines],
    ["Restriction map", restrictionLines],
    ["Primary translation", translate(seq, 0).slice(0, 80) + (translate(seq, 0).length > 80 ? "..." : "")],
  ]);

  const frames = sixFrames(seq);
  const orfs = allORFs(seq);
  signalPositions = buildSignalPositions(seq, motif, orfs);
  const frameLines = Object.entries(frames)
    .map(([f, p]) => `${f}: ${p.slice(0, 90)}${p.length > 90 ? "..." : ""}`)
    .join("\n");
  const orfLines = orfs.length
    ? orfs.map((o, i) => `${i + 1}. ${o.frame} aa:${o.aaStart}-${o.aaStop} len:${o.aaLength} pep:${o.peptide.slice(0, 34)}${o.peptide.length > 34 ? "..." : ""}`).join("\n")
    : "No ORFs >= 8 aa found.";
  orfOutput.textContent = `Six Frames\n${frameLines}\n\nTop ORFs\n${orfLines}`;

  lastSequence = seq;
  renderHelix(seq);
}

function initApp() {
  input = document.getElementById("dnaInput");
  analyzeBtn = document.getElementById("analyzeBtn");
  demoBtn = document.getElementById("demoBtn");
  validationMessage = document.getElementById("validationMessage");
  primaryMetrics = document.getElementById("primaryMetrics");
  complexityMetrics = document.getElementById("complexityMetrics");
  signalMetrics = document.getElementById("signalMetrics");
  orfOutput = document.getElementById("orfOutput");
  canvas = document.getElementById("helixCanvas");
  speedRange = document.getElementById("speedRange");
  labelDensity = document.getElementById("labelDensity");
  showSignals = document.getElementById("showSignals");

  if (
    !input || !analyzeBtn || !demoBtn || !validationMessage ||
    !primaryMetrics || !complexityMetrics || !signalMetrics || !orfOutput || !canvas ||
    !speedRange || !labelDensity || !showSignals
  ) {
    console.error("DNA HyperLab init failed: one or more required elements are missing.");
    return;
  }

  ctx = canvas.getContext("2d");
  if (!ctx) {
    validationMessage.textContent = "Canvas is not available in this browser.";
    validationMessage.style.color = "#b53b3b";
    return;
  }

  analyzeBtn.addEventListener("click", () => {
    try {
      analyze();
    } catch (error) {
      console.error(error);
      validationMessage.textContent = `Analysis failed: ${error.message}`;
      validationMessage.style.color = "#b53b3b";
    }
  });

  demoBtn.addEventListener("click", () => {
    input.value = "ATGCGTACGTTAGGATCCGCCACCATGGGCGGCGGCTATAAAGCGCGCGAAATTCCGGAATTCAAGCTTGCGGCCGCTCGAGATGAAACCCGGGTTTAAACGCGCGCGCGTATATATATATATAG";
    analyze();
  });

  input.addEventListener("input", () => {
    if (input.value.length < 4000) analyze();
  });
  speedRange.addEventListener("input", startAnimation);
  labelDensity.addEventListener("change", () => renderHelix(lastSequence));
  showSignals.addEventListener("change", () => renderHelix(lastSequence));

  analyze();
  startAnimation();
}

if (document.readyState === "loading") {
  document.addEventListener("DOMContentLoaded", initApp);
} else {
  initApp();
}
