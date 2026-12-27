/**
 * Build script for `neutron-montecarlo-lab` GitHub Pages web application.
 *
 * Responsibilities:
 *   1. Copy offline KaTeX (+ fonts) and Marked vendor bundles into `docs/vendor/`
 *   2. Copy generated SVG figures from `assets/figures/` into `docs/assets/figures/`
 *   3. Parse all 8 technical monographs in `notes/` + `benchmarks_summary.json`
 *      and bundle into `docs/data.js` (`window.MCLAB_DATA`)
 *   4. Emit `docs/.nojekyll` for clean GitHub Pages static deployment
 */

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);

const ROOT = __dirname;
const DOCS_DIR = path.join(ROOT, "docs");
const NOTES_DIR = path.join(ROOT, "notes");
const NOTES_ZH_DIR = path.join(ROOT, "notes-zh");
const FIGURES_SRC = path.join(ROOT, "assets", "figures");
const FIGURES_DST = path.join(DOCS_DIR, "assets", "figures");
const VENDOR_DST = path.join(DOCS_DIR, "vendor");
const SITE_TOOLS_NODE_MODULES =
  "C:\\Users\\21562\\.gemini\\antigravity\\scratch\\site-tools\\node_modules";

const NOTE_META = [
  {
    file: "01-monte-carlo-foundations.md",
    id: "01-foundations",
    num: "01",
    en: "Monte Carlo Foundations & Stochastic Transport",
    zh: "蒙特卡洛基础与随机中子输运",
    tagEn: "Foundations",
    tagZh: "基础理论",
  },
  {
    file: "02-collision-kinematics.md",
    id: "02-kinematics",
    num: "02",
    en: "Elastic Collision Kinematics & Slowing-Down",
    zh: "弹性散射运动学与中子慢化",
    tagEn: "Kinematics",
    tagZh: "散射运动学",
  },
  {
    file: "03-criticality-power-iteration.md",
    id: "03-criticality",
    num: "03",
    en: "Criticality & Power Iteration (k-Eigenvalue)",
    zh: "临界计算与源迭代法（k 特征值）",
    tagEn: "Criticality",
    tagZh: "临界特征值",
  },
  {
    file: "04-shannon-entropy-diagnostics.md",
    id: "04-entropy",
    num: "04",
    en: "Shannon Entropy & Source Convergence",
    zh: "香农熵与裂变源收敛诊断",
    tagEn: "Diagnostics",
    tagZh: "源收敛诊断",
  },
  {
    file: "05-variance-reduction.md",
    id: "05-variance",
    num: "05",
    en: "Variance Reduction: Implicit Capture & Roulette",
    zh: "降方差方法：隐式俘获与俄罗斯轮盘赌",
    tagEn: "Variance Reduction",
    tagZh: "降方差技术",
  },
  {
    file: "06-ray-tracing-and-lattices.md",
    id: "06-geometry",
    num: "06",
    en: "CSG Ray-Tracing & Heterogeneous Pin Lattices",
    zh: "构造实体几何光线追踪与栅元晶格",
    tagEn: "Geometry",
    tagZh: "CSG 几何追踪",
  },
  {
    file: "07-tallies-and-estimators.md",
    id: "07-tallies",
    num: "07",
    en: "Tallies, Estimators & Combined Statistics",
    zh: "通量计数器、估计器与联合方差最小化",
    tagEn: "Tallies",
    tagZh: "计数统计",
  },
  {
    file: "08-benchmarks-and-validation.md",
    id: "08-benchmarks",
    num: "08",
    en: "Analytical Verification & OpenMC Methodology",
    zh: "解析基准验证与 OpenMC 方法论",
    tagEn: "Verification",
    tagZh: "基准验证",
  },
];

function ensureDir(dir) {
  fs.mkdirSync(dir, { recursive: true });
}

function copyFileSafe(src, dst) {
  ensureDir(path.dirname(dst));
  fs.copyFileSync(src, dst);
}

function copyDirRecursive(src, dst) {
  ensureDir(dst);
  for (const entry of fs.readdirSync(src, { withFileTypes: true })) {
    const srcPath = path.join(src, entry.name);
    const dstPath = path.join(dst, entry.name);
    if (entry.isDirectory()) {
      copyDirRecursive(srcPath, dstPath);
    } else {
      fs.copyFileSync(srcPath, dstPath);
    }
  }
}

function copyVendorLibs() {
  const katexSrc = path.join(SITE_TOOLS_NODE_MODULES, "katex", "dist");
  const katexDst = path.join(VENDOR_DST, "katex");
  const markedSrc = path.join(SITE_TOOLS_NODE_MODULES, "marked", "lib", "marked.umd.js");
  const markedDst = path.join(VENDOR_DST, "marked", "marked.umd.js");

  copyFileSafe(path.join(katexSrc, "katex.min.js"), path.join(katexDst, "katex.min.js"));
  copyFileSafe(path.join(katexSrc, "katex.min.css"), path.join(katexDst, "katex.min.css"));
  copyFileSafe(
    path.join(katexSrc, "contrib", "auto-render.min.js"),
    path.join(katexDst, "auto-render.min.js")
  );
  copyDirRecursive(path.join(katexSrc, "fonts"), path.join(katexDst, "fonts"));
  copyFileSafe(markedSrc, markedDst);
  console.log("  [OK] Copied offline KaTeX (+ fonts) and Marked into docs/vendor/");
}

function copyFigures() {
  if (!fs.existsSync(FIGURES_SRC)) {
    console.warn("  [WARN] assets/figures/ not found yet; skipping SVG copy.");
    return [];
  }
  ensureDir(FIGURES_DST);
  const copied = [];
  for (const f of fs.readdirSync(FIGURES_SRC)) {
    if (f.endsWith(".svg") || f.endsWith(".json")) {
      copyFileSafe(path.join(FIGURES_SRC, f), path.join(FIGURES_DST, f));
      if (f.endsWith(".svg")) copied.push(f);
    }
  }
  console.log(`  [OK] Copied ${copied.length} vector SVG figures into docs/assets/figures/`);
  return copied;
}

function rewriteDocLinks(rawMd) {
  return rawMd
    .replace(/\(\.\.\/assets\/figures\//g, "(assets/figures/")
    .replace(
      /\(\.\.\/mclab\//g,
      "(https://github.com/Zephyr-zzf27/neutron-montecarlo-lab/blob/main/mclab/"
    );
}

function bundleNotes() {
  const notes = NOTE_META.map((meta) => {
    const filePathEn = path.join(NOTES_DIR, meta.file);
    const filePathZh = path.join(NOTES_ZH_DIR, meta.file);
    if (!fs.existsSync(filePathEn)) {
      throw new Error(`Missing English monograph file: ${filePathEn}`);
    }
    if (!fs.existsSync(filePathZh)) {
      throw new Error(`Missing Chinese monograph file: ${filePathZh}`);
    }
    const mdEn = rewriteDocLinks(fs.readFileSync(filePathEn, "utf-8"));
    const mdZh = rewriteDocLinks(fs.readFileSync(filePathZh, "utf-8"));
    const wordsEn = mdEn.split(/\s+/).filter(Boolean).length;
    const readMinEn = Math.max(3, Math.round(wordsEn / 180));
    const charsZh = mdZh.replace(/\s+/g, "").length;
    const readMinZh = Math.max(3, Math.round(charsZh / 420));
    return {
      ...meta,
      titleEn: meta.en,
      titleZh: meta.zh,
      readMin: readMinEn,
      readMinEn,
      readMinZh,
      markdown: mdEn,
      markdownEn: mdEn,
      markdownZh: mdZh,
    };
  });

  let benchmarks = null;
  const benchPath = path.join(FIGURES_SRC, "benchmarks_summary.json");
  if (fs.existsSync(benchPath)) {
    benchmarks = JSON.parse(fs.readFileSync(benchPath, "utf-8"));
  }

  const figures = [
    {
      file: "assets/figures/01-keff-convergence.svg",
      titleEn: "Power-Iteration k_eff Convergence (LA-13511 1G Critical Bare Slab)",
      titleZh: "一维临界裸平板 k_eff 源迭代收敛曲线（LA-13511）",
      descEn:
        "1,200 histories/cycle × 100 cycles against exact Peierls integral-transport critical thickness L_c = 1.4732 cm (c = 1.40).",
      descZh:
        "每代 1,200 历史 × 100 代，与精确 Peierls 积分输运临界厚度 L_c = 1.4732 cm（c = 1.40）基准比对。",
    },
    {
      file: "assets/figures/02-shannon-entropy.svg",
      titleEn: "Shannon Entropy H_src Source Convergence (7×7 PWR Assembly)",
      titleZh: "7×7 压水堆组件裂变源香农熵 H_src 收敛诊断",
      descEn:
        "Corner point-source initialization (H₀ = 0.00 bits) converging to stationary core distribution vs uniform initialization.",
      descZh:
        "单角燃料棒点源启动（H₀ = 0.00 bits）向稳态堆芯裂变源分布演化的香农熵收敛过程。",
    },
    {
      file: "assets/figures/03-variance-reduction-fom.svg",
      titleEn: "Analog vs Implicit Capture Error Scaling (N⁻¹/²) & FOM",
      titleZh: "模拟蒙卡与隐式俘获误差收敛斜率 (N⁻¹/²) 及品质因数 FOM",
      descEn:
        "Log-log CLT scaling confirming unbiased variance reduction via survival biasing and Russian roulette (w_cut = 0.20).",
      descZh:
        "双对数中心极限定理标度验证：隐式俘获配合无偏俄罗斯轮盘赌（w_cut = 0.20）降低方差并提高 FOM。",
    },
    {
      file: "assets/figures/04-2d-pin-lattice-tracks.svg",
      titleEn: "2D Heterogeneous PWR Pin-Lattice Neutron Tracks",
      titleZh: "二维非均匀压水堆栅元晶格中子径迹图",
      descEn:
        "Exact CSG ray-traced fast (burnt amber) and thermal (Prussian blue) tracks, UO₂ fission sites, and B₄C capture events.",
      descZh:
        "精确 CSG 光线追踪得到的快中子（赭褐）与热中子（普鲁士蓝）径迹、UO₂ 裂变位点与 B₄C 俘获事件。",
    },
    {
      file: "assets/figures/05-flux-mesh-heatmap.svg",
      titleEn: "2D Spatial Mesh Thermal Flux & Fission Power Density",
      titleZh: "二维网格热中子通量与裂变功率密度分布",
      descEn:
        "21×21 active-cycle mesh tallies showing thermal flux depressions at 5 B₄C rods and radial pin peaking factor F_Q.",
      descZh:
        "21×21 活跃代网格计数：呈现 5 根 B₄C 控制棒处的热通量凹陷与径向燃料棒功率峰因子 F_Q。",
    },
  ];

  const payload = {
    generatedAt: new Date().toISOString(),
    notes,
    figures,
    benchmarks,
  };

  ensureDir(DOCS_DIR);
  const outJs = `// Auto-generated by build.mjs — do not edit manually.\nwindow.MCLAB_DATA = ${JSON.stringify(payload)};\n`;
  fs.writeFileSync(path.join(DOCS_DIR, "data.js"), outJs, "utf-8");
  fs.writeFileSync(path.join(DOCS_DIR, ".nojekyll"), "", "utf-8");
  console.log(`  [OK] Bundled ${notes.length} technical monographs into docs/data.js`);
}

function main() {
  console.log("Building `neutron-montecarlo-lab` static GitHub Pages bundle...");
  copyVendorLibs();
  copyFigures();
  bundleNotes();
  console.log("Build complete.");
}

main();
