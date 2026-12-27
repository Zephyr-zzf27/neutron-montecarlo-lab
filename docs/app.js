/* ==========================================================================
   neutron-montecarlo-lab · 2D Monte Carlo PWR Simulator & Monograph Reader
   3-group CSG Monte Carlo transport, power-iteration k_eff, Shannon entropy
   H_src diagnostics, Implicit Capture + Russian Roulette, convergence plots,
   offline KaTeX monographs, and bilingual EN/ZH + Light/Dark archival themes.
   ========================================================================== */

(function () {
  "use strict";

  // ===================== Bilingual I18N Dictionary =====================
  const I18N = {
    en: {
      pageTitle: "neutron-montecarlo-lab · Monte Carlo Neutron Transport & Criticality Engine",
      brandSub: "Monte Carlo Neutron Transport · Harbin Engineering University",
      tabSim: "2D Lattice Simulator",
      tabNotes: "Monographs (8)",
      tabBench: "Benchmarks & Figures",
      navHome: "Portfolio ↗",
      coreTitle: "7×7 Heterogeneous PWR Fuel Assembly",
      coreHint: "Click any lattice cell to insert or withdraw a B₄C control rod.",
      ovTracks: "Tracks",
      ovHeat: "Heatmap",
      ovBoth: "Both",
      legFast: "Fast (>10 keV)",
      legEpi: "Epithermal",
      legTherm: "Thermal (≤0.625 eV)",
      legFiss: "UO₂ Fission",
      legCap: "B₄C Capture",
      legPitch: "Pitch p = 1.26 cm · 8.82×8.82 cm²",
      mKeff: "Active k_eff ± σ",
      mGen: "Generation",
      mEntropy: "Shannon H_src",
      mFT: "Fast / Thermal",
      mFiss: "Fissions / Gen",
      mLeak: "Leakage",
      spKeff: "k_eff Power-Iteration Convergence",
      spEntropy: "Shannon Entropy H_src (Source Stationarity)",
      secPresets: "CONFIGURATIONS",
      prCrit: "Critical Core",
      prSuper: "Supercritical (Unrodded)",
      prScram: "Control Rod SCRAM",
      prEntropy: "Point-Source Entropy Test",
      slEnrich: "UO₂ Fuel Enrichment (²³⁵U)",
      slMod: "H₂O Moderator Density",
      slBank: "B₄C Control Bank Insertion",
      swImplicit: "Implicit Capture (VR)",
      swLeak: "Finite Core Leakage",
      btnPause: "Pause",
      btnPlay: "Resume",
      btnStep: "Step +1 Gen",
      btnReset: "Reset",
      pil1K: "01 · CSG TRANSPORT",
      pil1T: "3-Group Pin-Cell Ray Tracking",
      pil1D:
        "Free-flight sampling $s = -\\ln\\xi / \\Sigma_{t,g}$ across cylindrical UO₂ pellets ($r_f = 0.41\\,\\text{cm}$), Zircaloy-4 cladding, H₂O channels, and B₄C absorber rods.",
      pil2K: "02 · VARIANCE REDUCTION",
      pil2T: "Implicit Capture & Roulette",
      pil2D:
        "Compare analog absorption termination against survival biasing ($w' = w\\Sigma_s/\\Sigma_t$) with unbiased Russian roulette cutoff at $w_{\\text{cut}} = 0.25$.",
      pil3K: "03 · SOURCE STATIONARITY",
      pil3T: "Shannon Entropy Diagnostic",
      pil3D:
        "Tracks $H_{\\text{src}} = -\\sum_j p_j \\log_2 p_j$ across fissile lattice bins to verify fundamental eigenmode stationarity from concentrated initial sources.",
      notesHeading: "Technical Monographs",
      notesSub: "Derivations grounded in Lewis & Miller (1984), Lux & Koblinger (1991), LA-13511 (2003), and Romano et al. (2015).",
      benchKicker: "PYTHON MCLAB VERIFICATION SUITE",
      benchTitle: "Analytical Benchmarks & Reproducible Vector Figures",
      benchDesc:
        "Generated directly from verified NumPy/SciPy Monte Carlo runs via py -3.10 scripts/generate_figures.py against Peierls integral-transport and LA-13511 reference solutions.",
      prevBtn: "← Previous",
      nextBtn: "Next →",
      regCrit: "CRITICAL",
      regSuper: "SUPERCRITICAL",
      regSub: "SUBCRITICAL",
      phaseInact: "INACTIVE",
      phaseAct: "ACTIVE",
      cyclePrefix: "Cycle k",
      popUnit: "n/gen",
      rodUnit: "B₄C",
      keffMetaPrefix: "Mean k",
      entropyMetaPrefix: "H_max",
      chartMean: "— Mean",
      chartCycle: "— Cycle",
      chartEntropy: "— H_src",
      chartCeil: "-- H_max",
      tipFuel: "UO₂ Fuel Pin",
      tipRod: "B₄C Control Rod",
      tipPower: "Rel. Power",
      tipClickInsert: "Click to insert B₄C rod",
      tipClickWithdraw: "Click to withdraw B₄C rod",
      readMin: "min read",
      footerAuthor:
        "Zefeng Zhang (Zephyr-zzf27) · Nuclear Engineering & Nuclear Technology (2025), Harbin Engineering University",
      footerLicense: "MIT License · Offline KaTeX & Marked",
      langBtnLabel: "中文",
      langSwitchTitle: "Switch to Chinese (中文)",
      themeSwitchTitle: "Toggle Light / Dark theme",
    },
    zh: {
      pageTitle: "neutron-montecarlo-lab · 蒙特卡洛中子输运与临界计算平台",
      brandSub: "蒙特卡洛中子输运与临界计算 · 哈尔滨工程大学核工程",
      tabSim: "二维晶格仿真",
      tabNotes: "技术专论 (8)",
      tabBench: "解析基准与图件",
      navHome: "个人主页 ↗",
      coreTitle: "7×7 非均匀压水堆（PWR）燃料组件",
      coreHint: "点击任意栅元即可插入或抽出 B₄C 控制棒。",
      ovTracks: "中子径迹",
      ovHeat: "功率热图",
      ovBoth: "径迹 + 热图",
      legFast: "快中子 (>10 keV)",
      legEpi: "超热中子",
      legTherm: "热中子 (≤0.625 eV)",
      legFiss: "UO₂ 裂变位点",
      legCap: "B₄C 俘获吸收",
      legPitch: "栅距 p = 1.26 cm · 组件 8.82×8.82 cm²",
      mKeff: "活跃代 k_eff ± σ",
      mGen: "迭代代数",
      mEntropy: "香农熵 H_src",
      mFT: "快热通量比",
      mFiss: "单代裂变数",
      mLeak: "边界泄漏率",
      spKeff: "k_eff 源迭代收敛曲线",
      spEntropy: "裂变源香农熵 H_src（源分布平稳性）",
      secPresets: "典型工况配置",
      prCrit: "临界基准态",
      prSuper: "超临界（全抽棒）",
      prScram: "控制棒紧急停堆 (SCRAM)",
      prEntropy: "单棒点源香农熵测试",
      slEnrich: "UO₂ 燃料富集度 (²³⁵U)",
      slMod: "H₂O 慢化剂密度",
      slBank: "B₄C 控制棒组插入比例",
      swImplicit: "隐式俘获（降方差）",
      swLeak: "有限堆芯边界泄漏",
      btnPause: "暂停",
      btnPlay: "继续",
      btnStep: "单步 +1 代",
      btnReset: "重置",
      pil1K: "01 · CSG 几何输运",
      pil1T: "三群栅元光线追踪",
      pil1D:
        "按指数自由程 $s = -\\ln\\xi / \\Sigma_{t,g}$ 追踪中子穿越圆柱 UO₂ 芯块（$r_f = 0.41\\,\\text{cm}$）、锆-4 包壳、轻水通道与 B₄C 吸收体。",
      pil2K: "02 · 降方差技术",
      pil2T: "隐式俘获与俄罗斯轮盘赌",
      pil2D:
        "对比纯模拟吸收终止与存活偏倚（$w' = w\\Sigma_s/\\Sigma_t$）配合无偏轮盘赌截断（$w_{\\text{cut}} = 0.25$）的降方差效果。",
      pil3K: "03 · 裂变源平稳性",
      pil3T: "香农熵源收敛诊断",
      pil3D:
        "在可裂变栅元网格上实时统计 $H_{\\text{src}} = -\\sum_j p_j \\log_2 p_j$，检验集中点源向基波本征模收敛的平稳性。",
      notesHeading: "核反应堆物理专论",
      notesSub: "立足 Lewis & Miller (1984)、Lux & Koblinger (1991)、LA-13511 (2003) 与 OpenMC (2015) 的公式推导。",
      benchKicker: "PYTHON MCLAB 解析基准验证套件",
      benchTitle: "解析基准验证与可复现矢量图件",
      benchDesc:
        "全部图件均由纯 Python/NumPy 蒙卡程序运行 py -3.10 scripts/generate_figures.py 生成，与 Peierls 积分输运及 LA-13511 基准比对。",
      prevBtn: "← 上一篇",
      nextBtn: "下一篇 →",
      regCrit: "临界状态",
      regSuper: "超临界",
      regSub: "次临界",
      phaseInact: "非活跃代",
      phaseAct: "活跃计数代",
      cyclePrefix: "本代 k",
      popUnit: "中子/代",
      rodUnit: "根 B₄C",
      keffMetaPrefix: "均值 k",
      entropyMetaPrefix: "上限 H_max",
      chartMean: "— 均值",
      chartCycle: "— 单代",
      chartEntropy: "— 香农熵",
      chartCeil: "-- 理论上限",
      tipFuel: "UO₂ 燃料棒",
      tipRod: "B₄C 控制棒",
      tipPower: "相对功率",
      tipClickInsert: "点击插入 B₄C 控制棒",
      tipClickWithdraw: "点击抽出 B₄C 控制棒",
      readMin: "分钟阅读",
      footerAuthor: "张泽峰（Zephyr-zzf27）· 哈尔滨工程大学核科学与技术学院 · 核工程与核技术专业（2025 级）",
      footerLicense: "MIT 开源许可 · 离线 KaTeX 与 Marked",
      langBtnLabel: "EN",
      langSwitchTitle: "切换至英文 (English)",
      themeSwitchTitle: "切换浅色 / 深色纸质主题",
    },
  };

  // Standard 9 PWR guide-tube insertion order for bank slider (center -> X-pattern -> full 9)
  const BANK_ORDER = [
    [3, 3],
    [1, 1],
    [5, 5],
    [1, 5],
    [5, 1],
    [1, 3],
    [5, 3],
    [3, 1],
    [3, 5],
  ];

  // ===================== Real 3-Group 2D Monte Carlo Engine =====================
  class ReactorMCSimulator {
    constructor() {
      this.N_PINS = 7;
      this.PITCH = 1.26;
      this.WIDTH = this.N_PINS * this.PITCH; // 8.82 cm
      this.R_FUEL = 0.41;
      this.R_CLAD = 0.475;
      this.R_ROD = 0.45;
      this.MESH_SUB = 3; // 21 x 21 spatial heatmap
      this.MESH_N = this.N_PINS * this.MESH_SUB;

      this.enrichment = 3.8; // wt% U-235
      this.modDensity = 0.72; // g/cm^3
      this.implicitCapture = true;
      this.finiteLeakage = true;
      this.overlayMode = "both"; // "tracks" | "heatmap" | "both"
      this.initialSourceMode = "uniform"; // "uniform" | "point"
      this.nInactive = 12;

      this.controlRods = new Set();
      this.setControlBankCount(3); // Critical baseline (~1.00 with finite core reflector albedo)

      // Visual + statistical state
      this.nVisualParticles = 125;
      this.nBgParticles = 185; // total = 310 real histories per generation
      this.running = true;
      this.generation = 0;
      this.genFrame = 0;
      this.framesPerGen = 56; // ~0.95s per generation at 60fps

      this.particles = [];
      this.flashes = []; // {x, y, type: 'fission'|'capture'|'rod', age, maxAge}
      this.sourceBank = [];
      this.nextBank = [];

      // Running generation tallies
      this.curColProd = 0;
      this.curTlProd = 0;
      this.curLeak = 0;
      this.curFissions = 0;
      this.curFastLen = 0;
      this.curThermLen = 0;
      this.kEst = 1.0;

      // Historical time series for sparklines
      this.kHistory = [];
      this.kRunningMean = [];
      this.kRunningStd = [];
      this.entropyHistory = [];
      this.activeKValues = [];

      // Spatial tallies
      this.fissionMesh = new Float64Array(this.MESH_N * this.MESH_N);
      this.pinPower = new Float64Array(this.N_PINS * this.N_PINS);
      this.pinPowerSmooth = new Float64Array(this.N_PINS * this.N_PINS);

      // Summary metrics for HUD
      this.metrics = {
        kMean: 1.0,
        kStd: 0.0,
        kLast: 1.0,
        entropy: 0.0,
        entropyMax: Math.log2(44),
        ftRatio: 1.0,
        fissionsPerGen: 0,
        leakagePct: 0.0,
      };

      this.resetSimulation("uniform");
    }

    rodKey(r, c) {
      return `${r},${c}`;
    }

    hasRod(r, c) {
      return this.controlRods.has(this.rodKey(r, c));
    }

    setControlBankCount(count) {
      this.controlRods.clear();
      const k = Math.max(0, Math.min(BANK_ORDER.length, Math.round(count)));
      for (let i = 0; i < k; i++) {
        this.controlRods.add(this.rodKey(BANK_ORDER[i][0], BANK_ORDER[i][1]));
      }
    }

    toggleRod(r, c) {
      const key = this.rodKey(r, c);
      if (this.controlRods.has(key)) {
        this.controlRods.delete(key);
      } else {
        // Keep at least 4 fuel pins so reactor has fissile fuel
        if (this.controlRods.size < this.N_PINS * this.N_PINS - 4) {
          this.controlRods.add(key);
        }
      }
      const cx = (c + 0.5) * this.PITCH;
      const cy = (r + 0.5) * this.PITCH;
      this.flashes.push({ x: cx, y: cy, type: "rod", age: 0, maxAge: 28 });
      this.resetActiveStatsOnly();
    }

    resetActiveStatsOnly() {
      // Clear active averaging window so live k_eff responds immediately to rod/slider change
      this.activeKValues = [];
      this.fissionMesh.fill(0);
    }

    // 3-Group Nuclear Cross-Section Evaluator (Fast=0, Epithermal=1, Thermal=2)
    getMaterialAt(x, y) {
      const col = Math.max(0, Math.min(this.N_PINS - 1, Math.floor(x / this.PITCH)));
      const row = Math.max(0, Math.min(this.N_PINS - 1, Math.floor(y / this.PITCH)));
      const cx = (col + 0.5) * this.PITCH;
      const cy = (row + 0.5) * this.PITCH;
      const dx = x - cx;
      const dy = y - cy;
      const r2 = dx * dx + dy * dy;

      if (this.hasRod(row, col)) {
        if (r2 <= this.R_ROD * this.R_ROD) {
          return {
            kind: "rod",
            row,
            col,
            st: [0.46, 0.92, 9.7],
            ss: [0.36, 0.28, 0.2],
            down: [0.04, 0.04, 0.0],
            sa: [0.1, 0.64, 9.5],
            sf: [0.0, 0.0, 0.0],
            nu: [0.0, 0.0, 0.0],
            A: 11.0,
          };
        }
      } else {
        if (r2 <= this.R_FUEL * this.R_FUEL) {
          const e = this.enrichment;
          const sf0 = 0.0065 + 0.0009 * e;
          const sa0 = 0.014 + 0.0012 * e;
          const sf1 = 0.004 * e;
          const sa1 = 0.032 + 0.0055 * e;
          const sf2 = 0.118 * e;
          const sa2 = 0.135 * e + 0.048;
          return {
            kind: "fuel",
            row,
            col,
            st: [0.34 + sa0, 0.36 + sa1, 0.38 + sa2],
            ss: [0.34, 0.36, 0.38],
            down: [0.004, 0.003, 0.0],
            sa: [sa0, sa1, sa2],
            sf: [sf0, sf1, sf2],
            nu: [2.58, 2.45, 2.43],
            A: 238.0,
          };
        }
        if (r2 <= this.R_CLAD * this.R_CLAD) {
          return {
            kind: "clad",
            row,
            col,
            st: [0.275, 0.28, 0.288],
            ss: [0.273, 0.276, 0.28],
            down: [0.002, 0.002, 0.0],
            sa: [0.002, 0.004, 0.008],
            sf: [0.0, 0.0, 0.0],
            nu: [0.0, 0.0, 0.0],
            A: 91.2,
          };
        }
      }

      // H2O Light-Water Moderator (scaled by density)
      const s = this.modDensity / 0.72;
      const sa0 = 0.0005 * s;
      const sa1 = 0.0018 * s;
      const sa2 = 0.0155 * s;
      const ss0 = 0.36 * s;
      const ss1 = 0.62 * s;
      const ss2 = 1.42 * s;
      return {
        kind: "mod",
        row,
        col,
        st: [ss0 + sa0, ss1 + sa1, ss2 + sa2],
        ss: [ss0, ss1, ss2],
        down: [0.155 * s, 0.24 * s, 0.0],
        sa: [sa0, sa1, sa2],
        sf: [0.0, 0.0, 0.0],
        nu: [0.0, 0.0, 0.0],
        A: 1.8,
      };
    }

    sampleUniformFissionSite() {
      const pins = [];
      for (let r = 0; r < this.N_PINS; r++) {
        for (let c = 0; c < this.N_PINS; c++) {
          if (!this.hasRod(r, c)) pins.push([r, c]);
        }
      }
      const [row, col] = pins[Math.floor(Math.random() * pins.length)];
      const cx = (col + 0.5) * this.PITCH;
      const cy = (row + 0.5) * this.PITCH;
      const rad = this.R_FUEL * Math.sqrt(Math.random());
      const th = Math.random() * 2 * Math.PI;
      return { x: cx + rad * Math.cos(th), y: cy + rad * Math.sin(th) };
    }

    samplePointFissionSite() {
      // Corner fuel pin (0, 0) for dramatic Shannon entropy diffusion
      let row = 0,
        col = 0;
      if (this.hasRod(0, 0)) {
        outer: for (let r = 0; r < this.N_PINS; r++) {
          for (let c = 0; c < this.N_PINS; c++) {
            if (!this.hasRod(r, c)) {
              row = r;
              col = c;
              break outer;
            }
          }
        }
      }
      const cx = (col + 0.5) * this.PITCH;
      const cy = (row + 0.5) * this.PITCH;
      const rad = 0.25 * this.R_FUEL * Math.sqrt(Math.random());
      const th = Math.random() * 2 * Math.PI;
      return { x: cx + rad * Math.cos(th), y: cy + rad * Math.sin(th) };
    }

    computeShannonEntropy(bank) {
      if (!bank.length) return 0.0;
      const counts = new Float64Array(this.N_PINS * this.N_PINS);
      for (let i = 0; i < bank.length; i++) {
        const col = Math.max(0, Math.min(this.N_PINS - 1, Math.floor(bank[i].x / this.PITCH)));
        const row = Math.max(0, Math.min(this.N_PINS - 1, Math.floor(bank[i].y / this.PITCH)));
        counts[row * this.N_PINS + col] += 1;
      }
      let h = 0;
      const invN = 1 / bank.length;
      for (let j = 0; j < counts.length; j++) {
        if (counts[j] > 0) {
          const p = counts[j] * invN;
          h -= p * Math.log2(p);
        }
      }
      return h;
    }

    resetSimulation(sourceMode = null) {
      if (sourceMode) this.initialSourceMode = sourceMode;
      this.generation = 0;
      this.genFrame = 0;
      this.kEst = 1.0;
      this.kHistory = [];
      this.kRunningMean = [];
      this.kRunningStd = [];
      this.entropyHistory = [];
      this.activeKValues = [];
      this.fissionMesh.fill(0);
      this.pinPower.fill(0);
      this.pinPowerSmooth.fill(0);
      this.flashes = [];

      const totalN = this.nVisualParticles + this.nBgParticles;
      this.sourceBank = [];
      for (let i = 0; i < totalN; i++) {
        this.sourceBank.push(
          this.initialSourceMode === "point"
            ? this.samplePointFissionSite()
            : this.sampleUniformFissionSite()
        );
      }

      this.startNewGeneration();
    }

    spawnVisualNeutron(site) {
      const ang = Math.random() * 2 * Math.PI;
      return {
        x: site.x,
        y: site.y,
        ux: Math.cos(ang),
        uy: Math.sin(ang),
        group: 0, // Born Fast!
        weight: 1.0,
        alive: true,
        steps: 0,
        distToColl: 0,
        trail: [{ x: site.x, y: site.y, g: 0 }],
      };
    }

    startNewGeneration() {
      this.genFrame = 0;
      this.nextBank = [];
      this.curColProd = 0;
      this.curTlProd = 0;
      this.curLeak = 0;
      this.curFissions = 0;
      this.curFastLen = 0;
      this.curThermLen = 0;
      this.pinPower.fill(0);

      // Compute entropy of the source bank entering this generation
      const hVal = this.computeShannonEntropy(this.sourceBank);
      const nFissPins = Math.max(1, this.N_PINS * this.N_PINS - this.controlRods.size);
      this.metrics.entropy = hVal;
      this.metrics.entropyMax = Math.log2(nFissPins);
      this.entropyHistory.push(hVal);
      if (this.entropyHistory.length > 90) this.entropyHistory.shift();

      // Spawn animated visual batch from source bank
      this.particles = [];
      for (let i = 0; i < this.nVisualParticles; i++) {
        const site = this.sourceBank[i % this.sourceBank.length];
        const p = this.spawnVisualNeutron(site);
        const mat = this.getMaterialAt(p.x, p.y);
        p.distToColl = -Math.log(Math.max(Math.random(), 1e-12)) / mat.st[0];
        this.particles.push(p);
      }
    }

    // Advance one neutron by at most maxStepDist (for smooth 60fps animation) OR to full termination
    advanceParticleStep(p, maxStepDist, visual) {
      if (!p.alive) return;
      let remaining = maxStepDist;
      const albedo = this.finiteLeakage ? 0.955 : 1.0;

      while (p.alive && remaining > 1e-7 && p.steps < 260) {
        const mat = this.getMaterialAt(p.x, p.y);
        const g = p.group;
        const st = mat.st[g];
        if (p.distToColl <= 0) {
          p.distToColl = -Math.log(Math.max(Math.random(), 1e-12)) / st;
        }

        // Compute distance to nearest cell wall or outer boundary for clean sub-stepping
        const col = mat.col;
        const row = mat.row;
        const xMin = col * this.PITCH;
        const xMax = (col + 1) * this.PITCH;
        const yMin = row * this.PITCH;
        const yMax = (row + 1) * this.PITCH;

        let dWall = 1e9;
        let hitSide = 0; // 1:+x, -1:-x, 2:+y, -2:-y
        if (p.ux > 1e-9) {
          const d = (xMax - p.x) / p.ux;
          if (d < dWall) {
            dWall = d;
            hitSide = 1;
          }
        } else if (p.ux < -1e-9) {
          const d = (xMin - p.x) / p.ux;
          if (d < dWall) {
            dWall = d;
            hitSide = -1;
          }
        }
        if (p.uy > 1e-9) {
          const d = (yMax - p.y) / p.uy;
          if (d < dWall) {
            dWall = d;
            hitSide = 2;
          }
        } else if (p.uy < -1e-9) {
          const d = (yMin - p.y) / p.uy;
          if (d < dWall) {
            dWall = d;
            hitSide = -2;
          }
        }

        const dSub = Math.min(remaining, p.distToColl, Math.max(dWall, 1e-5), 0.24);
        const mx = p.x + 0.5 * dSub * p.ux;
        const my = p.y + 0.5 * dSub * p.uy;
        p.x += dSub * p.ux;
        p.y += dSub * p.uy;
        remaining -= dSub;
        p.distToColl -= dSub;

        // Track-length tally
        const nuSf = mat.nu[g] * mat.sf[g];
        this.curTlProd += p.weight * dSub * nuSf;
        if (g === 0) this.curFastLen += p.weight * dSub;
        else if (g === 2) this.curThermLen += p.weight * dSub;

        if (mat.sf[g] > 0) {
          const fissContrib = p.weight * dSub * mat.sf[g];
          const ix = Math.max(0, Math.min(this.MESH_N - 1, Math.floor((mx / this.WIDTH) * this.MESH_N)));
          const iy = Math.max(0, Math.min(this.MESH_N - 1, Math.floor((my / this.WIDTH) * this.MESH_N)));
          this.fissionMesh[iy * this.MESH_N + ix] += fissContrib;
          this.pinPower[mat.row * this.N_PINS + mat.col] += fissContrib;
        }

        // Outer boundary check
        let hitOuter = false;
        if (p.x <= 1e-6) {
          p.x = 1e-5;
          p.ux = Math.abs(p.ux);
          hitOuter = true;
        } else if (p.x >= this.WIDTH - 1e-6) {
          p.x = this.WIDTH - 1e-5;
          p.ux = -Math.abs(p.ux);
          hitOuter = true;
        }
        if (p.y <= 1e-6) {
          p.y = 1e-5;
          p.uy = Math.abs(p.uy);
          hitOuter = true;
        } else if (p.y >= this.WIDTH - 1e-6) {
          p.y = this.WIDTH - 1e-5;
          p.uy = -Math.abs(p.uy);
          hitOuter = true;
        }

        if (hitOuter) {
          p.distToColl = 0; // memoryless resample on reflection
          if (Math.random() > albedo) {
            this.curLeak += p.weight;
            p.alive = false;
            break;
          }
          if (visual) {
            p.trail.push({ x: p.x, y: p.y, g: p.group });
            if (p.trail.length > 16) p.trail.shift();
          }
          continue;
        }

        // Crossed pin cell wall -> resample free flight
        if (Math.abs(dSub - dWall) < 1e-5 && hitSide !== 0) {
          p.x += p.ux * 1e-4;
          p.y += p.uy * 1e-4;
          p.distToColl = 0;
          continue;
        }

        // Collision occurred!
        if (p.distToColl <= 1e-6) {
          p.steps += 1;
          const cMat = this.getMaterialAt(p.x, p.y);
          const cg = p.group;
          const cst = cMat.st[cg];
          const cNuSf = cMat.nu[cg] * cMat.sf[cg];

          // Collision k_eff estimator (always unbiased!)
          this.curColProd += p.weight * (cNuSf / cst);

          if (this.implicitCapture) {
            // Implicit Capture (Survival Biasing) + Russian Roulette
            if (cNuSf > 0) {
              const expN = (p.weight * (cNuSf / cst)) / Math.max(this.kEst, 0.25);
              const nNew = Math.floor(expN + Math.random());
              if (nNew > 0) {
                this.curFissions += 1;
                for (let k = 0; k < nNew; k++) {
                  this.nextBank.push({ x: p.x, y: p.y });
                }
                if (visual && this.flashes.length < 140) {
                  this.flashes.push({ x: p.x, y: p.y, type: "fission", age: 0, maxAge: 26 });
                }
              }
            } else if (cMat.kind === "rod" && visual && Math.random() < 0.7 && this.flashes.length < 140) {
              this.flashes.push({ x: p.x, y: p.y, type: "capture", age: 0, maxAge: 20 });
            }

            p.weight *= cMat.ss[cg] / cst;
            if (p.weight < 0.25) {
              if (Math.random() < p.weight / 1.0) {
                p.weight = 1.0;
              } else {
                p.alive = false;
                break;
              }
            }
            this.scatterNeutron(p, cMat);
          } else {
            // Pure Analog Monte Carlo
            if (Math.random() < cMat.ss[cg] / cst) {
              this.scatterNeutron(p, cMat);
            } else {
              // Absorbed
              const pFiss = cMat.sa[cg] > 0 ? cMat.sf[cg] / cMat.sa[cg] : 0;
              if (Math.random() < pFiss) {
                this.curFissions += 1;
                const expN = (p.weight * cMat.nu[cg]) / Math.max(this.kEst, 0.25);
                const nNew = Math.floor(expN + Math.random());
                for (let k = 0; k < nNew; k++) {
                  this.nextBank.push({ x: p.x, y: p.y });
                }
                if (visual && this.flashes.length < 140) {
                  this.flashes.push({ x: p.x, y: p.y, type: "fission", age: 0, maxAge: 26 });
                }
              } else if (cMat.kind === "rod" && visual && this.flashes.length < 140) {
                this.flashes.push({ x: p.x, y: p.y, type: "capture", age: 0, maxAge: 20 });
              }
              p.alive = false;
              break;
            }
          }

          if (visual) {
            p.trail.push({ x: p.x, y: p.y, g: p.group });
            if (p.trail.length > 16) p.trail.shift();
          }
          p.distToColl = 0;
        }
      }

      if (visual && p.alive) {
        p.trail.push({ x: p.x, y: p.y, g: p.group });
        if (p.trail.length > 16) p.trail.shift();
      }
    }

    scatterNeutron(p, mat) {
      const g = p.group;
      // Down-scattering transition (Fast -> Epithermal -> Thermal)
      if (g < 2 && mat.ss[g] > 0) {
        const pDown = mat.down[g] / mat.ss[g];
        if (Math.random() < pDown) {
          p.group = g + 1;
        }
      }
      // Forward-biased CM-isotropic elastic scattering kinematics in 2D projection
      const muC = 2 * Math.random() - 1;
      const A = mat.A;
      const muL = (1 + A * muC) / Math.sqrt(1 + 2 * A * muC + A * A);
      const sign = Math.random() < 0.5 ? 1 : -1;
      const sinL = sign * Math.sqrt(Math.max(0, 1 - muL * muL));
      const nx = p.ux * muL - p.uy * sinL;
      const ny = p.ux * sinL + p.uy * muL;
      const norm = Math.hypot(nx, ny) || 1;
      p.ux = nx / norm;
      p.uy = ny / norm;
    }

    finishGeneration() {
      // 1. Finish any still-alive visual particles so tallies are strictly unbiased
      for (let i = 0; i < this.particles.length; i++) {
        if (this.particles[i].alive) {
          this.advanceParticleStep(this.particles[i], 400.0, false);
        }
      }

      // 2. Run synchronous background histories for tight statistical precision
      for (let i = 0; i < this.nBgParticles; i++) {
        const site = this.sourceBank[(this.nVisualParticles + i) % this.sourceBank.length];
        const p = this.spawnVisualNeutron(site);
        this.advanceParticleStep(p, 400.0, false);
      }

      const totalN = this.nVisualParticles + this.nBgParticles;
      const kCol = this.curColProd / totalN;
      const kTl = this.curTlProd / totalN;
      const kCycle = 0.5 * (kCol + kTl);

      this.generation += 1;
      if (kCycle > 0.05) this.kEst = 0.45 * this.kEst + 0.55 * kCycle;

      this.kHistory.push(kCycle);
      if (this.kHistory.length > 90) this.kHistory.shift();

      if (this.generation > this.nInactive) {
        this.activeKValues.push(kCycle);
      }

      let kMean = kCycle;
      let kStd = 0;
      if (this.activeKValues.length >= 2) {
        const n = this.activeKValues.length;
        kMean = this.activeKValues.reduce((a, b) => a + b, 0) / n;
        const varSum = this.activeKValues.reduce((a, v) => a + (v - kMean) * (v - kMean), 0);
        kStd = Math.sqrt(varSum / (n - 1) / n);
      } else if (this.kHistory.length >= 2) {
        const tail = this.kHistory.slice(-8);
        kMean = tail.reduce((a, b) => a + b, 0) / tail.length;
        const varSum = tail.reduce((a, v) => a + (v - kMean) * (v - kMean), 0);
        kStd = Math.sqrt(varSum / (tail.length - 1) / tail.length);
      }

      this.kRunningMean.push(kMean);
      this.kRunningStd.push(kStd);
      if (this.kRunningMean.length > 90) {
        this.kRunningMean.shift();
        this.kRunningStd.shift();
      }

      // Smooth pin power for tooltip & fuel pin thermal glow
      for (let i = 0; i < this.pinPower.length; i++) {
        this.pinPowerSmooth[i] =
          this.generation === 1
            ? this.pinPower[i]
            : 0.72 * this.pinPowerSmooth[i] + 0.28 * this.pinPower[i];
      }

      this.metrics.kLast = kCycle;
      this.metrics.kMean = kMean;
      this.metrics.kStd = kStd;
      this.metrics.ftRatio = this.curThermLen > 1e-6 ? this.curFastLen / this.curThermLen : 0;
      this.metrics.fissionsPerGen = this.curFissions;
      this.metrics.leakagePct = (this.curLeak / totalN) * 100;

      // Resample next-generation fission bank back to totalN
      const resampled = [];
      if (this.nextBank.length > 0) {
        for (let i = 0; i < totalN; i++) {
          const pick = this.nextBank[Math.floor(Math.random() * this.nextBank.length)];
          resampled.push({ x: pick.x, y: pick.y });
        }
      } else {
        for (let i = 0; i < totalN; i++) {
          resampled.push(this.sampleUniformFissionSite());
        }
      }
      this.sourceBank = resampled;
      this.startNewGeneration();
    }

    tickFrame() {
      // Update flashes
      for (let i = this.flashes.length - 1; i >= 0; i--) {
        this.flashes[i].age += 1;
        if (this.flashes[i].age >= this.flashes[i].maxAge) {
          this.flashes.splice(i, 1);
        }
      }

      if (!this.running) return false;

      let aliveCount = 0;
      for (let i = 0; i < this.particles.length; i++) {
        const p = this.particles[i];
        if (p.alive) {
          // Visual flight speed: fast neutrons stream slightly faster than thermal neutrons!
          const stepLen = p.group === 0 ? 0.42 : p.group === 1 ? 0.30 : 0.21;
          this.advanceParticleStep(p, stepLen, true);
          if (p.alive) aliveCount++;
        }
      }

      this.genFrame += 1;
      if (this.genFrame >= this.framesPerGen || aliveCount < 8) {
        this.finishGeneration();
        return true; // generation completed -> refresh HUD & sparklines
      }
      return false;
    }

    stepOneGeneration() {
      this.finishGeneration();
      // Advance a few visual frames so freshly spawned particles show tracks immediately
      for (let f = 0; f < 10; f++) {
        for (let i = 0; i < this.particles.length; i++) {
          if (this.particles[i].alive) {
            this.advanceParticleStep(this.particles[i], 0.32, true);
          }
        }
      }
    }
  }

  // ===================== Canvas Renderers =====================
  function resolveInitialLang() {
    try {
      const params = new URLSearchParams(window.location.search);
      const q = params.get("lang");
      if (q === "zh" || q === "en") return q;
      const saved = localStorage.getItem("mclab-lang");
      if (saved === "zh" || saved === "en") return saved;
    } catch (_) {}
    return "en";
  }

  const sim = new ReactorMCSimulator();
  let currentLang = resolveInitialLang();
  let currentTheme = "light";
  let hoverCell = null; // {row, col}

  const reactorCanvas = document.getElementById("reactorCanvas");
  const rCtx = reactorCanvas.getContext("2d");
  const keffCanvas = document.getElementById("keffChart");
  const kCtx = keffCanvas.getContext("2d");
  const entropyCanvas = document.getElementById("entropyChart");
  const eCtx = entropyCanvas.getContext("2d");
  const pinTooltip = document.getElementById("pinTooltip");

  function resizeHiDPICanvas(canvas) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const rect = canvas.getBoundingClientRect();
    const w = Math.max(100, Math.round(rect.width * dpr));
    const h = Math.max(80, Math.round(rect.height * dpr));
    if (canvas.width !== w || canvas.height !== h) {
      canvas.width = w;
      canvas.height = h;
    }
    return { w, h, dpr, cssW: rect.width, cssH: rect.height };
  }

  function heatColorRGBA(t, isDark) {
    const u = Math.max(0, Math.min(1, t));
    if (u < 0.04) return "rgba(0,0,0,0)";
    // Archival Oxide Terracotta ramp (light) / Muted Ochre ramp (dark)
    if (isDark) {
      const r = Math.round(170 + 55 * u);
      const g = Math.round(92 + 52 * u);
      const b = Math.round(52 + 24 * u);
      const a = 0.34 * Math.pow(u, 0.8);
      return `rgba(${r},${g},${b},${a.toFixed(3)})`;
    }
    const r = Math.round(196 - 42 * u);
    const g = Math.round(118 - 66 * u);
    const b = Math.round(62 - 44 * u);
    const a = 0.34 * Math.pow(u, 0.85);
    return `rgba(${r},${g},${b},${a.toFixed(3)})`;
  }

  function drawReactorCore() {
    const { cssW: W, cssH: H, dpr } = resizeHiDPICanvas(reactorCanvas);
    rCtx.save();
    rCtx.scale(dpr, dpr);

    const isDark = currentTheme === "dark";
    const pad = 24;
    const board = Math.min(W, H) - 2 * pad;
    const ox = (W - board) * 0.5;
    const oy = (H - board) * 0.5;
    const scale = board / sim.WIDTH;

    // 1. Crisp Archival Paper Canvas Margin + Water Moderator Lattice
    rCtx.fillStyle = isDark ? "#14171D" : "#FAF9F6";
    rCtx.fillRect(0, 0, W, H);

    rCtx.fillStyle = isDark ? "#181E27" : "#EDF3F8";
    rCtx.fillRect(ox, oy, board, board);

    // Coordinate drafting indices (1..7) along top and left edges
    rCtx.font = '500 10px "JetBrains Mono", monospace';
    rCtx.fillStyle = isDark ? "#8B95A5" : "#6B7280";
    rCtx.textAlign = "center";
    rCtx.textBaseline = "middle";
    for (let i = 0; i < sim.N_PINS; i++) {
      const mid = (i + 0.5) * sim.PITCH * scale;
      rCtx.fillText(String(i + 1), ox + mid, oy - 11);
      rCtx.fillText(String(i + 1), ox - 12, oy + mid);
    }

    // 2. Optional Fission Density Heatmap Overlay (21 x 21)
    if (sim.overlayMode === "heatmap" || sim.overlayMode === "both") {
      let maxVal = 1e-9;
      for (let i = 0; i < sim.fissionMesh.length; i++) {
        if (sim.fissionMesh[i] > maxVal) maxVal = sim.fissionMesh[i];
      }
      const cw = board / sim.MESH_N;
      for (let iy = 0; iy < sim.MESH_N; iy++) {
        for (let ix = 0; ix < sim.MESH_N; ix++) {
          const val = sim.fissionMesh[iy * sim.MESH_N + ix] / maxVal;
          if (val > 0.04) {
            rCtx.fillStyle = heatColorRGBA(val, isDark);
            rCtx.fillRect(ox + ix * cw, oy + iy * cw, cw + 0.5, cw + 0.5);
          }
        }
      }
    }

    // 3. Precision Pitch Grid
    rCtx.strokeStyle = isDark ? "rgba(125,166,214,0.12)" : "#CEDAE5";
    rCtx.lineWidth = 1;
    for (let i = 1; i < sim.N_PINS; i++) {
      const pos = i * sim.PITCH * scale;
      rCtx.beginPath();
      rCtx.moveTo(ox + pos, oy);
      rCtx.lineTo(ox + pos, oy + board);
      rCtx.stroke();
      rCtx.beginPath();
      rCtx.moveTo(ox, oy + pos);
      rCtx.lineTo(ox + board, oy + pos);
      rCtx.stroke();
    }

    // Normalize pin power for subtle ceramic thermal shading
    let avgPinP = 0;
    let fuelPinCount = 0;
    for (let r = 0; r < sim.N_PINS; r++) {
      for (let c = 0; c < sim.N_PINS; c++) {
        if (!sim.hasRod(r, c)) {
          avgPinP += sim.pinPowerSmooth[r * sim.N_PINS + c];
          fuelPinCount++;
        }
      }
    }
    avgPinP = fuelPinCount > 0 ? avgPinP / fuelPinCount : 1;

    // 4. Draw 7x7 UO2 Fuel Pins & B4C Control Rods (Engineering Schematic)
    const guideSet = new Set(BANK_ORDER.map(([r, c]) => `${r},${c}`));
    for (let r = 0; r < sim.N_PINS; r++) {
      for (let c = 0; c < sim.N_PINS; c++) {
        const cx = ox + (c + 0.5) * sim.PITCH * scale;
        const cy = oy + (r + 0.5) * sim.PITCH * scale;
        const isHovered = hoverCell && hoverCell.row === r && hoverCell.col === c;
        const isRod = sim.hasRod(r, c);

        if (isRod) {
          const rad = sim.R_ROD * scale;
          rCtx.beginPath();
          rCtx.arc(cx, cy, rad, 0, Math.PI * 2);
          rCtx.fillStyle = isDark ? "#351D21" : "#FDE8E8";
          rCtx.fill();
          rCtx.lineWidth = isHovered ? 2.4 : 1.7;
          rCtx.strokeStyle = isDark ? "#D96B6B" : "#991B1B";
          rCtx.stroke();

          // Subtle inner absorber ring
          rCtx.beginPath();
          rCtx.arc(cx, cy, rad * 0.52, 0, Math.PI * 2);
          rCtx.fillStyle = isDark ? "rgba(217,107,107,0.18)" : "rgba(185,28,28,0.12)";
          rCtx.fill();

          rCtx.fillStyle = isDark ? "#F3B5B5" : "#991B1B";
          rCtx.font = `700 ${Math.max(8.5, Math.round(rad * 0.46))}px "JetBrains Mono", monospace`;
          rCtx.textAlign = "center";
          rCtx.textBaseline = "middle";
          rCtx.fillText("B₄C", cx, cy + 0.5);
        } else {
          const rClad = sim.R_CLAD * scale;
          const rFuel = sim.R_FUEL * scale;
          const relP = avgPinP > 1e-9 ? sim.pinPowerSmooth[r * sim.N_PINS + c] / avgPinP : 1.0;
          const tint = Math.max(0, Math.min(1, (relP - 0.65) / 0.8));

          // Zircaloy-4 Cladding ring
          rCtx.beginPath();
          rCtx.arc(cx, cy, rClad, 0, Math.PI * 2);
          rCtx.fillStyle = isDark ? "#252C37" : "#E5E3DC";
          rCtx.fill();
          rCtx.lineWidth = isHovered ? 2.1 : 1.05;
          rCtx.strokeStyle = isHovered
            ? isDark
              ? "#7DA6D6"
              : "#123B5D"
            : guideSet.has(`${r},${c}`)
            ? isDark
              ? "rgba(217,107,107,0.5)"
              : "rgba(153,27,27,0.42)"
            : isDark
            ? "#4B5566"
            : "#787D86";
          rCtx.stroke();

          // UO2 Ceramic Fuel Pellet (restrained warm sand/parchment)
          rCtx.beginPath();
          rCtx.arc(cx, cy, rFuel, 0, Math.PI * 2);
          if (isDark) {
            const rr = Math.round(46 + 22 * tint);
            const gg = Math.round(38 + 14 * tint);
            const bb = Math.round(30 + 6 * tint);
            rCtx.fillStyle = `rgb(${rr},${gg},${bb})`;
          } else {
            const rr = Math.round(243 - 10 * tint);
            const gg = Math.round(236 - 24 * tint);
            const bb = Math.round(225 - 40 * tint);
            rCtx.fillStyle = `rgb(${rr},${gg},${bb})`;
          }
          rCtx.fill();
          rCtx.lineWidth = 1.15;
          rCtx.strokeStyle = isDark ? "#A6845B" : "#8B6B43";
          rCtx.stroke();
        }
      }
    }

    // 5. Crisp Non-Glowing Scientific Neutron Trajectories
    if (sim.overlayMode === "tracks" || sim.overlayMode === "both") {
      const groupColor = (g, alpha) => {
        if (isDark) {
          if (g === 0) return `rgba(217, 138, 84, ${alpha})`; // Fast Muted Ochre
          if (g === 1) return `rgba(157, 142, 199, ${alpha})`; // Epithermal Slate Violet
          return `rgba(125, 166, 214, ${alpha})`; // Thermal Steel Blue
        }
        if (g === 0) return `rgba(180, 83, 9, ${alpha})`; // Fast Burnt Amber (#B45309)
        if (g === 1) return `rgba(91, 75, 138, ${alpha})`; // Epithermal Slate Violet (#5B4B8A)
        return `rgba(18, 59, 93, ${alpha})`; // Thermal Deep Prussian Blue (#123B5D)
      };

      const dotFill = (g) => {
        if (isDark) {
          return g === 0 ? "#D98A54" : g === 1 ? "#9D8EC7" : "#7DA6D6";
        }
        return g === 0 ? "#B45309" : g === 1 ? "#5B4B8A" : "#123B5D";
      };

      rCtx.save();
      rCtx.beginPath();
      rCtx.rect(ox, oy, board, board);
      rCtx.clip();

      rCtx.lineCap = "round";
      for (let i = 0; i < sim.particles.length; i++) {
        const p = sim.particles[i];
        const tr = p.trail;
        if (tr.length >= 2) {
          for (let j = 1; j < tr.length; j++) {
            const fade = (j / tr.length) * (p.alive ? 0.82 : 0.30);
            rCtx.strokeStyle = groupColor(tr[j].g, fade.toFixed(2));
            rCtx.lineWidth = tr[j].g === 2 ? 1.55 : 1.3;
            rCtx.beginPath();
            rCtx.moveTo(ox + tr[j - 1].x * scale, oy + tr[j - 1].y * scale);
            rCtx.lineTo(ox + tr[j].x * scale, oy + tr[j].y * scale);
            rCtx.stroke();
          }
        }
        if (p.alive) {
          const px = ox + p.x * scale;
          const py = oy + p.y * scale;
          const rad = 2.0 + 0.75 * Math.min(p.weight, 1.0);
          rCtx.beginPath();
          rCtx.arc(px, py, rad, 0, Math.PI * 2);
          rCtx.fillStyle = dotFill(p.group);
          rCtx.fill();
          rCtx.lineWidth = 0.9;
          rCtx.strokeStyle = isDark ? "#14171D" : "#FFFFFF";
          rCtx.stroke();
        }
      }

      // 6. Clean Geometric Fission Rings, Capture Crosshairs & Rod Toggles
      for (let i = 0; i < sim.flashes.length; i++) {
        const fl = sim.flashes[i];
        const t = fl.age / fl.maxAge;
        const fx = ox + fl.x * scale;
        const fy = oy + fl.y * scale;
        if (fl.type === "fission") {
          const rOuter = 3.5 + t * 14;
          const alpha = (1 - t) * 0.9;
          rCtx.strokeStyle = isDark
            ? `rgba(217, 138, 84, ${alpha.toFixed(2)})`
            : `rgba(154, 52, 18, ${alpha.toFixed(2)})`;
          rCtx.lineWidth = 1.4;
          rCtx.beginPath();
          rCtx.arc(fx, fy, rOuter, 0, Math.PI * 2);
          rCtx.stroke();

          if (t < 0.7) {
            rCtx.beginPath();
            rCtx.arc(fx, fy, 2.8, 0, Math.PI * 2);
            rCtx.fillStyle = isDark ? "#14171D" : "#FFFFFF";
            rCtx.fill();
            rCtx.stroke();
          }
        } else if (fl.type === "capture") {
          const arm = 4.2;
          const alpha = (1 - t) * 0.9;
          rCtx.strokeStyle = isDark
            ? `rgba(217, 107, 107, ${alpha.toFixed(2)})`
            : `rgba(185, 28, 28, ${alpha.toFixed(2)})`;
          rCtx.lineWidth = 1.4;
          rCtx.beginPath();
          rCtx.moveTo(fx - arm, fy);
          rCtx.lineTo(fx + arm, fy);
          rCtx.moveTo(fx, fy - arm);
          rCtx.lineTo(fx, fy + arm);
          rCtx.stroke();

          rCtx.beginPath();
          rCtx.arc(fx, fy, 2.5 + t * 8, 0, Math.PI * 2);
          rCtx.stroke();
        } else if (fl.type === "rod") {
          const rOuter = 7 + t * 22;
          const alpha = (1 - t) * 0.85;
          rCtx.strokeStyle = isDark
            ? `rgba(125, 166, 214, ${alpha.toFixed(2)})`
            : `rgba(18, 59, 93, ${alpha.toFixed(2)})`;
          rCtx.lineWidth = 1.6;
          rCtx.beginPath();
          rCtx.arc(fx, fy, rOuter, 0, Math.PI * 2);
          rCtx.stroke();
        }
      }
      rCtx.restore();
    }

    // Clean crisp outer core boundary frame
    rCtx.strokeStyle = sim.finiteLeakage
      ? isDark
        ? "#7DA6D6"
        : "#123B5D"
      : isDark
      ? "#5FA896"
      : "#1F6E5C";
    rCtx.lineWidth = 1.6;
    rCtx.strokeRect(ox, oy, board, board);

    rCtx.restore();
  }

  function drawKeffSparkline() {
    const { cssW: W, cssH: H, dpr } = resizeHiDPICanvas(keffCanvas);
    kCtx.save();
    kCtx.scale(dpr, dpr);

    const isDark = currentTheme === "dark";
    kCtx.fillStyle = isDark ? "#171A21" : "#FFFFFF";
    kCtx.fillRect(0, 0, W, H);

    const padL = 38,
      padR = 10,
      padT = 10,
      padB = 14;
    const pw = W - padL - padR;
    const ph = H - padT - padB;

    const vals = sim.kHistory;
    let yMin = 0.65,
      yMax = 1.4;
    if (vals.length > 0) {
      const lo = Math.min(0.9, ...vals);
      const hi = Math.max(1.1, ...vals);
      yMin = Math.max(0.4, Math.floor((lo - 0.05) * 20) / 20);
      yMax = Math.min(1.8, Math.ceil((hi + 0.05) * 20) / 20);
    }

    const sx = (i) => padL + (i / Math.max(vals.length - 1, 1)) * pw;
    const sy = (v) => padT + ph - ((v - yMin) / Math.max(yMax - yMin, 0.01)) * ph;

    // Horizontal grid & labels
    kCtx.font = '10px "JetBrains Mono", monospace';
    kCtx.fillStyle = isDark ? "#8B95A5" : "#4B5563";
    kCtx.textAlign = "right";
    kCtx.textBaseline = "middle";
    [yMin, 1.0, yMax].forEach((v) => {
      if (v < yMin - 1e-6 || v > yMax + 1e-6) return;
      const yy = sy(v);
      const isCrit = Math.abs(v - 1.0) < 1e-4;
      kCtx.strokeStyle = isCrit
        ? isDark
          ? "rgba(95,168,150,0.75)"
          : "rgba(31,110,92,0.75)"
        : isDark
        ? "#262B35"
        : "#E5E2DA";
      kCtx.setLineDash(isCrit ? [4, 3] : []);
      kCtx.lineWidth = isCrit ? 1.2 : 1;
      kCtx.beginPath();
      kCtx.moveTo(padL, yy);
      kCtx.lineTo(padL + pw, yy);
      kCtx.stroke();
      kCtx.setLineDash([]);
      kCtx.fillText(v.toFixed(2), padL - 6, yy);
    });

    if (vals.length >= 2) {
      // +/- 1 sigma uncertainty band around running mean
      kCtx.fillStyle = isDark ? "rgba(125,166,214,0.16)" : "rgba(18,59,93,0.12)";
      kCtx.beginPath();
      for (let i = 0; i < vals.length; i++) {
        const yHi = sy(Math.min(yMax, sim.kRunningMean[i] + sim.kRunningStd[i]));
        if (i === 0) kCtx.moveTo(sx(i), yHi);
        else kCtx.lineTo(sx(i), yHi);
      }
      for (let i = vals.length - 1; i >= 0; i--) {
        const yLo = sy(Math.max(yMin, sim.kRunningMean[i] - sim.kRunningStd[i]));
        kCtx.lineTo(sx(i), yLo);
      }
      kCtx.closePath();
      kCtx.fill();

      // Cycle-by-cycle trace
      kCtx.strokeStyle = isDark ? "rgba(217,138,84,0.55)" : "rgba(154,52,18,0.45)";
      kCtx.lineWidth = 1.1;
      kCtx.beginPath();
      for (let i = 0; i < vals.length; i++) {
        const x = sx(i),
          y = sy(vals[i]);
        if (i === 0) kCtx.moveTo(x, y);
        else kCtx.lineTo(x, y);
      }
      kCtx.stroke();

      // Cumulative running mean
      kCtx.strokeStyle = isDark ? "#7DA6D6" : "#123B5D";
      kCtx.lineWidth = 2.1;
      kCtx.beginPath();
      for (let i = 0; i < sim.kRunningMean.length; i++) {
        const x = sx(i),
          y = sy(sim.kRunningMean[i]);
        if (i === 0) kCtx.moveTo(x, y);
        else kCtx.lineTo(x, y);
      }
      kCtx.stroke();
    }

    // Compact bilingual legend inside plot
    const dict = I18N[currentLang];
    kCtx.font = '600 9.5px "Inter", "PingFang SC", sans-serif';
    kCtx.textAlign = "right";
    kCtx.textBaseline = "top";
    kCtx.fillStyle = isDark ? "#7DA6D6" : "#123B5D";
    kCtx.fillText(dict.chartMean, padL + pw - 2, padT + 1);
    kCtx.fillStyle = isDark ? "#D98A54" : "#9A3412";
    kCtx.fillText(dict.chartCycle, padL + pw - 58, padT + 1);

    kCtx.restore();
  }

  function drawEntropySparkline() {
    const { cssW: W, cssH: H, dpr } = resizeHiDPICanvas(entropyCanvas);
    eCtx.save();
    eCtx.scale(dpr, dpr);

    const isDark = currentTheme === "dark";
    eCtx.fillStyle = isDark ? "#171A21" : "#FFFFFF";
    eCtx.fillRect(0, 0, W, H);

    const padL = 38,
      padR = 10,
      padT = 10,
      padB = 14;
    const pw = W - padL - padR;
    const ph = H - padT - padB;

    const vals = sim.entropyHistory;
    const yMin = 0;
    const yMax = Math.max(5.8, Math.ceil(sim.metrics.entropyMax + 0.4));

    const sx = (i) => padL + (i / Math.max(vals.length - 1, 1)) * pw;
    const sy = (v) => padT + ph - ((v - yMin) / (yMax - yMin)) * ph;

    // Horizontal guide lines
    eCtx.font = '10px "JetBrains Mono", monospace';
    eCtx.fillStyle = isDark ? "#8B95A5" : "#4B5563";
    eCtx.textAlign = "right";
    eCtx.textBaseline = "middle";
    [0, 3].forEach((v) => {
      const yy = sy(v);
      eCtx.strokeStyle = isDark ? "#262B35" : "#E5E2DA";
      eCtx.lineWidth = 1;
      eCtx.beginPath();
      eCtx.moveTo(padL, yy);
      eCtx.lineTo(padL + pw, yy);
      eCtx.stroke();
      eCtx.fillText(v.toFixed(1), padL - 6, yy);
    });

    // Ceiling line log2(M_fiss)
    const yCeil = sy(sim.metrics.entropyMax);
    eCtx.strokeStyle = isDark ? "rgba(157,142,199,0.72)" : "rgba(91,75,138,0.68)";
    eCtx.setLineDash([4, 3]);
    eCtx.lineWidth = 1.2;
    eCtx.beginPath();
    eCtx.moveTo(padL, yCeil);
    eCtx.lineTo(padL + pw, yCeil);
    eCtx.stroke();
    eCtx.setLineDash([]);
    eCtx.fillText((Math.round(sim.metrics.entropyMax * 10) / 10).toFixed(1), padL - 6, yCeil);

    if (vals.length >= 2) {
      eCtx.fillStyle = isDark ? "rgba(217,138,84,0.12)" : "rgba(154,52,18,0.09)";
      eCtx.beginPath();
      eCtx.moveTo(sx(0), padT + ph);
      for (let i = 0; i < vals.length; i++) eCtx.lineTo(sx(i), sy(vals[i]));
      eCtx.lineTo(sx(vals.length - 1), padT + ph);
      eCtx.closePath();
      eCtx.fill();

      eCtx.strokeStyle = isDark ? "#D98A54" : "#9A3412";
      eCtx.lineWidth = 2.0;
      eCtx.beginPath();
      for (let i = 0; i < vals.length; i++) {
        const x = sx(i),
          y = sy(vals[i]);
        if (i === 0) eCtx.moveTo(x, y);
        else eCtx.lineTo(x, y);
      }
      eCtx.stroke();
    }

    // Compact bilingual legend inside plot
    const dictE = I18N[currentLang];
    eCtx.font = '600 9.5px "Inter", "PingFang SC", sans-serif';
    eCtx.textAlign = "right";
    eCtx.textBaseline = "top";
    eCtx.fillStyle = isDark ? "#D98A54" : "#9A3412";
    eCtx.fillText(dictE.chartEntropy, padL + pw - 2, padT + 1);
    eCtx.fillStyle = isDark ? "#9D8EC7" : "#5B4B8A";
    eCtx.fillText(dictE.chartCeil, padL + pw - 62, padT + 1);

    eCtx.restore();
  }

  // ===================== Telemetry & UI Synchronization =====================
  function updateHUD() {
    const dict = I18N[currentLang];
    const m = sim.metrics;

    document.getElementById("valKeff").textContent = `${m.kMean.toFixed(3)} ± ${m.kStd.toFixed(3)}`;
    const rhoPcm = Math.round(((m.kMean - 1.0) / Math.max(m.kMean, 0.1)) * 1e5);
    const sign = rhoPcm >= 0 ? "+" : "";
    document.getElementById(
      "valKeffCycle"
    ).textContent = `${dict.cyclePrefix} = ${m.kLast.toFixed(3)} · ρ = ${sign}${rhoPcm} pcm`;

    // Criticality regime badge
    let regime = "critical";
    let regLabel = dict.regCrit;
    if (m.kMean > 1.035) {
      regime = "supercritical";
      regLabel = dict.regSuper;
    } else if (m.kMean < 0.965) {
      regime = "subcritical";
      regLabel = dict.regSub;
    }
    const pill = document.getElementById("regimePill");
    pill.className = `regime-pill ${regime}`;
    pill.textContent = regLabel;
    document.getElementById("regimeDot").className = `status-dot ${regime}`;

    document.getElementById("valGen").textContent = String(sim.generation);
    const isAct = sim.generation > sim.nInactive;
    const phPill = document.getElementById("phasePill");
    phPill.className = `phase-pill ${isAct ? "active" : "inactive"}`;
    phPill.textContent = isAct ? dict.phaseAct : dict.phaseInact;
    document.getElementById("valPop").textContent = `${sim.nVisualParticles + sim.nBgParticles} ${dict.popUnit}`;

    const pct = Math.min(100, Math.round((m.entropy / Math.max(m.entropyMax, 0.01)) * 100));
    document.getElementById("valEntropy").textContent = `${m.entropy.toFixed(2)} bits`;
    document.getElementById("valEntropyPct").textContent = `${pct}%`;
    document.getElementById("entropyFill").style.width = `${pct}%`;

    document.getElementById("valFT").textContent = m.ftRatio.toFixed(2);
    document.getElementById("valFiss").textContent = String(m.fissionsPerGen);
    document.getElementById("valLeak").textContent = `${m.leakagePct.toFixed(1)}%`;

    document.getElementById("rodCountBadge").textContent = `${sim.controlRods.size} ${dict.rodUnit}`;
    document.getElementById("spKeffMeta").textContent = `${dict.keffMetaPrefix} = ${m.kMean.toFixed(4)}`;
    document.getElementById("spEntropyMeta").textContent = `${dict.entropyMetaPrefix} = ${m.entropyMax.toFixed(2)} bits`;

    drawKeffSparkline();
    drawEntropySparkline();
  }

  function syncSlidersToSim() {
    document.getElementById("slEnrich").value = sim.enrichment.toFixed(1);
    document.getElementById("outEnrich").textContent = `${sim.enrichment.toFixed(2)}%`;
    document.getElementById("slMod").value = sim.modDensity.toFixed(2);
    document.getElementById("outMod").textContent = `${sim.modDensity.toFixed(2)} g/cm³`;

    const bankPct = Math.round((Math.min(sim.controlRods.size, 9) / 9) * 100);
    document.getElementById("slBank").value = String(bankPct);
    document.getElementById("outBank").textContent = `${bankPct}%`;
    document.getElementById("chkImplicit").checked = sim.implicitCapture;
    document.getElementById("chkLeakage").checked = sim.finiteLeakage;
  }

  function applyPreset(name) {
    document.querySelectorAll(".preset-btn").forEach((b) => {
      b.classList.toggle("active", b.dataset.preset === name);
    });
    if (name === "critical") {
      sim.enrichment = 3.8;
      sim.modDensity = 0.72;
      sim.finiteLeakage = true;
      sim.setControlBankCount(3);
      sim.resetSimulation("uniform");
    } else if (name === "supercritical") {
      sim.enrichment = 4.8;
      sim.modDensity = 0.78;
      sim.finiteLeakage = true;
      sim.setControlBankCount(0);
      sim.resetSimulation("uniform");
    } else if (name === "scram") {
      sim.enrichment = 3.5;
      sim.modDensity = 0.72;
      sim.finiteLeakage = true;
      sim.setControlBankCount(9);
      sim.resetSimulation("uniform");
    } else if (name === "entropy") {
      sim.enrichment = 3.6;
      sim.modDensity = 0.72;
      sim.finiteLeakage = false;
      sim.setControlBankCount(5);
      sim.resetSimulation("point");
    }
    syncSlidersToSim();
    updateHUD();
  }

  // ===================== Interactive Canvas Mouse Events =====================
  function canvasEventToCell(ev) {
    const rect = reactorCanvas.getBoundingClientRect();
    const x = ev.clientX - rect.left;
    const y = ev.clientY - rect.top;
    const pad = 24;
    const board = Math.min(rect.width, rect.height) - 2 * pad;
    const ox = (rect.width - board) * 0.5;
    const oy = (rect.height - board) * 0.5;
    if (x < ox || x > ox + board || y < oy || y > oy + board) return null;
    const col = Math.min(sim.N_PINS - 1, Math.max(0, Math.floor(((x - ox) / board) * sim.N_PINS)));
    const row = Math.min(sim.N_PINS - 1, Math.max(0, Math.floor(((y - oy) / board) * sim.N_PINS)));
    return { row, col, x, y, rect };
  }

  reactorCanvas.addEventListener("mousemove", (ev) => {
    const info = canvasEventToCell(ev);
    if (!info) {
      hoverCell = null;
      pinTooltip.classList.add("hidden");
      return;
    }
    hoverCell = { row: info.row, col: info.col };
    const dict = I18N[currentLang];
    const isRod = sim.hasRod(info.row, info.col);

    let avgP = 0,
      cnt = 0;
    for (let r = 0; r < sim.N_PINS; r++) {
      for (let c = 0; c < sim.N_PINS; c++) {
        if (!sim.hasRod(r, c)) {
          avgP += sim.pinPowerSmooth[r * sim.N_PINS + c];
          cnt++;
        }
      }
    }
    avgP = cnt > 0 ? avgP / cnt : 1;
    const relP = !isRod && avgP > 1e-9 ? sim.pinPowerSmooth[info.row * sim.N_PINS + info.col] / avgP : 0;

    pinTooltip.innerHTML = `<strong>(${info.row + 1}, ${info.col + 1}) · ${
      isRod ? dict.tipRod : dict.tipFuel
    }</strong><br>${
      isRod ? dict.tipClickWithdraw : `${dict.tipPower}: ${relP.toFixed(2)}× · ${dict.tipClickInsert}`
    }`;
    const tipX = Math.min(info.rect.width - 210, Math.max(8, info.x + 14));
    const tipY = Math.max(8, info.y - 44);
    pinTooltip.style.left = `${tipX}px`;
    pinTooltip.style.top = `${tipY}px`;
    pinTooltip.classList.remove("hidden");
  });

  reactorCanvas.addEventListener("mouseleave", () => {
    hoverCell = null;
    pinTooltip.classList.add("hidden");
  });

  reactorCanvas.addEventListener("click", (ev) => {
    const info = canvasEventToCell(ev);
    if (!info) return;
    sim.toggleRod(info.row, info.col);
    document.querySelectorAll(".preset-btn").forEach((b) => b.classList.remove("active"));
    syncSlidersToSim();
    updateHUD();
  });

  // ===================== Monographs & Benchmarks Renderer =====================
  let activeNoteIndex = 0;

  function renderMathIn(el) {
    if (typeof window.renderMathInElement === "function") {
      window.renderMathInElement(el, {
        delimiters: [
          { left: "$$", right: "$$", display: true },
          { left: "$", right: "$", display: false },
        ],
        throwOnError: false,
      });
    }
  }

  function renderNotesSidebar() {
    const data = window.MCLAB_DATA;
    if (!data || !data.notes) return;
    const list = document.getElementById("notesList");
    list.innerHTML = "";
    data.notes.forEach((n, idx) => {
      const btn = document.createElement("button");
      btn.className = `note-nav-item${idx === activeNoteIndex ? " active" : ""}`;
      btn.innerHTML = `<span class="note-nav-num">${n.num}</span><span class="note-nav-title">${
        currentLang === "zh" ? n.zh : n.en
      }</span>`;
      btn.addEventListener("click", () => selectNote(idx));
      list.appendChild(btn);
    });
  }

  function selectNote(idx) {
    const data = window.MCLAB_DATA;
    if (!data || !data.notes || !data.notes[idx]) return;
    activeNoteIndex = idx;
    const note = data.notes[idx];
    const dict = I18N[currentLang];

    document.getElementById("noteBadge").textContent = `${note.num} · ${(
      currentLang === "zh" ? note.tagZh : note.tagEn
    ).toUpperCase()}`;
    const readMin = currentLang === "zh" ? note.readMinZh || note.readMin : note.readMinEn || note.readMin;
    document.getElementById("noteReadTime").textContent = `${readMin} ${dict.readMin}`;

    const mdBody =
      currentLang === "zh"
        ? note.markdownZh || note.markdownEn || note.markdown
        : note.markdownEn || note.markdown;

    const contentEl = document.getElementById("noteContent");
    if (window.marked && typeof window.marked.parse === "function") {
      // Protect LaTeX blocks before marked parses underscores/backslashes!
      const mathHolders = [];
      let safeMd = mdBody.replace(/\$\$[\s\S]+?\$\$/g, (m) => {
        mathHolders.push(m);
        return `@@MATH_BLOCK_${mathHolders.length - 1}@@`;
      });
      safeMd = safeMd.replace(/\$([^$\n]+?)\$/g, (m) => {
        mathHolders.push(m);
        return `@@MATH_INLINE_${mathHolders.length - 1}@@`;
      });

      let html = window.marked.parse(safeMd);
      html = html.replace(/@@MATH_(?:BLOCK|INLINE)_(\d+)@@/g, (_, k) => mathHolders[Number(k)]);
      contentEl.innerHTML = html;
      renderMathIn(contentEl);
    } else {
      contentEl.textContent = mdBody;
    }

    document.getElementById("btnPrevNote").disabled = idx === 0;
    document.getElementById("btnNextNote").disabled = idx === data.notes.length - 1;
    renderNotesSidebar();
  }

  function renderBenchmarksTab() {
    const data = window.MCLAB_DATA;
    if (!data) return;

    const statsEl = document.getElementById("benchStats");
    const bm = data.benchmarks;
    const statItems = bm
      ? [
          {
            label: currentLang === "zh" ? "临界裸平板 k_comb" : "Critical Bare Slab k_comb",
            val: `${bm.fig1.k_comb.toFixed(5)} ± ${bm.fig1.k_comb_std.toFixed(5)}`,
          },
          {
            label: currentLang === "zh" ? "7×7 稳态香农熵 H_stat" : "7×7 Stationary H_src",
            val: `${bm.fig2.h_stat.toFixed(3)} / ${bm.fig2.h_max.toFixed(2)} bits`,
          },
          {
            label: currentLang === "zh" ? "隐式俘获降方差倍数" : "Implicit Capture VR Gain",
            val: `${bm.fig3.vr_factor.toFixed(2)}× σ²↓`,
          },
          {
            label: currentLang === "zh" ? "7×7 组件功率峰因子 F_Q" : "7×7 Pin Peaking Factor F_Q",
            val: `${bm.fig5.fq.toFixed(2)} (k=${bm.fig5.k_7x7.toFixed(3)})`,
          },
        ]
      : [];

    statsEl.innerHTML = statItems
      .map(
        (s) =>
          `<div class="bench-stat"><div class="bench-stat-label">${s.label}</div><div class="bench-stat-val mono">${s.val}</div></div>`
      )
      .join("");

    const gallery = document.getElementById("figureGallery");
    gallery.innerHTML = "";
    (data.figures || []).forEach((fig) => {
      const card = document.createElement("div");
      card.className = "fig-card card";
      const title = currentLang === "zh" ? fig.titleZh : fig.titleEn;
      const desc = currentLang === "zh" ? fig.descZh : fig.descEn;
      card.innerHTML = `<img src="${fig.file}" alt="${title}" loading="lazy" /><h3>${title}</h3><p>${desc}</p>`;
      card.addEventListener("click", () => openSvgModal(fig.file, title));
      gallery.appendChild(card);
    });
  }

  function openSvgModal(src, title) {
    document.getElementById("modalTitle").textContent = title;
    document.getElementById("modalImg").src = src;
    document.getElementById("modalImg").alt = title;
    document.getElementById("svgModal").classList.remove("hidden");
  }

  function closeSvgModal() {
    document.getElementById("svgModal").classList.add("hidden");
  }

  // ===================== Language & Theme Application =====================
  function applyLanguage() {
    const dict = I18N[currentLang];
    document.documentElement.setAttribute("data-lang", currentLang);
    document.documentElement.setAttribute("lang", currentLang === "zh" ? "zh-CN" : "en");
    document.title = dict.pageTitle;
    try {
      localStorage.setItem("mclab-lang", currentLang);
    } catch (_) {}

    document.querySelectorAll("[data-i18n]").forEach((el) => {
      const key = el.getAttribute("data-i18n");
      if (dict[key]) {
        el.textContent = dict[key];
      }
    });
    // Render inline math in pillar cards
    document.querySelectorAll(".pillar-card p").forEach((el) => renderMathIn(el));

    const langBtn = document.getElementById("langToggle");
    if (langBtn) {
      langBtn.textContent = dict.langBtnLabel;
      langBtn.title = dict.langSwitchTitle;
    }
    const themeBtn = document.getElementById("themeToggle");
    if (themeBtn) themeBtn.title = dict.themeSwitchTitle;

    const homeUrl = `https://zephyr-zzf27.github.io/?lang=${currentLang}`;
    const navHome = document.getElementById("navHomeLink");
    const footHome = document.getElementById("footerHomeLink");
    if (navHome) navHome.href = homeUrl;
    if (footHome) footHome.href = homeUrl;

    document.getElementById("btnPlayPause").textContent = sim.running ? dict.btnPause : dict.btnPlay;
    document.getElementById("btnPrevNote").textContent = dict.prevBtn;
    document.getElementById("btnNextNote").textContent = dict.nextBtn;
    updateHUD();
    renderNotesSidebar();
    selectNote(activeNoteIndex);
    renderBenchmarksTab();
  }

  function applyTheme() {
    document.documentElement.setAttribute("data-theme", currentTheme);
    document.getElementById("themeIcon").textContent = currentTheme === "dark" ? "☀" : "☾";
    drawReactorCore();
    drawKeffSparkline();
    drawEntropySparkline();
  }

  // ===================== Event Bindings =====================
  document.querySelectorAll(".tab-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      const target = btn.dataset.tab;
      document.querySelectorAll(".tab-btn").forEach((b) => {
        b.classList.toggle("active", b === btn);
        b.setAttribute("aria-selected", String(b === btn));
      });
      document.querySelectorAll(".tab-panel").forEach((p) => {
        p.classList.toggle("active", p.id === `tab-${target}`);
      });
      if (target === "simulator") {
        drawReactorCore();
        drawKeffSparkline();
        drawEntropySparkline();
      }
    });
  });

  document.querySelectorAll(".seg-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      sim.overlayMode = btn.dataset.overlay;
      document.querySelectorAll(".seg-btn").forEach((b) => b.classList.toggle("active", b === btn));
    });
  });

  document.querySelectorAll(".preset-btn").forEach((btn) => {
    btn.addEventListener("click", () => applyPreset(btn.dataset.preset));
  });

  document.getElementById("slEnrich").addEventListener("input", (e) => {
    sim.enrichment = parseFloat(e.target.value);
    document.getElementById("outEnrich").textContent = `${sim.enrichment.toFixed(2)}%`;
    sim.resetActiveStatsOnly();
  });

  document.getElementById("slMod").addEventListener("input", (e) => {
    sim.modDensity = parseFloat(e.target.value);
    document.getElementById("outMod").textContent = `${sim.modDensity.toFixed(2)} g/cm³`;
    sim.resetActiveStatsOnly();
  });

  document.getElementById("slBank").addEventListener("input", (e) => {
    const pct = parseInt(e.target.value, 10);
    document.getElementById("outBank").textContent = `${pct}%`;
    sim.setControlBankCount(Math.round((pct / 100) * 9));
    sim.resetActiveStatsOnly();
    updateHUD();
  });

  document.getElementById("chkImplicit").addEventListener("change", (e) => {
    sim.implicitCapture = e.target.checked;
    sim.resetActiveStatsOnly();
  });

  document.getElementById("chkLeakage").addEventListener("change", (e) => {
    sim.finiteLeakage = e.target.checked;
    sim.resetActiveStatsOnly();
  });

  document.getElementById("btnPlayPause").addEventListener("click", () => {
    sim.running = !sim.running;
    const dict = I18N[currentLang];
    document.getElementById("btnPlayPause").textContent = sim.running ? dict.btnPause : dict.btnPlay;
  });

  document.getElementById("btnStep").addEventListener("click", () => {
    sim.stepOneGeneration();
    updateHUD();
    drawReactorCore();
  });

  document.getElementById("btnReset").addEventListener("click", () => {
    sim.resetSimulation();
    updateHUD();
    drawReactorCore();
  });

  document.getElementById("langToggle").addEventListener("click", () => {
    currentLang = currentLang === "en" ? "zh" : "en";
    applyLanguage();
  });

  document.getElementById("themeToggle").addEventListener("click", () => {
    currentTheme = currentTheme === "dark" ? "light" : "dark";
    applyTheme();
  });

  document.getElementById("btnPrevNote").addEventListener("click", () => {
    if (activeNoteIndex > 0) selectNote(activeNoteIndex - 1);
  });
  document.getElementById("btnNextNote").addEventListener("click", () => {
    const n = (window.MCLAB_DATA && window.MCLAB_DATA.notes && window.MCLAB_DATA.notes.length) || 0;
    if (activeNoteIndex < n - 1) selectNote(activeNoteIndex + 1);
  });

  document.getElementById("modalBackdrop").addEventListener("click", closeSvgModal);
  document.getElementById("modalClose").addEventListener("click", closeSvgModal);
  window.addEventListener("keydown", (e) => {
    if (e.key === "Escape") closeSvgModal();
  });
  window.addEventListener("resize", () => {
    drawReactorCore();
    drawKeffSparkline();
    drawEntropySparkline();
  });

  // ===================== Main 60 FPS Animation Loop =====================
  function loop() {
    const genDone = sim.tickFrame();
    if (genDone) updateHUD();
    drawReactorCore();
    requestAnimationFrame(loop);
  }

  // Initialize cleanly
  syncSlidersToSim();
  applyLanguage();
  applyTheme();
  // Run 2 quick warm-up steps so HUD & sparklines are alive on first paint
  sim.stepOneGeneration();
  sim.stepOneGeneration();
  updateHUD();
  requestAnimationFrame(loop);
})();
