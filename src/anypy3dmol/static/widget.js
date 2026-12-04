/**
 * AnyPy3dmol frontend ESM for AnyWidget (Jupyter, VS Code, Marimo, Colab).
 *
 * Guarantees:
 * - Single persistent 3Dmol.GLViewer instance per mounted view (never rebuilt on update).
 * - Incremental diffing for models, style reps, surfaces, labels, and shapes.
 * - Camera orientation preserved across all scene updates and synced cleanly.
 * - Clicks on atoms/residues update `selected_residues` & fire Python callbacks.
 * - Supports CDN ESM loading by default and offline/local UMD bundle via `offline=True`.
 */

const _libPromiseCache = new Map();

function extract3DmolNamespace(mod) {
  if (mod && typeof mod.createViewer === "function") return mod;
  if (mod && mod.default && typeof mod.default.createViewer === "function") {
    return mod.default;
  }
  if (typeof globalThis !== "undefined") {
    if (globalThis.$3Dmol && typeof globalThis.$3Dmol.createViewer === "function") {
      return globalThis.$3Dmol;
    }
    if (globalThis["3Dmol"] && typeof globalThis["3Dmol"].createViewer === "function") {
      return globalThis["3Dmol"];
    }
  }
  return null;
}

function load3DmolFromSource(source) {
  const cacheKey = `source:${source.length}:${source.slice(0, 64)}`;
  if (_libPromiseCache.has(cacheKey)) {
    return _libPromiseCache.get(cacheKey);
  }

  const promise = (async () => {
    try {
      const fakeModule = { exports: {} };
      const runner = new Function("module", "exports", "define", source);
      runner.call(globalThis, fakeModule, fakeModule.exports, undefined);
      const ns = extract3DmolNamespace(fakeModule.exports);
      if (ns) return ns;
    } catch (_err) {
      // Fallback to Blob <script> tag if strict CSP disallows Function constructor
    }

    return await new Promise((resolve, reject) => {
      const blob = new Blob([source], { type: "text/javascript" });
      const blobUrl = URL.createObjectURL(blob);
      const script = document.createElement("script");
      script.src = blobUrl;
      script.onload = () => {
        URL.revokeObjectURL(blobUrl);
        const ns = extract3DmolNamespace(null);
        if (ns) resolve(ns);
        else reject(new Error("Loaded 3Dmol.js source, but $3Dmol.createViewer was not found."));
      };
      script.onerror = (e) => {
        URL.revokeObjectURL(blobUrl);
        reject(new Error(`Failed to load local 3Dmol.js script: ${e?.message || "unknown error"}`));
      };
      document.head.appendChild(script);
    });
  })();

  _libPromiseCache.set(cacheKey, promise);
  return promise;
}

function load3DmolFromCdn(url) {
  const cacheKey = `cdn:${url}`;
  if (_libPromiseCache.has(cacheKey)) {
    return _libPromiseCache.get(cacheKey);
  }

  const promise = (async () => {
    const mod = await import(/* @vite-ignore */ url);
    const ns = extract3DmolNamespace(mod);
    if (!ns) {
      throw new Error(`Imported module from ${url} did not expose createViewer.`);
    }
    return ns;
  })().catch((err) => {
    _libPromiseCache.delete(cacheKey);
    throw err;
  });

  _libPromiseCache.set(cacheKey, promise);
  return promise;
}

async function load3Dmol(model) {
  const source = model.get("three_dmol_source");
  if (source && source.length > 0) {
    return await load3DmolFromSource(source);
  }
  const url = model.get("three_dmol_url") || "https://esm.sh/3dmol@2.5.4?bundle";
  return await load3DmolFromCdn(url);
}

function viewsNearlyEqual(a, b, eps = 1e-5) {
  if (!Array.isArray(a) || !Array.isArray(b) || a.length !== 8 || b.length !== 8) {
    return false;
  }
  for (let i = 0; i < 8; i++) {
    if (Math.abs(a[i] - b[i]) > eps) return false;
  }
  return true;
}

function makeResidueKey(modelId, chain, resi, icode = "") {
  const m = modelId != null && modelId !== "" ? String(modelId) : "*";
  const c = chain != null ? String(chain) : "";
  const r = resi != null ? String(resi) : "0";
  const ic = icode != null ? String(icode) : "";
  return `${m}:${c}:${r}${ic}`;
}

function formatResidueShort(res) {
  const name = res.resn ? `${res.resn} ` : "";
  const chain = res.chain ? `:${res.chain}` : "";
  const icode = res.icode ? String(res.icode) : "";
  return `${name}${res.resi}${icode}${chain}`.trim();
}

// ---------------------------------------------------------------------------
// PyMOL Selection Algebra reference tables & evaluator
// ---------------------------------------------------------------------------
const PROTEIN_RESN = new Set([
  "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
  "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
  "MSE", "SEC", "PYL", "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH",
  "LYN", "SEP", "TPO", "PTR", "ACE", "NME", "ASX", "GLX",
]);

const NUCLEIC_RESN = new Set([
  "A", "C", "G", "U", "T", "I",
  "DA", "DC", "DG", "DT", "DU", "DI",
  "RA", "RC", "RG", "RU",
  "ADE", "CYT", "GUA", "URA", "THY",
  "PSU", "5MC", "5MU", "H2U", "M2G", "OMC", "OMG",
]);

const SOLVENT_RESN = new Set([
  "HOH", "WAT", "DOD", "H2O", "TIP", "TIP3", "TIP4", "SPC", "SOL",
]);

const AA_3TO1 = {
  ALA: "A", ARG: "R", ASN: "N", ASP: "D", CYS: "C",
  GLN: "Q", GLU: "E", GLY: "G", HIS: "H", ILE: "I",
  LEU: "L", LYS: "K", MET: "M", PHE: "F", PRO: "P",
  SER: "S", THR: "T", TRP: "W", TYR: "Y", VAL: "V",
  MSE: "M", SEC: "U", PYL: "O", HID: "H", HIE: "H",
  HIP: "H", CYX: "C", CYM: "C", ASH: "D", GLH: "E",
  LYN: "K", SEP: "S", TPO: "T", PTR: "Y",
};

const PROTEIN_BACKBONE_ATOMS = new Set(["N", "CA", "C", "O", "OXT"]);
const NUCLEIC_BACKBONE_ATOMS = new Set([
  "P", "OP1", "OP2", "OP3", "O1P", "O2P", "O3P",
  "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'",
  "O5*", "C5*", "C4*", "O4*", "C3*", "O3*", "C2*", "O2*", "C1*",
]);

const METAL_ELEMENTS = new Set([
  "LI", "BE", "NA", "MG", "AL", "K", "CA", "SC", "TI", "V", "CR", "MN",
  "FE", "CO", "NI", "CU", "ZN", "GA", "RB", "SR", "Y", "ZR", "NB", "MO",
  "TC", "RU", "RH", "PD", "AG", "CD", "IN", "SN", "CS", "BA",
  "LA", "CE", "PR", "ND", "PM", "SM", "EU", "GD", "TB", "DY", "HO", "ER", "TM", "YB", "LU",
  "HF", "TA", "W", "RE", "OS", "IR", "PT", "AU", "HG", "TL", "PB", "BI", "PO",
  "FR", "RA", "AC", "TH", "PA", "U", "NP", "PU", "AM", "CM", "BK", "CF", "ES", "FM", "MD", "NO", "LR",
]);

const SIDECHAIN_DONORS = {
  ARG: new Set(["NE", "NH1", "NH2"]),
  ASN: new Set(["ND2"]),
  CYS: new Set(["SG"]),
  GLN: new Set(["NE2"]),
  HIS: new Set(["ND1", "NE2"]),
  HID: new Set(["ND1"]),
  HIE: new Set(["NE2"]),
  HIP: new Set(["ND1", "NE2"]),
  LYS: new Set(["NZ"]),
  LYN: new Set(["NZ"]),
  SER: new Set(["OG"]),
  THR: new Set(["OG1"]),
  TRP: new Set(["NE1"]),
  TYR: new Set(["OH"]),
  A: new Set(["N6", "O2'", "O2*", "O3'", "O3*", "O5'", "O5*"]),
  DA: new Set(["N6", "O3'", "O3*", "O5'", "O5*"]),
  C: new Set(["N4", "O2'", "O2*", "O3'", "O3*", "O5'", "O5*"]),
  DC: new Set(["N4", "O3'", "O3*", "O5'", "O5*"]),
  G: new Set(["N1", "N2", "O2'", "O2*", "O3'", "O3*", "O5'", "O5*"]),
  DG: new Set(["N1", "N2", "O3'", "O3*", "O5'", "O5*"]),
  U: new Set(["N3", "O2'", "O2*", "O3'", "O3*", "O5'", "O5*"]),
  T: new Set(["N3", "O3'", "O3*", "O5'", "O5*"]),
  DT: new Set(["N3", "O3'", "O3*", "O5'", "O5*"]),
};

const SIDECHAIN_ACCEPTORS = {
  ASN: new Set(["OD1"]),
  ASP: new Set(["OD1", "OD2"]),
  ASH: new Set(["OD1", "OD2"]),
  CYS: new Set(["SG"]),
  CYM: new Set(["SG"]),
  GLN: new Set(["OE1"]),
  GLU: new Set(["OE1", "OE2"]),
  GLH: new Set(["OE1", "OE2"]),
  HIS: new Set(["ND1", "NE2"]),
  HID: new Set(["NE2"]),
  HIE: new Set(["ND1"]),
  MET: new Set(["SD"]),
  SER: new Set(["OG"]),
  THR: new Set(["OG1"]),
  TYR: new Set(["OH"]),
};

const PYMOL_REP_ALIASES = {
  cartoon: "cartoon",
  ribbon: "cartoon",
  stick: "stick",
  sticks: "stick",
  sphere: "sphere",
  spheres: "sphere",
  line: "line",
  lines: "line",
  cross: "cross",
  nonbonded: "cross",
  nb_spheres: "cross",
  surface: "surface",
  clicksphere: "clicksphere",
};

function wildcardMatch(text, pattern, caseInsensitive = true) {
  const s = text == null ? "" : String(text);
  const p = pattern == null ? "" : String(pattern);
  if (p === "*") return true;
  if (!p.includes("*")) {
    return caseInsensitive ? s.toLowerCase() === p.toLowerCase() : s === p;
  }
  const escaped = p.replace(/[.+?^${}()|[\]\\]/g, "\\$&").replace(/\*/g, ".*");
  const re = new RegExp(`^${escaped}$`, caseInsensitive ? "i" : "");
  return re.test(s);
}

function matchNumericItem(numVal, icode, item) {
  if (item.wildcard === "*") return true;
  if (numVal == null || Number.isNaN(Number(numVal))) return false;
  const n = Number(numVal);
  const ic = (icode || "").toUpperCase();
  if ("value" in item) {
    if (n !== Number(item.value)) return false;
    if (item.icode && ic !== String(item.icode).toUpperCase()) return false;
    return true;
  }
  if (item.start != null) {
    const startNum = Number(item.start);
    if (n < startNum) return false;
    if (n === startNum && item.start_icode && ic < String(item.start_icode).toUpperCase()) {
      return false;
    }
  }
  if (item.end != null) {
    const endNum = Number(item.end);
    if (n > endNum) return false;
    if (n === endNum && item.end_icode && ic > String(item.end_icode).toUpperCase()) {
      return false;
    }
  }
  return true;
}

function normalizeColorName(c) {
  if (c == null) return "";
  return String(c).trim().toLowerCase();
}

function render({ model, el }) {
  let disposed = false;
  let viewer = null;
  let $3Dmol = null;
  let hasInitializedCamera = false;
  let lastStyleSignature = null;
  let lastSyncedView = null;
  let wheelSyncTimer = null;
  let resizeRaf = null;

  // Incremental tracking maps (ID -> live 3Dmol objects)
  const loadedModels = new Map(); // modelId -> { spec, glModel, numericId }
  const numericToModelId = new Map(); // numericId -> modelId
  const loadedSurfaces = new Map(); // repId -> { key, surfId, removed, token }
  const surfaceAtoms = new Map(); // repId -> Set<AtomSpec>
  const loadedLabels = new Map(); // labelId -> { key, labelObj, text, atoms }
  const loadedShapes = new Map(); // shapeId -> { key, shapeObj }
  let atomStyleState = new Map(); // AtomSpec -> { reps: Set, colors: Set, cartoonColors: Set, ribbonColors: Set }
  let selectionLabelObjs = [];

  // Root DOM layout
  const root = document.createElement("div");
  root.className = "anypy3dmol-root";
  root.style.width = model.get("width") || "100%";
  root.style.height = model.get("height") || "500px";

  const canvasHost = document.createElement("div");
  canvasHost.className = "anypy3dmol-canvas";
  root.appendChild(canvasHost);

  // Compact status / selection overlay pill
  const statusBar = document.createElement("div");
  statusBar.className = "anypy3dmol-status";

  const statusPill = document.createElement("div");
  statusPill.className = "anypy3dmol-pill";

  const statusText = document.createElement("span");
  statusText.className = "anypy3dmol-status-text";
  statusText.textContent = "Loading 3Dmol.js...";
  statusPill.appendChild(statusText);

  const clearBtn = document.createElement("button");
  clearBtn.type = "button";
  clearBtn.className = "anypy3dmol-btn anypy3dmol-btn-clear";
  clearBtn.textContent = "Clear";
  clearBtn.title = "Clear selected residues";
  clearBtn.style.display = "none";
  statusPill.appendChild(clearBtn);

  const resetBtn = document.createElement("button");
  resetBtn.type = "button";
  resetBtn.className = "anypy3dmol-btn anypy3dmol-btn-reset";
  resetBtn.textContent = "Reset view";
  resetBtn.title = "Fit structure in view";
  statusPill.appendChild(resetBtn);

  statusBar.appendChild(statusPill);
  root.appendChild(statusBar);

  el.innerHTML = "";
  el.appendChild(root);

  function updateStatusVisibility() {
    const show = Boolean(model.get("show_status"));
    statusBar.style.display = show ? "flex" : "none";
  }

  function updateStatusContent() {
    updateStatusVisibility();
    if (!viewer) return;

    const selected = model.get("selected_residues") || [];
    const lastRes = model.get("last_clicked_residue");
    const count = selected.length;

    if (count > 0) {
      const preview = selected.slice(0, 3).map(formatResidueShort).join(", ");
      const more = count > 3 ? ` +${count - 3}` : "";
      statusText.textContent = `Selected (${count}): ${preview}${more}`;
      clearBtn.style.display = "inline-flex";
    } else if (lastRes) {
      statusText.textContent = `Last clicked: ${formatResidueShort(lastRes)}`;
      clearBtn.style.display = "none";
    } else {
      const modelCount = loadedModels.size;
      statusText.textContent =
        modelCount > 0
          ? "Click residue to select"
          : "No models loaded";
      clearBtn.style.display = "none";
    }
  }

  function getAllLoadedAtomsInfo() {
    const allAtoms = [];
    const atomMeta = new Map(); // AtomSpec -> { modelId, modelName, numericId, glModel, modelAtoms, resKey }
    const residueStats = new Map(); // resKey -> { hasCarbon, hasCA, hasN, hasC, hasP, hasC4Prime, resn, hetflag, atoms }

    for (const [modelId, entry] of loadedModels.entries()) {
      const modelAtoms = entry.glModel.selectedAtoms({});
      const modelName = entry.spec.name || modelId;
      for (const atom of modelAtoms) {
        allAtoms.push(atom);
        const chain = atom.chain != null ? String(atom.chain) : "";
        const resi = atom.resi != null ? atom.resi : 0;
        const icode = atom.icode != null ? String(atom.icode) : "";
        const resKey = `${modelId}:${chain}:${resi}:${icode}`;
        atomMeta.set(atom, {
          modelId,
          modelName,
          numericId: entry.numericId,
          glModel: entry.glModel,
          modelAtoms,
          resKey,
        });

        let rInfo = residueStats.get(resKey);
        if (!rInfo) {
          rInfo = {
            modelId,
            chain,
            resi,
            icode,
            resn: String(atom.resn || "").toUpperCase(),
            hetflag: Boolean(atom.hetflag),
            hasCarbon: false,
            hasCA: false,
            hasN: false,
            hasC: false,
            hasP: false,
            hasC4Prime: false,
            atoms: [],
          };
          residueStats.set(resKey, rInfo);
        }
        rInfo.atoms.push(atom);
        const elem = String(atom.elem || "").toUpperCase();
        const aname = String(atom.atom || "").toUpperCase();
        if (elem === "C") rInfo.hasCarbon = true;
        if (aname === "CA") rInfo.hasCA = true;
        if (aname === "N") rInfo.hasN = true;
        if (aname === "C") rInfo.hasC = true;
        if (aname === "P") rInfo.hasP = true;
        if (aname === "C4'" || aname === "C4*") rInfo.hasC4Prime = true;
      }
    }

    // Finalize chemical class booleans per residue
    for (const rInfo of residueStats.values()) {
      rInfo.isSolvent = SOLVENT_RESN.has(rInfo.resn);
      rInfo.isProtein =
        !rInfo.isSolvent &&
        (PROTEIN_RESN.has(rInfo.resn) || (!rInfo.hetflag && rInfo.hasCA && rInfo.hasN && rInfo.hasC));
      rInfo.isNucleic =
        !rInfo.isSolvent &&
        !rInfo.isProtein &&
        (NUCLEIC_RESN.has(rInfo.resn) || (!rInfo.hetflag && (rInfo.hasP || rInfo.hasC4Prime)));
      rInfo.isPolymer = rInfo.isProtein || rInfo.isNucleic;
    }

    return { allAtoms, atomMeta, residueStats };
  }

  function isAtomHydrogen(atom) {
    const elem = String(atom.elem || "").toUpperCase();
    return elem === "H" || elem === "D";
  }

  function isAtomBackbone(atom, rInfo, meta) {
    if (!rInfo || !rInfo.isPolymer) return false;
    const aname = String(atom.atom || "").toUpperCase();
    if (rInfo.isProtein && PROTEIN_BACKBONE_ATOMS.has(aname)) return true;
    if (rInfo.isNucleic && NUCLEIC_BACKBONE_ATOMS.has(aname)) return true;
    // Hydrogens bonded to backbone atoms are also backbone in PyMOL
    if (isAtomHydrogen(atom) && Array.isArray(atom.bonds) && meta?.modelAtoms) {
      for (const bIdx of atom.bonds) {
        const nbr = meta.modelAtoms[bIdx];
        if (!nbr) continue;
        const nName = String(nbr.atom || "").toUpperCase();
        if (
          (rInfo.isProtein && PROTEIN_BACKBONE_ATOMS.has(nName)) ||
          (rInfo.isNucleic && NUCLEIC_BACKBONE_ATOMS.has(nName))
        ) {
          return true;
        }
      }
    }
    return false;
  }

  function isAtomDonor(atom, rInfo, meta) {
    const elem = String(atom.elem || "").toUpperCase();
    if (elem !== "N" && elem !== "O" && elem !== "S") return false;
    // Direct check via bonded hydrogens if present
    if (Array.isArray(atom.bonds) && meta?.modelAtoms) {
      for (const bIdx of atom.bonds) {
        const nbr = meta.modelAtoms[bIdx];
        if (nbr && isAtomHydrogen(nbr)) return true;
      }
    }
    const resn = rInfo?.resn || String(atom.resn || "").toUpperCase();
    const aname = String(atom.atom || "").toUpperCase();
    if (rInfo?.isSolvent && elem === "O") return true;
    if (rInfo?.isProtein) {
      if (aname === "N" && resn !== "PRO") return true;
      return Boolean(SIDECHAIN_DONORS[resn]?.has(aname));
    }
    if (rInfo?.isNucleic) {
      return Boolean(SIDECHAIN_DONORS[resn]?.has(aname));
    }
    return false;
  }

  function isAtomAcceptor(atom, rInfo) {
    const elem = String(atom.elem || "").toUpperCase();
    if (elem !== "N" && elem !== "O" && elem !== "S" && elem !== "F") return false;
    const resn = rInfo?.resn || String(atom.resn || "").toUpperCase();
    const aname = String(atom.atom || "").toUpperCase();
    if (rInfo?.isSolvent && elem === "O") return true;
    if (rInfo?.isProtein) {
      if (aname === "O" || aname === "OXT") return true;
      return Boolean(SIDECHAIN_ACCEPTORS[resn]?.has(aname));
    }
    if (rInfo?.isNucleic) {
      return elem === "O" || elem === "N";
    }
    return elem === "O" || elem === "N" || elem === "F";
  }

  function evalPepseq(queryItems, ctx) {
    const matched = new Set();
    // Group protein residues in order per (modelId, chain)
    const chains = new Map(); // `${modelId}:${chain}` -> residueInfo[]
    for (const rInfo of ctx.residueStats.values()) {
      if (!rInfo.isProtein) continue;
      const ck = `${rInfo.modelId}:${rInfo.chain}`;
      let list = chains.get(ck);
      if (!list) {
        list = [];
        chains.set(ck, list);
      }
      list.push(rInfo);
    }

    for (const residues of chains.values()) {
      const seq = residues.map((r) => AA_3TO1[r.resn] || "X").join("");
      for (const item of queryItems) {
        const pattern = String(item.value || "").toUpperCase();
        if (!pattern) continue;
        const escaped = pattern
          .replace(/[.+?^${}()|[\]\\]/g, "\\$&")
          .replace(/\*/g, ".*")
          .replace(/X/g, ".");
        const re = new RegExp(escaped, "g");
        let m;
        while ((m = re.exec(seq)) !== null) {
          const start = m.index;
          const end = start + m[0].length;
          for (let idx = start; idx < end; idx++) {
            for (const a of residues[idx].atoms) matched.add(a);
          }
          // Advance by 1 to find overlapping occurrences too
          if (m[0].length === 0) re.lastIndex++;
          else re.lastIndex = start + 1;
        }
      }
    }
    return matched;
  }

  function hasAtomSurface(atom) {
    for (const s of surfaceAtoms.values()) {
      if (s.has(atom)) return true;
    }
    return false;
  }

  function evaluatePymolAst(ast, ctx) {
    if (!ast || typeof ast !== "object") return new Set(ctx.allAtoms);
    const op = ast.op;

    if (op === "all" || op === "enabled") {
      return new Set(ctx.allAtoms);
    }
    if (op === "none") {
      return new Set();
    }
    if (op === "not") {
      const inner = evaluatePymolAst(ast.expr, ctx);
      const out = new Set();
      for (const a of ctx.allAtoms) {
        if (!inner.has(a)) out.add(a);
      }
      return out;
    }
    if (op === "and") {
      const args = ast.args || [];
      if (args.length === 0) return new Set(ctx.allAtoms);
      let acc = evaluatePymolAst(args[0], ctx);
      for (let i = 1; i < args.length; i++) {
        if (acc.size === 0) return acc;
        const next = evaluatePymolAst(args[i], ctx);
        const inter = new Set();
        for (const a of acc) {
          if (next.has(a)) inter.add(a);
        }
        acc = inter;
      }
      return acc;
    }
    if (op === "or") {
      const out = new Set();
      for (const arg of ast.args || []) {
        const sub = evaluatePymolAst(arg, ctx);
        for (const a of sub) out.add(a);
      }
      return out;
    }
    if (op === "first") {
      const inner = evaluatePymolAst(ast.expr, ctx);
      for (const a of ctx.allAtoms) {
        if (inner.has(a)) return new Set([a]);
      }
      return new Set();
    }
    if (op === "last") {
      const inner = evaluatePymolAst(ast.expr, ctx);
      for (let i = ctx.allAtoms.length - 1; i >= 0; i--) {
        if (inner.has(ctx.allAtoms[i])) return new Set([ctx.allAtoms[i]]);
      }
      return new Set();
    }
    if (op === "sele") {
      // Live `sele`: residues selected at evaluation time (while applying queued
      // selection requests, the in-progress selection is passed via ctx.seleResidues).
      const residues = ctx.seleResidues || model.get("selected_residues") || [];
      const strictKeys = new Set();
      const looseKeys = new Set();
      for (const r of residues) {
        const tail = `${r.chain ?? ""}:${r.resi}${r.icode ?? ""}`;
        if (r.model_id == null || r.model_id === "") looseKeys.add(tail);
        else strictKeys.add(`${r.model_id}:${tail}`);
      }
      const out = new Set();
      for (const atom of ctx.allAtoms) {
        const meta = ctx.atomMeta.get(atom);
        const tail = `${atom.chain ?? ""}:${atom.resi ?? 0}${atom.icode ?? ""}`;
        if (looseKeys.has(tail) || strictKeys.has(`${meta.modelId}:${tail}`)) out.add(atom);
      }
      return out;
    }
    if (op === "raw_3dmol") {
      const resolved = resolveSelection(ast.spec, ctx);
      const out = new Set();
      for (const entry of loadedModels.values()) {
        for (const a of entry.glModel.selectedAtoms(resolved)) {
          out.add(a);
        }
      }
      return out;
    }

    if (op === "id") {
      const field = ast.field;
      const items = ast.items || [];
      if (field === "pepseq") {
        return evalPepseq(items, ctx);
      }
      if (field === "label") {
        const out = new Set();
        for (const entry of loadedLabels.values()) {
          if (items.some((it) => wildcardMatch(entry.text, it.value, true))) {
            for (const a of entry.atoms || []) out.add(a);
          }
        }
        return out;
      }

      const out = new Set();
      for (const atom of ctx.allAtoms) {
        const meta = ctx.atomMeta.get(atom);
        let matched = false;
        switch (field) {
          case "model":
            matched = items.some(
              (it) =>
                wildcardMatch(meta.modelId, it.value, true) ||
                wildcardMatch(meta.modelName, it.value, true)
            );
            break;
          case "chain":
            matched = items.some((it) => wildcardMatch(atom.chain ?? "", it.value, false));
            break;
          case "segi": {
            const seg = atom.segid ?? atom.properties?.segid ?? "";
            matched = items.some((it) => wildcardMatch(seg, it.value, true));
            break;
          }
          case "resn":
            matched = items.some((it) => wildcardMatch(atom.resn ?? "", it.value, true));
            break;
          case "resi":
            matched = items.some((it) => matchNumericItem(atom.resi, atom.icode, it));
            break;
          case "name":
            matched = items.some((it) => wildcardMatch(atom.atom ?? "", it.value, true));
            break;
          case "alt": {
            const altVal = atom.altLoc ?? atom.alt ?? "";
            matched = items.some((it) => wildcardMatch(altVal, it.value, false));
            break;
          }
          case "index":
            // PyMOL `index` is 1-based per-object atom index
            matched = items.some((it) => matchNumericItem((atom.index ?? 0) + 1, "", it));
            break;
          case "id":
            matched = items.some((it) => matchNumericItem(atom.serial, "", it));
            break;
          case "rank":
            // PyMOL `rank` is 0-based per-object load-order atom index
            matched = items.some((it) => matchNumericItem(atom.index, "", it));
            break;
          default:
            matched = false;
        }
        if (matched) out.add(atom);
      }
      return out;
    }

    if (op === "chem") {
      const cls = ast.class;
      const out = new Set();
      for (const atom of ctx.allAtoms) {
        const meta = ctx.atomMeta.get(atom);
        const rInfo = ctx.residueStats.get(meta.resKey);
        const elem = String(atom.elem || "").toUpperCase();
        const aname = String(atom.atom || "").toUpperCase();
        let matched = false;

        switch (cls) {
          case "solvent":
            matched = Boolean(rInfo?.isSolvent);
            break;
          case "polymer":
            matched = Boolean(rInfo?.isPolymer);
            break;
          case "polymer.protein":
            matched = Boolean(rInfo?.isProtein);
            break;
          case "polymer.nucleic":
            matched = Boolean(rInfo?.isNucleic);
            break;
          case "organic":
            matched = Boolean(rInfo && !rInfo.isPolymer && !rInfo.isSolvent && rInfo.hasCarbon);
            break;
          case "inorganic":
            matched = Boolean(rInfo && !rInfo.isPolymer && !rInfo.isSolvent && !rInfo.hasCarbon);
            break;
          case "guide":
            matched =
              (Boolean(rInfo?.isProtein) && aname === "CA") ||
              (Boolean(rInfo?.isNucleic) && (aname === "C4'" || aname === "C4*" || aname === "P"));
            break;
          case "hetatm":
            matched = Boolean(atom.hetflag);
            break;
          case "hydrogens":
            matched = isAtomHydrogen(atom);
            break;
          case "backbone":
            matched = isAtomBackbone(atom, rInfo, meta);
            break;
          case "sidechain":
            matched = Boolean(rInfo?.isPolymer) && !isAtomBackbone(atom, rInfo, meta);
            break;
          case "metals":
            matched = METAL_ELEMENTS.has(elem);
            break;
          case "donors":
            matched = isAtomDonor(atom, rInfo, meta);
            break;
          case "acceptors":
            matched = isAtomAcceptor(atom, rInfo);
            break;
          default:
            matched = false;
        }
        if (matched) out.add(atom);
      }
      return out;
    }

    if (op === "style") {
      const attr = ast.attr;
      const vals = (ast.values || []).map((v) => String(v).toLowerCase());
      const out = new Set();

      for (const atom of ctx.allAtoms) {
        const st = atomStyleState.get(atom);
        const hasSurf = hasAtomSurface(atom);
        let matched = false;

        if (attr === "visible") {
          matched = Boolean((st && st.reps.size > 0) || hasSurf);
        } else if (attr === "rep") {
          for (const v of vals) {
            const mapped = PYMOL_REP_ALIASES[v] || v;
            if (mapped === "surface") {
              if (hasSurf) {
                matched = true;
                break;
              }
            } else if (st) {
              for (const r of st.reps) {
                if (wildcardMatch(r, mapped, true)) {
                  matched = true;
                  break;
                }
              }
              if (matched) break;
            }
          }
        } else if (attr === "color") {
          if (st) {
            for (const c of st.colors) {
              if (vals.some((v) => wildcardMatch(c, v, true))) {
                matched = true;
                break;
              }
            }
          }
        } else if (attr === "cartoon_color") {
          if (st) {
            for (const c of st.cartoonColors) {
              if (vals.some((v) => wildcardMatch(c, v, true))) {
                matched = true;
                break;
              }
            }
          }
        } else if (attr === "ribbon_color") {
          if (st) {
            for (const c of st.ribbonColors) {
              if (vals.some((v) => wildcardMatch(c, v, true))) {
                matched = true;
                break;
              }
            }
          }
        }
        if (matched) out.add(atom);
      }
      return out;
    }

    return new Set();
  }

  function resolveSelection(sel, sharedCtx = null) {
    if (!sel || typeof sel !== "object") return {};
    const out = {};
    for (const [k, v] of Object.entries(sel)) {
      if (k === "__pymol__") {
        const ctx = sharedCtx || getAllLoadedAtomsInfo();
        const matchedSet = evaluatePymolAst(v, ctx);
        out.predicate = (atom) => matchedSet.has(atom);
      } else if (k === "model") {
        if (typeof v === "string") {
          const entry = loadedModels.get(v);
          if (entry) {
            out.model = entry.numericId;
          } else {
            // Unloaded model reference: match nothing safely
            return { serial: -999999 };
          }
        } else {
          out.model = v;
        }
      } else if ((k === "or" || k === "and") && Array.isArray(v)) {
        out[k] = v.map((sub) => resolveSelection(sub, sharedCtx));
      } else if (k === "not" && v && typeof v === "object") {
        out[k] = resolveSelection(v, sharedCtx);
      } else if (k === "within" && v && typeof v === "object") {
        out[k] = {
          ...v,
          sel: v.sel ? resolveSelection(v.sel, sharedCtx) : {},
        };
      } else {
        out[k] = v;
      }
    }
    return out;
  }

  function recordStyleApplication(resolvedSel, styleObj, mode) {
    const styleEntries = Object.entries(styleObj || {});
    for (const entry of loadedModels.values()) {
      const matched = entry.glModel.selectedAtoms(resolvedSel);
      for (const atom of matched) {
        let st = atomStyleState.get(atom);
        if (!st || mode === "set") {
          st = {
            reps: new Set(),
            colors: new Set(),
            cartoonColors: new Set(),
            ribbonColors: new Set(),
          };
          atomStyleState.set(atom, st);
        }
        for (const [repName, cfg] of styleEntries) {
          if (cfg && typeof cfg === "object" && cfg.hidden) continue;
          const normRep = PYMOL_REP_ALIASES[repName.toLowerCase()] || repName.toLowerCase();
          st.reps.add(normRep);
          if (cfg && typeof cfg === "object") {
            const colorVal = normalizeColorName(cfg.color);
            const schemeVal = normalizeColorName(cfg.colorscheme);
            if (colorVal) {
              st.colors.add(colorVal);
              if (normRep === "cartoon") {
                st.cartoonColors.add(colorVal);
                st.ribbonColors.add(colorVal);
              }
            }
            if (schemeVal) {
              st.colors.add(schemeVal);
              if (normRep === "cartoon") {
                st.cartoonColors.add(schemeVal);
                st.ribbonColors.add(schemeVal);
              }
            }
          }
        }
      }
    }
  }

  function buildStyleObject(rep) {
    const rawStyle = rep.style || {};
    if (rep.rep_type === "custom") {
      return rawStyle;
    }
    if (rep.rep_type === "ball_and_stick") {
      const stickCfg = { radius: 0.15, ...rawStyle };
      const sphereCfg = { scale: 0.28, ...rawStyle };
      return { stick: stickCfg, sphere: sphereCfg };
    }
    return { [rep.rep_type]: rawStyle };
  }

  function syncCameraToPython() {
    if (!viewer || disposed) return;
    try {
      const current = viewer.getView();
      if (!Array.isArray(current) || current.length !== 8) return;
      const rounded = current.map((n) => Number(n));
      if (viewsNearlyEqual(rounded, lastSyncedView)) return;
      lastSyncedView = rounded;
      model.set("camera_view", rounded);
      model.save_changes();
    } catch (_err) {
      // Ignore if viewer has no canvas ready yet
    }
  }

  function applyCameraFromPython() {
    if (!viewer || disposed) return;
    const view = model.get("camera_view");
    if (!Array.isArray(view) || view.length !== 8) return;
    try {
      const current = viewer.getView();
      if (viewsNearlyEqual(view, current)) return;
      lastSyncedView = [...view];
      viewer.setView(view);
      viewer.render();
    } catch (_err) {
      // Ignore invalid view array
    }
  }

  function clearSelectionLabels() {
    if (!viewer || selectionLabelObjs.length === 0) return;
    for (const lbl of selectionLabelObjs) {
      try {
        viewer.removeLabel(lbl);
      } catch (_err) {
        // Ignore if already removed
      }
    }
    selectionLabelObjs = [];
  }

  function applyStylesAndSelection(force = false) {
    if (!viewer || disposed) return;

    const reps = model.get("_representations") || [];
    const styleReps = reps.filter((r) => r.kind === "style" && r.visible !== false);
    const highlightSelected = Boolean(model.get("highlight_selected"));
    const selectionStyle = model.get("selection_style") || {};
    const selectionLabels = Boolean(model.get("selection_labels"));
    const granularity = model.get("selection_granularity") || "residue";
    const selectedResidues = model.get("selected_residues") || [];
    const selectedAtoms = model.get("selected_atoms") || [];

    const signature = JSON.stringify({
      styleReps: styleReps.map((r) => ({
        id: r.id,
        rep_type: r.rep_type,
        mode: r.mode || "add",
        selection: r.selection,
        style: r.style,
      })),
      highlightSelected,
      selectionStyle,
      selectionLabels,
      granularity,
      selectedResidues,
      selectedAtoms,
      modelIds: Array.from(loadedModels.keys()),
      surfaceIds: Array.from(surfaceAtoms.keys()),
    });

    if (!force && signature === lastStyleSignature) {
      return false;
    }
    lastStyleSignature = signature;

    // Reset atom styles cleanly without touching models, surfaces, labels, shapes, or camera
    viewer.setStyle({}, {});
    atomStyleState = new Map();
    const evalCtx = getAllLoadedAtomsInfo();

    for (const rep of styleReps) {
      const sel = resolveSelection(rep.selection, evalCtx);
      const styleObj = buildStyleObject(rep);
      const mode = rep.mode === "set" ? "set" : "add";
      if (mode === "set") {
        viewer.setStyle(sel, styleObj);
      } else {
        viewer.addStyle(sel, styleObj);
      }
      recordStyleApplication(sel, styleObj, mode);
    }

    clearSelectionLabels();

    if (highlightSelected && selectionStyle && Object.keys(selectionStyle).length > 0) {
      if (granularity === "atom" && selectedAtoms.length > 0) {
        for (const atom of selectedAtoms) {
          const sel = {};
          if (atom.model_id && loadedModels.has(atom.model_id)) {
            sel.model = loadedModels.get(atom.model_id).numericId;
          } else if (atom.model != null) {
            sel.model = atom.model;
          }
          if (atom.serial != null) {
            sel.serial = atom.serial;
          } else {
            sel.chain = atom.chain;
            sel.resi = atom.resi;
            sel.atom = atom.atom;
          }
          viewer.addStyle(sel, selectionStyle);
        }
      } else if (selectedResidues.length > 0) {
        for (const res of selectedResidues) {
          const sel = { chain: res.chain, resi: res.resi };
          if (res.model_id && loadedModels.has(res.model_id)) {
            sel.model = loadedModels.get(res.model_id).numericId;
          } else if (res.model != null) {
            sel.model = res.model;
          }
          viewer.addStyle(sel, selectionStyle);

          if (selectionLabels) {
            try {
              const lbl = viewer.addLabel(
                formatResidueShort(res),
                {
                  fontSize: 11,
                  fontColor: "#111827",
                  backgroundColor: "#fef3c7",
                  backgroundOpacity: 0.9,
                  borderThickness: 1,
                  borderColor: "#f59e0b",
                  inFront: true,
                },
                sel
              );
              if (lbl) selectionLabelObjs.push(lbl);
            } catch (_err) {
              // Ignore label errors for selections without matching atoms
            }
          }
        }
      }
    }

    return true;
  }

  function resolveSurfaceType(surfaceTypeName) {
    const st = $3Dmol?.SurfaceType || {};
    const key = String(surfaceTypeName || "VDW").toUpperCase();
    if (st[key] != null) return st[key];
    const fallback = { VDW: 1, MS: 2, SAS: 3, SES: 4 };
    return fallback[key] ?? 1;
  }

  function syncSurfaces() {
    if (!viewer || disposed) return false;
    let changed = false;

    const reps = model.get("_representations") || [];
    const activeSurfaces = reps.filter((r) => r.kind === "surface" && r.visible !== false);
    const activeIds = new Set(activeSurfaces.map((r) => r.id));

    // 1. Remove surfaces that were removed or hidden
    for (const [repId, entry] of loadedSurfaces.entries()) {
      if (!activeIds.has(repId)) {
        entry.removed = true;
        if (entry.surfId != null) {
          try {
            viewer.removeSurface(entry.surfId);
          } catch (_err) {
            // Ignore already removed
          }
        }
        loadedSurfaces.delete(repId);
        surfaceAtoms.delete(repId);
        changed = true;
      }
    }

    // 2. Add or update changed surfaces (skip untouched surfaces!)
    const evalCtx = activeSurfaces.length > 0 ? getAllLoadedAtomsInfo() : null;
    for (const rep of activeSurfaces) {
      const surfaceTypeVal = resolveSurfaceType(rep.surface_type);
      const styleObj = rep.style || {};
      const key = JSON.stringify({
        surfaceTypeVal,
        styleObj,
        selection: rep.selection,
        allSelection: rep.all_selection,
        modelIds: Array.from(loadedModels.keys()),
      });

      const existing = loadedSurfaces.get(rep.id);
      if (existing && existing.key === key) {
        continue;
      }

      const sel = resolveSelection(rep.selection, evalCtx);
      const allSel = rep.all_selection ? resolveSelection(rep.all_selection, evalCtx) : sel;

      // Record atoms covered by this surface for `visible` and `rep surface`
      const covered = new Set();
      for (const mEntry of loadedModels.values()) {
        for (const a of mEntry.glModel.selectedAtoms(sel)) covered.add(a);
      }
      surfaceAtoms.set(rep.id, covered);

      if (existing) {
        existing.removed = true;
        if (existing.surfId != null) {
          try {
            viewer.removeSurface(existing.surfId);
          } catch (_err) {
            // Ignore
          }
        }
      }

      const token = Symbol("surface");
      const entry = { key, surfId: null, removed: false, token };
      loadedSurfaces.set(rep.id, entry);
      changed = true;

      try {
        const result = viewer.addSurface(surfaceTypeVal, styleObj, sel, allSel);
        Promise.resolve(result).then((surfId) => {
          if (disposed || entry.removed || loadedSurfaces.get(rep.id)?.token !== token) {
            if (surfId != null && viewer) {
              try {
                viewer.removeSurface(surfId);
                viewer.render();
              } catch (_err) {
                // Ignore
              }
            }
            return;
          }
          entry.surfId = surfId;
          viewer.render();
        });
      } catch (_err) {
        // Ignore surface failure if no atoms match
      }
    }

    return changed;
  }

  function syncLabels() {
    if (!viewer || disposed) return false;
    let changed = false;

    const labels = model.get("_labels") || [];
    const activeIds = new Set(labels.map((l) => l.id));

    for (const [id, entry] of loadedLabels.entries()) {
      if (!activeIds.has(id)) {
        try {
          viewer.removeLabel(entry.labelObj);
        } catch (_err) {
          // Ignore
        }
        loadedLabels.delete(id);
        changed = true;
      }
    }

    const evalCtx = labels.length > 0 ? getAllLoadedAtomsInfo() : null;
    for (const spec of labels) {
      const key = JSON.stringify({
        text: spec.text,
        options: spec.options,
        selection: spec.selection,
        modelIds: Array.from(loadedModels.keys()),
      });
      const existing = loadedLabels.get(spec.id);
      if (existing && existing.key === key) continue;

      if (existing) {
        try {
          viewer.removeLabel(existing.labelObj);
        } catch (_err) {
          // Ignore
        }
      }
      const resolvedSel = spec.selection ? resolveSelection(spec.selection, evalCtx) : undefined;
      const labelObj = viewer.addLabel(spec.text, spec.options || {}, resolvedSel);
      const matchedAtoms = [];
      if (resolvedSel) {
        for (const mEntry of loadedModels.values()) {
          for (const a of mEntry.glModel.selectedAtoms(resolvedSel)) matchedAtoms.push(a);
        }
      }
      loadedLabels.set(spec.id, { key, labelObj, text: spec.text, atoms: matchedAtoms });
      changed = true;
    }

    return changed;
  }

  function syncShapes() {
    if (!viewer || disposed) return false;
    let changed = false;

    const shapes = model.get("_shapes") || [];
    const activeIds = new Set(shapes.map((s) => s.id));

    for (const [id, entry] of loadedShapes.entries()) {
      if (!activeIds.has(id)) {
        try {
          viewer.removeShape(entry.shapeObj);
        } catch (_err) {
          // Ignore
        }
        loadedShapes.delete(id);
        changed = true;
      }
    }

    for (const item of shapes) {
      const key = JSON.stringify({ shape_type: item.shape_type, spec: item.spec });
      const existing = loadedShapes.get(item.id);
      if (existing && existing.key === key) continue;

      if (existing) {
        try {
          viewer.removeShape(existing.shapeObj);
        } catch (_err) {
          // Ignore
        }
      }

      let shapeObj = null;
      const spec = item.spec || {};
      switch (item.shape_type) {
        case "sphere":
          shapeObj = viewer.addSphere(spec);
          break;
        case "cylinder":
          shapeObj = viewer.addCylinder(spec);
          break;
        case "arrow":
          shapeObj = viewer.addArrow(spec);
          break;
        case "line":
          shapeObj = viewer.addLine(spec);
          break;
        case "box":
          shapeObj = viewer.addBox(spec);
          break;
        default:
          shapeObj = viewer.addShape(spec);
          break;
      }
      loadedShapes.set(item.id, { key, shapeObj });
      changed = true;
    }

    return changed;
  }

  // Apply queued PyMOL-selection (de)select requests from Python
  // (`select_residues`, `deselect_residues`, `set_selected_residues`).
  function processSelectionRequests() {
    if (!viewer || disposed) return false;
    const applied = Number(model.get("_selection_requests_applied") || 0);
    const pending = (model.get("_selection_requests") || [])
      .filter((r) => Number(r.id) > applied)
      .sort((a, b) => Number(a.id) - Number(b.id));
    if (pending.length === 0) return false;

    let current = [...(model.get("selected_residues") || [])];
    for (const req of pending) {
      const ctx = getAllLoadedAtomsInfo();
      ctx.seleResidues = current;
      const resolved = resolveSelection(req.selection || {}, ctx);
      const matched = new Map(); // residue key -> payload
      for (const [modelId, entry] of loadedModels.entries()) {
        for (const atom of entry.glModel.selectedAtoms(resolved)) {
          const chain = atom.chain != null ? String(atom.chain) : "";
          const resi = atom.resi != null ? atom.resi : 0;
          const icode = atom.icode != null ? String(atom.icode) : "";
          const key = makeResidueKey(modelId, chain, resi, icode);
          if (matched.has(key)) continue;
          matched.set(key, {
            model_id: modelId,
            model: entry.numericId,
            chain,
            resi,
            resn: atom.resn != null ? String(atom.resn) : "",
            icode,
            key,
          });
        }
      }

      if (req.action === "set") {
        current = [...matched.values()];
      } else if (req.action === "add") {
        const existing = new Set(current.map((r) => r.key));
        for (const [key, res] of matched) {
          if (!existing.has(key)) current.push(res);
        }
      } else if (req.action === "remove") {
        // Entries selected from Python without a model id match on chain/resi/icode
        const loose = new Set(
          [...matched.values()].map((r) => `${r.chain}:${r.resi}${r.icode}`)
        );
        current = current.filter((r) => {
          if (matched.has(r.key)) return false;
          if (r.model_id == null || r.model_id === "") {
            return !loose.has(`${r.chain ?? ""}:${r.resi}${r.icode ?? ""}`);
          }
          return true;
        });
      }
    }

    model.set("selected_residues", current);
    model.set("_selection_requests_applied", Number(pending[pending.length - 1].id));
    model.save_changes();
    return true;
  }

  function handleAtomClick(atom, _viewer, event, _container) {
    if (!atom || disposed) return;

    const numericModel = atom.model != null ? atom.model : null;
    const modelId =
      numericModel != null && numericToModelId.has(numericModel)
        ? numericToModelId.get(numericModel)
        : null;
    const chain = atom.chain != null ? String(atom.chain) : "";
    const resi = atom.resi != null ? atom.resi : 0;
    const resn = atom.resn != null ? String(atom.resn) : "";
    const icode = atom.icode != null ? String(atom.icode) : "";
    const resKey = makeResidueKey(modelId, chain, resi, icode);

    const atomPayload = {
      model_id: modelId,
      model: numericModel,
      chain,
      resi,
      resn,
      icode,
      atom: atom.atom != null ? String(atom.atom) : "",
      elem: atom.elem != null ? String(atom.elem) : "",
      serial: atom.serial != null ? Number(atom.serial) : null,
      index: atom.index != null ? Number(atom.index) : null,
      x: atom.x != null ? Number(atom.x) : null,
      y: atom.y != null ? Number(atom.y) : null,
      z: atom.z != null ? Number(atom.z) : null,
      b: atom.b != null ? Number(atom.b) : null,
      ss: atom.ss != null ? String(atom.ss) : "",
      hetflag: Boolean(atom.hetflag),
      shift_key: Boolean(event?.shiftKey),
      ctrl_key: Boolean(event?.ctrlKey),
      alt_key: Boolean(event?.altKey),
      meta_key: Boolean(event?.metaKey),
    };

    const residuePayload = {
      model_id: modelId,
      model: numericModel,
      chain,
      resi,
      resn,
      icode,
      key: resKey,
    };

    const selectionMode = (model.get("selection_mode") || "toggle").toLowerCase();
    const granularity = (model.get("selection_granularity") || "residue").toLowerCase();
    const multiMod = Boolean(event?.shiftKey || event?.ctrlKey || event?.metaKey);

    model.set("last_clicked_atom", atomPayload);
    model.set("last_clicked_residue", residuePayload);

    if (selectionMode !== "none") {
      const currentRes = [...(model.get("selected_residues") || [])];
      const existingIdx = currentRes.findIndex((r) => r.key === resKey);

      if (selectionMode === "toggle" || multiMod) {
        if (existingIdx >= 0) {
          currentRes.splice(existingIdx, 1);
        } else {
          currentRes.push(residuePayload);
        }
      } else if (selectionMode === "replace") {
        currentRes.length = 0;
        currentRes.push(residuePayload);
      }
      model.set("selected_residues", currentRes);

      if (granularity === "atom") {
        const atomKey = `${resKey}:${atomPayload.atom}:${atomPayload.serial ?? atomPayload.index}`;
        const atomEntry = { ...atomPayload, key: atomKey };
        const currentAtoms = [...(model.get("selected_atoms") || [])];
        const aIdx = currentAtoms.findIndex((a) => a.key === atomKey);
        if (selectionMode === "toggle" || multiMod) {
          if (aIdx >= 0) currentAtoms.splice(aIdx, 1);
          else currentAtoms.push(atomEntry);
        } else if (selectionMode === "replace") {
          currentAtoms.length = 0;
          currentAtoms.push(atomEntry);
        }
        model.set("selected_atoms", currentAtoms);
      }
    }

    model.save_changes();
    model.send({
      type: "atom_click",
      atom: atomPayload,
      residue: residuePayload,
    });

    // Update highlight in-place immediately without moving camera
    applyStylesAndSelection(true);
    updateStatusContent();
    viewer.render();
  }

  function applyClickable() {
    if (!viewer || disposed) return;
    const isClickable = Boolean(model.get("clickable"));
    viewer.setClickable({}, isClickable, isClickable ? handleAtomClick : null);
  }

  function syncModels() {
    if (!viewer || disposed) return false;
    const specs = model.get("_models") || [];
    const incomingIds = new Set(specs.map((s) => s.id));
    let modelsChanged = false;

    // 1. Remove deleted models
    for (const [modelId, entry] of loadedModels.entries()) {
      if (!incomingIds.has(modelId)) {
        try {
          viewer.removeModel(entry.glModel);
        } catch (_err) {
          // Ignore
        }
        numericToModelId.delete(entry.numericId);
        loadedModels.delete(modelId);
        modelsChanged = true;
      }
    }

    // 2. Add newly arrived models (never rebuild existing ones!)
    for (const spec of specs) {
      if (loadedModels.has(spec.id)) continue;
      const glModel = viewer.addModel(spec.data, spec.format || "pdb", spec.options || {});
      const numericId =
        glModel && typeof glModel.getID === "function"
          ? glModel.getID()
          : glModel?.id ?? loadedModels.size;
      loadedModels.set(spec.id, { spec, glModel, numericId });
      numericToModelId.set(numericId, spec.id);
      modelsChanged = true;
    }

    if (modelsChanged) {
      applyClickable();
    }

    // Only set initial camera once when the very first model appears
    if (!hasInitializedCamera && loadedModels.size > 0) {
      hasInitializedCamera = true;
      const savedView = model.get("camera_view");
      if (Array.isArray(savedView) && savedView.length === 8) {
        lastSyncedView = [...savedView];
        viewer.setView(savedView);
      } else if (model.get("auto_zoom")) {
        viewer.zoomTo();
        syncCameraToPython();
      }
    }

    return modelsChanged;
  }

  function applyAppearance() {
    if (!viewer || disposed) return;
    const bg = model.get("background_color") || "white";
    const alpha = model.get("background_alpha");
    viewer.setBackgroundColor(bg, alpha != null ? Number(alpha) : 1.0);
    if (typeof viewer.setProjection === "function") {
      viewer.setProjection(model.get("orthographic") ? "orthographic" : "perspective");
    }
    viewer.render();
  }

  function applyDimensions() {
    root.style.width = model.get("width") || "100%";
    root.style.height = model.get("height") || "500px";
    if (viewer && !disposed) {
      viewer.resize();
      viewer.render();
    }
  }

  function fullSync({ forceStyles = false } = {}) {
    if (!viewer || disposed) return;
    const mChanged = syncModels();
    const selReqChanged = processSelectionRequests();
    const lblChanged = syncLabels();
    let sChanged = applyStylesAndSelection(forceStyles || mChanged || lblChanged || selReqChanged);
    const surfChanged = syncSurfaces();
    if (surfChanged) {
      sChanged = applyStylesAndSelection(false) || sChanged;
    }
    const shpChanged = syncShapes();
    updateStatusContent();
    if (mChanged || sChanged || surfChanged || lblChanged || shpChanged) {
      viewer.render();
    }
  }

  function handleCustomMessage(msg) {
    if (!viewer || disposed || !msg || typeof msg !== "object") return;
    if (msg.type === "render") {
      viewer.render();
      return;
    }
    if (msg.type === "camera") {
      const duration = Number(msg.duration || 0);
      switch (msg.action) {
        case "zoomTo":
          viewer.zoomTo(resolveSelection(msg.selection), duration);
          break;
        case "center":
          viewer.center(resolveSelection(msg.selection), duration);
          break;
        case "zoom":
          viewer.zoom(Number(msg.factor ?? 1.2), duration);
          break;
        case "rotate":
          viewer.rotate(Number(msg.angle ?? 90), msg.axis || "y", duration);
          break;
        case "translate":
          viewer.translate(Number(msg.x ?? 0), Number(msg.y ?? 0), duration);
          break;
        case "spin":
          viewer.spin(msg.axis ?? "y", Number(msg.speed ?? 1.0));
          break;
        default:
          return;
      }
      viewer.render();
      setTimeout(syncCameraToPython, Math.max(duration + 50, 80));
    }
  }

  // UI button listeners
  function onClearClick(ev) {
    ev.stopPropagation();
    model.set("selected_residues", []);
    model.set("selected_atoms", []);
    model.save_changes();
    applyStylesAndSelection(true);
    updateStatusContent();
    if (viewer) viewer.render();
  }

  function onResetClick(ev) {
    ev.stopPropagation();
    if (!viewer) return;
    viewer.zoomTo({}, 250);
    viewer.render();
    setTimeout(syncCameraToPython, 300);
  }

  clearBtn.addEventListener("click", onClearClick);
  resetBtn.addEventListener("click", onResetClick);

  // Sync camera after user pointer / wheel interaction (without interrupting drag)
  function onPointerUp() {
    setTimeout(syncCameraToPython, 30);
  }
  function onWheel() {
    if (wheelSyncTimer) clearTimeout(wheelSyncTimer);
    wheelSyncTimer = setTimeout(syncCameraToPython, 180);
  }
  canvasHost.addEventListener("pointerup", onPointerUp);
  canvasHost.addEventListener("touchend", onPointerUp);
  canvasHost.addEventListener("wheel", onWheel, { passive: true });

  // Traitlet listeners
  const listeners = [
    ["change:width", applyDimensions],
    ["change:height", applyDimensions],
    ["change:background_color", applyAppearance],
    ["change:background_alpha", applyAppearance],
    ["change:orthographic", applyAppearance],
    ["change:show_status", updateStatusContent],
    ["change:clickable", () => { applyClickable(); if (viewer) viewer.render(); }],
    ["change:camera_view", applyCameraFromPython],
    ["change:_models", () => fullSync({ forceStyles: true })],
    ["change:_representations", () => fullSync()],
    ["change:_labels", () => { if (syncLabels() && viewer) viewer.render(); }],
    ["change:_shapes", () => { if (syncShapes() && viewer) viewer.render(); }],
    ["change:selected_residues", () => {
      if (applyStylesAndSelection() && viewer) viewer.render();
      updateStatusContent();
    }],
    ["change:_selection_requests", () => {
      if (processSelectionRequests()) {
        if (applyStylesAndSelection(true) && viewer) viewer.render();
        updateStatusContent();
      }
    }],
    ["change:selected_atoms", () => {
      if (applyStylesAndSelection() && viewer) viewer.render();
      updateStatusContent();
    }],
    ["change:highlight_selected", () => {
      if (applyStylesAndSelection(true) && viewer) viewer.render();
    }],
    ["change:selection_style", () => {
      if (applyStylesAndSelection(true) && viewer) viewer.render();
    }],
    ["change:selection_labels", () => {
      if (applyStylesAndSelection(true) && viewer) viewer.render();
    }],
    ["change:selection_granularity", () => {
      if (applyStylesAndSelection(true) && viewer) viewer.render();
    }],
    ["msg:custom", handleCustomMessage],
  ];

  for (const [eventName, fn] of listeners) {
    model.on(eventName, fn);
  }

  // ResizeObserver keeps WebGL canvas crisp when panels/cells resize
  const resizeObserver = new ResizeObserver(() => {
    if (!viewer || disposed) return;
    if (resizeRaf) cancelAnimationFrame(resizeRaf);
    resizeRaf = requestAnimationFrame(() => {
      if (!viewer || disposed) return;
      viewer.resize();
      viewer.render();
    });
  });
  resizeObserver.observe(root);

  // Initialize 3Dmol.js asynchronously
  load3Dmol(model)
    .then((lib) => {
      if (disposed) return;
      $3Dmol = lib;
      viewer = $3Dmol.createViewer(canvasHost, {
        backgroundColor: model.get("background_color") || "white",
        backgroundAlpha: Number(model.get("background_alpha") ?? 1.0),
        orthographic: Boolean(model.get("orthographic")),
        disableFog: false,
      });

      fullSync({ forceStyles: true });
      applyAppearance();

      // Expose viewer instance on root element for debugging & automated testing
      root.__anypy3dmol_viewer = viewer;
    })
    .catch((err) => {
      if (disposed) return;
      statusText.textContent = "Failed to load 3Dmol.js";
      const errBox = document.createElement("div");
      errBox.className = "anypy3dmol-error";
      errBox.innerHTML = `
        <strong>AnyPy3dmol: Could not load 3Dmol.js</strong>
        <p>${String(err?.message || err)}</p>
        <p>Tip: Pass <code>Viewer(offline=True)</code> to use the bundled offline copy of 3Dmol.js.</p>
      `;
      canvasHost.appendChild(errBox);
    });

  // Clean teardown when widget view unmounts
  return () => {
    disposed = true;
    if (wheelSyncTimer) clearTimeout(wheelSyncTimer);
    if (resizeRaf) cancelAnimationFrame(resizeRaf);
    resizeObserver.disconnect();
    clearBtn.removeEventListener("click", onClearClick);
    resetBtn.removeEventListener("click", onResetClick);
    canvasHost.removeEventListener("pointerup", onPointerUp);
    canvasHost.removeEventListener("touchend", onPointerUp);
    canvasHost.removeEventListener("wheel", onWheel);
    for (const [eventName, fn] of listeners) {
      model.off(eventName, fn);
    }
    if (viewer) {
      try {
        viewer.spin(false);
      } catch (_err) {
        // Ignore
      }
      viewer = null;
    }
    delete root.__anypy3dmol_viewer;
  };
}

export default { render };
