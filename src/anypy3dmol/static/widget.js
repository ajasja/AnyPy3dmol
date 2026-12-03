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
  const loadedLabels = new Map(); // labelId -> { key, labelObj }
  const loadedShapes = new Map(); // shapeId -> { key, shapeObj }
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

  function resolveSelection(sel) {
    if (!sel || typeof sel !== "object") return {};
    const out = {};
    for (const [k, v] of Object.entries(sel)) {
      if (k === "model") {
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
        out[k] = v.map((sub) => resolveSelection(sub));
      } else if (k === "not" && v && typeof v === "object") {
        out[k] = resolveSelection(v);
      } else if (k === "within" && v && typeof v === "object") {
        out[k] = {
          ...v,
          sel: v.sel ? resolveSelection(v.sel) : {},
        };
      } else {
        out[k] = v;
      }
    }
    return out;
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
        selection: resolveSelection(r.selection),
        style: r.style,
      })),
      highlightSelected,
      selectionStyle,
      selectionLabels,
      granularity,
      selectedResidues,
      selectedAtoms,
      modelIds: Array.from(loadedModels.keys()),
    });

    if (!force && signature === lastStyleSignature) {
      return false;
    }
    lastStyleSignature = signature;

    // Reset atom styles cleanly without touching models, surfaces, labels, shapes, or camera
    viewer.setStyle({}, {});

    for (const rep of styleReps) {
      const sel = resolveSelection(rep.selection);
      const styleObj = buildStyleObject(rep);
      if (rep.mode === "set") {
        viewer.setStyle(sel, styleObj);
      } else {
        viewer.addStyle(sel, styleObj);
      }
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
        changed = true;
      }
    }

    // 2. Add or update changed surfaces (skip untouched surfaces!)
    for (const rep of activeSurfaces) {
      const sel = resolveSelection(rep.selection);
      const allSel = rep.all_selection ? resolveSelection(rep.all_selection) : sel;
      const surfaceTypeVal = resolveSurfaceType(rep.surface_type);
      const styleObj = rep.style || {};
      const key = JSON.stringify({
        surfaceTypeVal,
        styleObj,
        sel,
        allSel,
        modelIds: Array.from(loadedModels.keys()),
      });

      const existing = loadedSurfaces.get(rep.id);
      if (existing && existing.key === key) {
        continue;
      }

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

    for (const spec of labels) {
      const resolvedSel = spec.selection ? resolveSelection(spec.selection) : undefined;
      const key = JSON.stringify({ text: spec.text, options: spec.options, resolvedSel });
      const existing = loadedLabels.get(spec.id);
      if (existing && existing.key === key) continue;

      if (existing) {
        try {
          viewer.removeLabel(existing.labelObj);
        } catch (_err) {
          // Ignore
        }
      }
      const labelObj = viewer.addLabel(spec.text, spec.options || {}, resolvedSel);
      loadedLabels.set(spec.id, { key, labelObj });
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
    const sChanged = applyStylesAndSelection(forceStyles || mChanged);
    const surfChanged = syncSurfaces();
    const lblChanged = syncLabels();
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
