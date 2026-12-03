const form = document.querySelector("#buildForm");
const submitButton = document.querySelector("#submitButton");
const submitText = document.querySelector("#submitText");
const resourceRow = document.querySelector("#resourceRow");
const statusEl = document.querySelector("#status");
const emptyState = document.querySelector("#emptyState");
const resultBody = document.querySelector("#resultBody");
const downloadLink = document.querySelector("#downloadLink");
const runCommands = document.querySelector("#runCommands");
const copyCommands = document.querySelector("#copyCommands");
const toast = document.querySelector("#toast");
const linearInput = document.querySelector("#linearPdb");
const cyclicInput = document.querySelector("#cyclicPdb");
const linearMeta = document.querySelector("#linearMeta");
const cyclicMeta = document.querySelector("#cyclicMeta");
const jobName = document.querySelector("#jobName");
const highfoldOptions = document.querySelector("#highfoldOptions");
const runMdAfterBuild = document.querySelector("#runMdAfterBuild");
const mdRunOptions = document.querySelector("#mdRunOptions");
const placementMode = document.querySelector("#placementMode");
const orientationMode = document.querySelector("#orientationMode");
const membraneTemplate = document.querySelector("#membraneTemplate");
const zOffsetField = document.querySelector("#zOffsetField");
const surfaceDistanceField = document.querySelector("#surfaceDistanceField");
const manualOrientationFields = Array.from(document.querySelectorAll(".manual-orientation-field"));
const cyclicSourceInputs = Array.from(document.querySelectorAll("input[name='cyclic_source']"));
const viewerStyleButtons = Array.from(document.querySelectorAll("[data-viewer-style]"));
const resetViewers = document.querySelector("#resetViewers");
const systemStyleButtons = Array.from(document.querySelectorAll("[data-system-style]"));
const resetSystemViewers = document.querySelector("#resetSystemViewers");
const structureViewers = {
  linear: {
    input: linearInput,
    node: document.querySelector("#linearViewer"),
    meta: document.querySelector("#linearViewerMeta"),
    emptyText: "等待线性肽 PDB",
    viewer: null,
    pdbText: "",
    fileName: "",
  },
  cyclic: {
    input: cyclicInput,
    node: document.querySelector("#cyclicViewer"),
    meta: document.querySelector("#cyclicViewerMeta"),
    emptyText: "等待环肽 PDB",
    viewer: null,
    pdbText: "",
    fileName: "",
  },
};
let activeViewerStyle = "hybrid";

const peptideSelection = "protein";
// The NGL preview PDB uses three-character residue names, so POPE/POPG become
// POP and DPPG becomes DPP. Counterions and solvent remain hidden.
const membraneSelection = "POP or DPP";
const systemFocusSelection = peptideSelection;
const systemInitialAzimuthRotationRad = -Math.PI / 2;
const systemInitialYRotationRad = (3 * Math.PI) / 2;
const systemInitialZoomOutFactor = 1.45;
const systemViewers = {
  linear: {
    node: document.querySelector("#linearSystemViewer"),
    meta: document.querySelector("#linearSystemViewerMeta"),
    emptyText: "等待完整线性体系",
    stage: null,
    component: null,
    fileName: "",
    orientationTimer: null,
  },
  cyclic: {
    node: document.querySelector("#cyclicSystemViewer"),
    meta: document.querySelector("#cyclicSystemViewerMeta"),
    emptyText: "等待完整环肽体系",
    stage: null,
    component: null,
    fileName: "",
    orientationTimer: null,
  },
};
let activeSystemStyle = "balanced";

function showToast(message) {
  toast.textContent = message;
  toast.classList.add("is-visible");
  window.clearTimeout(showToast.timer);
  showToast.timer = window.setTimeout(() => toast.classList.remove("is-visible"), 2400);
}

function cleanName(value) {
  return (value || "peptide_pair_001")
    .replace(/\.[^.]+$/, "")
    .replace(/[^A-Za-z0-9_.-]+/g, "_")
    .replace(/^_+|_+$/g, "")
    .slice(0, 80) || "peptide_pair_001";
}

function setStatus(text, kind = "") {
  statusEl.textContent = text;
  statusEl.classList.toggle("is-error", kind === "error");
}

function setLoading(isLoading) {
  submitButton.disabled = isLoading;
  submitButton.classList.toggle("is-loading", isLoading);
  submitText.textContent = isLoading ? "正在生成" : "生成文件";
}

function formatSize(bytes) {
  if (!bytes) return "0 KB";
  if (bytes < 1024 * 1024) return `${(bytes / 1024).toFixed(1)} KB`;
  return `${(bytes / 1024 / 1024).toFixed(2)} MB`;
}

function cyclicSource() {
  return document.querySelector("input[name='cyclic_source']:checked")?.value || "upload";
}

function updateCyclicSourceUi() {
  const useHighFold = cyclicSource() === "highfold2";
  document.querySelector("#cyclicDrop").hidden = useHighFold;
  highfoldOptions.hidden = !useHighFold;
  cyclicInput.required = !useHighFold;
  if (useHighFold) {
    structureViewers.cyclic.pdbText = "";
    structureViewers.cyclic.fileName = "";
    setViewerPlaceholder("cyclic", "HighFold2 生成后写入 ZIP");
    cyclicMeta.textContent = "由 HighFold2 生成";
  } else {
    const file = cyclicInput.files[0];
    cyclicMeta.textContent = file ? `${file.name} · ${formatSize(file.size)}` : "选择或拖入文件";
    loadPdbPreview("cyclic", file);
  }
}

function updateMdRunUi() {
  mdRunOptions.hidden = !runMdAfterBuild.checked;
}

function updateMembraneUi() {
  const isDppg = membraneTemplate.value === "dppg";
  const disulfide = document.querySelector("input[name='cyclization'][value='disulfide']");
  const headtail = document.querySelector("input[name='cyclization'][value='headtail']");
  disulfide.disabled = isDppg;
  disulfide.closest("label")?.classList.toggle("is-disabled", isDppg);
  if (isDppg && disulfide.checked) {
    headtail.checked = true;
    showToast("DPPG 当前使用首尾相连环肽流程");
  }
}

function updatePlacementUi() {
  const useSurfaceDistance = placementMode.value === "lowest_atom_to_upper_surface";
  zOffsetField.hidden = useSurfaceDistance;
  surfaceDistanceField.hidden = !useSurfaceDistance;
}

function updateOrientationUi() {
  const useManual = orientationMode.value === "manual";
  manualOrientationFields.forEach((field) => {
    field.hidden = !useManual;
  });
}

function putPlaceholder(node, text) {
  const label = document.createElement("span");
  label.className = "viewer-placeholder";
  label.textContent = text;
  node.replaceChildren(label);
}

function setViewerPlaceholder(kind, text) {
  const target = structureViewers[kind];
  target.viewer = null;
  putPlaceholder(target.node, text);
  target.meta.textContent = "等待 PDB";
}

function disposeSystemViewer(target) {
  if (target.orientationTimer) {
    window.clearTimeout(target.orientationTimer);
    target.orientationTimer = null;
  }
  if (target.stage && target.stage.dispose) {
    try {
      target.stage.dispose();
    } catch {
      // NGL disposal is best-effort; the node is rebuilt below.
    }
  }
  target.stage = null;
  target.component = null;
  target.fileName = "";
}

function setSystemPlaceholder(kind, text, metaText = "生成后显示") {
  const target = systemViewers[kind];
  disposeSystemViewer(target);
  putPlaceholder(target.node, text);
  target.meta.textContent = metaText;
}

function setViewerStyle(viewer) {
  viewer.setStyle({}, {});
  if (viewer.removeAllSurfaces) viewer.removeAllSurfaces();

  if (activeViewerStyle === "stick") {
    viewer.setStyle({}, {
      stick: { colorscheme: "Jmol", radius: 0.18 },
      sphere: { colorscheme: "Jmol", scale: 0.22 },
    });
    return;
  }

  if (activeViewerStyle === "surface") {
    viewer.setStyle({}, {
      cartoon: { color: "spectrum", thickness: 0.42 },
      stick: { colorscheme: "Jmol", radius: 0.08 },
    });
    viewer.addSurface($3Dmol.SurfaceType.VDW, {
      opacity: 0.58,
      color: "white",
    });
    return;
  }

  viewer.setStyle({}, {
    cartoon: { color: "spectrum", thickness: 0.45 },
    stick: { colorscheme: "Jmol", radius: 0.08 },
  });
}

function renderPdb(kind, shouldZoom = true) {
  const target = structureViewers[kind];
  if (!target.pdbText) {
    setViewerPlaceholder(kind, target.emptyText);
    return;
  }

  if (!window.$3Dmol) {
    target.node.innerHTML = '<span class="viewer-placeholder">3Dmol 加载失败</span>';
    target.meta.textContent = "不可用";
    return;
  }

  target.node.innerHTML = "";
  const viewer = $3Dmol.createViewer(target.node, {
    backgroundColor: "white",
    antialias: true,
  });
  viewer.addModel(target.pdbText, "pdb");
  setViewerStyle(viewer);
  if (shouldZoom) viewer.zoomTo();
  viewer.render();
  target.viewer = viewer;
  target.meta.textContent = target.fileName;
}

function loadPdbPreview(kind, file) {
  const target = structureViewers[kind];
  if (!file) {
    target.pdbText = "";
    target.fileName = "";
    setViewerPlaceholder(kind, target.emptyText);
    return;
  }

  if (!file.name.toLowerCase().endsWith(".pdb")) {
    setViewerPlaceholder(kind, "请选择 PDB 文件");
    return;
  }

  const reader = new FileReader();
  reader.onload = () => {
    const text = String(reader.result || "");
    if (!/(^|\n)(ATOM  |HETATM)/.test(text)) {
      target.pdbText = "";
      target.fileName = "";
      setViewerPlaceholder(kind, "未识别到 ATOM/HETATM");
      return;
    }
    target.pdbText = text;
    target.fileName = file.name;
    renderPdb(kind);
  };
  reader.onerror = () => {
    setViewerPlaceholder(kind, "读取失败");
  };
  reader.readAsText(file);
}

async function loadPdbFromUrl(kind, url, fileName) {
  const target = structureViewers[kind];
  setViewerPlaceholder(kind, "正在加载生成结构");
  target.meta.textContent = "加载中";
  try {
    const response = await fetch(url, { cache: "no-store" });
    if (!response.ok) throw new Error(`HTTP ${response.status}`);
    const text = await response.text();
    if (!/(^|\n)(ATOM  |HETATM)/.test(text)) {
      throw new Error("未识别到 ATOM/HETATM");
    }
    target.pdbText = text;
    target.fileName = fileName || url.split("/").pop() || "generated_cyclic.pdb";
    renderPdb(kind);
  } catch (error) {
    target.pdbText = "";
    target.fileName = "";
    setViewerPlaceholder(kind, "生成结构读取失败");
    showToast(`环肽预览失败：${error.message}`);
  }
}

function loadPdbFromText(kind, text, fileName) {
  const target = structureViewers[kind];
  if (!text || !/(^|\n)(ATOM  |HETATM)/.test(text)) {
    setViewerPlaceholder(kind, "生成结构无 ATOM/HETATM");
    return false;
  }
  target.pdbText = text;
  target.fileName = fileName || "generated_cyclic.pdb";
  renderPdb(kind);
  return true;
}

function rerenderLoadedPdbs(shouldZoom = false) {
  Object.keys(structureViewers).forEach((kind) => {
    if (structureViewers[kind].pdbText) renderPdb(kind, shouldZoom);
  });
}

function ensureSystemStage(kind) {
  const target = systemViewers[kind];
  if (!window.NGL) return null;
  if (!target.stage) {
    target.node.innerHTML = "";
    target.stage = new NGL.Stage(target.node, {
      backgroundColor: "white",
      tooltip: false,
    });
    target.stage.setParameters({
      clipDist: 10,
      fogNear: 80,
      fogFar: 100,
    });
  }
  return target.stage;
}

function applySystemStyle(target, shouldZoom = false) {
  if (!target.component) return;
  target.component.removeAllRepresentations();
  let representationCount = 0;
  const peptideRibbonParams = {
    sele: peptideSelection,
    colorScheme: "resname",
  };
  const membraneVdwParams = {
    sele: membraneSelection,
    colorScheme: "resname",
    opacity: 0.32,
    radiusScale: 0.22,
  };

  function addRepresentation(type, params) {
    try {
      target.component.addRepresentation(type, params);
      representationCount += 1;
    } catch (error) {
      console.warn("NGL representation failed", type, params, error);
    }
  }

  function autoView(selection) {
    try {
      target.component.autoView(selection, 700);
    } catch (error) {
      console.warn("NGL autoView selection failed", selection, error);
      target.component.autoView(undefined, 700);
    }
  }

  function applyPreferredOrientation() {
    if (target.orientationTimer) {
      window.clearTimeout(target.orientationTimer);
    }
    target.orientationTimer = window.setTimeout(() => {
      if (!target.stage?.viewerControls || !target.component || !window.NGL?.Matrix4) return;
      try {
        const controls = target.stage.viewerControls;
        const orientation = controls.getOrientation(new NGL.Matrix4());
        const azimuthRotation = new NGL.Matrix4().makeRotationZ(systemInitialAzimuthRotationRad);
        const rotation = new NGL.Matrix4().makeRotationY(systemInitialYRotationRad);
        orientation.multiply(azimuthRotation);
        orientation.multiply(rotation);
        controls.orient(orientation);
        controls.distance(controls.getCameraDistance() * systemInitialZoomOutFactor);
        if (target.stage.requestRender) target.stage.requestRender();
      } catch (error) {
        console.warn("NGL preferred orientation failed", error);
      } finally {
        target.orientationTimer = null;
      }
    }, 740);
  }

  if (activeSystemStyle === "peptide") {
    addRepresentation("ribbon", peptideRibbonParams);
    if (shouldZoom) {
      autoView(peptideSelection);
      applyPreferredOrientation();
    }
    if (!representationCount) addRepresentation("line", {});
    if (target.stage.requestRender) target.stage.requestRender();
    return;
  }

  if (activeSystemStyle === "membrane") {
    addRepresentation("spacefill", membraneVdwParams);
    if (shouldZoom) {
      autoView(membraneSelection);
      applyPreferredOrientation();
    }
    if (!representationCount) addRepresentation("line", {});
    if (target.stage.requestRender) target.stage.requestRender();
    return;
  }

  addRepresentation("ribbon", peptideRibbonParams);
  addRepresentation("spacefill", membraneVdwParams);
  if (shouldZoom) {
    autoView(systemFocusSelection);
    applyPreferredOrientation();
  }
  if (!representationCount) addRepresentation("line", {});
  if (target.stage.requestRender) target.stage.requestRender();
}

async function loadSystemPreview(kind, preview) {
  const target = systemViewers[kind];
  if (!preview?.url) {
    setSystemPlaceholder(kind, target.emptyText);
    return;
  }
  if (!window.NGL) {
    setSystemPlaceholder(kind, "NGL 加载失败", "不可用");
    return;
  }

  setSystemPlaceholder(kind, "正在加载完整体系", "加载中");
  try {
    const stage = ensureSystemStage(kind);
    const fileName = preview.file_name || preview.url.split("/").pop() || `${kind}_system.gro`;
    const format = (preview.format || fileName.split(".").pop() || "pdb").toLowerCase();
    target.component = await stage.loadFile(preview.url, {
      ext: format,
      defaultRepresentation: false,
    });
    target.fileName = fileName;
    target.meta.textContent = `${fileName}${preview.atoms_in_preview ? ` · ${preview.atoms_in_preview} atoms` : ""}`;
    applySystemStyle(target, true);
  } catch (error) {
    console.error("NGL system preview failed", kind, preview, error);
    setSystemPlaceholder(kind, "完整体系读取失败", "加载失败");
    showToast(`完整体系预览失败：${error.message}`);
  }
}

function loadSystemPreviews(data) {
  loadSystemPreview("linear", data.system_previews?.linear);
  loadSystemPreview("cyclic", data.system_previews?.cyclic);
}

function rerenderLoadedSystems(shouldZoom = false) {
  Object.values(systemViewers).forEach((target) => {
    if (target.component) applySystemStyle(target, shouldZoom);
  });
}

function clearSystemPreviews() {
  setSystemPlaceholder("linear", systemViewers.linear.emptyText);
  setSystemPlaceholder("cyclic", systemViewers.cyclic.emptyText);
}

function wireDrop(zoneId, input, meta, kind) {
  const zone = document.querySelector(zoneId);
  input.addEventListener("change", () => {
    const file = input.files[0];
    meta.textContent = file ? `${file.name} · ${formatSize(file.size)}` : "选择或拖入文件";
    if (kind === "linear" && file && jobName.value === "peptide_pair_001") {
      jobName.value = cleanName(file.name).replace(/_?representative.*/i, "").replace(/_?linear.*/i, "") || cleanName(file.name);
    }
    loadPdbPreview(kind, file);
  });

  ["dragenter", "dragover"].forEach((eventName) => {
    zone.addEventListener(eventName, (event) => {
      event.preventDefault();
      zone.classList.add("is-dragging");
    });
  });

  ["dragleave", "drop"].forEach((eventName) => {
    zone.addEventListener(eventName, (event) => {
      event.preventDefault();
      zone.classList.remove("is-dragging");
    });
  });

  zone.addEventListener("drop", (event) => {
    const file = event.dataTransfer.files[0];
    if (!file) return;
    if (!file.name.toLowerCase().endsWith(".pdb")) {
      showToast("请选择 .pdb 文件");
      return;
    }
    const dataTransfer = new DataTransfer();
    dataTransfer.items.add(file);
    input.files = dataTransfer.files;
    input.dispatchEvent(new Event("change"));
  });
}

function resourcePill(label, ok) {
  const pill = document.createElement("span");
  pill.className = `resource-pill ${ok ? "is-ok" : "is-bad"}`;
  pill.textContent = `${label}: ${ok ? "已内置" : "缺失"}`;
  return pill;
}

function gromacsLabel(data) {
  if (!data.gromacs_found) return "GROMACS";
  if (data.gromacs_source === "bundled") return "GROMACS bundled";
  if (data.gromacs_source === "explicit") return "GROMACS explicit";
  return "GROMACS PATH";
}

async function loadResources() {
  try {
    const response = await fetch("/api/resources");
    if (!response.ok) throw new Error("resource endpoint unavailable");
    const data = await response.json();
    runMdAfterBuild.disabled = !(data.slurm?.enabled && data.slurm?.found);
    if (data.link_access) {
      runMdAfterBuild.checked = false;
      runMdAfterBuild.closest("label").hidden = true;
      form.elements.highfold_model_type.readOnly = true;
      form.elements.highfold_timeout_minutes.max = "720";
      updateMdRunUi();
    }
    resourceRow.replaceChildren(
      resourcePill("脚本", Object.values(data.scripts || {}).every(Boolean)),
      resourcePill("POPE:POPG", Boolean(data.membrane_templates?.pope_popg_3_1?.found)),
      resourcePill("DPPG", Boolean(data.membrane_templates?.dppg?.found)),
      resourcePill("CHARMM36", Boolean(data.forcefield)),
      resourcePill("specbond", Boolean(data.specbond)),
      resourcePill(gromacsLabel(data), Boolean(data.gromacs_found)),
      resourcePill("Slurm 提交", !runMdAfterBuild.disabled),
      resourcePill("HighFold2 CPU", Boolean(data.highfold2?.found)),
    );
  } catch {
    const pill = document.createElement("span");
    pill.className = "resource-pill is-bad";
    pill.textContent = "请通过 server.py 打开网页";
    resourceRow.replaceChildren(pill);
  }
}

function renderResult(data) {
  emptyState.hidden = true;
  resultBody.hidden = false;
  downloadLink.href = data.download_url;
  downloadLink.textContent = `下载 ${data.job_id}.zip`;
  runCommands.textContent = `${data.run_hint.linear}\n${data.run_hint.cyclic}`;
  if (data.cyclic_source === "highfold2" && data.highfold2) {
    runCommands.textContent += `\n\n# HighFold2 generated cyclic PDB\n${data.highfold2.copied_pdb}`;
    runCommands.textContent += `\n# selected: ${data.highfold2.selected_pdb_state || "unknown"} | preferred: ${data.highfold2.preferred_pdb_state || "unknown"}`;
    const renderedInline = loadPdbFromText(
      "cyclic",
      data.highfold2.preview_pdb_text,
      data.highfold2.preview_url?.split("/").pop() || "highfold2_cyclic.pdb",
    );
    if (!renderedInline && data.highfold2.preview_url) {
      loadPdbFromUrl("cyclic", data.highfold2.preview_url, data.highfold2.preview_url.split("/").pop());
    }
  }
  loadSystemPreviews(data);
  if (data.md_run?.submitted) {
    runCommands.textContent += `\n\n# Slurm MD submitted`;
    runCommands.textContent += `\n# job ID: ${data.md_run.slurm_job_id}`;
    runCommands.textContent += `\n${data.md_run.queue_command}`;
    runCommands.textContent += `\n${data.md_run.cancel_command}`;
    runCommands.textContent += `\n# resources: 1 GPU | ${data.md_run.cpus_per_task} CPUs | ${data.md_run.memory_gb} GB | ${data.md_run.time_limit}`;
    runCommands.textContent += `\n# linear/cyclic run concurrently; ${data.md_run.threads_per_run} threads each`;
    runCommands.textContent += `\n# status: ${data.md_run.status_file}`;
    runCommands.textContent += `\n# linear log: ${data.md_run.linear_log}`;
    runCommands.textContent += `\n# cyclic log: ${data.md_run.cyclic_log}`;
    setStatus(`生成完成，Slurm 作业 ${data.md_run.slurm_job_id} 已提交`);
  } else {
    setStatus(`生成完成 · ${data.membrane_label || "膜体系"}`);
  }
}

form.addEventListener("submit", async (event) => {
  event.preventDefault();
  if (!linearInput.files[0]) {
    showToast("请上传线性肽 PDB");
    return;
  }
  if (cyclicSource() === "upload" && !cyclicInput.files[0]) {
    showToast("请上传环肽 PDB，或选择 HighFold2 生成");
    return;
  }

  const formData = new FormData(form);
  setLoading(true);
  setStatus("正在构建");
  emptyState.hidden = false;
  resultBody.hidden = true;
  clearSystemPreviews();

  try {
    const response = await fetch("/api/build", {
      method: "POST",
      body: formData,
    });
    const data = await response.json();
    if (!response.ok || !data.ok) {
      throw new Error(data.error || "生成失败");
    }
    renderResult(data);
    showToast("GROMACS 文件已生成");
  } catch (error) {
    setStatus("生成失败", "error");
    showToast(error.message);
  } finally {
    setLoading(false);
  }
});

copyCommands.addEventListener("click", async () => {
  try {
    await navigator.clipboard.writeText(runCommands.textContent);
    showToast("运行命令已复制");
  } catch {
    showToast("复制失败，请手动选择命令");
  }
});

viewerStyleButtons.forEach((button) => {
  button.addEventListener("click", () => {
    activeViewerStyle = button.dataset.viewerStyle;
    viewerStyleButtons.forEach((item) => item.classList.toggle("is-active", item === button));
    rerenderLoadedPdbs(false);
  });
});

resetViewers.addEventListener("click", () => {
  rerenderLoadedPdbs(true);
});

systemStyleButtons.forEach((button) => {
  button.addEventListener("click", () => {
    activeSystemStyle = button.dataset.systemStyle;
    systemStyleButtons.forEach((item) => item.classList.toggle("is-active", item === button));
    rerenderLoadedSystems(false);
  });
});

resetSystemViewers.addEventListener("click", () => {
  rerenderLoadedSystems(true);
});

window.addEventListener("resize", () => {
  window.clearTimeout(window.viewerResizeTimer);
  window.viewerResizeTimer = window.setTimeout(() => {
    Object.values(structureViewers).forEach((target) => {
      if (target.viewer && target.viewer.resize) {
        target.viewer.resize();
        target.viewer.render();
      }
    });
    Object.values(systemViewers).forEach((target) => {
      if (target.stage && target.stage.handleResize) {
        target.stage.handleResize();
      }
    });
  }, 120);
});

wireDrop("#linearDrop", linearInput, linearMeta, "linear");
wireDrop("#cyclicDrop", cyclicInput, cyclicMeta, "cyclic");
cyclicSourceInputs.forEach((input) => input.addEventListener("change", updateCyclicSourceUi));
runMdAfterBuild.addEventListener("change", updateMdRunUi);
placementMode.addEventListener("change", updatePlacementUi);
orientationMode.addEventListener("change", updateOrientationUi);
membraneTemplate.addEventListener("change", updateMembraneUi);
document.documentElement.dataset.viewerLibrary = window.$3Dmol ? "ready" : "missing";
updateCyclicSourceUi();
updateMdRunUi();
updatePlacementUi();
updateOrientationUi();
updateMembraneUi();
loadResources();
document.documentElement.dataset.systemViewerLibrary = window.NGL ? "ready" : "missing";
