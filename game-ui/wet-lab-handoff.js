// Candidate review shares the saved-run and PDF settings with the existing exporter.
// Each download has its own selection, request and object URL.
// Use only documentation gaps and file availability. Scientific verdicts do not assign work.
function suggestHandoffInstructions(rows, runFiles, availableFields, mode, translate) {
  if (!rows.length) return null;
  const runs = new Set(rows.map(row => row.run_id));
  const gaps = rows.filter(row => row.completeness === "incomplete" || row.gaps?.length).length;
  const missing = rows.filter(row => row.missing_files?.length).length;
  const shared = [...runs].filter(id => runFiles?.[id]?.missing?.length).length;
  const duplicateNames = new Set(rows.map(row => row.example_id)).size < rows.length;
  const response = mode || (gaps || missing || shared ? "workbook" : "reference");
  const reply = response === "workbook";
  const notes = availableFields?.Review?.["Review.review_notes"];
  if (reply && !notes) return null;

  const reasons = [];
  if (gaps) reasons.push(translate("Records with gaps") + " · " + gaps + " / " + rows.length);
  if (missing) reasons.push(translate("Records with unavailable files") + " · " + missing);
  if (shared) reasons.push(translate("Runs with unavailable shared files") + " · " + shared);
  if (!reasons.length) reasons.push(translate("No gaps are flagged for the shortlist."));
  if (duplicateNames) reasons.push(translate("Some sample names repeat."));

  const sentences = [translate(reply ?
    "Check each shortlisted record in Start-Here.html." :
    "Use Start-Here.html to locate the shortlisted records and their files.")];
  if (duplicateNames) sentences.push(translate("Match records by full candidate ID."));
  if (missing || shared) sentences.push(translate("Check missing files against the export inventory."));
  if (reply) {
    sentences.push(translate(gaps || missing || shared ?
      "In Review notes for each ID, quote any gap code or file path you need clarified, or write “No questions”." :
      "In Review notes for each ID, list any questions or write “No questions”."));
    sentences.push(translate("Return your saved workbook copy."));
  } else {
    if (gaps) sentences.push(translate("The guide lists known gaps by record."));
    sentences.push(translate("No reply is requested."));
  }
  return {mode: response, task: sentences.join(" "), notes: reply ? notes : "", reasons};
}

// Populate the editable project draft only from the reviewed run and candidate data.
// The actual ZIP member counts come from its verification receipt after creation.
const HANDOFF_INVENTORY_NAMES = {
  run_provenance: "runs/…/provenance/",
  refold_record: "runs/…/candidates/…/refolds/…/record.json",
  experimental_records: "evidence/experimental_records.csv",
  candidate_assessments: "evidence/candidate_assessments.json",
  matched_saved_molecular_graph: "runs/…/candidates/…/chemistry/*-saved-*",
  saved_ligand_nomination: "Saved ligand nominations",
  other_verified_artifacts: "Other verified artifacts",
};
function acquiredProjectData(result, candidates) {
  const selected = candidates.filter(row => row.selectable);
  const all = result.candidates ?? [];
  const metadata = selected.length ? selected : all;
  const unique = values => [...new Set(values.filter(value => typeof value === "string" && value.trim()))];
  const runs = unique(result.runs?.length ? result.runs : metadata.map(row => row.run_id));
  const runNames = unique(runs.map(id => result.run_files?.[id]?.name ?? metadata.find(row => row.run_id === id)?.original_run_name ?? id));
  const targets = unique(metadata.map(row => row.target));
  const diseases = unique(metadata.map(row => row.disease));
  const entries = unique(metadata.map(row => row.entry_id));
  const targetRecords = unique(metadata.map(row => [row.target, row.entry_id, row.target_chain && `chain ${row.target_chain}`].filter(Boolean).join(" · ")));
  const available = (row, kind) => Boolean(row.available_files?.includes(kind));
  const suggested = row => Number(Boolean(row.suggested && row.identity_status === "verified"));
  const ordered = [...selected].sort((a, b) => suggested(b) - suggested(a));
  const components = ordered.flatMap(row => (row.components ?? []).filter(item => item.role === "designed").map(item => ({row, item})));
  const codingComponents = components.filter(({item}) => item.coding_sequence_file && item.aa_seq_tagged);
  const numeric = value => Number.isFinite(value) ? String(value) : "";
  const methods = unique(components.map(({item}) => item.synthesis_method));
  const tags = unique(components.map(({item}) => {
    const native = item.aa_seq_native, tagged = item.aa_seq_tagged;
    if (!native || !tagged || !tagged.endsWith(native)) return "";
    const prefix = tagged.slice(0, tagged.length - native.length);
    return prefix ? `${prefix}-[Binder_Sequence]` : "Untagged production sequence";
  }));
  const priority = components.slice(0, 5).map(({row, item}) => {
    const nativeLength = !Number.isFinite(item.length_aa) && typeof item.aa_seq_native === "string" && item.aa_seq_native ? item.aa_seq_native.length : null;
    const iptm = (row.refolds ?? []).filter(refold => refold.method && Number.isFinite(refold.metrics?.iptm) &&
      (refold.binder_chain === item.chain || (!refold.binder_chain && (row.components ?? []).filter(part => part.role === "designed").length === 1)))
      .map(refold => `${refold.method}: ${refold.metrics.iptm}${refold.verdict ? ` (${refold.verdict})` : " (recorded)"}`).join(" | ");
    const notes = [
      item.modality, row.identity_status && `Identity ${row.identity_status}`, row.refold_status && `Refold ${row.refold_status}`,
      row.target_interface_status === "carrier_contact_only" && "Carrier-only interface at 4 Å (qualification blocker)",
      row.pdbcheck_status && `PDBCheck ${row.pdbcheck_status}`,
      row.calibrated_bond_angle_summary,
      row.calibrated_bond_angle_status === "fail" && "Calibrated bond-angle criterion failed",
      row.scientific_qualification_status === "verified_fail" && "Scientific qualification failed",
      row.scientific_qualification_status === "verified_pass" && "Documented criteria passed",
      row.scientific_qualification_status === "incomplete" && "Scientific qualification incomplete",
      row.screen_status && `Screen ${row.screen_status}`, row.completeness,
      row.experimental?.status && `Experiment ${row.experimental.status}`, nativeLength !== null && "Native length",
      item.synthesis_method, Number.isFinite(item.ext_coeff_m1cm1) && `A280 ε ${item.ext_coeff_m1cm1}${item.ext_coeff_basis ? ` (${item.ext_coeff_basis})` : ""}`,
      Number.isFinite(item.cys_count) && `Cys ${item.cys_count}`, Number.isFinite(item.disulfide_pairs) && `Annotated pairs ${item.disulfide_pairs}`,
      Number.isFinite(item.max_intrachain_disulfide_pairs) && `Sequence maximum intrachain pairs ${item.max_intrachain_disulfide_pairs}`,
      item.disulfide_basis && `Disulfide ${item.disulfide_basis}`, item.disulfide_pair_residues,
      item.auto_qc_flags && `QC ${item.auto_qc_flags}`, item.redox_guidance,
    ].filter(Boolean).join(" · ");
    return [
      [row.candidate_id, item.chain && `chain ${item.chain}`].filter(Boolean).join(" · "),
      numeric(Number.isFinite(item.length_aa) ? item.length_aa : nativeLength),
      Number.isFinite(item.mw_da_tagged) ? String(Math.round(item.mw_da_tagged * 10) / 10000) : "",
      numeric(item.pi_theoretical), iptm, "", notes,
    ];
  });
  const known = key => components.filter(({item}) => Number.isFinite(item[key])).length;
  const flagged = components.filter(({item}) => item.auto_qc_flags && item.auto_qc_flags !== "OK").length;
  const checked = components.filter(({item}) => item.auto_qc_flags).length;
  const blocked = result.counts?.blocked ?? all.filter(row => !row.selectable).length;
  const qc = components.length ? [
    `Designed components: ${components.length}. Tagged molecular weight recorded for ${known("mw_da_tagged")}, theoretical pI for ${known("pi_theoretical")}, and A280 extinction for ${known("ext_coeff_m1cm1")}.`,
    `Cysteine counts recorded for ${known("cys_count")}. Automated QC flags recorded for ${checked} components, including ${flagged} flagged.`,
    "Refer to the molecular components CSV and workbook for individual native/production sequences, mass estimates, disulfide annotations, and redox guidance.",
  ].join(" ") : "";
  const fields = {
    "project-name": (runNames[0] || "Saved workflow runs").slice(0, runs.length > 1 ? 80 : 100) + (runs.length > 1 ? ` + ${runs.length - 1} saved runs` : ""),
    "project-date": new Date().toLocaleDateString("sv-SE"),
    "project-computational": "", "project-lab": "",
    "project-goal": [runNames.length && `Saved runs: ${runNames.join(" · ")}`,
      diseases.length && `Disease: ${diseases.join(" · ")}`, targets.length && `Target: ${targets.join(" · ")}`,
      entries.length && `Entry IDs: ${entries.join(" · ")}`].filter(Boolean).join("\n").slice(0, 1000),
    "project-designs": selected.length, "project-positive": 0, "project-negative": 0,
    "project-gene-synthesis": [methods.length && `Proposed production routes: ${methods.join(" · ")}.`,
      codingComponents.length ?
        "On successful export, the Wet Lab Handoff ZIP includes proposed coding DNA FASTA and GenBank files for exact recombinant proteins, a synthesis request draft covering eligible inserts, and a cloning plan for each insert. Excluded DNA motifs can prevent export when no valid coding sequence exists. The saved-run route and His6-TEV tag may still be E. coli pET. Confirm the expression system, vector, assembly method, and vendor order with the lab." :
        "No proposed coding DNA insert or synthesis request draft is available for the selected candidates. Confirm the sequence and production route with the lab."].filter(Boolean).join(" "),
    "project-tag": tags.join(" · ").slice(0, 500),
    "project-tag-note": tags.length ? "Tag architecture is derived from the proposed production sequence. Confirm vector and cleavage site before ordering." : "",
    "project-host": methods.includes("Recombinant (E. coli pET)") ?
      "Saved-run production route proposes E. coli pET. The ZIP selector changes the codon usage profile only; confirm the expression host, strain, vector, and tag, especially for yeast or CHO." : "",
    "project-scale": "", "project-lysis": "", "project-elution": "", "project-qc": "", "project-biochemical-qc": qc,
    "project-target": (targetRecords.length ? targetRecords : targets).join(" · ").slice(0, 1000),
    "project-sensors": "", "project-assay-buffer": "", "project-single-point": "", "project-hit-criteria": "",
    "project-review-notes": [
      selected.length ? `${selected.length} selected candidates. ${blocked} blocked candidates excluded from the package.` :
        `No selectable candidates acquired. ${blocked} blocked candidates excluded. Review the saved-run evidence before retrying.`,
      "Positive and negative controls were not identified in the saved run records. Counts of zero represent unassigned control counts.",
      "The saved run export does not include a purification or screening SOP. Experimental conditions and target epitope require confirmation.",
      `The reviewed-candidate table lists ${Math.min(5, components.length)} of ${components.length} designed components in verified-suggestion-first order. ipTM values retain method and recorded verdict.`,
    ].join(" "),
  };
  const inventory = [];
  const add = (name, kinds, expected) => { if (expected > 0) inventory.push({name, kinds, expected}); };
  const expectedComponents = (test, kind) => selected.reduce((total, row) => {
    const count = (row.components ?? []).filter(item => item.role === "designed" && test(item)).length;
    return total + (count || Number(available(row, kind)));
  }, 0);
  const artifactCount = (test, kind) => selected.reduce((total, row) => {
    const count = (row.artifacts ?? []).filter(item => !item.blocker).reduce((sum, item) => sum + (item.available ?? []).filter(test).length, 0);
    return total + (count || Number(available(row, kind)));
  }, 0);
  if (selected.length) {
    add("candidates.csv · molecular_components.csv", ["candidate_index", "component_index"], 2);
    add("runs/…/candidates/…/design.cif", ["generated_design"], selected.length);
    add("runs/…/candidates/…/sequences/*.fasta", ["designed_sequence"], expectedComponents(item => Boolean(item.sequence_file || item.sequence), "designed_sequence"));
    add("sequences_tagged.fasta", ["proposed_production_sequences"], Number(components.some(({item}) => item.tagged_sequence_file) || selected.some(row => available(row, "proposed_production_sequences"))));
    add("runs/.../candidates/.../sequences/*-coding.fasta", ["proposed_coding_insert_fasta"], expectedComponents(item => Boolean(item.coding_sequence_file && item.aa_seq_tagged), "proposed_coding_insert_fasta"));
    add("runs/.../candidates/.../sequences/*-coding.gb", ["proposed_coding_insert_genbank"], expectedComponents(item => Boolean(item.coding_genbank_file && item.aa_seq_tagged), "proposed_coding_insert_genbank"));
    add("runs/.../candidates/.../sequences/*-cloning.json", ["proposed_cloning_plan"], expectedComponents(item => Boolean(item.cloning_plan_file && item.aa_seq_tagged), "proposed_cloning_plan"));
    add("Synthesis-Request-Draft.csv", ["proposed_synthesis_request_draft"], Number(codingComponents.length > 0));
    add("runs/…/candidates/…/chemistry/*.mol · *.smi", ["cif_derived_molecular_graph", "isomeric_smiles"], 2 * expectedComponents(item => Boolean(item.chemistry_file), "chemistry"));
    add(HANDOFF_INVENTORY_NAMES.matched_saved_molecular_graph, ["matched_saved_molecular_graph"], expectedComponents(item => item.chemistry_source === "matched saved nomination and CIF", "matched_saved_molecular_graph"));
    add(HANDOFF_INVENTORY_NAMES.saved_ligand_nomination, ["saved_ligand_nomination"], selected.filter(row => available(row, "saved_ligand_nomination")).length);
    add("Lab-Submission.xlsx · README.md", ["laboratory_workbook", "package_guide"], 2);
    add("Full-Run-Generation-Report.pdf · Handoff-Summary.pdf", ["full_run_generation_report", "handoff_summary"], 2);
    add("Start-Here.html · Submission-Note.txt", ["recipient_guide", "submission_note"], 2);
    add("evidence/", ["evidence_status", "recorded_metrics"], 3);
    add(HANDOFF_INVENTORY_NAMES.experimental_records, ["experimental_records"], 1);
    if (selected.some(row => row.computational_review)) {
      add(HANDOFF_INVENTORY_NAMES.candidate_assessments, ["candidate_assessments"], 1);
    }
    const evidenceMethods = unique([...runs.flatMap(id => result.run_evidence?.[id] ?? []),
      ...selected.flatMap(row => [...(row.evidence ?? []), ...(row.refolds ?? [])])].map(item => item.method));
    add("evidence/methods/*.csv", ["method_evidence"], evidenceMethods.length);
    const inputCount = runs.reduce((total, id) => total + (unique(all.filter(row => row.run_id === id).flatMap(row => row.available_inputs ?? [])).length ||
      Number(Boolean(result.run_files?.[id]?.available?.includes("conditioning_input")))), 0);
    add("runs/…/inputs/", ["conditioning_input"], inputCount);
    add(HANDOFF_INVENTORY_NAMES.run_provenance, ["run_provenance"], runs.filter(id => result.run_files?.[id]?.available?.includes("run_provenance")).length);
    const predictions = artifactCount(role => role === "prediction", "refold_prediction");
    add("runs/…/candidates/…/refolds/…/prediction.*", ["refold_prediction"], predictions);
    add(HANDOFF_INVENTORY_NAMES.refold_record, ["refold_record"], predictions);
    add("runs/…/candidates/…/refolds/…/confidence, summary, PAE", ["refold_confidence"], artifactCount(role => ["confidence", "summary", "pae"].includes(role), "refold_confidence"));
    add("runs/…/candidates/…/provenance/", ["research_trace"], selected.filter(row => available(row, "research_trace")).length);
    add("artifacts.csv", ["manifest"], 1);
  }
  return {fields, priority, inventory};
}

// Compare names under one selected root. No File objects or local paths leave
// the picker, and another project's nested folder cannot satisfy this list.
function handoffFileNames(files) {
  const names = new Set(), paths = new Set();
  let root;
  for (const file of files) {
    const path = file.webkitRelativePath || "";
    const parts = path.split("/");
    root ??= parts[0];
    if (parts.length < 2 || parts[0] !== root || paths.has(path) ||
        parts.some(part => !part || part === "." || part === ".." || part.includes("\\"))) return new Set();
    paths.add(path);
    if (parts.length === 2) names.add(parts[1]);
    if (parts.length === 3 && parts[1] === "structures" && /.+\.cif$/i.test(parts[2])) {
      names.add("structures/*.cif");
    }
  }
  return names;
}

// Compare the exact headers and ZIP bytes with the local launcher's receipt.
// Keep one 4 MiB block in flight and just 32 bytes per block for the final hash.
async function handoffTransferMatches(zip, inventory, note, checksum, signal) {
  if (!/^v1=[0-9a-f]{64}$/.test(checksum) || !inventory || !zip.size) return false;
  const block = 4 * 1024 * 1024;
  const prefix = new TextEncoder().encode(inventory + '\n' + (note || '') + '\n');
  const hashes = new Uint8Array(prefix.length + 32 * Math.ceil(zip.size / block));
  hashes.set(prefix);
  for (let pos = 0, at = prefix.length; pos < zip.size; pos += block, at += 32) {
    if (signal?.aborted) return false;
    const bytes = await zip.slice(pos, pos + block).arrayBuffer();
    hashes.set(new Uint8Array(await crypto.subtle.digest('SHA-256', bytes)), at);
  }
  const result = new Uint8Array(await crypto.subtle.digest('SHA-256', hashes));
  return !signal?.aborted && checksum === 'v1=' + Array.from(result, n => n.toString(16).padStart(2, '0')).join('');
}

// Reconcile inventory counts with the directory of the actual download. Read
// only bounded windows of metadata, even for a multi-gigabyte archive.
async function handoffReceipt(zip, header, signal) {
  if (!header) return null;
  try {
    const receipt = JSON.parse(header);
    const required = {
      manifest: 'artifacts.csv', laboratory_workbook: 'Lab-Submission.xlsx', package_guide: 'README.md',
      recipient_guide: 'Start-Here.html', submission_note: 'Submission-Note.txt',
      handoff_summary: 'Handoff-Summary.pdf', full_run_generation_report: 'Full-Run-Generation-Report.pdf',
      candidate_index: 'candidates.csv', component_index: 'molecular_components.csv',
      evidence_status: 'evidence/evidence_status.csv', experimental_records: 'evidence/experimental_records.csv',
    };
    if (receipt?.recorded_metrics !== 2 || Object.keys(required).some(key => receipt[key] !== 1)) return null;
    let count = 0;
    for (const [kind, total] of Object.entries(receipt)) {
      if (!/^[a-z][a-z0-9_]*$/.test(kind) || !Number.isSafeInteger(total) || total < 0) return null;
      count += total;
    }
    if (!Number.isSafeInteger(count)) return null;
    const missing = new Set([...Object.values(required), 'evidence/generation_metrics.csv', 'evidence/evaluation_metrics.csv']);
    // The launcher writes single-volume ZIPs with no comment. Its optional
    // ZIP64 footer has a 56-byte record followed by the 20-byte locator.
    const tail = new DataView(await zip.slice(-98).arrayBuffer());
    const end = tail.byteLength - 22;
    if (end < 0 || tail.getUint32(end, true) !== 0x06054b50 || tail.getUint32(end + 4, true) ||
        tail.getUint16(end + 20, true) || tail.getUint16(end + 8, true) !== Math.min(65535, count) ||
        tail.getUint16(end + 10, true) !== Math.min(65535, count)) return null;
    const zip64 = end === 76 && tail.getUint32(56, true) === 0x07064b50;
    const limit = zip.size - (zip64 ? 98 : 22);
    const wide = at => Number(tail.getBigUint64(at, true));
    if (zip64 && (tail.getUint32(0, true) !== 0x06064b50 || wide(4) !== 44 ||
                  tail.getUint32(16, true) || tail.getUint32(20, true) ||
                  wide(24) !== count || wide(32) !== count || tail.getUint32(60, true) ||
                  wide(64) !== limit || tail.getUint32(72, true) !== 1)) return null;
    if (!zip64 && count > 65535) return null;
    const length = zip64 ? wide(40) : tail.getUint32(end + 12, true);
    const offset = zip64 ? wide(48) : tail.getUint32(end + 16, true);
    if (offset + length !== limit || length < count * 46 ||
        tail.getUint32(end + 12, true) !== Math.min(length, 0xffffffff) ||
        tail.getUint32(end + 16, true) !== Math.min(offset, 0xffffffff)) return null;
    const decoder = new TextDecoder('utf-8', {fatal: true});
    const names = new Set();
    let directory, start, pos = offset;
    for (let i = 0; i < count; i++) {
      if (!directory || (pos + 46 + 65535 > start + directory.byteLength && start + directory.byteLength < limit)) {
        if (signal?.aborted) return null;
        start = pos;
        directory = new DataView(await zip.slice(pos, Math.min(pos + 262144, limit)).arrayBuffer());
      }
      const at = pos - start;
      const local = directory.getUint32(at + 42, true);
      if (directory.getUint32(at, true) !== 0x02014b50 || (directory.getUint16(at + 8, true) & 0x41) ||
          directory.getUint16(at + 34, true) || ![0, 8].includes(directory.getUint16(at + 10, true)) ||
          (local + 30 > offset && !(zip64 && local === 0xffffffff))) return null;
      const size = directory.getUint16(at + 28, true);
      const name = decoder.decode(new Uint8Array(directory.buffer, at + 46, size));
      if (names.has(name) || /[\\:\0]/.test(name) ||
          name.split('/').some(part => !part || part === '.' || part === '..')) return null;
      names.add(name);
      missing.delete(name);
      pos += 46 + size + directory.getUint16(at + 30, true) + directory.getUint16(at + 32, true);
    }
    return pos === limit && !missing.size ? receipt : null;
  } catch {
    return null;
  }
}

function parseCodingExcludedSites(raw = "") {
  const sites = [...new Set(String(raw).split(/[\s,]+/).filter(Boolean).map(site => site.toUpperCase()))];
  if (sites.some(site => site.length < 4 || site.length > 20 || /[^ACGT]/.test(site))) {
    return {sites: [], error: "Use 4–20 A/C/G/T bases per excluded DNA site, separated by commas or spaces."};
  }
  if (sites.length > 12) return {sites: [], error: "Choose no more than 12 unique excluded DNA sites."};
  return {sites, error: ""};
}

function codingPreflightKey(data) {
  if (!data) return "";
  return JSON.stringify({
    runs: [...data.runs].sort(), archive_revision: data.archive_revision,
    candidates: [...data.candidates].sort(), coding_host: data.coding_host,
    coding_excluded_sites: data.coding_excluded_sites,
  });
}

function codingPreflightState(saved, current) {
  if (!saved || !current || saved.key !== codingPreflightKey(current)) return {current: false, ready: false};
  const value = saved.result;
  if (!value || value.archive_revision !== current.archive_revision || value.coding_host !== current.coding_host ||
      JSON.stringify(value.coding_excluded_sites) !== JSON.stringify(current.coding_excluded_sites) ||
      !Array.isArray(value.components) || !Number.isInteger(value.eligible_count) ||
      !Number.isInteger(value.ready_count) || !Number.isInteger(value.blocked_count)) {
    return {current: false, ready: false};
  }
  const candidates = new Set(current.candidates);
  const ready = value.components.filter(item => item.status === "ready").length;
  const blocked = value.components.filter(item => ["infeasible", "search_limit", "invalid_construct"].includes(item.status)).length;
  if (value.components.some(item => !candidates.has(item.candidate_id) || !item.component_id ||
      !["ready", "infeasible", "search_limit", "invalid_construct"].includes(item.status)) ||
      value.eligible_count !== value.components.length || value.ready_count !== ready ||
      value.blocked_count !== blocked) return {current: false, ready: false};
  return {current: true, ready: blocked === 0};
}

window.createWetLabHandoff = () => {
  const el = id => document.getElementById(id);
  const review = el("handoff-preview"), passers = el("handoff-passers"), clear = el("handoff-clear");
  const lookup = el("handoff-rcsb");
  const create = el("handoff-create"), download = el("handoff-download"), status = el("handoff-status");
  const codingHost = el("handoff-coding-host"), codingExcludedSites = el("handoff-coding-excluded-sites");
  const codingPreflight = el("handoff-coding-preflight"), codingPreflightResult = el("handoff-coding-preflight-result");
  const note = el("handoff-note"), noteDownload = el("handoff-note-download"), message = el("handoff-message");
  const copyStatus = el("handoff-copy-status");
  const table = el("handoff-candidates"), wrap = el("handoff-table-wrap"), count = el("handoff-count");
  const filters = el("handoff-filters"), search = el("handoff-search"), run = el("handoff-run");
  const selection = el("handoff-selection"), incomplete = el("handoff-incomplete"), missing = el("handoff-missing");
  const previous = el("handoff-prev"), next = el("handoff-next"), pageSize = 50;
  const instructions = el("handoff-instructions"), mode = el("handoff-mode"), fields = el("handoff-fields");
  const fieldSearch = el("handoff-field-search"), chosenOnly = el("handoff-chosen");
  const task = el("handoff-task"), recipient = el("handoff-to"), channel = el("handoff-channel");
  const deadline = el("handoff-deadline"), extras = el("handoff-extras");
  const suggestion = el("handoff-suggestion"), apply = el("handoff-apply"), undo = el("handoff-undo");
  const noteBox = () => fields.querySelector('input[value="Review.review_notes"]');
  let shortlist = [], draft, beforeSuggestion;
  const fold = window.gameLocale.fold;
  const selected = new Set();
  const byId = new Map();
  let summaries = new WeakMap();
  let result, request, zipURL, noteURL, checkedCoding;
  let needsSelection = false;
  let matches = [], start = 0, qualificationPanel;
  const boxes = new Map();
  const fileLabels = {
    generated_design: "Design coordinates", conditioning_input: "Conditioning inputs", run_provenance: "Run provenance",
    research_trace: "Research traces", designed_sequence: "Sequences", chemistry: "Molecular chemistry",
    proposed_production_sequences: "Proposed production sequences",
    proposed_coding_insert_fasta: "Proposed coding DNA FASTA",
    proposed_coding_insert_genbank: "Proposed coding DNA GenBank",
    proposed_cloning_plan: "Proposed cloning plans",
    proposed_synthesis_request_draft: "Draft synthesis request worksheet",
    refold_prediction: "Refolded structures", refold_confidence: "Refolding confidence",
  };
  const labels = {
    verified: "Verified", usable_unverified: "Usable with unverified chain assignment", blocked: "Blocked",
    pass: "Pass", fail: "Fail", unresolved: "Unresolved", untested: "Untested", unverified: "Unverified",
    missing: "Missing", not_applicable: "Not applicable", recorded_legacy: "Legacy record", recorded: "Recorded",
    not_recorded: "Not recorded", incomplete: "Incomplete", complete: "Complete", available: "Available",
    review: "Review required", verified_fail: "Scientific qualification failed", verified_pass: "Documented criteria passed",
  };
  const settings = () => window.gameRecords.pdfSettings();
  function node(tag, text = "", raw = false) {
    const item = document.createElement(tag);
    item.textContent = text;
    if (raw) item.translate = false;
    return item;
  }
  // Manual records and acquired snapshots are local drafts. The normal handoff
  // request is always scoped by the reviewed run revision and candidate IDs.
  function projectRecord() {
    const record = el("handoff-project");
    const folder = el("project-folder"), clearCheck = el("project-clear");
    const rows = [...el("project-files").children];
    const counts = [...record.querySelectorAll(".project-counts input")];
    const total = el("project-total"), matches = el("project-matches");
    const testNote = el("project-test-note");
    const error = el("project-error"), print = el("project-print");
    const editor = record.querySelector(".project-columns"), preview = el("project-preview");
    const toggle = el("project-review"), project = el("project-name");
    const priorityRows = el("project-priority-rows");
    const priorityTemplate = priorityRows.firstElementChild.cloneNode(true);
    const acquire = el("project-acquire"), manual = el("project-manual"), acquireStatus = el("project-acquire-status");
    const build = el("project-create"), verifiedDownload = el("project-download");
    const acquiredInventory = el("project-acquired-inventory"), acquiredFiles = el("project-acquired-files");
    const acquiredScope = el("project-acquired-scope");
    const labProgress = [...el("project-lab-progress").querySelectorAll("select")];
    const manualElements = [el("project-files"), el("project-files-title").closest(".field-head"),
      el("project-manual-scope"), folder.closest("label"), el("project-scope"), clearCheck, testNote];
    const sourceFields = [project, el("project-goal"), ...counts];
    let acquired, manualDraft;
    const priorityValues = () => [...priorityRows.rows].map(row => [...row.querySelectorAll("[data-project-column]")]
      .map(field => field.value));
    function priorityRow(values = []) {
      const row = priorityTemplate.cloneNode(true);
      for (const [index, field] of [...row.querySelectorAll("[data-project-column]")].entries()) {
        field.value = values[index] ?? "";
        field.defaultValue = field.value;
      }
      return row;
    }
    el("project-priority-add").onclick = () => {
      const row = priorityRow();
      priorityRows.append(row);
      row.querySelector("[data-project-column=id]").focus();
    };
    priorityRows.onclick = event => {
      const remove = event.target.closest("[data-project-remove]");
      if (remove) {
        remove.closest("tr").remove();
        el("project-priority-add").focus();
      }
    };
    function updateTotal() {
      const valid = counts.every(field => field.validity.valid);
      total.textContent = valid ? counts.reduce((sum, field) => sum + field.valueAsNumber, 0) + " total" : "—";
    }
    function showNames(names) {
      let found = 0;
      for (const row of rows) {
        const matched = names?.has(row.querySelector("code").textContent);
        if (matched) found++;
        if (names) row.dataset.found = String(matched);
        else delete row.dataset.found;
        row.querySelector("span").textContent = !names ? "Unchecked" : matched ? "Name matched" : "Not found";
      }
      clearCheck.hidden = !names;
      testNote.hidden = !names?.has("BROWSER-TEST-ONLY.txt");
      matches.textContent = names ? found + " of " + rows.length + " matched" : "No folder checked";
      refreshPreview();
    }
    function checkFolder() {
      if (!folder.files.length) return;
      showNames(handoffFileNames(folder.files));
      folder.value = "";
    }
    folder.onchange = checkFolder;
    if (!("webkitdirectory" in folder)) {
      folder.closest("label").hidden = true;
      el("project-scope").textContent = "Folder checks are unavailable in this browser.";
    }
    clearCheck.onclick = () => {
      showNames();
      folder.focus({preventScroll: true});
    };
    project.oninput = () => { if (!clearCheck.hidden) showNames(); };
    for (const field of counts) field.oninput = updateTotal;
    updateTotal();
    // The picker is available while the optional script is still loading.
    // A selection made before initialization will not fire change a second time.
    checkFolder();
    function validRecord() {
      return [...editor.querySelectorAll("input, textarea")].every(input => input.reportValidity());
    }

    function inventoryEntries() {
      if (!acquired) return [];
      const entries = acquired.inventory.map(item => {
        const actual = acquired.receipt && item.kinds.reduce((sum, key) => sum + (acquired.receipt[key] ?? 0), 0);
        const status = acquired.stale ? "Review again" : actual == null ? "Ready to export" :
          actual > 0 ? "Verified in ZIP" : "Unavailable in ZIP";
        return {name: item.name, kinds: item.kinds, status, count: actual ?? item.expected};
      });
      if (acquired.receipt) {
        const represented = new Set(acquired.inventory.flatMap(item => item.kinds));
        for (const [kind, count] of Object.entries(acquired.receipt)) {
          if (count > 0 && !represented.has(kind)) {
            const name = Object.hasOwn(HANDOFF_INVENTORY_NAMES, kind) ? HANDOFF_INVENTORY_NAMES[kind] : kind.replaceAll("_", " ");
            entries.push({name, kinds: [kind], status: "Verified in ZIP", count});
          }
        }
      }
      return entries;
    }
    function inventoryScope() {
      if (acquired.stale) return "The saved run selection or archive changed. Acquire the current selection again.";
      if (!acquired.candidates.size) return "No readable candidates are available for export from the selected runs.";
      return acquired.receipt ? "The exported ZIP passed its file inventory and checksum checks." :
        "Available data acquired. Create the Wet Lab Handoff package to verify the exported files.";
    }
    function renderInventory() {
      if (!acquired) return;
      acquiredFiles.replaceChildren(...inventoryEntries().map(item => {
        const row = node("li");
        const named = item.kinds.includes("other_verified_artifacts") || item.kinds.includes("saved_ligand_nomination");
        row.append(node(named ? "bdi" : "code", item.name, !named), node("span", item.status), node("small", String(item.count), true));
        row.dataset.status = item.status;
        row.dataset.kind = item.kinds.join(" ");
        if (item.status === "Verified in ZIP") row.dataset.verified = "true";
        return row;
      }));
      acquiredScope.textContent = inventoryScope();
      acquireStatus.textContent = inventoryScope();
      refreshPreview();
    }
    function populate(value, candidates) {
      if (!manualDraft) {
        manualDraft = {
          fields: [...editor.querySelectorAll("input[id], textarea[id]")].map(field => [field, field.value, field.readOnly]),
          labProgress: labProgress.map(field => field.value),
          priority: priorityValues(), hidden: manualElements.map(item => item.hidden),
        };
      }
      const data = acquiredProjectData(value, candidates);
      for (const field of labProgress) field.value = "";
      acquired = {inventory: data.inventory, revision: value.archive_revision,
        candidates: new Set(candidates.map(item => item.candidate_id)), stale: false, receipt: null};
      verifiedDownload.hidden = true;
      verifiedDownload.removeAttribute("href");
      for (const [id, fieldValue] of Object.entries(data.fields)) el(id).value = fieldValue;
      priorityRows.replaceChildren(...data.priority.map(priorityRow));
      el("project-priority-title").textContent = "Reviewed candidates (up to 5)";
      for (const field of sourceFields) field.readOnly = true;
      for (const field of priorityRows.querySelectorAll("[data-project-column]")) field.readOnly = true;
      for (const button of priorityRows.querySelectorAll("[data-project-remove]")) button.hidden = true;
      el("project-priority-add").hidden = true;
      updateTotal();
      for (const item of manualElements) item.hidden = true;
      manual.hidden = false;
      build.hidden = false;
      acquiredInventory.hidden = false;
      record.open = true;
      renderInventory();
      if (preview.hidden) toggle.click();
    }
    manual.onclick = () => {
      if (!manualDraft) return;
      for (const [field, value, readOnly] of manualDraft.fields) {
        field.value = value;
        field.readOnly = readOnly;
      }
      labProgress.forEach((field, index) => { field.value = manualDraft.labProgress[index]; });
      priorityRows.replaceChildren(...manualDraft.priority.map(priorityRow));
      el("project-priority-title").textContent = "Top priority candidates (Tier 1 — test first if batching)";
      el("project-priority-add").hidden = false;
      manualElements.forEach((item, i) => { item.hidden = manualDraft.hidden[i]; });
      acquired = manualDraft = undefined;
      acquiredInventory.hidden = manual.hidden = true;
      build.hidden = verifiedDownload.hidden = true;
      verifiedDownload.removeAttribute("href");
      acquiredFiles.replaceChildren();
      acquireStatus.textContent = "";
      updateTotal();
      refreshPreview();
    };
    function sameSelection(revision, ids) {
      return acquired && !acquired.stale && acquired.revision === revision && acquired.candidates.size === ids.length &&
        ids.every(id => acquired.candidates.has(id));
    }
    function invalidate(revision, ids = []) {
      if (acquired && !sameSelection(revision, ids)) {
        acquired.stale = true;
        acquired.receipt = null;
        verifiedDownload.hidden = true;
        verifiedDownload.removeAttribute("href");
        renderInventory();
      }
    }
    function clearReceipt() {
      if (acquired) {
        acquired.receipt = null;
        verifiedDownload.hidden = true;
        verifiedDownload.removeAttribute("href");
        renderInventory();
      }
    }
    function verify(revision, ids, receipt, href) {
      if (!sameSelection(revision, ids)) return false;
      if (!receipt) {
        acquireStatus.textContent = "The ZIP was created. This launcher did not return a verified inventory receipt.";
        return false;
      }
      acquired.receipt = receipt;
      verifiedDownload.href = href;
      verifiedDownload.hidden = false;
      renderInventory();
      return true;
    }
    acquire.onclick = acquireProject;
    build.onclick = () => create.click();

    // Resolve the captions now, even if the language observer hasn't run yet.
    // User-entered text and identifiers are always literal, including in print.
    function buildSheet() {
      const {translate, original} = window.gameLocale;
      const caption = item => translate(original(item));
      const sheet = node("article", "", true);
      sheet.className = "project-sheet";
      const line = (name, ...items) => {
        const group = node("div");
        group.className = name;
        group.append(...items);
        sheet.append(group);
      };
      const fields = (name, inputs) => {
        const list = node("dl");
        list.className = name;
        for (const input of inputs) {
          const pair = node("div");
          const value = input instanceof HTMLSelectElement ? caption(input.selectedOptions[0]) :
            input.type === "number" ? input.valueAsNumber : input.value.trim() || translate("Unassigned");
          pair.append(node("dt", caption(input.labels[0].querySelector("span"))), node("dd", value));
          list.append(pair);
        }
        sheet.append(list);
      };
      const section = title => line("sheet-section", node("h2", translate(title)));
      const sectionFields = (title, ids) => {
        section(title);
        fields("sheet-fields", ids.map(el));
      };
      function priorityTable() {
        const rows = [...priorityRows.rows].map(row => [...row.querySelectorAll("[data-project-column]")]
          .map(field => field.value.trim())).filter(values => values.some(Boolean));
        if (!rows.length) return;
        section(acquired ? "Reviewed candidates (up to 5)" : "Top priority candidates (Tier 1 — test first if batching)");
        const wrapper = node("div"), table = node("table"), head = node("thead"), headings = node("tr");
        wrapper.className = "sheet-priority";
        for (const heading of [...priorityRows.closest("table").querySelectorAll("thead th")].slice(0, 7)) {
          const cell = node("th", caption(heading));
          cell.scope = "col";
          headings.append(cell);
        }
        head.append(headings);
        const body = node("tbody");
        for (const values of rows) {
          const row = node("tr");
          for (const value of values) row.append(node("td", value || "—"));
          body.append(row);
        }
        table.append(head, body);
        wrapper.append(table);
        sheet.append(wrapper);
      }
      line("sheet-heading", node("strong", caption(el("project-title"))), node("time", el("project-date").value));
      const purpose = acquired ? "Acquired saved-run record" : testNote.hidden ? "For manual review" : "Browser test only";
      line("sheet-name", node("h1", project.value.trim()), node("span", translate(purpose)));
      fields("sheet-leads", [el("project-computational"), el("project-lab")]);
      fields("sheet-goal", [el("project-goal")]);
      sheet.append(node("p", translate(acquired ? "Saved-run data acquired for the reviewed selection. Confirm laboratory-specific conditions before ordering or testing." :
        "Project-supplied values. Confirm sequences, metrics, control identity and assay settings before ordering or testing.")));
      line("sheet-section", node("h2", translate(acquired ? "Acquired package inventory" : "Expected deliverables")),
        node("strong", acquired ? "" : `${caption(el("project-files-title"))} · ${caption(matches)}`));
      const files = node("dl");
      files.className = "sheet-files sheet-deliverables";
      if (acquired) {
        for (const item of inventoryEntries()) {
          const entry = node("div");
          entry.append(node("dt", item.name), node("dd", `${translate(item.status)} · ${item.count}`));
          if (item.status === "Verified in ZIP") entry.dataset.match = "true";
          files.append(entry);
        }
        sheet.append(files, node("p", translate(inventoryScope())));
      } else {
        for (const row of rows) {
          const entry = node("div");
          entry.append(node("dt", row.querySelector("code").textContent), node("dd", caption(row.querySelector("span"))));
          const description = row.querySelector("textarea").value.trim();
          if (description) entry.append(node("p", description));
          if (row.dataset.found) entry.dataset.match = row.dataset.found;
          files.append(entry);
        }
        const scope = testNote.hidden ? "This checklist covers filenames only. No files are attached." :
          "Browser test files only. These names do not confirm any project materials.";
        sheet.append(files, node("p", translate(scope)));
      }
      section("Lab-reported progress");
      fields("sheet-fields", labProgress);
      line("sheet-section", node("h2", translate("Candidate summary & ordering specs")), node("strong", caption(total)));
      fields("sheet-counts", counts);
      fields("sheet-fields", ["project-gene-synthesis", "project-tag", "project-tag-note"].map(el));
      priorityTable();
      sectionFields("Expression & purification notes", ["project-host", "project-scale", "project-lysis", "project-elution", "project-qc", "project-biochemical-qc"]);
      sectionFields("Primary screening assay (Octet BLI)", ["project-target", "project-sensors", "project-assay-buffer", "project-single-point", "project-hit-criteria"]);
      fields("sheet-fields", [el("project-review-notes")]);
      const notes = node("div", translate("Review notes"));
      notes.className = "sheet-notes";
      sheet.append(notes);
      line("sheet-review", node("span", translate("Reviewed by")), node("span", translate("Review date")));
      return sheet;
    }
    toggle.disabled = print.disabled = false;
    toggle.onclick = () => {
      error.hidden = true;
      const reviewing = preview.hidden;
      if (reviewing && !validRecord()) return;
      preview.replaceChildren(...(reviewing ? [buildSheet()] : []));
      editor.hidden = reviewing;
      preview.hidden = !reviewing;
      toggle.setAttribute("aria-expanded", String(reviewing));
      toggle.textContent = reviewing ? "Edit record" : "Review record";
      (reviewing ? preview : project).focus({preventScroll: true});
      record.scrollIntoView({block: "start"});
    };
    function refreshPreview() {
      if (!preview.hidden) preview.replaceChildren(buildSheet());
    }
    window.addEventListener("game-language-change", refreshPreview);
    print.onclick = () => {
      error.hidden = true;
      if (preview.hidden && !validRecord()) return;
      try {
        const sheet = buildSheet();
        error.textContent = window.gameRecords.printSheet(sheet);
      } catch {
        error.textContent = "Could not print the project record. Try again.";
      }
      error.hidden = !error.textContent;
    };
    return {acquire, acquireStatus, build, verifiedDownload, populate, invalidate, clearReceipt, sameSelection, verify};
  }
  const projectRecordUi = projectRecord();
  function badge(value, caption = labels[value]) {
    const item = node("span", caption || value || "Not recorded");
    item.className = "handoff-state";
    item.dataset.status = value;
    return item;
  }
  function detail(caption, data) {
    const item = node("details");
    item.append(node("summary", caption));
    // Format long evidence only when the reader opens it.
    item.addEventListener("toggle", () => {
      item.append(node("pre", typeof data === "string" ? data : JSON.stringify(data, null, 2), true));
    }, { once: true });
    return item;
  }
  function blockerDetails(row, caption = "Blocker explanations", codes = null) {
    const records = codes
      ? codes.map(code => row.blocker_explanations?.find(record => record.blocker === code) || {blocker: code})
      : row.blocker_explanations;
    return reasonList(records, caption);
  }
  function reasonList(records, caption) {
    if (!records?.length) return [];
    const details = node("details");
    details.append(node("summary", caption));
    const list = node("ul");
    for (const record of records) {
      const item = node("li");
      if (record.affected != null) item.append(node("bdi", record.affected + " · ", true));
      item.append(node("small", record.blocker, true));
      if (record.explanation) item.append(node("p", record.explanation));
      if (record.action) item.append(node("p", record.action));
      list.append(item);
    }
    details.append(list);
    return [details];
  }
  function productionQC(item) {
    const components = item.components.filter(component => component.auto_qc_flags);
    if (!components.length) return [];
    const flagged = components.filter(component => component.auto_qc_flags !== "OK").length;
    const qc = detail("Protein QC flags", components.map(component => [
      [component.chain, component.synthesis_method].filter(Boolean).join(" · "),
      component.mw_da_tagged != null && component.mw_da_tagged !== "" ? `MW ${component.mw_da_tagged} Da` : "",
      component.ext_coeff_m1cm1 != null && component.ext_coeff_m1cm1 !== "" ? `ε280 ${component.ext_coeff_m1cm1} M⁻¹ cm⁻¹` : "",
      component.disulfide_pair_residues,
      component.auto_qc_flags,
      component.redox_guidance,
    ].filter(Boolean).join("\n")).join("\n\n"));
    qc.querySelector("summary").append(" · ", node("span", `${flagged} / ${components.length}`, true));
    return [qc];
  }
  function addCell(row, ...items) {
    const cell = node("td");
    cell.append(...items);
    row.append(cell);
    return cell;
  }
  function setStatus(text = "", error = false) {
    status.textContent = text;
    status.dataset.error = error ? "true" : "false";
  }
  function codingInput() {
    const excluded = parseCodingExcludedSites(codingExcludedSites.value);
    if (!result || !selected.size || excluded.error) return null;
    const runs = settings().runs;
    if (!Array.isArray(runs) || runs.length !== result.runs.length ||
        !runs.every(id => result.runs.includes(id))) return null;
    return {
      runs, archive_revision: result.archive_revision, candidates: [...selected].sort(),
      coding_host: codingHost.value, coding_excluded_sites: excluded.sites,
    };
  }
  function codingCheck() {
    return codingPreflightState(checkedCoding, codingInput());
  }
  function renderCodingCheck() {
    codingPreflightResult.replaceChildren();
    if (!result || !selected.size) return;
    const check = codingCheck();
    if (!check.current) {
      codingPreflightResult.append(node("p", "Check coding inserts before creating the ZIP."));
      return;
    }
    const value = checkedCoding.result;
    if (!value.eligible_count) {
      codingPreflightResult.append(node("p", "No eligible coding inserts. The package can still be created without coding DNA."));
      return;
    }
    const summary = node("p");
    summary.append(node("span", "Coding sequences found"), " ", node("bdi", `${value.ready_count} / ${value.eligible_count}`, true));
    if (value.blocked_count) summary.append(" · ", node("span", "Coding inserts requiring review"), " ",
      node("bdi", value.blocked_count, true));
    codingPreflightResult.append(summary);
    const list = node("ul");
    for (const item of value.components) {
      const line = node("li");
      line.append(node("bdi", `${item.candidate_id} / ${item.component_id}`, true), " · ",
        node("span", item.status === "ready" ? "Coding sequence found" :
          item.status === "infeasible" ? "No coding sequence satisfies the selected constraints" :
            item.status === "search_limit" ? "Codon search limit reached; feasibility is unknown" :
              "Coding construct validation failed"));
      if (item.status === "ready") {
        line.append(" · ", node("bdi", `${item.coding_length_bp} bp · GC ${item.coding_gc_fraction}`, true));
      }
      const details = node("details");
      details.append(node("summary", "Coding check details"));
      if (item.coding_dna_sha256) {
        const digest = node("p");
        digest.append(node("span", "Coding DNA SHA-256"), ": ", node("code", item.coding_dna_sha256, true));
        details.append(digest);
      }
      if (item.coding_method) {
        const method = node("p");
        method.append(node("span", "Coding design method"), ": ", node("code", item.coding_method, true));
        details.append(method);
      }
      for (const warning of item.warnings ?? []) details.append(node("p", warning));
      if (item.error) details.append(node("p", item.error));
      if (details.childElementCount > 1) line.append(details);
      list.append(line);
    }
    codingPreflightResult.append(list);
  }
  function invalidateCodingCheck() {
    if (request?.kind === "preflight") cancelRequest();
    checkedCoding = undefined;
    renderCodingCheck();
  }
  function resetDownload() {
    projectRecordUi.clearReceipt();
    if (zipURL) URL.revokeObjectURL(zipURL);
    if (noteURL) URL.revokeObjectURL(noteURL);
    noteURL = undefined;
    note.hidden = true;
    noteDownload.removeAttribute("href");
    message.value = copyStatus.textContent = "";
    zipURL = undefined;
    download.hidden = true;
    download.removeAttribute("href");
  }
  // The exporter stores the verified text in the ZIP without compression. Only the
  // short cover is decoded here, even when the full record index spans many pages.
  async function submissionNote(zip, header) {
    if (!header || !/^\d+,\d+,\d+$/.test(header)) return;
    const [start, length, cover] = header.split(",").map(Number);
    if (start + length > zip.size || !cover || cover > length || cover > 65536) return;
    const file = zip.slice(start, start + length, "text/plain;charset=utf-8");
    const text = await file.slice(0, cover).text();
    if (text.startsWith("PROJECT H.U.M.A.N.")) return {file, text};
  }
  el("handoff-copy").onclick = async () => {
    const url = noteURL;
    if (!url) return;
    try {
      await navigator.clipboard.writeText(message.value);
      if (url === noteURL) copyStatus.textContent = "Submission message copied.";
    } catch {
      if (url !== noteURL) return;
      message.focus();
      message.select();
      copyStatus.textContent = "Message selected. Use your device’s Copy command.";
    }
  };
  function addFiles(entry, available, unavailable) {
    const files = node("div");
    files.append(node("span", "Available package files"), " · ");
    if (!available.length) files.append(node("span", "None available"));
    available.forEach((kind, index) => {
      if (index) files.append(", ");
      files.append(node("span", fileLabels[kind] || kind));
    });
    entry.append(files);
    if (unavailable.length) entry.append(detail("Missing or unavailable files", unavailable.join("\n")));
  }
  function updateSummary() {
    const list = el("handoff-shortlist"), shared = el("handoff-run-files");
    shortlist = Array.from(selected, id => byId.get(id)).sort((a, b) => a.order - b.order);
    refreshSuggestion();
    el("handoff-empty").hidden = Boolean(selected.size);
    el("handoff-contents").hidden = !selected.size;
    if (!selected.size) {
      list.replaceChildren();
      shared.replaceChildren();
      return;
    }
    // Follow the export order, independent of the current filter or the order of clicks.
    const rows = shortlist.map(item => {
      if (summaries.has(item)) return summaries.get(item);
      const entry = node("li");
      entry.append(node("strong", item.example_id, true), " · ", badge(item.completeness),
        node("small", [item.original_run_name, item.target, item.candidate_id].filter(Boolean).join(" · "), true));
      addFiles(entry, item.available_files ?? [], item.missing_files ?? []);
      if (item.gaps.length) entry.append(detail("Evidence gaps", item.gaps.join("\n")));
      entry.append(...blockerDetails(item));
      entry.append(...productionQC(item));
      summaries.set(item, entry);
      return entry;
    });
    window.gameRecords.showRows(list, rows);
    if (shared.childElementCount) return;
    for (const id of result.runs) {
      const files = result.run_files?.[id];
      if (!files) continue;
      const entry = node("li");
      entry.append(node("strong", [files.name, files.target].filter(Boolean).join(" · "), true), node("small", id, true));
      addFiles(entry, files.available, files.missing);
      shared.append(entry);
    }
  }
  // Keep exact Excel headings visible in French so recipients can find the columns.
  function workbookCaption(value) {
    const label = window.gameLocale.translate(value);
    return label === value ? value : label + " (" + value + ")";
  }
  function fieldCaption(tag, value) {
    const item = node(tag, workbookCaption(value), true);
    item.dataset.workbookCaption = value;
    return item;
  }
  function filterFields() {
    const words = fold(fieldSearch.value.trim()).split(/\s+/).filter(Boolean);
    const active = words.length > 0 || chosenOnly.checked;
    let shown = 0, total = 0, checked = 0;
    for (const group of fields.children) {
      const sheet = group.querySelector("summary").textContent;
      const before = shown;
      for (const label of group.querySelectorAll("label")) {
        const chosen = label.querySelector("input").checked;
        const text = fold(sheet + " " + label.textContent);
        label.hidden = (chosenOnly.checked && !chosen) || !words.every(word => text.includes(word));
        total++;
        if (chosen) checked++;
        if (!label.hidden) shown++;
      }
      group.hidden = before === shown;
      if (active) {
        group.dataset.wasOpen ??= String(group.open);
        group.open = !group.hidden;
      } else if (group.dataset.wasOpen !== undefined) {
        group.open = group.dataset.wasOpen === "true";
        delete group.dataset.wasOpen;
      }
    }
    el("handoff-field-count").replaceChildren(
      node("span", shown ? "Matching fields · " + shown + " / " + total : "No matches"),
      node("span", "Selected fields · " + checked));
    el("handoff-field-reset").disabled = !active;
  }
  el("handoff-field-reset").onclick = () => {
    fieldSearch.value = "";
    chosenOnly.checked = false;
    filterFields();
    fieldSearch.focus();
  };
  function prepareFields() {
    const chosen = new Set(Array.from(fields.querySelectorAll(":checked"), box => box.value));
    fields.replaceChildren();
    fieldSearch.value = "";
    chosenOnly.checked = false;
    for (const [sheet, columns] of Object.entries(result.response_fields ?? {})) {
      const group = node("details");
      group.open = sheet === "Review";
      group.append(fieldCaption("summary", sheet));
      for (const [key, caption] of Object.entries(columns)) {
        const label = node("label"), box = node("input");
        label.className = "check-line";
        box.type = "checkbox";
        box.value = key;
        box.checked = chosen.has(key);
        label.append(box, fieldCaption("span", caption));
        group.append(label);
      }
      fields.append(group);
    }
    filterFields();
  }
  function readBrief() {
    if (!mode.value) return undefined;
    const value = {mode: mode.value, task: task.value.trim()};
    if (value.mode === "workbook") Object.assign(value, {
      return_to: recipient.value.trim(), channel: channel.value.trim(), deadline: deadline.value,
      extras: extras.value.trim(), fields: Array.from(fields.querySelectorAll(":checked"), box => box.value),
    });
    return value;
  }
  function showSuggestionActions() {
    apply.hidden = Boolean(beforeSuggestion);
    undo.hidden = el("handoff-following").hidden = !beforeSuggestion;
    apply.textContent = task.value.trim() && task.value !== draft?.task ?
      "Replace task with suggestion" : "Use suggestion";
  }
  function restoreSuggestion() {
    if (!beforeSuggestion) return;
    mode.value = beforeSuggestion.mode;
    task.value = beforeSuggestion.task;
    if (beforeSuggestion.addedNotes && noteBox()) {
      noteBox().checked = false;
      filterFields();
    }
    beforeSuggestion = undefined;
  }
  function refreshSuggestion() {
    draft = suggestHandoffInstructions(shortlist, result?.run_files, result?.response_fields,
      mode.value, window.gameLocale.translate);
    suggestion.hidden = !draft;
    if (!draft) { restoreSuggestion(); return; }
    el("handoff-suggested-mode").textContent = draft.mode === "workbook" ?
      "Return a completed workbook" : "For information only";
    el("handoff-reason").replaceChildren(...draft.reasons.map(text => node("span", text, true)));
    el("handoff-draft").textContent = draft.task;
    const notes = el("handoff-suggested-fields");
    notes.replaceChildren();
    if (draft.notes) notes.append(node("span", "Suggested field"),
      node("span", " · Review / " + workbookCaption(draft.notes), true));
    if (beforeSuggestion) task.value = draft.task;
    showSuggestionActions();
  }
  apply.onclick = () => {
    if (!draft || request || beforeSuggestion) return;
    const addedNotes = Boolean(draft.notes && !noteBox().checked);
    beforeSuggestion = {mode: mode.value, task: task.value, addedNotes};
    mode.value = draft.mode;
    task.value = draft.task;
    if (addedNotes) {
      noteBox().checked = true;
      filterFields();
    }
    showSuggestionActions();
    updateBrief();
    if (draft.mode === "workbook" && !recipient.value.trim()) recipient.focus();
    else task.focus();
  };
  undo.onclick = () => {
    restoreSuggestion();
    refreshSuggestion();
    updateBrief();
    apply.focus();
  };
  function briefIssue(brief) {
    if (!brief) return "";
    if (!brief.task) return "Describe the purpose or requested work.";
    if (brief.mode !== "workbook") return "";
    if (!brief.return_to || !brief.channel) return "Enter who should receive the workbook and how to return it.";
    if (!deadline.validity.valid) return "Choose a valid return date.";
    if (!brief.fields.length) return "Select at least one required workbook field.";
    return "";
  }
  function refreshBrief() {
    const brief = readBrief(), issue = briefIssue(brief);
    instructions.hidden = !result;
    instructions.disabled = Boolean(request);
    el("handoff-separate").hidden = Boolean(brief);
    el("handoff-brief").hidden = !brief;
    el("handoff-return").hidden = brief?.mode !== "workbook";
    const names = [];
    for (const [sheet, columns] of Object.entries(result?.response_fields ?? {})) {
      const captions = Object.keys(columns).filter(key => brief?.fields?.includes(key)).map(key => columns[key]);
      if (captions.length) names.push(sheet + " · " + captions.map(workbookCaption).join(", "));
    }
    el("handoff-required").textContent = names.join(" / ");
    el("handoff-brief-status").textContent = issue;
    return !issue;
  }
  function updateBrief() {
    resetDownload();
    setStatus();
    const valid = refreshBrief();
    create.disabled = Boolean(request) || !result || !selected.size || !valid || !codingCheck().ready;
    projectRecordUi.build.disabled = create.disabled || !projectRecordUi.sameSelection(result?.archive_revision, [...selected]);
  }
  instructions.oninput = instructions.onchange = event => {
    // Searching the list is a view change. Keep the draft and both downloads.
    if (event.target === fieldSearch || event.target === chosenOnly) {
      filterFields();
      return;
    }
    if (fields.contains(event.target)) filterFields();
    if (event.target === mode) {
      const nextMode = mode.value;
      restoreSuggestion();
      mode.value = nextMode;
      refreshSuggestion();
    } else if (event.target === task || event.target === noteBox()) {
      // A manual edit takes ownership. Never rewrite it on a language or shortlist change.
      beforeSuggestion = undefined;
      showSuggestionActions();
    }
    updateBrief();
  };
  function qualificationOverview(records) {
    const overview = node("div");
    overview.className = "handoff-qualification";
    if (records.some(item => !item.scientific_qualification_status || !item.pdbcheck_status)) {
      overview.append(node("strong", "This launcher lacks the current qualification checks. Restart the launcher to load them."));
      return overview;
    }
    overview.append(node("strong", "Qualification of visible records"));
    const panels = [["PDBCheck", "pdbcheck_status"], ["Calibrated bond angles", "calibrated_bond_angle_status"]];
    if (records.some(item => item.computational_review)) panels.push(["Automated screen review", "computational_verdict"]);
    panels.push(["Scientific qualification", "scientific_qualification_status"]);
    for (const [title, field] of panels) {
      const panel = node("div"), totals = new Map();
      panel.append(node("b", title));
      for (const record of records) {
        const status = record[field] || "not_recorded";
        totals.set(status, (totals.get(status) || 0) + 1);
      }
      for (const [status, n] of totals) {
        const line = node("div");
        if (records.length > 1) line.append(node("bdi", n + " · ", true));
        line.append(badge(status));
        panel.append(line);
      }
      if (field === "computational_verdict") {
        const completed = records.filter(item => item.computational_review_status === "reviewed").length;
        const summary = node("div");
        summary.append(node("span", "Records with measurements"), node("bdi", ` ${completed} / ${records.length}`, true));
        panel.append(summary);
        const references = records.filter(item => item.public_reference_status);
        if (references.length) {
          const reference = node("div");
          reference.append(node("span", "Public reference checks"), node("bdi", " " + references.length, true));
          panel.append(reference);
        }
      }
      if (records.length === 1) {
        const [item] = records;
        function metric(label, value) {
          const line = node("div");
          line.append(node("span", label), node("bdi", " " + value, true));
          panel.append(line);
        }
        if (field === "pdbcheck_status" && Number.isFinite(item.pdbcheck_steric)) {
          metric("Steric contacts", item.pdbcheck_steric);
          metric("Tight contacts", item.pdbcheck_tight);
        }
        if (field === "calibrated_bond_angle_status" && Number.isFinite(item.calibrated_bond_angle_measured)) {
          metric("Angles measured", `${item.calibrated_bond_angle_measured} / ${item.calibrated_bond_angle_total}`);
          for (const [label, value] of [
            ["Unmeasurable angles", item.calibrated_bond_angle_unmeasurable],
            ["Angles without a reference", item.calibrated_bond_angle_missing_reference],
            ["Angles missing connectivity", item.calibrated_bond_angle_missing_connectivity],
            ["Components outside coverage", item.calibrated_bond_angle_excluded_components],
          ]) if (value > 0) metric(label, value);
          if (item.calibrated_bond_angle_measured > 0) {
            metric("Outliers", `${item.calibrated_bond_angle_outliers} (|Z| > ${item.calibrated_bond_angle_threshold_sigma})`);
            metric("Local outlier limit", item.calibrated_bond_angle_outlier_limit);
          }
          if (typeof item.calibrated_bond_angle_reference_match === "boolean") {
            panel.append(node("div", item.calibrated_bond_angle_reference_match ? "Matched 2025.11 reference" : "Angle reference mismatch"));
          }
        }
        if (field === "computational_verdict" && item.computational_review) {
          metric("Measurement sets", item.computational_measurement_sets);
          const reference = item.computational_review.public_target_reference;
          if (reference) {
            if (reference.deposited_accessions?.length) metric("Deposited accession", reference.deposited_accessions.join(", "));
            if (reference.sifts_accession) metric("RCSB SIFTS accession", reference.sifts_accession);
            panel.append(node("div", reference.status === "alternate_mapping" ? "Different accessions require review." :
              reference.status === "reference_mapping" ? "Reference mapping only" : "Public mapping unresolved"));
          }
        }
        if (field === "scientific_qualification_status") {
          if (Number.isFinite(item.target_interface_intended_pairs)) {
            metric("Intended target accession", item.target_interface_accession);
            metric("Intended target atom pairs at 4 Å", item.target_interface_intended_pairs);
            metric("Fusion carrier atom pairs at 4 Å", item.target_interface_carrier_pairs);
          }
        }
      }
      overview.append(panel);
    }
    // Count each affected record once per cause across the full filter, including
    // other pages. A record can be missing evidence for more than one criterion.
    const causes = new Map();
    for (const item of records) {
      const codes = (item.scientific_qualification_blockers || "").split("\n").filter(Boolean);
      for (const blocker of new Set(codes)) {
        const reason = causes.get(blocker) || {
          ...item.blocker_explanations?.find(record => record.blocker === blocker), blocker,
        };
        if (records.length > 1) reason.affected = (reason.affected || 0) + 1;
        causes.set(blocker, reason);
      }
    }
    const reasons = [...causes.values()].sort((a, b) => (b.affected || 0) - (a.affected || 0));
    overview.append(...reasonList(reasons, "Scientific qualification blockers"));
    return overview;
  }
  function refreshControls() {
    const busy = Boolean(request), rows = result?.candidates ?? [];
    lookup.disabled = busy;
    review.disabled = busy || !Number(el("pdf-create").dataset.selected);
    projectRecordUi.acquire.disabled = review.disabled;
    review.textContent = request?.kind === "preview" ? "Reviewing saved candidates…" : "Review handoff candidates";
    passers.disabled = busy || !rows.some(item => item.suggested && item.selectable && !selected.has(item.candidate_id));
    clear.disabled = busy || !selected.size;
    codingPreflight.disabled = busy || !codingInput();
    codingPreflight.textContent = request?.kind === "preflight" ? "Checking coding inserts…" : "Check coding inserts";
    create.disabled = !refreshBrief() || busy || !result || !selected.size || !codingCheck().ready;
    projectRecordUi.build.disabled = create.disabled || !projectRecordUi.sameSelection(result?.archive_revision, [...selected]);
    create.textContent = request?.kind === "export" ? "Creating Wet Lab Handoff package…" : "Create Wet Lab Handoff package";
    for (const [item, box] of boxes) {
      box.checked = selected.has(item.candidate_id);
      box.disabled = busy || !item.selectable;
    }
    count.replaceChildren();
    if (result) {
      const { total, suggested, incomplete, blocked } = result.counts;
      let outside = selected.size;
      for (const item of matches) if (selected.has(item.candidate_id)) outside--;
      for (const text of [
        selected.size === 1 ? "1 selected candidate" : `${selected.size} selected candidates`,
        matches.length === 1 ? "1 visible record" : `${matches.length} visible records`,
        suggested === 1 ? "1 suggested passer" : `${suggested} suggested passers`,
        incomplete === 1 ? "1 incomplete record" : `${incomplete} incomplete records`,
        blocked === 1 ? "1 blocked design" : `${blocked} blocked designs`,
        total === 1 ? "1 total candidate" : `${total} total candidates`,
      ]) count.append(node("span", text));
      if (outside) count.append(node("span", outside + " selected outside the filter"));
      if (qualificationPanel) count.append(qualificationPanel);
    }
  }
  function cancelRequest() {
    request?.controller.abort();
    request = undefined;
  }
  function resetReview(message = "") {
    cancelRequest();
    result = undefined;
    selected.clear();
    checkedCoding = undefined;
    projectRecordUi.acquireStatus.textContent = "";
    projectRecordUi.invalidate(undefined);
    byId.clear();
    boxes.clear();
    matches = [];
    qualificationPanel = undefined;
    clearFilters();
    run.length = 1;
    filters.hidden = el("handoff-no-match").hidden = el("handoff-pages").hidden = true;
    updateSummary();
    table.replaceChildren();
    wrap.hidden = true;
    resetDownload();
    renderCodingCheck();
    setStatus(message);
    refreshControls();
  }
  function clearFilters() {
    search.value = run.value = selection.value = "";
    incomplete.checked = missing.checked = false;
    start = 0;
  }
  function prepareFilters(view) {
    for (const id of result.runs) {
      const files = result.run_files?.[id];
      const option = node("option", [files?.name, files?.target, id].filter(Boolean).join(" · "), true);
      option.value = id;
      run.append(option);
    }
    for (const [order, item] of result.candidates.entries()) {
      item.order = order;
      byId.set(item.candidate_id, item);
      item.searchText = fold([item.candidate_id, item.example_id, item.run_id, item.original_run_id,
        item.original_run_name, item.disease, item.target, item.entry_id, item.target_chain, item.original_structure].join(" "));
    }
    filters.hidden = !result.candidates.length;
    if (view) {
      search.value = view.search;
      run.value = view.run;
      selection.value = view.selection;
      incomplete.checked = view.incomplete;
      missing.checked = view.missing;
      start = view.start;
    }
    applyFilters();
  }
  function applyFilters() {
    if (!result) return;
    const terms = fold(search.value.trim()).split(/\s+/).filter(Boolean);
    const runId = run.value, kind = selection.value;
    const onlyIncomplete = incomplete.checked, onlyMissing = missing.checked;
    matches = result.candidates.filter(item => {
      if (runId && runId !== item.run_id) return false;
      if (kind === "selected" && !selected.has(item.candidate_id)) return false;
      if (kind === "unselected" && selected.has(item.candidate_id)) return false;
      if (kind === "blocked" && item.selectable) return false;
      if (onlyIncomplete && item.completeness !== "incomplete") return false;
      if (onlyMissing && !item.missing_files?.length && !result.run_files?.[item.run_id]?.missing.length) return false;
      return terms.every(term => item.searchText.includes(term));
    });
    qualificationPanel = matches.length ? qualificationOverview(matches) : undefined;
    if (start >= matches.length) start = Math.max(0, Math.ceil(matches.length / pageSize) - 1) * pageSize;
    render();
  }
  function selectionChanged() {
    if (selected.size) needsSelection = false;
    projectRecordUi.invalidate(result?.archive_revision, [...selected]);
    invalidateCodingCheck();
    resetDownload();
    setStatus();
    updateSummary();
    if (selection.value === "selected" || selection.value === "unselected") applyFilters();
    else refreshControls();
  }
  search.oninput = run.onchange = selection.onchange = incomplete.onchange = missing.onchange = () => {
    start = 0;
    applyFilters();
  };
  el("handoff-reset").onclick = () => { clearFilters(); applyFilters(); };
  previous.onclick = () => { start -= pageSize; render(); };
  next.onclick = () => { start += pageSize; render(); };
  function render() {
    el("handoff-no-match").hidden = !result.candidates.length || Boolean(matches.length);
    el("handoff-pages").hidden = matches.length <= pageSize;
    previous.disabled = !start;
    next.disabled = start + pageSize >= matches.length;
    el("handoff-page").textContent = `Page ${start / pageSize + 1} of ${Math.ceil(matches.length / pageSize)}`;
    wrap.hidden = !matches.length;
    wrap.scrollTop = 0;
    const old = new Map(boxes);
    boxes.clear();
    const rows = [];
    for (const item of matches.slice(start, start + pageSize)) {
      if (old.has(item)) {
        const box = old.get(item);
        boxes.set(item, box);
        rows.push(box.closest("tr"));
        continue;
      }
      const row = node("tr");
      row.dataset.blocked = String(!item.selectable);
      const box = node("input");
      box.type = "checkbox";
      box.value = item.candidate_id;
      box.setAttribute("aria-label", "Include candidate " + item.candidate_id);
      box.disabled = !item.selectable;
      box.addEventListener("change", () => {
        if (box.checked) selected.add(item.candidate_id);
        else selected.delete(item.candidate_id);
        selectionChanged();
      });
      boxes.set(item, box);
      addCell(row, box);
      addCell(row, node("strong", item.example_id, true), node("small", item.original_run_name, true),
        node("small", item.candidate_id, true));
      const targetCell = addCell(row, node("strong", item.target || item.entry_id || "Not recorded", Boolean(item.target || item.entry_id)),
        node("small", item.disease, true), node("small", [item.entry_id, item.target_chain].filter(Boolean).join(" / "), true));
      if (item.target_interface_status === "carrier_contact_only") {
        targetCell.append(badge("fail", "Carrier-only contact at 4 Å"));
      } else if (item.target_interface_status) {
        const interfaceLabels = {
          intended_contact_observed: "Intended target contact observed",
          unmapped_contacts: "Unmapped target contacts",
          no_contacts_at_4_angstrom: "No heavy-atom contacts at 4 Å",
          no_intended_contact: "No intended target contact at 4 Å",
          unresolved: "Target interface attribution unresolved",
        };
        targetCell.append(node("small", interfaceLabels[item.target_interface_status] ?? "Target interface attribution unresolved"));
      }
      addCell(row, node("span", item.modality || "Not recorded"), node("small", item.designed_chains, true),
        ...productionQC(item), detail("Molecular components", item.components));
      const identity = {verified: "Verified identity", blocked: "Blocked candidate"}[item.identity_status];
      addCell(row, badge(item.identity_status, identity), node("small", item.identity_basis, true),
        node("small", item.identity_blocker, true));
      const metricCell = addCell(row);
      for (const metric of item.metrics) {
        metricCell.append(badge(metric.status), node("small", metric.source, true));
        if (metric.blocker) metricCell.append(node("small", metric.blocker, true));
      }
      metricCell.append(detail("Recorded generation and evaluation metrics", item.metrics));
      const refoldCell = addCell(row, badge(item.refold_status));
      for (const method of item.refolds) {
        const verdict = node("div");
        verdict.append(node("span", method.method + " ", true), badge(method.verdict));
        refoldCell.append(verdict);
      }
      refoldCell.append(detail("Refold measurements and criteria", item.refolds));
      const screenCell = addCell(row, badge(item.screen_status), detail("Screening records and method evidence", [
        ...item.evidence, ...(result.run_evidence?.[item.run_id] ?? []),
      ]));
      if (item.computational_review) {
        const line = node("div");
        line.append(node("span", "Automated screen review"), node("bdi", " · ", true), badge(item.computational_verdict));
        screenCell.append(line, detail("Candidate measurements and sources", item.computational_review));
        if (item.computational_review.public_target_reference) {
          screenCell.append(detail("Public target reference", item.computational_review.public_target_reference));
        }
      }
      if (item.pdbcheck_status) {
        const line = node("div");
        line.append(node("span", "PDBCheck · ", true), badge(item.pdbcheck_status));
        screenCell.append(line);
      }
      if (item.calibrated_bond_angle_status === "pass" || item.calibrated_bond_angle_status === "fail") {
        screenCell.append(badge(item.calibrated_bond_angle_status,
          item.calibrated_bond_angle_status === "pass" ? "Calibrated bond-angle criterion passed" : "Calibrated bond-angle criterion failed"));
      } else if (item.calibrated_bond_angle_status === "unresolved") {
        screenCell.append(badge("unresolved", "Calibrated bond-angle criterion unresolved"));
      }
      const statusCode = item.experimental.status;
      const experimentCell = addCell(row, node("span", item.experimental.scope),
        node("small", statusCode === "not_recorded" ? "Not recorded" : statusCode, statusCode !== "not_recorded"),
        detail("Recorded experimental evidence", item.experimental));
      if (item.experimental_review_status && item.experimental_review_status !== "not_recorded") {
        const reviewLabels = {pass: "Experimental criterion passed", fail: "Experimental criterion failed",
          unresolved: "Experimental review unresolved"};
        experimentCell.append(badge(item.experimental_review_status, reviewLabels[item.experimental_review_status]));
        if (item.experimental_review_id) experimentCell.append(detail("Recorded experimental review", item.experimental_review));
      }
      const completeness = addCell(row, badge(item.completeness));
      const qualification = node("div");
      if (item.scientific_qualification_status === "verified_fail") {
        qualification.append(badge("fail", "Scientific qualification failed"));
      } else if (item.scientific_qualification_status === "verified_pass") {
        qualification.append(badge("pass", "Documented criteria passed"));
      } else if (item.scientific_qualification_status === "incomplete") {
        qualification.append(badge("incomplete", "Scientific qualification incomplete"));
      }
      if (qualification.childElementCount) completeness.append(qualification);
      if (item.scientific_qualification_blockers) {
        const codes = item.scientific_qualification_blockers.split("\n").filter(Boolean);
        completeness.append(...blockerDetails(item, "Scientific qualification blockers", codes));
      }
      if (item.gaps.length) completeness.append(detail("Evidence gaps", item.gaps.join("\n")));
      completeness.append(...blockerDetails(item));
      const absent = [...(result.run_files?.[item.run_id]?.missing ?? []), ...(item.missing_files ?? [])];
      if (absent.length) completeness.append(detail("Missing or unavailable files", absent.join("\n")));
      completeness.append(detail("Proposed package files", { design: item.selectable ? item.design_file : null,
        inputs: item.available_inputs, refolds: item.artifacts, components: item.components.map(component => ({
          chain: component.chain, sequence: component.sequence_file, production_sequence: component.tagged_sequence_file,
          coding_dna: component.coding_sequence_file, coding_genbank: component.coding_genbank_file,
          cloning_plan: component.cloning_plan_file,
          chemistry: component.chemistry_file,
        })) }));
      rows.push(row);
    }
    window.gameRecords.showRows(table, rows);
    refreshControls();
  }
  async function post(path, data, current) {
    const response = await fetch(path, {
      method: "POST", headers: { "Content-Type": "application/json", "X-Game-UI": "1" },
      body: JSON.stringify(data), signal: current.controller.signal,
    });
    if (!response.ok) {
      const error = new Error((await response.json()).error || "The wet lab handoff could not be prepared.");
      error.status = response.status;
      throw error;
    }
    return response;
  }
  function sameDesign(previous, fresh) {
    return fresh?.selectable && Boolean(previous.decoded_design_sha256) &&
      ["run_id", "decoded_design_sha256", "entry_id", "target", "target_chain", "designed_chains"].every(
        field => previous[field] === fresh[field]);
  }
  async function readReview({acquire = false, refresh = false} = {}) {
    const { runs } = settings();
    if (request || !runs.length) return;
    const prior = acquire || refresh ? [...selected].map(id => byId.get(id)) : [];
    const populate = acquire || (refresh && projectRecordUi.sameSelection(result.archive_revision, [...selected]));
    const view = acquire && result && {
      search: search.value, run: run.value, selection: selection.value,
      incomplete: incomplete.checked, missing: missing.checked, start,
    };
    // A failed refresh must never turn a previously narrowed selection into an
    // implicit request for every candidate on the next acquisition.
    if (prior.length) needsSelection = true;
    resetReview();
    const current = request = { kind: "preview", controller: new AbortController() };
    if (populate) projectRecordUi.acquireStatus.textContent = "Acquiring saved workflow data…";
    setStatus("Reading saved designs and recorded evidence…");
    refreshControls();
    try {
      const data = { runs };
      if (lookup.checked) data.lookup_missing_references = true;
      const response = await post("/api/wet-lab-handoff/preview", data, current);
      const value = await response.json();
      if (request !== current) return;
      if (value.runs.length !== runs.length || !runs.every(id => value.runs.includes(id))) {
        throw new Error("Saved workflow data could not be acquired. Review the selected runs again.");
      }
      result = value;
      prepareFields();
      prepareFilters(view);
      if (prior.length && prior.every(item => sameDesign(item, byId.get(item.candidate_id)))) {
        for (const item of prior) selected.add(item.candidate_id);
      } else if (needsSelection) {
        clearFilters();
        applyFilters();
        const message = "The saved shortlist could not be confirmed. Select the candidates again before acquiring.";
        projectRecordUi.acquireStatus.textContent = message;
        setStatus(message, true);
        return;
      } else if (acquire) {
        for (const item of value.candidates) if (item.selectable) selected.add(item.candidate_id);
      }
      if (selected.size) selectionChanged();
      if (populate) projectRecordUi.populate(value, value.candidates.filter(item => selected.has(item.candidate_id)));
      setStatus(value.candidates.length ? "Review the candidate evidence and choose molecules to include." : "No generated candidates were found in the selected runs.");
    } catch (error) {
      if (request !== current) return;
      if (populate) projectRecordUi.acquireStatus.textContent = "Saved workflow data could not be acquired. Review the selected runs again.";
      setStatus(error.message || "The candidate review could not be prepared.", true);
    } finally {
      if (request === current) { request = undefined; refreshControls(); }
    }
  }
  review.onclick = () => readReview();
  lookup.onchange = () => result && readReview({refresh: true});
  codingPreflight.onclick = async () => {
    const data = codingInput();
    if (!data || request) return;
    const key = codingPreflightKey(data);
    const current = request = {kind: "preflight", key, controller: new AbortController()};
    checkedCoding = undefined;
    renderCodingCheck();
    setStatus("Checking coding inserts against the selected host and DNA motifs…");
    refreshControls();
    try {
      if (lookup.checked) data.lookup_missing_references = true;
      const response = await post("/api/wet-lab-handoff/preflight", data, current);
      const value = await response.json();
      if (request !== current) return;
      const checked = {key, result: value};
      if (!codingPreflightState(checked, codingInput()).current) {
        throw new Error("The coding check no longer matches this shortlist and its settings. Check again.");
      }
      checkedCoding = checked;
      renderCodingCheck();
      setStatus(value.blocked_count ? "Some coding inserts need review before the ZIP can be created." :
        "Coding check complete. This does not confirm vendor acceptance.", Boolean(value.blocked_count));
    } catch (error) {
      if (request !== current) return;
      if (error.status === 409 || error.status === 404) resetReview();
      setStatus(error.message || "The coding check could not be completed.", true);
    } finally {
      if (request === current) { request = undefined; refreshControls(); }
    }
  };
  function acquireProject() { return readReview({acquire: true}); }
  passers.onclick = () => {
    if (!result || request) return;
    for (const item of result.candidates) if (item.suggested && item.selectable) selected.add(item.candidate_id);
    selectionChanged();
  };
  clear.onclick = () => {
    selected.clear();
    selectionChanged();
  };
  create.onclick = async () => {
    if (!result || request || !selected.size) return;
    if (!codingCheck().ready) {
      setStatus("Check coding inserts for the current shortlist and settings before creating the ZIP.", true);
      return;
    }
    const brief = readBrief();
    if (briefIssue(brief)) { updateBrief(); return; }
    const excluded = parseCodingExcludedSites(codingExcludedSites.value);
    if (excluded.error) {
      codingExcludedSites.setAttribute("aria-invalid", "true");
      setStatus(excluded.error, true);
      codingExcludedSites.focus();
      return;
    }
    const data = { ...settings(), candidates: [...selected], archive_revision: result.archive_revision,
      coding_host: codingHost.value, coding_excluded_sites: excluded.sites };
    if (lookup.checked) data.lookup_missing_references = true;
    if (brief) data.brief = brief;
    const current = request = { kind: "export", controller: new AbortController() };
    resetDownload();
    if (projectRecordUi.sameSelection(data.archive_revision, data.candidates)) {
      projectRecordUi.acquireStatus.textContent = "Creating and verifying the package…";
    }
    setStatus("Building the shortlist, printable summary and full generation report…");
    refreshControls();
    try {
      const response = await post("/api/wet-lab-handoff", data, current);
      const zip = await response.blob();
      if (request !== current) return;
      if (zip.type !== "application/zip") throw new Error("No wet lab handoff ZIP received.");
      const header = response.headers.get("X-Handoff-Inventory");
      const cover = response.headers.get("X-Handoff-Note");
      const checksum = response.headers.get("X-Handoff-Checksum");
      const receipt = await handoffReceipt(zip, header, current.controller.signal);
      if (request !== current) return;
      if ((header !== null || checksum !== null) && !receipt) {
        throw new Error("The wet lab handoff archive inventory could not be verified.");
      }
      // Older launchers and insecure browser contexts can still offer the
      // download, but cannot earn a verified badge without a byte check.
      const canCheck = checksum !== null && Boolean(globalThis.crypto?.subtle);
      if (canCheck && !await handoffTransferMatches(zip, header, cover, checksum, current.controller.signal)) {
        throw new Error("The wet lab handoff archive inventory could not be verified.");
      }
      if (request !== current) return;
      const submission = await submissionNote(zip, cover);
      if (request !== current) return;
      if (submission) {
        noteDownload.href = noteURL = URL.createObjectURL(submission.file);
        noteDownload.hreflang = message.lang = data.language;
        message.value = submission.text;
        note.hidden = false;
      }
      download.href = zipURL = URL.createObjectURL(zip);
      download.hreflang = data.language;
      download.hidden = false;
      const verified = projectRecordUi.verify(data.archive_revision, data.candidates, canCheck ? receipt : null, zipURL);
      setStatus("Wet Lab Handoff package ready · " + Math.ceil(zip.size / 1024) + " KiB");
      if (!el("pdf").hidden) (verified ? projectRecordUi.verifiedDownload : download).focus();
    } catch (error) {
      if (request !== current) return;
      if (error.status === 409 || error.status === 404) resetReview();
      if (projectRecordUi.sameSelection(data.archive_revision, data.candidates)) {
        projectRecordUi.acquireStatus.textContent = error.message || "The wet lab handoff could not be prepared.";
      }
      setStatus(error.message || "The wet lab handoff could not be prepared.", true);
    } finally {
      if (request === current) { request = undefined; refreshControls(); }
    }
  };
  codingHost.onchange = () => {
    if (request?.kind === "export") cancelRequest();
    invalidateCodingCheck();
    resetDownload();
    const error = parseCodingExcludedSites(codingExcludedSites.value).error;
    setStatus(error, Boolean(error));
    refreshControls();
  };
  codingExcludedSites.oninput = codingExcludedSites.onchange = () => {
    if (request?.kind === "export") cancelRequest();
    invalidateCodingCheck();
    resetDownload();
    const error = parseCodingExcludedSites(codingExcludedSites.value).error;
    if (error) codingExcludedSites.setAttribute("aria-invalid", "true");
    else codingExcludedSites.removeAttribute("aria-invalid");
    setStatus(error, Boolean(error));
    refreshControls();
  };
  function runsChanged() {
    const hadReview = Boolean(result || request);
    needsSelection = false;
    lookup.checked = false;
    // A different set of runs must never inherit another recipient's destination.
    beforeSuggestion = undefined;
    mode.value = task.value = recipient.value = channel.value = deadline.value = extras.value = "";
    fields.replaceChildren();
    resetReview(hadReview ? "Review handoff candidates for the current saved runs." : "");
  }
  window.addEventListener("game-pdf-runs", runsChanged);
  window.addEventListener("game-saved-archive", runsChanged);
  window.addEventListener("game-language-change", () => {
    // Detached summary rows missed this translation pass.
    summaries = new WeakMap();
    for (const field of fields.querySelectorAll("[data-workbook-caption]")) {
      field.textContent = workbookCaption(field.dataset.workbookCaption);
    }
    if (result) filterFields();
    const previousTask = task.value;
    refreshSuggestion();
    if (task.value !== previousTask) {
      if (request?.kind === "export") cancelRequest();
      resetDownload();
      setStatus();
      refreshControls();
    } else refreshBrief();
  });
  window.addEventListener("game-pdf-options", () => {
    if (request?.kind === "export") cancelRequest();
    if (request?.kind === "preflight" && request.key !== codingPreflightKey(codingInput())) cancelRequest();
    if (checkedCoding && !codingCheck().current) invalidateCodingCheck();
    if (zipURL) setStatus("");
    resetDownload();
    refreshControls();
  });
  window.addEventListener("pagehide", () => { cancelRequest(); resetDownload(); });
  refreshControls();
};
