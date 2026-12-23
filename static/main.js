const $ = (id) => document.getElementById(id);
const esc = (s) =>
  String(s ?? "")
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;")
    .replaceAll("'", "&#39;");
const icon = (n) => '<i data-lucide="' + n + '"></i>';
const icons = () => lucide.createIcons();
const fmt = (n) => n.toLocaleString("en-US");
let sets = [],
  ds,
  result,
  historyQ = [],
  token = 0,
  browser = null;
const demos = {
  "hg002-v3": "HG002 reads",
  "clinvar-v3": "ClinVar examples",
  "repeats-v3": "STR examples",
};
const isDemo = () => ds.id in demos;
const switchSet = (id) => {
  $("dataset").value = id;
  change();
};
function demoNav() {
  if (!isDemo()) return "";
  return (
    '<div class="demos"><small>OTHER PUBLIC EXAMPLES</small>' +
    Object.entries(demos)
      .filter(([k]) => k !== ds.id)
      .map(
        ([k, v]) =>
          '<button class="link" data-demo="' + k + '">' + v + " ↗</button>",
      )
      .join("") +
    "</div>"
  );
}
document.addEventListener("click", (e) => {
  const b = e.target.closest("[data-demo]");
  if (b) switchSet(b.dataset.demo);
});
async function api(path, data, method = data ? "POST" : "GET") {
  const opts = { method, body: data, headers: { "X-Variant-Glance": "local" } };
  if (data && !(data instanceof FormData)) {
    opts.headers["Content-Type"] = "application/json";
    opts.body = JSON.stringify(data);
  }
  const res = await fetch("/api/" + path, opts);
  if (!res.ok) {
    const detail = (await res.json().catch(() => ({}))).detail;
    throw Error(
      typeof detail === "string"
        ? detail
        : "Request failed. Check the input and try again.",
    );
  }
  return res.json();
}
const clock = (s) =>
  Math.floor(s / 60) + ":" + String(Math.floor(s % 60)).padStart(2, "0");
// Uploads use XMLHttpRequest because fetch does not report bytes sent.
function send(path, data) {
  const job = crypto.randomUUID().replaceAll("-", ""),
    began = Date.now(),
    box = $("progress"),
    bar = box.querySelector("progress");
  let state = { stage: "Uploading", fraction: 0 },
    sent = false,
    polling = false;
  const paint = () => {
    const { stage, fraction } = state,
      known = typeof fraction === "number";
    if (box.querySelector("b").textContent !== stage)
      box.querySelector("b").textContent = stage;
    box.querySelector("span").textContent = known
      ? Math.floor(Math.min(fraction, 1) * 100) + "%"
      : "";
    if (known) bar.value = fraction;
    else bar.removeAttribute("value");
    box.querySelector("p").textContent =
      "Elapsed " +
      clock((Date.now() - began) / 1000) +
      " · Keep this tab open. Large files can take several minutes.";
  };
  const timer = setInterval(async () => {
    paint();
    if (!sent || polling) return;
    polling = true;
    const next = await api("progress/" + job).catch(() => ({}));
    if (next.stage) state = next;
    polling = false;
  }, 500);
  paint();
  return new Promise((resolve, reject) => {
    const xhr = new XMLHttpRequest();
    xhr.open("POST", "/api/" + path);
    xhr.setRequestHeader("X-Variant-Glance", "local");
    xhr.setRequestHeader("X-Job", job);
    xhr.responseType = "json";
    xhr.upload.onprogress = (e) => {
      if (e.lengthComputable) state.fraction = e.loaded / e.total;
    };
    xhr.upload.onload = () => {
      sent = true;
      state = { stage: "Preparing", fraction: null };
    };
    xhr.onload = () => {
      if (xhr.status === 200) return resolve(xhr.response);
      const detail = xhr.response?.detail;
      reject(
        Error(
          typeof detail === "string"
            ? detail
            : "Request failed. Check the input and try again.",
        ),
      );
    };
    xhr.onerror = () =>
      reject(Error("Connection lost. Check that VariantGlance is running."));
    xhr.send(data);
  }).finally(() => clearInterval(timer));
}
async function load(id = "hg002-v3") {
  sets = await api("datasets");
  $("dataset").innerHTML = sets
    .map(
      (d) =>
        '<option value="' +
        d.id +
        '">' +
        esc(d.sample ? d.sample + " · " + d.name : d.name) +
        "</option>",
    )
    .join("");
  $("dataset").value = id;
  change();
}
function change() {
  ds = sets.find((d) => d.id === $("dataset").value);
  $("demo").hidden = !isDemo();
  $("assembly").innerHTML = icon("dna") + esc(ds.assembly);
  $("bam").innerHTML = icon("align-left") + (ds.bam ? "BAM indexed" : "No BAM");
  start();
}
function start() {
  historyQ = [];
  $("ask").value = "";
  const hints = [];
  if (!ds.sites && !ds.strs && ds.schema >= 3)
    hints.push(["git-compare", "Show compound het SNV or SV pairs"]);
  if (ds.id === "repeats-v3" || (ds.strs && !ds.impacts))
    hints.push(
      ["repeat", "Show all STRs"],
      ["list-filter", "STRs with more than 10 repeats"],
    );
  if (ds.id === "repeats-v3")
    hints.push(["dna", "Show CAG repeats"], ["scan-line", "Show SVs and STRs"]);
  if (ds.id === "hg002-v3" || (!ds.sites && ds.svs && !ds.strs))
    hints.push(
      ["scan-line", "Show all structural variants"],
      ["dna", "Genes with a heterozygous SNV and a deletion"],
    );
  if (ds.classified && ds.id !== "hg002-v3")
    hints.push(["book-open", "Show pathogenic or likely pathogenic variants"]);
  if (ds.trio) hints.push(["git-merge", "Show de novo variants"]);
  if (ds.frequencies && ds.impacts)
    hints.push(["list-filter", "Show rare HIGH or MODERATE impact variants"]);
  if (ds.impacts)
    hints.push([
      "list-filter",
      ds.id === "hg002-v3"
        ? "Show moderate impact variants"
        : "Show HIGH or MODERATE impact variants",
    ]);
  if (ds.id === "clinvar-v3")
    hints.push(
      ["scan-line", "Show pathogenic deletions"],
      ["dna", "Show missense variants"],
    );
  if (!isDemo() && ds.strs && ds.impacts)
    hints.push(["repeat", "Show all STRs"]);
  if (!hints.length)
    hints.push(
      ["search", "Show all SNVs"],
      ["scan-line", "Show all structural variants"],
    );
  const intro =
    ds.id === "clinvar-v3"
      ? "Public ClinVar sites with SnpEff annotations. These sites have no sample genotypes."
      : ds.id === "repeats-v3"
        ? "Public HG002 calls from the GRCh38 tandem repeat benchmark. Counts come from TRF."
        : ds.schema === 1
          ? "Legacy index. Reimport your original files to search annotations and repeats."
          : "Search " +
            esc(ds.sample || "this dataset") +
            " by gene, variant type or annotation. Use a follow-up to narrow results.";
  $("messages").innerHTML =
    '<div class="avatar">' +
    icon("dna") +
    "</div><h3>What would you like to find?</h3><p>" +
    intro +
    "</p><small>TRY A LOOKUP</small>" +
    hints
      .map(
        ([i, t]) =>
          '<button class="suggest">' +
          icon(i) +
          "<span>" +
          t +
          "</span>" +
          icon("arrow-up-right") +
          "</button>",
      )
      .join("") +
    demoNav();
  document
    .querySelectorAll(".suggest")
    .forEach((b) => (b.onclick = () => ask(b.textContent)));
  icons();
  if (initial === "pairs" && ds.id === "hg002-v3" && !window.pairDemoLoaded) {
    window.pairDemoLoaded = true;
    ask("Show compound het SNV or SV pairs");
  } else search(["All variants"], 0, "variants");
}
function message(html, cls) {
  const el = document.createElement("div");
  el.className = cls;
  el.innerHTML = html;
  $("messages").append(el);
  $("messages").scrollTop = $("messages").scrollHeight;
  return el;
}
async function ask(q) {
  if (!q.trim()) return;
  if (historyQ.length >= 16) {
    message(
      "Start a new chat to continue after 16 consecutive filters.",
      "reply error",
    );
    return;
  }
  if ($("messages").querySelector("h3")) $("messages").replaceChildren();
  $("ask").value = "";
  message(esc(q), "bubble");
  const reply = message("Searching locally…", "reply");
  await search([...historyQ, q], 0, null, reply);
}
function blank(text, busy = false) {
  result = null;
  $("chart").replaceChildren();
  $("quick").replaceChildren();
  $("table").innerHTML = '<div class="empty">' +
    esc(text) +
    (busy ? '<progress aria-label="Searching"></progress>' : "") +
    "</div>";
  for (const id of ["range", "filters", "total"]) $(id).textContent = "";
  for (const id of ["prev", "next", "variants", "genes"]) $(id).disabled = true;
}
async function search(q, offset = 0, view = null, reply = null) {
  const turn = ++token;
  blank("Searching locally…", true);
  $("compose").querySelector("button").disabled = true;
  try {
    const data = await api(ds.id + "/search", { history: q, offset, view });
    if (turn !== token) return;
    result = data;
    historyQ = data.follow ? q : q.slice(-1);
    render();
    if (reply) {
      reply.innerHTML =
        "<b>" +
        fmt(data.total) +
        (data.view === "pairs"
          ? data.total === 1
            ? " candidate pair"
            : " candidate pairs"
          : data.total === 1
            ? " variant"
            : " variants") +
        " · " +
        fmt(data.genes) +
        (data.genes === 1 ? " gene" : " genes") +
        "</b>" +
        esc(data.labels.join(" · ")) +
        "<br><button>View results ↘</button>";
      reply.querySelector("button").onclick = async () => {
        await search(q, 0, data.view);
        $("resultTitle").scrollIntoView({ behavior: "smooth" });
      };
    }
  } catch (e) {
    if (turn !== token) return;
    blank("Search unavailable. No results displayed.");
    if (reply) {
      reply.textContent =
        e.message + " Follow-ups use the last successful lookup.";
      reply.classList.add("error");
    } else $("table").textContent = e.message;
  } finally {
    if (turn === token) {
      $("compose").querySelector("button").disabled = false;
      if (reply) $("messages").scrollTop = $("messages").scrollHeight;
      else if ($("messages").querySelector("h3")) $("messages").scrollTop = 0;
    }
  }
}
const tag = (k) => '<span class="tag ' + esc(k) + '">' + esc(k) + "</span>";
const contig = (c) => ds.names?.[c] ?? "chr" + c;
const locus = (r) => esc(contig(r.chrom)) + ":" + fmt(r.pos);
const primary = [
  ...Array.from({ length: 22 }, (_, i) => String(i + 1)),
  "X",
  "Y",
];
const links = (r) =>
  r.clin
    ? r.clin
        .split(",")
        .map(
          (v) =>
            '<a target="_blank" rel="noopener noreferrer" title="Open ClinVar at NCBI" href="https://www.ncbi.nlm.nih.gov/clinvar/variation/' +
            encodeURIComponent(v) +
            '/">' +
            esc(v) +
            icon("arrow-up-right") +
            "</a>",
        )
        .join(" ")
    : "—";
const percent = (n) => +(n * 100).toPrecision(3) + "%";
const present = (n) => n !== null && n !== undefined;
const parentage = { inconsistent: "Mendelian error", unknown: "origin unknown" };
function measures(r) {
  return [
    present(r.dp) && "DP " + r.dp,
    present(r.gq) && "GQ " + r.gq,
    present(r.vaf) && "AF " + percent(r.vaf),
  ]
    .filter(Boolean)
    .map(esc)
    .join(" · ");
}
const genotype = (r) =>
  esc(r.gt || "—") +
  (r.origin ? " · " + esc(parentage[r.origin] || r.origin) : "");
function significance(r) {
  const style = [
    "Pathogenic",
    "Likely pathogenic",
    "Pathogenic/Likely pathogenic",
  ].includes(r.category)
    ? "plp"
    : r.category === "Conflicting"
      ? "conflict"
      : "";
  return (
    (r.clnsig
      ? '<span title="' +
        esc(r.clnsig) +
        '" class="significance ' +
        style +
        '">' +
        esc(r.clnsig) +
        "</span>"
      : "") + (r.clin ? links(r) : r.clnsig ? "" : "—")
  );
}
function impact(r, f) {
  const effects = r.effects.filter(
    ([, source, level, effect]) =>
      (!f.annotation || source === f.annotation) &&
      (!f.impact || f.impact.includes(level)) &&
      (!f.consequence ||
        effect
          .split("&")
          .some((x) =>
            f.consequence === "splice site"
              ? ["splice_donor_variant", "splice_acceptor_variant"].includes(x)
              : x.startsWith(f.consequence.replaceAll(" ", "_")),
          )),
  );
  const levels = [...new Set(effects.map((a) => a[2]).filter(Boolean))];
  const types = [...new Set(effects.map((a) => a[3]).filter(Boolean))];
  if (!effects.length) return "—";
  return (
    '<div class="levels">' +
    levels.map(tag).join(" ") +
    '</div><span class="minor" title="' +
    esc(types.join(", ")) +
    '">' +
    esc((types[0] || "").replaceAll("_", " ").replaceAll("&", " · ")) +
    (types.length > 1 ? " +" + (types.length - 1) : "") +
    "</span>"
  );
}
function annotations(r) {
  if (!r.kind)
    return (
      "<p>" +
      r.strs +
      " STRs · " +
      r.classified +
      " with CLNSIG · " +
      r.plp +
      " pathogenic or likely pathogenic calls</p>"
    );
  const clin =
    r.clnsig || r.clin || r.review || r.conditions
      ? "<h3>ClinVar</h3>" +
        significance(r) +
        (r.review ? "<p>Review status · " + esc(r.review) + "</p>" : "") +
        (r.conditions
          ? "<p>Reported conditions · " +
            esc(r.conditions.replaceAll("|", " · ")) +
            "</p>"
          : "")
      : "";
  const repeat = r.repeat_data
    ? "<h3>Tandem repeat</h3><p>" +
      esc(r.motif || "Motif unavailable") +
      " · " +
      esc(r.repeat_label || "Count unavailable") +
      "</p><p>" +
      Object.entries(r.repeat_data)
        .map(([key, val]) => esc(key) + " = " + esc(val))
        .join(" · ") +
      "</p>"
    : "";
  const effects = r.effects.length
    ? "<h3>Transcript annotations · " +
      r.effects.length +
      '</h3><div class="transcripts">' +
      r.effects
        .map(
          ([g, source, level, effect, id, c, p]) =>
            "<div>" +
            tag(level || "—") +
            " <b>" +
            esc(g || "Unmapped") +
            "</b> · " +
            esc(source) +
            " · " +
            esc(id) +
            "<p>" +
            esc(effect) +
            "<br>" +
            esc([c, p].filter(Boolean).join(" · ")) +
            "</p></div>",
        )
        .join("") +
      "</div>"
    : "";
  return clin + repeat + effects;
}
function render() {
  const d = result,
    genes = d.view === "genes",
    count = genes ? d.genes : d.total;
  $("total").textContent = fmt(count);
  for (const v of ["variants", "genes"]) {
    $(v).disabled = false;
    $(v).classList.toggle("active", v === d.view);
    $(v).onclick = () => search(historyQ, 0, v);
  }
  const max = Math.max(1, ...d.distribution.map((r) => r[1]));
  // A custom genome without human chromosomes shows the contigs with most calls.
  const shown =
    ds.build === null
      ? [...d.distribution]
          .sort((a, b) => b[1] - a[1])
          .slice(0, 24)
          .map((r) => r[0])
          .sort((a, b) => a.localeCompare(b, "en", { numeric: true }))
      : primary;
  $("chart").innerHTML = shown
    .map((c) => {
      const [, n, s] = d.distribution.find((r) => r[0] === c) || [c, 0, 0];
      const title =
        esc(contig(c)) + " · " + fmt(n) + " variants · " + fmt(s) + " SVs";
      return (
        '<button title="' +
        title +
        '" aria-label="' +
        title +
        '" ' +
        (n ? "" : "disabled") +
        '><i style="height:' +
        (s / max) * 72 +
        "%;min-height:" +
        (s ? 3 : 0) +
        'px"></i><i style="height:' +
        ((n - s) / max) * 72 +
        "%;min-height:" +
        (n > s ? 3 : 0) +
        'px"></i><span>' +
        esc(c) +
        "</span></button>"
      );
    })
    .join("");
  $("chart")
    .querySelectorAll("button")
    .forEach((b) => (b.onclick = () => ask("Only on chr" + b.textContent)));
  const pairView = d.view === "pairs";
  document.querySelector(".switch").style.display = pairView ? "none" : "flex";
  $("resultTitle").textContent = pairView ? "Candidate pairs" : "Results";
  if (pairView) {
    renderPairs(d);
    return;
  }
  $("filters").innerHTML =
    d.labels.map((x) => "<span>" + esc(x) + "</span>").join("") +
    " · " +
    fmt(d.genes) +
    " genes · " +
    fmt(d.svs) +
    " SVs · " +
    fmt(d.strs) +
    " STRs · " +
    fmt(d.classified) +
    " classified" +
    (d.labels[0] === "All calls"
      ? ""
      : '<button id="reset">Clear filters</button>');
  if ($("reset")) $("reset").onclick = () => ask("All variants");
  const showRepeat = !!ds.strs,
    showSig = !!(ds.classified || ds.clin),
    showFx = !!(ds.impacts || ds.consequences),
    showFreq = !!ds.frequencies;
  const headings = genes
    ? [
        "Gene",
        "Variants",
        "SVs",
        "STRs",
        "Types",
        "P / LP",
        "First locus",
        "IGV",
      ]
    : [
        "Gene",
        "Position",
        "Type",
        "Ref → Alt",
        "GT",
        ...(showRepeat ? ["Motif · copies"] : []),
        ...(showSig ? ["ClinVar"] : []),
        ...(showFx ? ["Impact · consequence"] : []),
        ...(showFreq ? ["gnomAD"] : []),
        "IGV",
      ];
  const options = [
    [
      "Type",
      [
        "Deletions",
        "Structural deletions",
        "Small deletions",
        "SNVs",
        "Indels",
        "SVs",
        ...(ds.strs ? ["STRs", "SVs and STRs"] : []),
      ],
    ],
    ...(ds.classified
      ? [
          [
            "ClinVar",
            [
              "Pathogenic or likely pathogenic",
              "Pathogenic",
              "Likely pathogenic",
              "VUS",
              "Conflicting",
              "Benign or likely benign",
            ],
          ],
        ]
      : []),
    ...(ds.impacts
      ? [
          [
            "Impact",
            ["HIGH", "MODERATE", "LOW", "MODIFIER", "HIGH or MODERATE"],
          ],
        ]
      : []),
    ...(ds.consequences
      ? [
          [
            "Consequence",
            [
              "Missense",
              "Frameshift",
              "Stop gained",
              "Splice site",
              "Synonymous",
              "Intronic",
            ],
          ],
        ]
      : []),
  ];
  if (ds.frequencies)
    options.push([
      "gnomAD",
      ["gnomAD under 1%", "gnomAD under 0.1%", "Absent from gnomAD"],
    ]);
  if (ds.trio)
    options.push([
      "Inheritance",
      ["De novo", "Paternal", "Maternal", "Biparental", "Mendelian errors"],
    ]);
  const quality = [
    ...(ds.depths ? ["Depth at least 10", "Depth at least 20"] : []),
    ...(ds.qualities ? ["GQ at least 20", "GQ at least 50"] : []),
    ...(ds.fractions
      ? ["Allele fraction at least 20%", "Allele fraction under 20%"]
      : []),
    ...(ds.trio ? ["Parent depth at least 10"] : []),
  ];
  if (quality.length) options.push(["Quality", quality]);
  if (ds.counted)
    options.push([
      "Repeat count",
      [
        "At least 10 repeats",
        "At least 20 repeats",
        "Over 30 repeats",
        "Under 10 repeats",
      ],
    ]);
  $("quick").innerHTML = options
    .filter(([, items]) => items.length)
    .map(
      ([k, items]) =>
        '<select aria-label="Narrow by ' +
        k +
        '"><option value="">' +
        k +
        "</option>" +
        items.map((item) => "<option>" + item + "</option>").join("") +
        "</select>",
    )
    .join("");
  $("quick")
    .querySelectorAll("select")
    .forEach(
      (el) =>
        (el.onchange = () => {
          if (el.value) ask("Only " + el.value);
        }),
    );
  const rows = d.rows.map((r, i) => {
    const gene =
      '<button class="gene" title="Open locus in IGV">' +
      esc(r.gene || "Unmapped") +
      "</button>";
    const launch =
      '<button class="launch" title="Open reads in IGV" aria-label="View ' +
      locus(r) +
      ' in IGV">' +
      icon("align-left") +
      "</button>";
    const cells = genes
      ? [
          gene,
          fmt(r.n),
          r.svs,
          r.strs,
          r.kinds.split(", ").map(tag).join(" "),
          ds.classified ? r.plp : "—",
          locus(r),
          launch,
        ]
      : [
          gene,
          locus(r),
          (r.indel
            ? '<span class="tag INDEL">' + r.indel + "</span>"
            : tag(r.kind)) +
            (r.repeat_data && r.kind !== "STR" ? " " + tag("STR") : ""),
          '<span class="seq">' + esc(r.ref) + " → " + esc(r.alt) + "</span>",
          genotype(r) +
            (measures(r) ? '<span class="minor">' + measures(r) + "</span>" : ""),
          ...(showRepeat
            ? [
                r.repeat_data
                  ? "<b>" +
                    esc(r.motif || "—") +
                    '</b><span class="minor">' +
                    esc(r.repeat_label || "Count unavailable") +
                    "</span>"
                  : "—",
              ]
            : []),
          ...(showSig ? [significance(r)] : []),
          ...(showFx ? [impact(r, d.criteria)] : []),
          ...(showFreq ? [present(r.popaf) ? percent(r.popaf) : "—"] : []),
          launch,
        ];
    return (
      '<tr data-i="' +
      i +
      '">' +
      cells.map((c) => "<td>" + c + "</td>").join("") +
      "</tr>"
    );
  });
  $("table").innerHTML = rows.length
    ? "<table><thead><tr>" +
      headings.map((h) => "<th>" + h + "</th>").join("") +
      "</tr></thead><tbody>" +
      rows.join("") +
      "</tbody></table>"
    : '<div class="empty"><h3>No ' +
      d.view +
      " matched</h3><p>Check the active dataset and filters." +
      (genes ? " Unmapped calls appear in Variants." : "") +
      "</p>" +
      (ds.id === "hg002-v3" && (d.criteria.significance || d.criteria.impact)
        ? '<button class="link" data-demo="clinvar-v3">Browse public ClinVar examples ↗</button>'
        : "") +
      "</div>";
  $("table").scrollTop = 0;
  $("table").scrollLeft = 0;
  $("table").onclick = (e) => {
    const tr = e.target.closest("tr[data-i]");
    if (!tr || e.target.closest("a")) return;
    const r = d.rows[tr.dataset.i];
    if (e.target.closest("button")) openIGV(r);
    else detail(r);
  };
  $("range").textContent =
    (count ? fmt(d.offset + 1) + "–" + fmt(d.offset + d.rows.length) : "0") +
    " of " +
    fmt(count) +
    " " +
    d.view;
  $("prev").disabled = d.offset === 0;
  $("next").disabled = d.offset + d.rows.length >= count;
  icons();
}
function renderPairs(d) {
  $("quick").innerHTML =
    '<div class="scope">Two heterozygous sites in one gene. Same-haplotype pairs excluded. Unresolved pairs need phase evidence.</div>';
  $("filters").innerHTML =
    d.labels.map((t) => "<span>" + esc(t) + "</span>").join("") +
    " · " +
    d.genes +
    " genes · " +
    d.trans +
    " in trans · " +
    (d.total - d.trans) +
    ' unresolved <button id="reset">Clear filters</button>';
  $("reset").onclick = () => ask("All variants");
  const member = (r, side) =>
    '<button class="member" data-side="' +
    side +
    '" title="Open in IGV">' +
    tag(r.kind) +
    " " +
    locus(r) +
    '</button><span class="minor">GT ' +
    genotype(r) +
    (measures(r) ? " · " + measures(r) : "") +
    (r.clnsig ? " · " + esc(r.clnsig) : "") +
    "</span>";
  $("table").innerHTML = d.total
    ? '<table class="pairs"><thead><tr><th>Gene</th><th>First call</th><th>Second call</th><th>Phase</th><th></th></tr></thead><tbody>' +
      d.rows
        .map(
          (r, i) =>
            '<tr data-i="' +
            i +
            '"><td><button data-side="first" class="gene">' +
            esc(r.gene) +
            "</button></td><td>" +
            member(r.first, "first") +
            "</td><td>" +
            member(r.second, "second") +
            '</td><td><span class="tag ' +
            (r.phase === "trans" ? "SNV" : "MODIFIER") +
            '">' +
            (r.phase === "trans" ? "In trans" : "Unresolved") +
            '</span></td><td><button class="link">Details</button></td></tr>',
        )
        .join("") +
      "</tbody></table>"
    : '<div class="empty">No matching candidate pairs.</div>';
  $("table").scrollTop = 0;
  $("table").onclick = (e) => {
    const tr = e.target.closest("tr[data-i]");
    if (!tr) return;
    const pair = d.rows[tr.dataset.i],
      side = e.target.closest("[data-side]")?.dataset.side;
    if (side) {
      openIGV(pair[side]);
      return;
    }
    modal(
      pair.gene + " · Candidate pair",
      "<p>" +
        (pair.phase === "trans"
          ? pair.evidence === "parents"
            ? "One call was inherited from each parent."
            : "Opposite haplotypes in the same phase set."
          : pair.evidence === "conflict"
            ? "Parental genotypes and the phase set disagree."
            : "No shared, comparable phase set. These calls may be on the same haplotype.") +
        "</p>" +
        ["first", "second"]
          .map((key, i) => {
            const r = pair[key];
            return (
              "<h3>Call " +
              (i + 1) +
              " · " +
              locus(r) +
              "</h3><p>" +
              tag(r.kind) +
              " " +
              esc(r.ref) +
              " → " +
              esc(r.alt) +
              " · GT " +
              esc(r.gt) +
              " · PS " +
              esc(r.phase_set || "—") +
              "</p><p>" +
              esc(r.source) +
              " · " +
              esc(r.mapping) +
              "</p>" +
              significance(r) +
              '<button class="link" id="show-' +
              key +
              '">Inspect call ' +
              (i + 1) +
              "</button>"
            );
          })
          .join(""),
    );
    for (const key of ["first", "second"])
      $("show-" + key).onclick = () => detail(pair[key]);
  };
  $("range").textContent =
    (d.total ? fmt(d.offset + 1) + "–" + fmt(d.offset + d.rows.length) : "0") +
    " of " +
    fmt(d.total) +
    " candidate pairs";
  $("prev").disabled = d.offset === 0;
  $("next").disabled = d.offset + d.rows.length >= d.total;
  icons();
}
function modal(title, html, wide = false) {
  $("modal").querySelector("h2").textContent = title;
  $("body").innerHTML = html;
  $("modal").classList.toggle("wide", wide);
  if (!$("modal").open) $("modal").showModal();
  icons();
}
function detail(r) {
  modal(
    r.gene || "Unmapped",
    r.kind
      ? "<p>" +
          locus(r) +
          " – " +
          fmt(r.stop) +
          " · " +
          tag(r.kind) +
          " · " +
          esc(r.status) +
          "</p><p>" +
          esc(r.ref) +
          " → " +
          esc(r.alt) +
          "</p><p>Genotype " +
          esc(r.gt || "unavailable") +
          " " +
          esc(r.zyg) +
          (measures(r) ? " · " + measures(r) : "") +
          (present(r.popaf) ? " · gnomAD " + percent(r.popaf) : "") +
          (r.origin
            ? "</p><p>Inheritance " +
              esc(parentage[r.origin] || r.origin) +
              " · Father " +
              esc(r.father) +
              " · Mother " +
              esc(r.mother) +
              (present(r.parent_dp) ? " · Lowest parent DP " + r.parent_dp : "")
            : "") +
          "</p><p>VCF " +
          esc(r.source) +
          " · ID " +
          esc(r.record) +
          " · ALT " +
          r.allele +
          "</p>"
      : "<p>" +
          r.n +
          " variants · " +
          r.svs +
          " SVs · " +
          r.linked +
          " with ClinVar</p><p>First matching locus " +
          locus(r) +
          "</p>",
  );
  $("body").insertAdjacentHTML(
    "beforeend",
    annotations(r) +
      "<p>Gene source · " +
      esc(r.mapping) +
      '</p><button class="primary" id="goIGV">Open in IGV</button>',
  );
  $("goIGV").onclick = () => openIGV(r);
}
async function openIGV(r) {
  const chrom = contig(r.chrom);
  const reads = !!ds.contigs[r.chrom];
  const center = chrom + ":" + Math.max(1, r.pos - 100) + "-" + (r.pos + 100);
  const tracks = "/api/" + ds.id + "/tracks/";
  if (ds.reference ? !(r.chrom in ds.names) : !primary.includes(r.chrom)) {
    modal(
      "IGV unavailable",
      ds.reference
        ? "<p>This contig is missing from the custom reference.</p>"
        : "<p>Only primary chromosomes 1–22, X and Y are available in this reference.</p>",
    );
    return;
  }
  const custom = "/api/references/" + ds.reference + "/genome.fa";
  const tags = (reads && ds.tags) || [];
  modal(
    (r.gene || "Unmapped") + " · " + chrom + ":" + fmt(r.pos),
    "<p>" +
      esc(ds.assembly) +
      " · " +
      esc(ds.sample || ds.name) +
      " · " +
      (reads ? "BAM alignments" : "No matching BAM. Reference only.") +
      (tags.includes("HP") ? " · Grouped by haplotype (HP)" : "") +
      (tags.includes("PS") ? " · Colored by phase set (PS)" : "") +
      (ds.id === "hg002-v3"
        ? " · Demo reads cover selected windows only."
        : "") +
      (r.kind
        ? " · " + esc(r.kind) + " · " + esc(r.gt) + " · " + links(r)
        : " · First matching call") +
      '</p><div id="igv"></div>',
    true,
  );
  const pane = $("igv");
  try {
    const instance = await igv.createBrowser(pane, {
      loadDefaultGenomes: false,
      showGenomeWidget: false,
      showChromosomeWidget: false,
      showIdeogram: false,
      reference: {
        id: ds.assembly,
        name: ds.assembly,
        ...(ds.reference
          ? { fastaURL: custom, indexURL: custom + ".fai" }
          : { twoBitURL: tracks + "ref.2bit" }),
      },
      locus: center,
      showCenterGuide: true,
      showCursorGuide: false,
      tracks: reads
        ? [
            {
              name: "Reads",
              type: "alignment",
              format: "bam",
              url: tracks + "reads.bam",
              indexURL: tracks + "reads.bam.bai",
              height: 405,
              showCoverage: true,
              viewAsPairs: false,
              ...(tags.includes("HP") && { groupBy: "tag:HP" }),
              ...(tags.includes("PS") && { colorBy: "tag:PS" }),
            },
          ]
        : [],
    });
    // IGV inserts read names and tags as HTML. Build the popup from escaped text.
    instance.on("trackclick", (_, data) =>
      Array.isArray(data) && data.length
        ? data
            .map((d) =>
              d === "<hr/>" || d === "<hr>"
                ? "<hr>"
                : d.name
                  ? "<div><span>" +
                    esc(d.name) +
                    "</span>&nbsp;&nbsp;&nbsp;" +
                    esc(d.value) +
                    "</div>"
                  : "<div>" +
                    esc(String(d.html ?? d).replace(/<\/?(ul|li)>/g, "")) +
                    "</div>",
            )
            .join("")
        : false,
    );
    if (!pane.isConnected || !$("modal").open) igv.removeBrowser(instance);
    else browser = instance;
  } catch (e) {
    pane.textContent = "IGV could not load this locus. " + e.message;
  }
}
$("modal").onclose = () => {
  if (browser) igv.removeBrowser(browser);
  browser = null;
  $("body").replaceChildren();
};
$("dataset").onchange = change;
$("prev").onclick = () => search(historyQ, result.offset - 50, result.view);
$("next").onclick = () => search(historyQ, result.offset + 50, result.view);
$("close").onclick = () => $("modal").close();
$("clear").onclick = start;
$("compose").onsubmit = (e) => {
  e.preventDefault();
  ask($("ask").value);
};
$("ask").onkeydown = (e) => {
  if (e.key === "Enter" && !e.shiftKey) {
    e.preventDefault();
    if (!$("compose").querySelector("button").disabled)
      $("compose").requestSubmit();
  }
};
async function listFiles() {
  const found = await api("files"),
    form = $("files");
  if (!form) return;
  const size = (n) =>
    n < 1e9 ? (n / 1e6).toFixed(1) + " MB" : (n / 1e9).toFixed(1) + " GB";
  for (const [kind, files] of Object.entries(found)) {
    const box = form.querySelector('[data-folder="' + kind + '"]');
    box.hidden = !files.length;
    const label = (f) => esc(f.path) + " · " + size(f.size);
    if (kind === "vcf")
      box.querySelector(".choices").innerHTML = files
        .map(
          (f) =>
            '<label><input type="checkbox" name="vcf_path" value="' +
            esc(f.path) +
            '" />' +
            label(f) +
            "</label>",
        )
        .join("");
    else
      box.querySelector("select").innerHTML =
        '<option value="">None</option>' +
        files
          .map(
            (f) => '<option value="' + esc(f.path) + '">' + label(f) + "</option>",
          )
          .join("");
  }
}
async function listReferences(selected) {
  const refs = await api("references"),
    select = $("files")?.elements.assembly;
  if (!select) return;
  const value = selected || select.value,
    add = select.querySelector("[value=new]");
  select.replaceChildren(
    ...[...select.options].filter((o) => !o.dataset.ref && o !== add),
    ...refs.map((r) => {
      const o = new Option(r.name, r.id);
      o.dataset.ref = r.id;
      return o;
    }),
    add,
  );
  select.value = value;
  if (select.selectedIndex < 0) select.value = "";
  select.onchange();
  $("references").innerHTML = refs.length
    ? "<p>Custom references · " +
      refs
        .map(
          (r) =>
            esc(r.name) +
            ' <button type="button" class="link" data-delete="' +
            r.id +
            '">Delete</button>',
        )
        .join(" · ") +
      "</p>"
    : "";
  $("references")
    .querySelectorAll("[data-delete]")
    .forEach(
      (b) =>
        (b.onclick = async () => {
          if (!confirm("Delete this reference genome? This cannot be undone."))
            return;
          try {
            await api("references/" + b.dataset.delete, undefined, "DELETE");
            await listReferences();
          } catch (e) {
            $("files").querySelector("[role=alert]").textContent = e.message;
          }
        }),
    );
}
$("import").onclick = () => {
  modal("Import data", $("upload").innerHTML);
  const assembly = $("files").elements.assembly;
  assembly.onchange = () => {
    $("custom").hidden = assembly.value !== "new";
  };
  listReferences().catch(() => {});
  listFiles().catch(() => {});
  $("files").onsubmit = async (e) => {
    e.preventDefault();
    const f = e.target,
      b = f.querySelector("button.primary"),
      data = new FormData(f);
    for (const k of ["vcf", "bam", "bai", "fasta"])
      if (!data.get(k).name) data.delete(k);
    const reference = new FormData();
    reference.set("name", data.get("refname"));
    if (data.has("fasta")) reference.set("fasta", data.get("fasta"));
    else reference.set("fasta_path", data.get("fasta_path"));
    for (const k of ["fasta", "fasta_path", "refname"]) data.delete(k);
    const problem =
      !data.has("vcf") && !data.has("vcf_path")
        ? "Choose at least one VCF."
        : assembly.value === "new" &&
            !reference.has("fasta") &&
            !reference.get("fasta_path")
          ? "Choose a FASTA reference."
          : "";
    f.querySelector("[role=alert]").textContent = problem;
    if (problem) return;
    b.disabled = true;
    f.querySelector("[role=alert]").textContent = "";
    f.classList.add("busy");
    $("close").disabled = true;
    $("modal").oncancel = (e) => e.preventDefault();
    try {
      if (assembly.value === "new") {
        const added = await send("references", reference);
        // Keep it selected, so a rejected VCF does not repeat this upload.
        await listReferences(added.id);
        data.set("assembly", added.id);
      }
      const d = await send("import", data);
      $("modal").close();
      await load(d.id);
    } catch (err) {
      f.querySelector("[role=alert]").textContent = err.message;
    } finally {
      $("close").disabled = false;
      $("modal").oncancel = null;
      b.disabled = false;
      f.classList.remove("busy");
    }
  };
};
$("details").onclick = () => {
  modal(
    "Dataset details",
    "<h3>" +
      esc(ds.name) +
      "</h3><p>" +
      esc(ds.assembly) +
      (ds.reference
        ? " · custom reference, " +
          (ds.build ? ds.build + " gene spans" : "no gene spans")
        : "") +
      " · " +
      esc(ds.sample || "Sites only") +
      " · Parquet v" +
      ds.schema +
      "</p><p>" +
      fmt(ds.calls) +
      " alternate calls from " +
      fmt(ds.records) +
      " records · " +
      fmt(ds.missing) +
      " incomplete genotypes skipped.</p><p>VCF gene annotations take precedence over RefSeq gene spans. Span overlap includes introns. Click a row to inspect its source.</p>" +
      "<p>" +
      fmt(ds.classified || 0) +
      " with CLNSIG · " +
      fmt(ds.impacts || 0) +
      " with impact · " +
      fmt(ds.strs || 0) +
      " STRs. P / LP counts calls with pathogenic, likely pathogenic or combined aggregate labels.</p>" +
      (ds.id === "hg002-v3"
        ? "<p>GIAB HG002 v4.2.1 and SV v0.6 subset with selected reads, exact ClinVar matches and SnpEff GRCh37.75.</p>"
        : ds.id === "clinvar-v3"
          ? "<p>Public ClinVar GRCh37 reference sites, 15 December 2026. SnpEff 5.4c GRCh37.75. No individual genotypes.</p>"
          : ds.id === "repeats-v3"
            ? "<p>GIAB HG002 GRCh38 tandem repeats v1.0.1. TRF reports copies in the aligned repeat. A repeat may overlap a structural call.</p>"
            : "") +
      (ds.bam && !ds.verified_sample
        ? "<p>BAM has no sample tag. Sample identity could not be verified from the header.</p>"
        : "") +
      ds.files
        .map(
          (f) =>
            "<p>" +
            esc(f.name) +
            "<br><code>SHA-256 " +
            esc(f.sha256) +
            "</code></p>",
        )
        .join("") +
      (ds.linked
        ? "<p>Reads stay in the data folder · " +
          esc(ds.linked.bam.replace(/^\/files\//, "")) +
          "</p>"
        : "") +
      (ds.trio
        ? "<p>Father " +
          esc(ds.parents[0]) +
          " · Mother " +
          esc(ds.parents[1]) +
          "</p>"
        : "") +
      (isDemo()
        ? ""
        : '<button class="primary" id="discard">Delete dataset</button><div role="alert"></div>'),
  );
  if (isDemo()) return;
  const { id, name } = ds;
  $("discard").onclick = async () => {
    if (
      !confirm(
        "Delete “" + name + "” with its index and reads? This cannot be undone.",
      )
    )
      return;
    try {
      await api("datasets/" + id, undefined, "DELETE");
      $("modal").close();
      await load();
    } catch (e) {
      $("body").querySelector("[role=alert]").textContent = e.message;
    }
  };
};
$("help").onclick = () =>
  modal(
    "Lookup guide",
    "<p>Search by gene, chromosome, genotype, PASS, variant type or annotations. Use commas between gene symbols.</p><h3>Try a search</h3><p>Show pathogenic or likely pathogenic variants<br>Only deletions<br>Show genes with pathogenic variants and a deletion<br>Show HIGH or MODERATE impact variants<br>Show SVs and STRs<br>Show CAG repeats<br>Show compound het SNV or SV pairs<br>Show STRs with at least 10 repeats<br>Show rare missense variants with depth at least 20<br>Only GQ over 30<br>Only allele fraction under 20%<br>Show de novo variants</p><h3>Frequency and inheritance</h3><p>Rare means gnomAD under 1%, or absent from gnomAD. Inheritance needs both parents in the VCF. De novo calls are candidates: check parent depth and the reads.</p><h3>Filter scope</h3><p>Only deletions keeps matching deletion calls, including small ones. A gene with a pathogenic variant and a deletion can have two separate calls. Use DEL for structural deletions. A new query starting with Show resets filters.</p><h3>Candidate pairs</h3><p>Ask for compound het SNV or SV pairs, or use SNV + SV for mixed pairs. In trans requires one call from each parent, or opposite phased GT calls in the same PS and source file. Unknown phase remains unresolved.</p><h3>Read annotations</h3><p>ClinVar labels come from CLNSIG. P / LP includes combined labels. ANN and CSQ impacts are transcript predictions. Click a row to see all reported transcripts, repeat fields and review details. Click a gene for IGV. ClinVar links open NCBI externally.</p><p>Qwen2.5 0.5B runs locally. This is a lookup tool with no clinical interpretation or ranking.</p>",
  );
const initial = new URLSearchParams(location.search).get("demo");
load(
  initial === "clinvar"
    ? "clinvar-v3"
    : initial === "str"
      ? "repeats-v3"
      : "hg002-v3",
).catch((e) => blank(e.message));
