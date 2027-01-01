(function () {
  "use strict";
  var root = document.documentElement;
  root.classList.add("js");
  var looks = [["", "Light"], ["dark", "Dark"], ["contrast", "High contrast"]], look = 0;
  var lookButton = document.getElementById("look");
  function setLook(i) {
    look = i % looks.length;
    if (looks[look][0]) root.setAttribute("data-look", looks[look][0]); else root.removeAttribute("data-look");
    lookButton.textContent = "Colours: " + looks[look][1] + " (change)";
  }
  lookButton.addEventListener("click", function () { setLook(look + 1); });
  setLook(0);

  var copy = document.getElementById("copy-methods");
  if (copy) copy.addEventListener("click", function () {
    var text = document.getElementById("methods-text");
    var range = document.createRange();
    range.selectNodeContents(text);
    var sel = window.getSelection();
    sel.removeAllRanges();
    sel.addRange(range);
    var ok = false;
    try { ok = document.execCommand("copy"); } catch (e) { ok = false; }
    document.getElementById("copy-state").textContent = ok ? "Copied." : "The text is selected; press Ctrl+C.";
  });

  var source = document.getElementById("gene-data");
  if (!source) return;
  var data = JSON.parse(source.textContent);
  var COLS = ["Gene", "Name", "Mean count", "log2 fold change", "p-value", "Adjusted p-value", "Call"];
  var CALLS = { up: "up", down: "down", ns: "not significant" };
  var state = { contrast: 0, sort: 5, asc: true, page: 0, rows: [] };
  function $(id) { return document.getElementById(id); }
  function el(tag, text, cls) {
    var e = document.createElement(tag);
    if (text !== undefined) e.textContent = text;
    if (cls) e.className = cls;
    return e;
  }
  function value(row, col) { return col === 1 ? (data.symbols[row[0]] || null) : row[col > 1 ? col - 1 : col]; }
  function show(v, col) {
    if (v === null || v === undefined) return col === 1 ? "" : "NA";
    if (typeof v !== "number") return col === 6 ? CALLS[v] || v : v;
    if (v === 0) return "0";
    var a = Math.abs(v);
    return a < 0.001 || a >= 1e6 ? v.toExponential(2) : a >= 100 ? v.toFixed(0) : a >= 1 ? v.toFixed(2) : v.toPrecision(3);
  }
  function cutoff(id) {
    var t = $(id).value.trim();
    return t === "" || !isFinite(Number(t)) ? null : Number(t);
  }
  function update() {
    var c = data.contrasts[state.contrast], q = $("gene-search").value.trim().toLowerCase(), call = $("gene-call").value;
    var p = cutoff("gene-p"), f = cutoff("gene-fc");
    state.rows = c.rows.filter(function (r) {
      if (q && String(r[0]).toLowerCase().indexOf(q) < 0 && String(data.symbols[r[0]] || "").toLowerCase().indexOf(q) < 0) return false;
      if (call === "sig" ? r[5] === "ns" : call === "na" ? r[4] !== null : call && r[5] !== call) return false;
      if (p !== null && (r[4] === null || r[4] >= p)) return false;
      return !(f !== null && (r[2] === null || Math.abs(r[2]) < f));
    });
    var col = state.sort, dir = state.asc ? 1 : -1;
    state.rows = state.rows.map(function (r, i) { return [value(r, col), i, r]; }).sort(function (a, b) {
      if (a[0] === null || b[0] === null) return a[0] === b[0] ? a[1] - b[1] : a[0] === null ? 1 : -1;
      return a[0] < b[0] ? -dir : a[0] > b[0] ? dir : a[1] - b[1];
    }).map(function (x) { return x[2]; });
    $("gene-what-if").hidden = p === null && f === null;
    state.page = 0;
    draw();
  }
  function draw() {
    var size = Number($("gene-size").value), n = state.rows.length, pages = Math.max(1, Math.ceil(n / size));
    state.page = Math.min(state.page, pages - 1);
    var c = data.contrasts[state.contrast], table = $("gene-table"), head = el("tr"), body = el("tbody");
    table.textContent = "";
    table.appendChild(el("caption", c.meaning));
    COLS.forEach(function (name, i) {
      var th = el("th"), b = el("button", name + (state.sort === i ? (state.asc ? " \u25b2" : " \u25bc") : ""));
      th.scope = "col";
      th.setAttribute("aria-sort", state.sort === i ? (state.asc ? "ascending" : "descending") : "none");
      b.type = "button";
      b.addEventListener("click", function () {
        state.asc = state.sort === i ? !state.asc : true;
        state.sort = i;
        update();
        $("gene-table").querySelectorAll("th button")[i].focus();
      });
      th.appendChild(b);
      head.appendChild(th);
    });
    var thead = el("thead");
    thead.appendChild(head);
    table.appendChild(thead);
    state.rows.slice(state.page * size, (state.page + 1) * size).forEach(function (r) {
      var tr = el("tr");
      COLS.forEach(function (_, i) {
        var td = el(i ? "td" : "th", i ? show(value(r, i), i) : undefined, i > 1 && i < 6 ? "n" : i === 6 && r[5] !== "ns" ? r[5] : "");
        if (!i) {
          td.scope = "row";
          var b = el("button", r[0]);
          b.type = "button";
          b.addEventListener("click", function () { detail(r); });
          td.appendChild(b);
        }
        tr.appendChild(td);
      });
      body.appendChild(tr);
    });
    table.appendChild(body);
    $("gene-count").textContent = n.toLocaleString("en") + " of " + c.rows.length.toLocaleString("en") + " genes; page " + (state.page + 1) + " of " + pages;
    $("gene-prev").disabled = state.page === 0;
    $("gene-next").disabled = state.page >= pages - 1;
  }
  function detail(r) {
    var box = $("gene-detail"), counts = data.counts && data.counts[r[0]];
    box.textContent = "";
    box.appendChild(el("h4", r[0] + (data.symbols[r[0]] ? " (" + data.symbols[r[0]] + ")" : "") + ": normalized count in each sample"));
    if (!counts) box.appendChild(el("p", "The counts of single samples are not part of this report because of its size; see results/deseq2/normalized_counts.tsv."));
    else {
      var t = el("table"), h = el("tr");
      ["Sample", "Group", "Normalized count"].forEach(function (x) { var th = el("th", x); th.scope = "col"; h.appendChild(th); });
      t.appendChild(h);
      data.samples.forEach(function (s, i) {
        var tr = el("tr");
        tr.appendChild(el("td", s.id));
        tr.appendChild(el("td", s.group));
        tr.appendChild(el("td", show(counts[i], 2), "n"));
        t.appendChild(tr);
      });
      box.appendChild(t);
      box.appendChild(el("p", "0 means that no read was counted. NA means that a value could not be calculated.", "muted"));
    }
    box.focus();
  }
  function safe(v) {           /* a spreadsheet must not run text from a gene name as a formula; numbers are unchanged */
    if (v === null || v === undefined) return "NA";
    if (typeof v === "number") return String(v);
    v = String(v).replace(/[\t\r\n]/g, " ");
    return /^[=+\-@]/.test(v) ? "'" + v : v;
  }
  $("gene-download").addEventListener("click", function () {
    var c = data.contrasts[state.contrast];
    var lines = [["gene_id", "gene_name", "baseMean", "log2FoldChange", "pvalue", "padj", "call"].join("\t")];
    state.rows.forEach(function (r) { lines.push(COLS.map(function (_, i) { return safe(value(r, i)); }).join("\t")); });
    var a = el("a");
    a.href = URL.createObjectURL(new Blob([lines.join("\n") + "\n"], { type: "text/tab-separated-values" }));
    a.download = c.name + "_selected_genes.tsv";
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    setTimeout(function () { URL.revokeObjectURL(a.href); }, 1000);
  });
  data.contrasts.forEach(function (c, i) {
    var o = el("option", c.num + " compared with " + c.den);
    o.value = i;
    $("gene-contrast").appendChild(o);
  });
  $("gene-contrast").addEventListener("change", function () { state.contrast = Number(this.value); $("gene-detail").textContent = ""; update(); });
  var timer;
  ["gene-search", "gene-p", "gene-fc"].forEach(function (id) {
    $(id).addEventListener("input", function () { clearTimeout(timer); timer = setTimeout(update, 200); });
  });
  $("gene-call").addEventListener("change", update);
  $("gene-size").addEventListener("change", function () { state.page = 0; draw(); });
  $("gene-prev").addEventListener("click", function () { state.page--; draw(); });
  $("gene-next").addEventListener("click", function () { state.page++; draw(); });
  $("gene-reset").addEventListener("click", function () {
    ["gene-search", "gene-p", "gene-fc", "gene-call"].forEach(function (id) { $(id).value = ""; });
    state.sort = 5;
    state.asc = true;
    update();
  });
  update();
})();
