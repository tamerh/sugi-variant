/* Sugi Atlas — search autocomplete. Attaches to every search box; queries
   /suggest.json (variants on GENE + partial change; genes, diseases and drugs
   by name or synonym).

   Interaction model: a suggestion is a link. Click a row, or press Enter on the
   highlighted row, and it opens. Enter with nothing highlighted submits the box,
   which resolves one item to its page or a comma-separated list to a /set page. */
(function () {
  var BASE = window.BASE || "";
  var box = document.createElement("div");
  box.className = "ac-box";
  box.setAttribute("role", "listbox");
  box.style.display = "none";
  document.body.appendChild(box);

  var items = [], sel = -1, curInput = null, timer = null;


  function hide() { box.style.display = "none"; sel = -1; items = []; }
  function esc(s) {
    return (s || "").replace(/[&<>"]/g, function (c) {
      return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c];
    });
  }
  // The dropdown aligns to the visible search box, not the (inset) <input> —
  // the hero box pads its input in by ~3.6rem, so anchoring to the input made
  // the menu narrower than and offset from the box.
  function anchorOf(input) {
    return input.closest(".hero-search-box, .header-search") || input;
  }
  function position(input) {
    var r = anchorOf(input).getBoundingClientRect();
    box.style.left = r.left + "px";
    box.style.top = (r.bottom + 5) + "px";
    box.style.width = Math.max(r.width, 240) + "px";
  }
  // The box may hold a comma-separated list; suggestions are for the token
  // currently being typed (everything after the last comma).
  // Grow the hero <textarea> to fit its content (CSS caps it at ~4 lines, then scrolls).
  function autogrow(el) {
    if (el.tagName !== "TEXTAREA") return;
    el.style.height = "auto";
    el.style.height = el.scrollHeight + "px";
  }
  function currentToken(input) {
    var t = input.value.split(",");
    return t[t.length - 1].trim();
  }
  function render() {
    if (!items.length) { hide(); return; }
    // The row is the link: click it, or press Enter on it, and it opens. There is no
    // second action -- the set builder lives on the variant index page.
    box.innerHTML = items.map(function (it, i) {
      var cls = "ac-item" + (i === sel ? " ac-sel" : "");
      return '<div class="' + cls + '" role="option" tabindex="-1" data-i="' + i + '">' +
        '<span class="ac-kind ac-' + it.kind + '">' + esc(it.badge || it.kind) + "</span>" +
        '<span class="ac-label">' + esc(it.label) + "</span>" +
        (it.sub ? '<span class="ac-sub">' + esc(it.sub) + "</span>" : "") + "</div>";
    }).join("");
    box.style.display = "block";
  }
  function query(input) {
    var q = currentToken(input);
    if (q.length < 2) { hide(); return; }
    fetch(BASE + "/suggest.json?q=" + encodeURIComponent(q))
      .then(function (r) { return r.json(); })
      .then(function (d) {
        if (input !== curInput) return;
        items = d || []; sel = -1; position(input); render();
      }).catch(hide);
  }
  function open(i) {
    var it = items[i];
    if (it) window.location.href = BASE + "/" + it.url;
  }
  function pick(i) { open(i); }
  function onInput(e) {
    curInput = e.target; autogrow(curInput); position(curInput);
    clearTimeout(timer);
    timer = setTimeout(function () { query(curInput); }, 110);
  }
  function onKey(e) {
    var open = box.style.display !== "none" && items.length;
    if (e.key === "ArrowDown") { if (!open) return; e.preventDefault(); sel = Math.min(sel + 1, items.length - 1); render(); }
    else if (e.key === "ArrowUp") { if (!open) return; e.preventDefault(); sel = Math.max(sel - 1, -1); render(); }
    else if (e.key === "Enter") {
      if (open && sel >= 0) { e.preventDefault(); pick(sel); }
      else if (e.target.tagName === "TEXTAREA") {                         // submit instead of a newline
        e.preventDefault();
        var f = e.target.form;
        if (f) { if (f.requestSubmit) f.requestSubmit(); else f.submit(); }
      }
      // (a plain <input> submits its form on Enter natively)
    }
    else if (e.key === "Escape") { hide(); }
  }
  Array.prototype.forEach.call(document.querySelectorAll('input[type=search][name=q], textarea.hero-search-input'), function (inp) {
    inp.setAttribute("autocomplete", "off");
    inp.addEventListener("input", onInput);
    inp.addEventListener("keydown", onKey);
    inp.addEventListener("blur", function () { setTimeout(hide, 150); });
    inp.addEventListener("focus", function (e) { curInput = e.target; if (currentToken(inp).length >= 2) query(inp); });
  });
  box.addEventListener("mousedown", function (e) { e.preventDefault(); });   // keep input focus on click
  box.addEventListener("click", function (e) {
    var row = e.target.closest(".ac-item");
    if (!row) return;
    e.preventDefault();
    pick(+row.getAttribute("data-i"));
  });
  window.addEventListener("resize", function () { if (curInput) position(curInput); });
  window.addEventListener("scroll", function () { if (curInput && box.style.display !== "none") position(curInput); }, true);
})();
