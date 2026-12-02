/* spinpy project site: tabs (WAI-ARIA), copy buttons, mobile menu, scroll spy,
   and deferred loading of animated GIFs. No dependencies. */
(function () {
  "use strict";
  var reduceMotion = window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches;

  /* Mobile menu */
  var toggle = document.querySelector(".nav-toggle");
  var nav = document.getElementById("site-nav");
  if (toggle && nav) {
    toggle.addEventListener("click", function () {
      var open = nav.classList.toggle("open");
      toggle.setAttribute("aria-expanded", open ? "true" : "false");
    });
    nav.addEventListener("click", function (e) {
      if (e.target.tagName === "A") { nav.classList.remove("open"); toggle.setAttribute("aria-expanded", "false"); }
    });
    document.addEventListener("keydown", function (e) {
      if (e.key === "Escape" && nav.classList.contains("open")) {
        nav.classList.remove("open"); toggle.setAttribute("aria-expanded", "false"); toggle.focus();
      }
    });
  }

  /* Animated images: the HTML ships a static poster plus data-gif. */
  function loadGif(img) {
    if (!img || !img.dataset.gif || img.dataset.state === "playing") return;
    img.src = img.dataset.gif;
    img.dataset.state = "playing";
  }
  function setupGifs() {
    var imgs = document.querySelectorAll("img[data-gif]");
    Array.prototype.forEach.call(imgs, function (img) {
      if (!reduceMotion) return;
      var cap = img.closest("figure").querySelector(".cap-row");
      if (!cap || cap.querySelector(".play")) return;
      var b = document.createElement("button");
      b.type = "button"; b.className = "play"; b.textContent = "Play animation";
      b.addEventListener("click", function () { loadGif(img); b.hidden = true; });
      cap.appendChild(b);
    });
  }

  /* Tabs, following the WAI-ARIA authoring practices (automatic activation) */
  function initTabs(root) {
    var list = root.querySelector('[role="tablist"]');
    var tabs = Array.prototype.slice.call(list.querySelectorAll('[role="tab"]'));
    function select(tab, focus, interactive) {
      tabs.forEach(function (t) {
        var on = t === tab;
        t.setAttribute("aria-selected", on ? "true" : "false");
        t.tabIndex = on ? 0 : -1;
        var p = document.getElementById(t.getAttribute("aria-controls"));
        if (p) { p.hidden = !on; }
        if (on && p && !reduceMotion) {
          Array.prototype.forEach.call(p.querySelectorAll("img[data-gif]"), loadGif);
        }
      });
      if (focus) tab.focus();
      if (interactive) {
        /* Keep the selected tab visible inside the tab list without moving the page. */
        var l = tab.offsetLeft, r = l + tab.offsetWidth;
        if (l < list.scrollLeft) list.scrollLeft = l;
        else if (r > list.scrollLeft + list.clientWidth) list.scrollLeft = r - list.clientWidth;
      }
    }
    tabs.forEach(function (tab, i) {
      tab.addEventListener("click", function () { select(tab, false, true); });
      tab.addEventListener("keydown", function (e) {
        var n = tabs.length, j = null;
        if (e.key === "ArrowRight") j = (i + 1) % n;
        else if (e.key === "ArrowLeft") j = (i - 1 + n) % n;
        else if (e.key === "Home") j = 0;
        else if (e.key === "End") j = n - 1;
        if (j !== null) { e.preventDefault(); select(tabs[j], true, true); }
      });
    });
    var init = tabs.filter(function (t) { return t.getAttribute("aria-selected") === "true"; })[0] || tabs[0];
    select(init, false);
  }
  Array.prototype.forEach.call(document.querySelectorAll(".tabs"), initTabs);
  setupGifs();

  /* Copy buttons */
  Array.prototype.forEach.call(document.querySelectorAll(".copy"), function (btn) {
    btn.addEventListener("click", function () {
      var code = btn.parentNode.querySelector("pre code, pre");
      var text = code.innerText.replace(/\n$/, "");
      function done(ok) {
        var old = btn.dataset.label || btn.textContent;
        btn.dataset.label = old;
        btn.textContent = ok ? "Copied" : "Press Ctrl+C";
        setTimeout(function () { btn.textContent = old; }, 1600);
      }
      if (navigator.clipboard && window.isSecureContext) {
        navigator.clipboard.writeText(text).then(function () { done(true); }, function () { fallback(text, done); });
      } else { fallback(text, done); }
    });
  });
  function fallback(text, done) {
    var ta = document.createElement("textarea");
    ta.value = text; ta.setAttribute("readonly", ""); ta.style.position = "fixed"; ta.style.opacity = "0";
    document.body.appendChild(ta); ta.select();
    var ok = false;
    try { ok = document.execCommand("copy"); } catch (e) { ok = false; }
    document.body.removeChild(ta); done(ok);
  }

  /* Scroll spy */
  var links = Array.prototype.slice.call(document.querySelectorAll('#site-nav a[href^="#"]'));
  var map = {};
  links.forEach(function (a) { map[a.getAttribute("href").slice(1)] = a; });
  if ("IntersectionObserver" in window) {
    var io = new IntersectionObserver(function (entries) {
      entries.forEach(function (en) {
        if (en.isIntersecting && map[en.target.id]) {
          links.forEach(function (a) { a.removeAttribute("aria-current"); });
          map[en.target.id].setAttribute("aria-current", "true");
        }
      });
    }, { rootMargin: "-40% 0px -55% 0px" });
    Object.keys(map).forEach(function (id) { var s = document.getElementById(id); if (s) io.observe(s); });
  }
})();
