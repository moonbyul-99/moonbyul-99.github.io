/* RuiRui Blog — minimal reading behaviours (no dependencies) */
(function () {
  "use strict";

  // Preview-only hook: ?theme=dark / ?theme=light forces a colour scheme.
  try {
    var forced = new URLSearchParams(window.location.search).get("theme");
    if (forced === "dark" || forced === "light") {
      document.documentElement.setAttribute("data-theme", forced);
    }
  } catch (e) {
    /* ignore */
  }

  var headings = Array.prototype.slice.call(
    document.querySelectorAll(".prose h2[id], .prose h3[id]")
  );
  var tocItems = Array.prototype.slice.call(
    document.querySelectorAll(".toc__item")
  );

  if (!headings.length || !tocItems.length) return;

  var itemById = {};
  tocItems.forEach(function (item) {
    var link = item.querySelector("a[href^='#']");
    if (!link) return;
    var id = decodeURIComponent(link.getAttribute("href").slice(1));
    itemById[id] = item;
  });

  var active = null;
  var ticking = false;

  function currentId() {
    var offset = 96;
    var picked = headings[0].id;
    for (var i = 0; i < headings.length; i++) {
      var top = headings[i].getBoundingClientRect().top;
      if (top - offset <= 0) {
        picked = headings[i].id;
      } else {
        break;
      }
    }
    return picked;
  }

  function render() {
    ticking = false;
    var id = currentId();
    if (id === active) return;
    active = id;
    tocItems.forEach(function (item) {
      item.classList.remove("is-active");
    });
    if (itemById[id]) {
      itemById[id].classList.add("is-active");
      itemById[id].setAttribute("aria-current", "true");
    }
  }

  function onScroll() {
    if (ticking) return;
    ticking = true;
    window.requestAnimationFrame(render);
  }

  window.addEventListener("scroll", onScroll, { passive: true });
  window.addEventListener("resize", onScroll);
  render();
})();
