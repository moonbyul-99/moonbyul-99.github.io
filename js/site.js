/* RuiRui Blog — article table of contents + reading position marker */
(function () {
  "use strict";

  /* preview hook kept for convenience: ?theme=dark / ?theme=light */
  try {
    var forced = new URLSearchParams(window.location.search).get("theme");
    if (forced === "dark" || forced === "light") {
      document.documentElement.setAttribute("data-theme", forced);
    }
  } catch (error) {
    /* ignore */
  }

  /* language label for code blocks (Rouge wraps them in
     <div class="language-python highlighter-rouge">) */
  var codeBlocks = document.querySelectorAll(".highlighter-rouge, .code-block");
  Array.prototype.forEach.call(codeBlocks, function (block) {
    if (block.querySelector(".code-lang")) return;
    var match = String(block.className).match(/language-([A-Za-z0-9+#._-]+)/);
    if (!match) return;
    var label = document.createElement("span");
    label.className = "code-lang";
    label.textContent = match[1];
    block.insertBefore(label, block.firstChild);
  });

  var body = document.querySelector(".post__body");
  if (!body) return;

  var headings = Array.prototype.slice.call(body.querySelectorAll("h2, h3"));
  if (!headings.length) return;

  /* kramdown ids for CJK headings can collide or be empty; make them unique */
  var used = {};
  headings.forEach(function (heading, index) {
    var id = heading.getAttribute("id");
    if (!id || used[id]) {
      var base = "sec-" + (index + 1);
      id = base;
      var suffix = 2;
      while (used[id]) {
        id = base + "-" + suffix;
        suffix += 1;
      }
      heading.setAttribute("id", id);
    }
    used[id] = true;
  });

  function labelOf(heading) {
    return (heading.textContent || "").replace(/\s+/g, " ").trim();
  }

  var aside = document.querySelector('[data-toc="aside"]');
  var condensed = document.querySelector('[data-toc="condensed"]');
  var asideItems = [];

  if (aside) {
    var asideList = aside.querySelector("ol");
    headings.forEach(function (heading) {
      var item = document.createElement("li");
      item.className = "toc__item toc__item--h" + (heading.tagName === "H2" ? "2" : "3");
      var link = document.createElement("a");
      link.href = "#" + heading.id;
      link.textContent = labelOf(heading);
      item.appendChild(link);
      asideList.appendChild(item);
      asideItems.push(item);
    });
  }

  if (condensed) {
    var condensedList = condensed.querySelector("ol");
    headings.forEach(function (heading) {
      var item = document.createElement("li");
      item.className = "toc-condensed__h" + (heading.tagName === "H2" ? "2" : "3");
      var link = document.createElement("a");
      link.href = "#" + heading.id;
      link.textContent = labelOf(heading);
      item.appendChild(link);
      condensedList.appendChild(item);
    });
  }

  var itemById = {};
  headings.forEach(function (heading, index) {
    if (asideItems[index]) itemById[heading.id] = asideItems[index];
  });

  var activeId = null;
  var ticking = false;

  function currentId() {
    var offset = 96;
    var picked = headings[0].id;
    for (var i = 0; i < headings.length; i += 1) {
      if (headings[i].getBoundingClientRect().top - offset <= 0) {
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
    if (id === activeId) return;
    activeId = id;
    asideItems.forEach(function (item) {
      item.classList.remove("is-active");
      item.removeAttribute("aria-current");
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
