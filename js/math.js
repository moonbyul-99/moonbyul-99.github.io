/* RuiRui Blog — render LaTeX with a locally hosted KaTeX.
 *
 * Three shapes of maths can reach the browser, all handled here:
 *
 *   1. <script type="math/tex"> elements — kramdown 1.x with
 *      `math_engine: mathjax` (kept for older builds / local previews);
 *   2. \[ ... \] and \( ... \) — kramdown 2.x with `math_engine: mathjax`
 *      (what GitHub Pages currently runs); the former is display maths,
 *      the latter inline maths;
 *   3. plain $...$ / $$...$$ left untouched by the markdown parser.
 */
(function () {
  "use strict";

  if (!window.katex) return;
  var root = document.querySelector(".post__body");
  if (!root) return;

  var KATEX_OPTIONS = {
    throwOnError: false,
    strict: "ignore",
    trust: false
  };

  /* Environments KaTeX only accepts in display mode (equation, align, ...).
     Older notes are written paper-style and use them, so normalise first. */
  var DISPLAY_ONLY =
    /\\begin\{(?:equation|displaymath|align|flalign|gather|multline|eqnarray)\*?\}|\\tag\*?\{/;

  function normalizeTex(tex) {
    tex = tex
      .replace(/\\begin\{equation\*?\}/g, "")
      .replace(/\\end\{equation\*?\}/g, "")
      .replace(/\\begin\{displaymath\}/g, "")
      .replace(/\\end\{displaymath\}/g, "")
      .replace(/\\begin\{(?:align|flalign|eqnarray)\*?\}/g, "\\begin{aligned}")
      .replace(/\\end\{(?:align|flalign|eqnarray)\*?\}/g, "\\end{aligned}")
      .replace(/\\begin\{(?:gather|multline)\*?\}/g, "\\begin{gathered}")
      .replace(/\\end\{(?:gather|multline)\*?\}/g, "\\end{gathered}");
    /* KaTeX allows a single \tag per formula; papers tag every line, so keep
       the first and turn the rest into a trailing (9-1)-style label */
    var seen = 0;
    return tex.replace(/\\tag\*?\{([^{}]*)\}/g, function (all, label) {
      seen += 1;
      return seen === 1 ? all : "\\quad\\text{(" + label + ")}";
    });
  }

  function render(tex, display) {
    var holder = document.createElement("span");
    if (display) holder.className = "math-block";
    try {
      holder.innerHTML = window.katex.renderToString(normalizeTex(tex), {
        displayMode: display,
        throwOnError: KATEX_OPTIONS.throwOnError,
        strict: KATEX_OPTIONS.strict,
        trust: KATEX_OPTIONS.trust
      });
    } catch (error) {
      holder.textContent = display ? "$$" + tex + "$$" : "$" + tex + "$";
    }
    return holder;
  }

  /* 1. maths emitted by kramdown 1.x as <script type="math/tex"> */
  var scripts = Array.prototype.slice.call(
    root.querySelectorAll('script[type^="math/tex"]')
  );
  scripts.forEach(function (script) {
    var tex = script.textContent || "";
    var type = script.getAttribute("type") || "";
    var parent = script.parentElement;
    /* kramdown treats a one-line $$...$$ as inline maths; if it sits alone
       in its block (a formula line), show it as display maths like the rest */
    var alone =
      parent &&
      parent.textContent.replace(/\s+/g, "") === tex.replace(/\s+/g, "") &&
      tex.trim().length > 8;
    var display = /mode=display/.test(type) || alone;
    script.parentNode.replaceChild(render(tex.trim(), display), script);
  });

  function isSkipped(node) {
    var parent = node.parentElement;
    return !!(
      parent &&
      parent.closest("pre, code, script, style, .katex, .math-block")
    );
  }

  /* Replace every match of `pattern` (group 1 = display, group 2 = inline)
     in the text nodes of `root` that contain one of `needles`. */
  function substitute(pattern, needles) {
    var walker = document.createTreeWalker(root, NodeFilter.SHOW_TEXT, {
      acceptNode: function (node) {
        var value = node.nodeValue;
        if (!value) return NodeFilter.FILTER_REJECT;
        var hit = false;
        for (var i = 0; i < needles.length; i += 1) {
          if (value.indexOf(needles[i]) !== -1) {
            hit = true;
            break;
          }
        }
        if (!hit || isSkipped(node)) return NodeFilter.FILTER_REJECT;
        return NodeFilter.FILTER_ACCEPT;
      }
    });

    var nodes = [];
    while (walker.nextNode()) nodes.push(walker.currentNode);

    nodes.forEach(function (node) {
      var text = node.nodeValue;
      var match;
      var lastIndex = 0;
      var fragment = document.createDocumentFragment();
      var changed = false;

      pattern.lastIndex = 0;
      while ((match = pattern.exec(text))) {
        changed = true;
        if (match.index > lastIndex) {
          fragment.appendChild(
            document.createTextNode(text.slice(lastIndex, match.index))
          );
        }
        var display = match[1] != null;
        var tex = (display ? match[1] : match[2]).trim();
        /* $$...$$ written right after a paragraph or inside a list item is
           parsed by kramdown as inline \(...\); if the formula is really a
           block (an equation/align environment, a \tag), show it as display */
        if (!display && DISPLAY_ONLY.test(tex)) display = true;
        if (tex) fragment.appendChild(render(tex, display));
        lastIndex = pattern.lastIndex;
      }

      if (!changed) return;
      if (lastIndex < text.length) {
        fragment.appendChild(document.createTextNode(text.slice(lastIndex)));
      }
      node.parentNode.replaceChild(fragment, node);
    });
  }

  /* 2. MathJax-style delimiters produced by kramdown 2.x */
  var TEX_PATTERN = /\\\[([\s\S]+?)\\\]|\\\(([\s\S]+?)\\\)/g;

  /* 3. remaining $...$ / $$...$$ left as plain text */
  /* 单字符公式（如 $T$）也要命中，故内容部分用 *? 而非 +? */
  var MATH_PATTERN =
    /\$\$([\s\S]+?)\$\$|\$(?![\s$])([^$\n]*?[^\s$])[ \t]*\$(?!\$)/g;

  function entryAt(entries, position) {
    for (var i = entries.length - 1; i >= 0; i -= 1) {
      if (position >= entries[i].start) return entries[i];
    }
    return null;
  }

  /* kramdown runs Markdown emphasis parsing over inline maths before math.js
     sees it. Underscores such as \mathbb{E}_{z} can therefore turn into
     <em> tags and split one formula into several text nodes. Rebuild each
     formula that crosses a text-node boundary as a single text node. */
  function repairSplitMath() {
    var blocks = root.querySelectorAll(
      "p, li, td, th, h1, h2, h3, h4, h5, h6, dt, dd"
    );
    Array.prototype.forEach.call(blocks, function (block) {
      if (block.querySelector("p, div, li, ul, ol, table, pre, blockquote")) {
        return;
      }

      var walker = document.createTreeWalker(block, NodeFilter.SHOW_TEXT, null);
      var entries = [];
      var text = "";
      while (walker.nextNode()) {
        var node = walker.currentNode;
        if (isSkipped(node)) continue;
        entries.push({ node: node, start: text.length });
        text += node.nodeValue;
      }
      if (text.indexOf("$") === -1) return;

      var spans = [];
      var match;
      MATH_PATTERN.lastIndex = 0;
      while ((match = MATH_PATTERN.exec(text))) {
        var start = match.index;
        var end = start + match[0].length;
        var startEntry = entryAt(entries, start);
        var endEntry = entryAt(entries, end - 1);
        if (startEntry && endEntry && startEntry !== endEntry) {
          spans.push({ start: start, end: end });
        }
      }

      /* Work backwards: edits at the end of the block leave the positions of
         earlier matches untouched. */
      for (var i = spans.length - 1; i >= 0; i -= 1) {
        var span = spans[i];
        var first = entryAt(entries, span.start);
        var last = entryAt(entries, span.end - 1);
        var range = document.createRange();
        range.setStart(first.node, span.start - first.start);
        range.setEnd(last.node, span.end - last.start);
        range.deleteContents();
        range.insertNode(
          document.createTextNode(text.slice(span.start, span.end))
        );
      }
    });
  }

  repairSplitMath();
  substitute(TEX_PATTERN, ["\\[", "\\("]);
  substitute(MATH_PATTERN, ["$"]);
})();
