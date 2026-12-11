/* RuiRui Blog — render LaTeX with a locally hosted KaTeX.
 *
 * kramdown (math_engine: mathjax) turns $$...$$ maths into
 * <script type="math/tex"> elements; single-$ maths and any maths the
 * markdown parser leaves alone are still plain text. Both are handled here.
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

  function render(tex, display) {
    var holder = document.createElement("span");
    if (display) holder.className = "math-block";
    try {
      holder.innerHTML = window.katex.renderToString(tex, {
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

  /* 1. maths emitted by kramdown as <script type="math/tex"> */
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

  /* 2. remaining $...$ / $$...$$ in text nodes */
  var walker = document.createTreeWalker(root, NodeFilter.SHOW_TEXT, {
    acceptNode: function (node) {
      if (!node.nodeValue || node.nodeValue.indexOf("$") === -1) {
        return NodeFilter.FILTER_REJECT;
      }
      var parent = node.parentElement;
      if (
        parent &&
        parent.closest("pre, code, script, style, .katex, .math-block")
      ) {
        return NodeFilter.FILTER_REJECT;
      }
      return NodeFilter.FILTER_ACCEPT;
    }
  });

  var nodes = [];
  while (walker.nextNode()) nodes.push(walker.currentNode);

  /* 单字符公式（如 $T$）也要命中，故内容部分用 *? 而非 +? */
  var MATH_PATTERN = /\$\$([\s\S]+?)\$\$|\$(?![\s$])([^$\n]*?[^\s$])\$(?!\$)/g;

  nodes.forEach(function (node) {
    var text = node.nodeValue;
    var match;
    var lastIndex = 0;
    var fragment = document.createDocumentFragment();
    var changed = false;

    while ((match = MATH_PATTERN.exec(text))) {
      changed = true;
      if (match.index > lastIndex) {
        fragment.appendChild(document.createTextNode(text.slice(lastIndex, match.index)));
      }
      var display = match[1] != null;
      var tex = (display ? match[1] : match[2]).trim();
      if (tex) fragment.appendChild(render(tex, display));
      lastIndex = MATH_PATTERN.lastIndex;
    }

    if (!changed) return;
    if (lastIndex < text.length) {
      fragment.appendChild(document.createTextNode(text.slice(lastIndex)));
    }
    node.parentNode.replaceChild(fragment, node);
  });
})();
