#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Render a local, self-contained preview of the redesigned blog.

The production blog is a Jekyll site.  Ruby/Jekyll is not installed on this
machine, so this script reimplements just enough of the Jekyll pipeline
(front matter, markdown, posts, tags, pages) to render the new design as
static HTML under ``preview/out/`` for review in a browser.

Nothing in the production site is modified by this script.
"""

from __future__ import annotations

import html
import json
import math
import re
import shutil
import subprocess
import sys
from datetime import date, datetime
from pathlib import Path
from urllib.parse import quote

import yaml
from bs4 import BeautifulSoup, Comment

import markdown as md_lib
from pygments import highlight as pygments_highlight
from pygments.formatters import HtmlFormatter
from pygments.lexers import TextLexer, get_lexer_by_name
from pygments.util import ClassNotFound

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

PREVIEW_DIR = Path(__file__).resolve().parent
ROOT = PREVIEW_DIR.parent
THEME_DIR = PREVIEW_DIR / "theme"
OUT_DIR = PREVIEW_DIR / "out"
VENDOR_KATEX = THEME_DIR / "vendor" / "katex"
KATEX_RENDERER = PREVIEW_DIR / "katex-render.mjs"

# KaTeX ships with R's rmarkdown on this machine; reuse it instead of network.
KATEX_CANDIDATES = [
    Path(r"D:\anaconda\envs\seurat_env\lib\R\doc\html\katex"),
]


# ---------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------


def esc(value: object) -> str:
    return html.escape(str(value), quote=True)


def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8").lstrip("\ufeff")


def parse_front_matter(raw: str) -> tuple[dict, str]:
    match = re.match(r"^---\s*\n(.*?)\n---\s*\n?", raw, re.S)
    if not match:
        return {}, raw
    meta = yaml.safe_load(match.group(1)) or {}
    if not isinstance(meta, dict):
        meta = {}
    return meta, raw[match.end():]


def to_datetime(value) -> datetime:
    if isinstance(value, datetime):
        return value
    if isinstance(value, date):
        return datetime(value.year, value.month, value.day)
    text = str(value).strip()
    for fmt in ("%Y-%m-%d %H:%M:%S %z", "%Y-%m-%d %H:%M:%S", "%Y-%m-%d"):
        try:
            return datetime.strptime(text, fmt)
        except ValueError:
            continue
    return datetime(1970, 1, 1)


def url_quote(text: str) -> str:
    return quote(text, safe="")


# ---------------------------------------------------------------------------
# KaTeX
# ---------------------------------------------------------------------------


def vendor_katex() -> None:
    """Copy KaTeX css/fonts/renderer out of the local R installation."""
    source = None
    for candidate in KATEX_CANDIDATES:
        if candidate.is_dir() and (candidate / "katex.js").is_file():
            source = candidate
            break
    if source is None:
        raise SystemExit(
            "KaTeX assets not found. Set KATEX_SRC or install a local copy of "
            "katex (the preview needs katex.js, katex.css and fonts/)."
        )

    VENDOR_KATEX.mkdir(parents=True, exist_ok=True)
    fonts_dir = VENDOR_KATEX / "fonts"
    fonts_dir.mkdir(exist_ok=True)
    for name in ("katex.js", "katex.css", "LICENSE"):
        src = source / name
        if src.is_file():
            shutil.copyfile(src, VENDOR_KATEX / name)
    for woff2 in (source / "fonts").glob("*.woff2"):
        shutil.copyfile(woff2, fonts_dir / woff2.name)


def render_math(items: list[dict]) -> list[str]:
    """Render every LaTeX snippet with KaTeX in one node process."""
    if not items:
        return []
    node = shutil.which("node")
    if node is None:
        raise SystemExit("node was not found on PATH; it is needed to run KaTeX.")

    payload = json.dumps(
        [{"id": i, "tex": item["tex"], "display": item["display"]} for i, item in enumerate(items)],
        ensure_ascii=False,
    ).encode("utf-8")
    proc = subprocess.run(
        [node, str(KATEX_RENDERER), str(VENDOR_KATEX / "katex.js")],
        input=payload,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    if proc.returncode != 0:
        raise SystemExit(
            "KaTeX renderer failed:\n" + proc.stderr.decode("utf-8", "replace")
        )
    result = json.loads(proc.stdout.decode("utf-8"))
    if result.get("errors"):
        for err in result["errors"][:10]:
            print(f"  ! KaTeX fallback: {err['error'][:80]} :: {err['tex'][:60]!r}")
        if len(result["errors"]) > 10:
            print(f"  ! ... {len(result['errors']) - 10} more formula fallbacks")
    by_id = {item["id"]: item for item in result["results"]}
    return [by_id.get(i, {}).get("html", "") for i in range(len(items))]


# ---------------------------------------------------------------------------
# Markdown pipeline (fences, inline code, maths stashed before conversion)
# ---------------------------------------------------------------------------

FENCE_RE = re.compile(
    r"^(?P<fence>`{3,}|~{3,})[ \t]*(?P<info>[^\n]*)\n(?P<code>.*?)^(?P=fence)[ \t]*$",
    re.S | re.M,
)
LIST_ITEM_RE = re.compile(r"^ {0,3}(?:[-*+]|\d{1,9}[.)])\s+")
DISPLAY_MATH_RE = re.compile(r"\$\$(.+?)\$\$", re.S)
INLINE_MATH_RE = re.compile(
    r"(?<![\\$])\$(?![\s$])((?:(?!\n\s*\n)[^$])*?[^\s$])[ \t]*\$(?!\$)",
    re.S,
)


def warn_bare_pipes(text: str) -> None:
    """Warn about a kramdown pitfall the Python-Markdown preview cannot show.

    kramdown turns any line containing an unescaped ``|`` into a table, even
    without a header separator.  Inside inline maths the preview's table
    extension does not do that, so the local page can look fine while the
    production page is broken into table cells.  The source has to use
    ``\\mid`` / ``\\vert`` / ``\\lVert...\\rVert`` instead.
    """
    masked = DISPLAY_MATH_RE.sub(lambda match: " " * len(match.group(0)), text)
    for match in INLINE_MATH_RE.finditer(masked):
        if re.search(r"(?<!\\)\|", match.group(1)):
            line = masked.count("\n", 0, match.start()) + 1
            snippet = match.group(0).replace("\n", " ")[:80]
            print(
                f"  ! line {line}: bare '|' in inline math can become a kramdown "
                f"table — use \\mid / \\vert / \\lVert...\\rVert: {snippet}"
            )


MD_EXTENSIONS = ["extra", "sane_lists", "smarty"]

placeholders: list[tuple[str, object]] = []
math_items: list[dict] = []
math_indexes: list[int] = []


def stash(kind: str, payload: object) -> str:
    placeholders.append((kind, payload))
    return f"@@X{len(placeholders) - 1:04d}@@"


def stash_math(tex: str, display: bool) -> str:
    tex = tex.strip()
    math_items.append({"tex": tex, "display": display})
    math_indexes.append(len(math_items) - 1)
    return stash("math", len(math_items) - 1)


def _fence_repl(match: re.Match) -> str:
    info = (match.group("info") or "").strip().split()
    lang = info[0].lower() if info else ""
    return stash("fence", (lang, match.group("code")))


def stash_indented_code(text: str) -> str:
    """Protect four-space indented code blocks from the maths pass.

    Only blocks that real Markdown would treat as code are taken: the block
    must follow a blank line and must not be a continuation of a list item
    (list continuations are also indented).
    """
    lines = text.split("\n")
    out: list[str] = []
    in_list = False
    i = 0
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()
        is_indented = line.startswith("    ") or line.startswith("\t")
        prev_blank = i == 0 or lines[i - 1].strip() == ""
        if is_indented and prev_blank and not in_list:
            block: list[str] = []
            j = i
            while j < len(lines):
                current = lines[j]
                if current.startswith("    "):
                    block.append(current[4:])
                elif current.startswith("\t"):
                    block.append(current[1:])
                elif current.strip() == "":
                    block.append("")
                else:
                    break
                j += 1
            while block and block[-1] == "":
                block.pop()
            block_text = "\n".join(block)
            # A few posts indent whole prose paragraphs (with maths) by four
            # spaces by accident; those are not code and read badly as <pre>.
            looks_like_prose = (
                bool(re.search(r"[\u4e00-\u9fff]", block_text)) and "$" in block_text
            )
            if looks_like_prose:
                out.extend(block)
                out.append("")
            else:
                out.append(stash("indentcode", block_text))
                out.append("")
            i = j
            continue
        if stripped:
            if LIST_ITEM_RE.match(line):
                in_list = True
            elif not is_indented and not line.startswith(">"):
                in_list = False
        out.append(line)
        i += 1
    return "\n".join(out)


def preprocess_markdown(text: str) -> str:
    placeholders.clear()
    math_items.clear()
    math_indexes.clear()
    text = text.replace("\r\n", "\n")
    text = FENCE_RE.sub(_fence_repl, text)
    text = stash_indented_code(text)
    text = re.sub(r"``(.+?)``", lambda m: stash("inlinecode", m.group(1)), text, flags=re.S)
    text = re.sub(r"`([^`\n]+)`", lambda m: stash("inlinecode", m.group(1)), text)
    warn_bare_pipes(text)
    text = DISPLAY_MATH_RE.sub(lambda m: stash_math(m.group(1), True), text)
    text = INLINE_MATH_RE.sub(lambda m: stash_math(m.group(1), False), text)
    return text


def highlighted_code(lang: str, code: str) -> str:
    code = code.rstrip("\n") + "\n"
    formatter = HtmlFormatter(nowrap=True)
    try:
        lexer = get_lexer_by_name(lang, stripnl=False) if lang else TextLexer(stripnl=False)
    except ClassNotFound:
        lexer = TextLexer(stripnl=False)
    inner = pygments_highlight(code, lexer, formatter)
    label = f'<span class="code-lang">{esc(lang)}</span>' if lang else ""
    return f'<div class="code-block">{label}<pre><code>{inner}</code></pre></div>'


def strip_inline_styles(html_text: str) -> str:
    """Raw HTML copied from Notion/Typora carries rounded corners, soft
    shadows and orange captions; the theme owns that presentation now.
    Run this before KaTeX markup is injected, so generated styles survive."""
    soup = BeautifulSoup(html_text, "html.parser")
    for img in soup.find_all("img"):
        for attr in ("style", "width", "height", "class", "border"):
            img.attrs.pop(attr, None)
        if not img.get("alt"):
            img["alt"] = ""
        img["loading"] = "lazy"
        img["decoding"] = "async"
    for tag in soup.find_all(style=True):
        tag.attrs.pop("style", None)
    return str(soup)


def restore_math_inside_code(converted: str) -> str:
    """Some posts indent LaTeX far enough that Markdown turns the whole
    paragraph into a code block.  Code blocks that contain Chinese prose are
    lifted back into a paragraph (keeping the rendered maths); genuinely
    literal LaTeX in code is put back as its original TeX source."""
    soup = BeautifulSoup(converted, "html.parser")
    if not soup.select("pre .katex, pre .math-block, pre .math-fallback"):
        return converted

    def tex_of(node) -> str | None:
        annotation = node.find("annotation", attrs={"encoding": "application/x-tex"})
        return annotation.get_text() if annotation else None

    for pre in list(soup.find_all("pre")):
        if not pre.select(".katex, .math-block, .math-fallback"):
            continue
        if re.search(r"[\u4e00-\u9fff]", pre.get_text(" ")):
            lifted = soup.new_tag("div")
            lifted["class"] = "prose-lift"
            code = pre.find("code")
            source = code if code is not None else pre
            for child in list(source.children):
                lifted.append(child.extract())
            pre.replace_with(lifted)

    for pre in soup.find_all("pre"):
        for block in pre.select(".math-block"):
            tex = tex_of(block)
            block.replace_with(f"$${tex}$$" if tex else block.get_text())
        for span in pre.select(".katex"):
            tex = tex_of(span)
            span.replace_with(f"${tex}$" if tex else span.get_text())
        for fallback in pre.select("code.math-fallback"):
            fallback.replace_with(fallback.get_text())
    return str(soup)


def build_toc(soup: BeautifulSoup) -> list[dict]:
    toc: list[dict] = []
    for tag in soup.find_all(["h2", "h3"]):
        text = re.sub(r"\s+", " ", tag.get_text(" ", strip=True))
        if not text:
            continue
        index = len(toc) + 1
        ident = f"sec-{index}"
        tag["id"] = ident
        toc.append({"level": 2 if tag.name == "h2" else 3, "text": text, "id": ident})
    return toc


def render_body(raw_markdown: str) -> tuple[str, list[dict], int]:
    pre = preprocess_markdown(raw_markdown)
    converted = md_lib.markdown(pre, extensions=MD_EXTENSIONS)

    # raw HTML styling is dropped before KaTeX/code markup is injected
    converted = strip_inline_styles(converted)

    # maths: one node process renders the whole batch
    katex_html = render_math(math_items)

    for position, (kind, payload) in enumerate(placeholders):
        token = f"@@X{position:04d}@@"
        if kind == "fence":
            lang, code = payload  # type: ignore[misc]
            replacement = highlighted_code(lang, code)
            converted = re.sub(
                rf"<p>\s*{re.escape(token)}\s*</p>", lambda _m: replacement, converted
            )
            converted = converted.replace(token, replacement)
        elif kind == "inlinecode":
            converted = converted.replace(token, f"<code>{esc(payload)}</code>")
        elif kind == "indentcode":
            replacement = (
                '<div class="code-block"><pre><code>'
                + esc(payload)
                + "</code></pre></div>"
            )
            converted = re.sub(
                rf"<p>\s*{re.escape(token)}\s*</p>", lambda _m: replacement, converted
            )
            converted = converted.replace(token, replacement)
        elif kind == "math":
            index = int(payload)  # type: ignore[arg-type]
            rendered = katex_html[index] if index < len(katex_html) else ""
            if not rendered:
                rendered = f'<code class="math-fallback">{esc(math_items[index]["tex"])}</code>'
            if math_items[index]["display"]:
                replacement = f'<div class="math-block">{rendered}</div>'
                converted = re.sub(
                    rf"<p>\s*{re.escape(token)}\s*</p>", lambda _m: replacement, converted
                )
                converted = converted.replace(token, replacement)
            else:
                converted = converted.replace(token, rendered)

    converted = converted.replace("\\$", "$")
    converted = restore_math_inside_code(converted)
    soup = BeautifulSoup(converted, "html.parser")
    for table in soup.find_all("table"):
        wrapper = soup.new_tag("div")
        wrapper["class"] = "table-wrap"
        table.replace_with(wrapper)
        wrapper.append(table)
    for heading in soup.find_all("h1"):
        heading.name = "h2"
    toc = build_toc(soup)
    return str(soup), toc, len(math_items)


# ---------------------------------------------------------------------------
# Post model
# ---------------------------------------------------------------------------


def make_slug(stem: str, taken: set[str], dt: datetime) -> str:
    match = re.match(r"^\d{4}-\d{2}-\d{2}-(.*)$", stem)
    rest = match.group(1) if match else stem
    slug = re.sub(r"[^A-Za-z0-9]+", "-", rest).strip("-").lower()
    if len(re.sub(r"[^a-z]", "", slug)) < 2:
        slug = "note-" + dt.strftime("%Y-%m-%d")
    base = slug
    counter = 2
    while slug in taken:
        slug = f"{base}-{counter}"
        counter += 1
    taken.add(slug)
    return slug


def count_reading_minutes(text: str) -> int:
    cjk = len(re.findall(r"[\u4e00-\u9fff]", text))
    words = len(re.findall(r"[A-Za-z0-9_]+", re.sub(r"```.*?```", " ", text, flags=re.S)))
    minutes = math.ceil(cjk / 380 + words / 220)
    return max(1, minutes)


def make_excerpt(raw: str, limit: int = 96) -> str:
    text = re.sub(r"```.*?```", " ", raw, flags=re.S)
    text = re.sub(r"\$\$.*?\$\$", " ", text, flags=re.S)
    text = re.sub(r"\$[^$\n]*\$", " ", text)
    text = re.sub(r"!\[[^\]]*\]\([^)]*\)", " ", text)
    text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", text)
    text = re.sub(r"<[^>]+>", " ", text)
    text = re.sub(r"^\s{0,3}#{1,6}\s.*$", " ", text, flags=re.M)
    text = re.sub(r"^\s{0,3}>.*$", " ", text, flags=re.M)
    text = re.sub(r"[*_`~>|#-]{1,}", " ", text)
    text = re.sub(r"\s+", " ", text).strip()
    if not text:
        return ""
    if len(text) <= limit:
        return text
    cut = text[:limit]
    for mark in ("。", "！", "？", ".", ";", "；"):
        pos = cut.rfind(mark)
        if pos > limit * 0.55:
            return cut[: pos + 1]
    return cut.rstrip() + "…"


SECTION_ALIASES = {
    "tech": "tech",
    "技术": "tech",
    "技术博客": "tech",
    "notes": "notes",
    "note": "notes",
    "reflections": "notes",
    "感想": "notes",
    "个人感想": "notes",
    "随笔": "notes",
    "生活": "notes",
}


def section_key_from_meta(meta: dict, tags: list[str]) -> str:
    explicit = meta.get("section")
    if explicit is not None:
        mapped = SECTION_ALIASES.get(str(explicit).strip().lower())
        if mapped:
            return mapped
        mapped = SECTION_ALIASES.get(str(explicit).strip())
        if mapped:
            return mapped
    return "notes" if NOTE_TAGS.intersection(tags) else "tech"


def load_posts() -> list[dict]:
    posts = []
    taken: set[str] = set()
    for path in sorted((ROOT / "_posts").iterdir()):
        if path.suffix.lower() not in (".md", ".markdown"):
            continue
        meta, body = parse_front_matter(read_text(path))
        if meta.get("published") is False:
            continue
        dt = to_datetime(meta.get("date"))
        title = str(meta.get("title") or path.stem).strip()
        tags = [str(t).strip() for t in (meta.get("tags") or []) if str(t).strip()]
        header_img = str(meta.get("header-img") or "").strip()
        if header_img and not header_img.startswith("/"):
            header_img = "/" + header_img
        # do not emit a broken plate when the referenced file is gone
        if header_img and not (ROOT / header_img.lstrip("/")).is_file():
            print(f"  ! header image missing, skipped: {header_img}")
            header_img = ""
        author = str(meta.get("author") or "RuiRui").strip()
        body_html, toc, math_count = render_body(body)
        excerpt = make_excerpt(body)
        slug = make_slug(path.stem, taken, dt)
        posts.append(
            {
                "source": path,
                "slug": slug,
                "url": f"/preview/out/p/{slug}.html",
                "title": title,
                "subtitle": str(
                    meta.get("subtitle") or meta.get("description") or ""
                ).strip(),
                "date": dt,
                "iso": dt.strftime("%Y-%m-%d"),
                "display_date": dt.strftime("%Y.%m.%d"),
                "short_date": dt.strftime("%m.%d"),
                "year": dt.year,
                "tags": tags,
                "author": author,
                "header_img": header_img,
                "body_html": body_html,
                "toc": toc,
                "math_count": math_count,
                "reading_minutes": count_reading_minutes(body),
                "excerpt": excerpt,
                "section": section_key_from_meta(meta, tags),
            }
        )
    posts.sort(key=lambda p: p["date"], reverse=True)
    return posts


# ---------------------------------------------------------------------------
# Shared page chrome
# ---------------------------------------------------------------------------

INDEX_URL = "/preview/out/index.html"
TECH_URL = "/preview/out/tech.html"
REFLECTIONS_URL = "/preview/out/reflections.html"
TAGS_URL = "/preview/out/tags.html"
ABOUT_URL = "/preview/out/about.html"
DESIGN_URL = "/preview/out/design.html"
NOTFOUND_URL = "/preview/out/404.html"

# Two sections. A post belongs to 个人感想 when it carries one of these tags;
# otherwise it is filed under 技术博客.  A future Jekyll build can use an
# explicit `section:` front-matter key instead.
NOTE_TAGS = {"碎碎念", "随笔", "感想", "个人感想", "生活", "日记"}

SECTIONS = {
    "tech": {
        "key": "tech",
        "label": "技术",
        "title": "技术博客",
        "url": TECH_URL,
        "desc": "论文精读、方法笔记与工程实践",
    },
    "notes": {
        "key": "notes",
        "label": "感想",
        "title": "个人感想",
        "url": REFLECTIONS_URL,
        "desc": "实习、阅读，以及一些不一定有用的想法",
    },
}


def section_key(post: dict) -> str:
    return "notes" if NOTE_TAGS.intersection(post["tags"]) else "tech"


def nav_html(active: str) -> str:
    items = [
        ("tech", TECH_URL, "技术"),
        ("reflections", REFLECTIONS_URL, "感想"),
        ("tags", TAGS_URL, "标签"),
        ("about", ABOUT_URL, "关于"),
    ]
    out = []
    for key, href, label in items:
        current = ' aria-current="page"' if key == active else ""
        cls = "nav__link is-active" if key == active else "nav__link"
        out.append(f'<a class="{cls}" href="{href}"{current}>{label}</a>')
    return "\n        ".join(out)


def page_html(*, title: str, description: str, active: str, body: str) -> str:
    return f"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="color-scheme" content="light dark">
<title>{esc(title)}</title>
<meta name="description" content="{esc(description)}">
<link rel="stylesheet" href="/preview/theme/vendor/katex/katex.css">
<link rel="stylesheet" href="/preview/theme/style.css">
<link rel="alternate" type="application/rss+xml" title="RSS" href="/feed.xml">
<link rel="icon" href="/img/favicon.ico">
</head>
<body id="top">
<a class="skip" href="#main">跳到正文</a>

<header class="masthead">
  <div class="shell masthead__inner">
    <a class="brand" href="{INDEX_URL}">RuiRui <span class="brand__sub">Blog</span></a>
    <nav class="nav" aria-label="主导航">
        {nav_html(active)}
    </nav>
  </div>
</header>

<main id="main">
{body}
</main>

<footer class="footer">
  <div class="shell footer__inner">
    <p class="footer__note">© RuiRui · 版式预览稿</p>
    <p class="footer__links">
      <a href="/feed.xml">RSS</a>
      <a href="https://github.com/moonbyul-99">GitHub</a>
      <a href="mailto:sunrui171@mails.ucas.edu.cn">Email</a>
      <a href="{DESIGN_URL}">设计说明</a>
    </p>
  </div>
</footer>
<script src="/preview/theme/app.js" defer></script>
</body>
</html>
"""


def tags_inline(tags: list[str], prefix: str = "") -> str:
    parts = []
    for tag in tags:
        parts.append(
            f'<a href="{TAGS_URL}#{url_quote(tag)}">{prefix}{esc(tag)}</a>'
        )
    return '<span class="sep">/</span>'.join(parts)


# ---------------------------------------------------------------------------
# Pages
# ---------------------------------------------------------------------------


def archive_html(posts: list[dict]) -> str:
    years: dict[int, list[dict]] = {}
    for post in posts:
        years.setdefault(post["year"], []).append(post)

    year_blocks = []
    for year in sorted(years, reverse=True):
        entries = []
        for post in years[year]:
            meta_bits = [f'<span>{esc(tag)}</span>' for tag in post["tags"]]
            meta_bits.append(f"<span>约 {post['reading_minutes']} 分钟</span>")
            meta_line = '<span class="dot">·</span>'.join(meta_bits)
            entries.append(
                f"""        <li class="entry">
          <time class="entry__date" datetime="{post['iso']}">{post['short_date']}</time>
          <div class="entry__body">
            <h3 class="entry__title"><a href="{post['url']}">{esc(post['title'])}</a></h3>
            <p class="entry__excerpt">{esc(post['excerpt'])}</p>
            <p class="entry__meta">{meta_line}</p>
          </div>
        </li>"""
            )
        year_blocks.append(
            f"""    <section class="year">
      <h2 class="year__title">
        <span class="year__num">{year}</span>
        <span class="year__rule" aria-hidden="true"></span>
        <span class="year__count">{len(years[year])} 篇</span>
      </h2>
      <ol class="entries">
{chr(10).join(entries)}
      </ol>
    </section>"""
        )
    return "\n".join(year_blocks)


def render_index(posts: list[dict], tag_counts: dict[str, int]) -> str:
    top_tags = [t for t, _ in sorted(tag_counts.items(), key=lambda kv: (-kv[1], kv[0]))[:3]]
    topics = " · ".join(top_tags)

    tech_posts = [p for p in posts if p["section"] == "tech"]
    note_posts = [p for p in posts if p["section"] == "notes"]

    section_rows = []
    for key in ("tech", "notes"):
        info = SECTIONS[key]
        members = tech_posts if key == "tech" else note_posts
        section_rows.append(
            f"""    <a class="section-row" href="{info['url']}">
      <span class="section-row__name">{info['title']}</span>
      <span class="section-row__desc">{info['desc']}</span>
      <span class="section-row__meta">{len(members)} 篇</span>
    </a>"""
        )

    recent = posts[:8]
    recent_items = []
    for post in recent:
        recent_items.append(
            f"""      <li class="recent__item">
        <time class="recent__date" datetime="{post['iso']}">{post['short_date']}</time>
        <span class="recent__section">{SECTIONS[post['section']]['label']}</span>
        <a class="recent__link" href="{post['url']}">{esc(post['title'])}</a>
      </li>"""
        )

    body = f"""<div class="shell">
  <section class="hero">
    <p class="hero__topics">{esc(topics)}</p>
    <h1 class="hero__title">RuiRui Blog</h1>
    <p class="hero__quote">Every failure is leading towards success.</p>
  </section>

  <section class="sections" aria-label="栏目">
{chr(10).join(section_rows)}
  </section>

  <section class="recent" aria-label="最近更新">
    <h2 class="recent__head">
      <span class="recent__title">最近更新</span>
      <span class="recent__count">技术 {len(tech_posts)} · 感想 {len(note_posts)}</span>
    </h2>
    <ol class="recent__list">
{chr(10).join(recent_items)}
    </ol>
  </section>
</div>"""
    return page_html(
        title="RuiRui Blog · 技术博客与个人感想",
        description="RuiRui 的个人博客：技术笔记（计算生物学、机器学习、论文阅读）与个人感想。",
        active="",
        body=body,
    )


def render_tech(posts: list[dict]) -> str:
    tech_posts = [p for p in posts if p["section"] == "tech"]
    body = f"""<div class="shell">
  <header class="page-head">
    <h1 class="page-head__title">技术博客</h1>
    <p class="page-head__note">{len(tech_posts)} 篇 · 按年份</p>
  </header>
  <div class="archive">
{archive_html(tech_posts)}
  </div>
</div>"""
    return page_html(
        title="技术博客 · RuiRui Blog",
        description="计算生物学、机器学习与论文阅读的技术笔记。",
        active="tech",
        body=body,
    )


def render_reflections(posts: list[dict]) -> str:
    note_posts = [p for p in posts if p["section"] == "notes"]
    if note_posts:
        blocks = []
        for post in note_posts:
            meta = " · ".join([post["display_date"], *post["tags"]])
            blocks.append(
                f"""    <article class="reflection">
      <p class="reflection__meta">{esc(meta)}</p>
      <h2 class="reflection__title"><a href="{post['url']}">{esc(post['title'])}</a></h2>
      <p class="reflection__excerpt">{esc(post['excerpt'])}</p>
    </article>"""
            )
        listing = chr(10).join(blocks)
    else:
        listing = '<p class="reflections__empty">还没有感想，之后会补上。</p>'

    body = f"""<div class="shell">
  <div class="reflections">
    <header class="page-head">
      <h1 class="page-head__title">个人感想</h1>
      <p class="page-head__note">{len(note_posts)} 篇</p>
      <p class="page-head__lede">实习、阅读，以及一些不一定有用的想法。</p>
    </header>
{listing}
  </div>
</div>"""
    return page_html(
        title="个人感想 · RuiRui Blog",
        description="实习、阅读与一些个人随想。",
        active="reflections",
        body=body,
    )


def render_post(post: dict, posts: list[dict]) -> str:
    section = SECTIONS[post["section"]]
    siblings = [p for p in posts if p["section"] == post["section"]]
    index = siblings.index(post)
    newer = siblings[index - 1] if index > 0 else None
    older = siblings[index + 1] if index + 1 < len(siblings) else None

    kicker_parts = [
        f'<a class="post__section" href="{section["url"]}">{section["title"]}</a>',
        f'<time datetime="{post["iso"]}">{post["display_date"]}</time>',
        tags_inline(post["tags"]),
    ]
    kicker = '<span class="sep">/</span>'.join(kicker_parts)

    subtitle = (
        f'<p class="post__subtitle">{esc(post["subtitle"])}</p>'
        if post["subtitle"]
        else ""
    )
    plate = (
        f'<figure class="post__plate"><img src="{esc(post["header_img"])}" alt="" '
        'loading="lazy" decoding="async"></figure>'
        if post["header_img"]
        else ""
    )

    toc = post["toc"]
    toc_aside = ""
    toc_condensed = ""
    if toc:
        aside_items = "\n          ".join(
            f'<li class="toc__item toc__item--h{item["level"]}"><a href="#{item["id"]}">{esc(item["text"])}</a></li>'
            for item in toc
        )
        toc_aside = f"""<aside class="toc" aria-label="本文目录">
        <p class="toc__label">目录</p>
        <ol class="toc__list">
          {aside_items}
        </ol>
      </aside>"""
        condensed_items = "\n          ".join(
            f'<li class="toc-condensed__h{item["level"]}"><a href="#{item["id"]}">{esc(item["text"])}</a></li>'
            for item in toc
        )
        toc_condensed = f"""<details class="toc-condensed">
        <summary>本文目录</summary>
        <ol>
          {condensed_items}
        </ol>
      </details>"""

    nav_items = []
    if older:
        nav_items.append(
            f"""<a class="post-nav__item post-nav__item--prev" href="{older['url']}">
        <span class="post-nav__label">上一篇</span>
        <span class="post-nav__title">{esc(older['title'])}</span>
      </a>"""
        )
    if newer:
        nav_items.append(
            f"""<a class="post-nav__item post-nav__item--next" href="{newer['url']}">
        <span class="post-nav__label">下一篇</span>
        <span class="post-nav__title">{esc(newer['title'])}</span>
      </a>"""
        )
    post_nav = (
        '<nav class="post-nav" aria-label="相邻文章">\n      '
        + "\n      ".join(nav_items)
        + "\n    </nav>"
        if nav_items
        else ""
    )

    tag_footer = '<span class="sep">·</span>'.join(
        f'<a href="{TAGS_URL}#{url_quote(tag)}">{esc(tag)}</a>' for tag in post["tags"]
    )

    body = f"""<div class="shell">
  <div class="post-layout">
      {toc_aside}

      <article class="post">
        <header class="post__header">
          <p class="post__kicker">{kicker}</p>
          <h1 class="post__title">{esc(post['title'])}</h1>
          {subtitle}
          <p class="post__byline">{esc(post['author'])} · 约 {post['reading_minutes']} 分钟</p>
        </header>

        {plate}

        {toc_condensed}

        <div class="post__body prose">
{post['body_html']}
        </div>

        <footer class="post__footer">
          <p class="post__tags">{tag_footer}</p>
          {post_nav}
          <section class="comments" id="comments">
            <h2 class="comments__title">评论</h2>
            <p class="comments__note">评论由 GitHub Issues（utterances）承载，预览环境不加载。</p>
            <div class="comments__frame">评论区将在正式站点显示在这里</div>
          </section>
          <p class="to-top"><a href="#top">回到顶部 ↑</a></p>
        </footer>
      </article>
  </div>
</div>"""

    return page_html(
        title=f"{post['title']} · RuiRui Blog",
        description=post["excerpt"] or "RuiRui Blog",
        active="tech" if post["section"] == "tech" else "reflections",
        body=body,
    )


def render_tags(posts: list[dict], tag_counts: dict[str, int]) -> str:
    by_tag: dict[str, list[dict]] = {}
    for post in posts:
        for tag in post["tags"]:
            by_tag.setdefault(tag, []).append(post)

    ordered = sorted(by_tag.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    blocks = []
    for tag, tag_posts in ordered:
        rows = []
        for post in sorted(tag_posts, key=lambda p: p["date"], reverse=True):
            rows.append(
                f"""        <li><time datetime="{post['iso']}">{post['display_date']}</time><a href="{post['url']}">{esc(post['title'])}</a></li>"""
            )
        blocks.append(
            f"""    <section class="tag-block" id="{esc(tag)}">
      <h2 class="tag-block__name">{esc(tag)} <span class="tag-block__count">{len(tag_posts)}</span></h2>
      <ul class="tag-block__posts">
{chr(10).join(rows)}
      </ul>
    </section>"""
        )

    body = f"""<div class="shell">
  <header class="page-head">
    <h1 class="page-head__title">标签</h1>
    <p class="page-head__note">{len(by_tag)} 个标签 · {len(posts)} 篇笔记</p>
  </header>
  <div class="tag-index">
{chr(10).join(blocks)}
  </div>
</div>"""
    return page_html(
        title="标签 · RuiRui Blog",
        description="按标签浏览 RuiRui 的所有笔记。",
        active="tags",
        body=body,
    )


def render_about() -> str:
    raw = read_text(ROOT / "about.html")
    soup = BeautifulSoup(raw, "html.parser")
    for node in soup.find_all(["script", "style", "select"]):
        node.decompose()
    for node in soup.find_all(string=lambda s: isinstance(s, Comment)):
        node.extract()
    bio = soup.select_one(".zh")
    if bio is None:
        bio = soup
    for node in bio.find_all(["script", "style"]):
        node.decompose()
    # demote the small "Talks" heading to the article scale
    for heading in bio.find_all(["h4", "h5", "h6"]):
        heading.name = "h2"
    for anchor in bio.find_all("a"):
        anchor.attrs.pop("target", None)

    bio_html = "\n".join(str(child) for child in bio.children).strip()
    body = f"""<div class="shell">
  <header class="page-head">
    <h1 class="page-head__title">关于</h1>
    <p class="page-head__note">RuiRui · 计算生物学</p>
  </header>
  <div class="about">
    <figure class="about__portrait">
      <img src="/img/sunrui_ai.jpg" alt="RuiRui" loading="lazy" decoding="async">
      <figcaption>RuiRui</figcaption>
    </figure>
    <div class="about__bio prose">
{bio_html}
      <p class="about__contact">邮箱 <a href="mailto:sunrui171@mails.ucas.edu.cn">sunrui171@mails.ucas.edu.cn</a></p>
    </div>
  </div>
</div>"""
    return page_html(
        title="关于 · RuiRui Blog",
        description="关于 RuiRui：计算生物学博士生，记录学习与阅读。",
        active="about",
        body=body,
    )


def render_design() -> str:
    body = """<div class="shell">
  <div class="notes">
  <header class="page-head">
    <h1 class="page-head__title">设计说明</h1>
    <p class="page-head__note">版式预览稿 · 供审阅</p>
  </header>

  <div class="notes__body">
    <div class="prose">
      <p>这一版在上一稿的基础上改了两件事：整站改成纯白 / 纯黑，去掉全部米色；同时把博客分成「技术博客」和「个人感想」两个栏目。旧模板（Bootstrap + 全屏照片头图 + 卡片标签）没有保留，正式站点仍未改动，你看到的所有页面都是本地生成的预览。</p>

      <h2>界面是黑白，图片和代码保持原样</h2>
      <ul class="notes-list">
        <li>背景纯白 <code>#ffffff</code>，正文墨黑 <code>#111111</code>，分隔线是极浅的灰；深色模式是纯黑底加近白字。</li>
        <li>没有彩色强调色：链接是黑色加下划线，当前导航和当前目录只靠颜色明暗与字重区分。</li>
        <li><strong>图片不参与黑白处理</strong>：关于页头像、文章题图和正文里的截图都保持原色。</li>
        <li><strong>代码高亮保留正常的语法配色</strong>（关键字、字符串、数字各用固定颜色），只影响代码块内部，不影响页面整体配色。</li>
        <li>没有渐变、色块、阴影、圆角卡片；层级全靠字号、留白和 1px 细线。</li>
        <li>中文正文用衬线（Noto Serif SC / 宋体），界面小字用无衬线，剩下的交给留白。</li>
      </ul>

      <h2>两个栏目</h2>
      <ul class="notes-list">
        <li>首页顶部是「技术博客 / 个人感想」两个入口，下面是最近更新，每条前面标明所属栏目。</li>
        <li><strong>技术博客</strong>：论文精读、方法笔记、工程实践，按年份归档；文章页是窄栏正文加左侧目录。</li>
        <li><strong>个人感想</strong>：只放随笔类内容，单栏大标题列表。原来的「碎碎念」标签自动归入这里，目前有 1 篇（「360大模型算法实习经历」）。</li>
        <li>分类规则：带 <code>碎碎念 / 随笔 / 感想 / 个人感想 / 生活 / 日记</code> 任一标签的文章归入个人感想，其余归入技术博客；也可以在 front matter 里写 <code>section: notes</code> 或 <code>section: tech</code> 直接指定（预览已支持）。</li>
      </ul>

      <h2>和旧版的主要区别</h2>
      <table>
        <thead>
          <tr><th>部分</th><th>旧版</th><th>新版</th></tr>
        </thead>
        <tbody>
          <tr><td>结构</td><td>所有文章混在一个列表里</td><td>技术博客 / 个人感想 两个栏目，各有列表页</td></tr>
          <tr><td>首页</td><td>全屏照片头图 + 深色遮罩 + 侧栏</td><td>黑白刊头 + 两个栏目入口 + 最近更新</td></tr>
          <tr><td>文章页</td><td>大图头图 + 卡片式正文区</td><td>小字标签行 + 衬线大标题 + 窄栏正文 + 边栏目录</td></tr>
          <tr><td>标签</td><td>彩色胶囊、标签云</td><td>两栏索引，标签名 + 篇数 + 日期列表</td></tr>
          <tr><td>公式</td><td>依赖已停止服务的 MathJax CDN</td><td>本地 KaTeX 预渲染，不依赖网络</td></tr>
          <tr><td>配色</td><td>青色强调 + 灰色侧栏</td><td>界面纯白纸 + 墨黑字，无彩色；深色为纯黑底；图片和代码高亮保留原色</td></tr>
        </tbody>
      </table>

      <h2>技术上是怎样预览的</h2>
      <p>生产站点是 Jekyll，但这台机器没有 Ruby，所以预览由本地脚本直接读取 <code>_posts</code> 生成：Markdown 转 HTML、LaTeX 用本地 KaTeX 预渲染、标签与栏目页一并生成。生成的页面在 <code>preview/out/</code>，由本地服务器提供访问。正式落地时会把同一套版式写回 Jekyll 的 layouts 与 CSS。</p>

      <h2>想请你确认</h2>
      <ol class="notes-list">
        <li>黑白够不够「干脆」？还是想保留一个只在链接上出现的小强调色。</li>
        <li>栏目的划分和命名是否合适（现在叫「技术博客 / 个人感想」，也可以换成「技术 / 随笔」）。「360大模型算法实习经历」我归到了个人感想，如果还有别的文章要归过去，告诉我标题即可。</li>
        <li>正文首行缩进 2 个字符，保留还是改成段间留白？</li>
        <li>正文字号 18px、行高 1.85、栏宽 688px，是否合适？</li>
        <li>文章页的「题图」：保留、还是完全去掉照片？</li>
        <li>目录放在宽屏左侧边栏、窄屏折叠成「本文目录」，位置可以改到右侧或去掉。</li>
      </ol>

      <h2>已知的小问题</h2>
      <ul class="notes-list">
        <li><code>scRNA-seq分析基本流程</code> 里有一张图片 <code>/img/20231020/pca_var_raw.png</code> 在仓库中不存在（旧版同样会裂图），需要你确认原本想用哪张图。</li>
        <li><code>生信笔记-1</code> 有一段正文被缩进了 4 个空格，Markdown 会当成代码块；预览里已自动还原成段落并重新渲染公式，落地时建议直接修源文件。</li>
        <li>预览里的评论框是占位；正式站点会接回原来的 utterances 评论。</li>
      </ul>

      <p class="notes__aside">改法：先看首页、技术博客和一篇感想，再告诉我哪几条要调整。直接把序号写给我即可，例如「2 改成技术/随笔、3 改成不缩进、5 去掉题图」。深色模式可以按系统切换，或在链接后加 <code>?theme=dark</code> 强制查看。</p>
    </div>
  </div>
  </div>
</div>"""
    return page_html(
        title="设计说明 · RuiRui Blog 预览",
        description="重做版博客的版式说明与审阅要点。",
        active="",
        body=body,
    )


def render_notfound() -> str:
    body = f"""<div class="shell">
  <div class="notfound">
    <p class="notfound__code">404</p>
    <p class="notfound__text">这一页好像走丢了。</p>
    <p class="notfound__link"><a href="{INDEX_URL}">返回文章列表 →</a></p>
  </div>
</div>"""
    return page_html(
        title="页面未找到 · RuiRui Blog",
        description="页面未找到。",
        active="",
        body=body,
    )


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------


def main() -> int:
    if not (ROOT / "_config.yml").is_file():
        raise SystemExit("Run this script inside the blog repository.")
    vendor_katex()
    posts = load_posts()
    tag_counts: dict[str, int] = {}
    for post in posts:
        for tag in post["tags"]:
            tag_counts[tag] = tag_counts.get(tag, 0) + 1

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    stem_dir = OUT_DIR / "p"
    stem_dir.mkdir(exist_ok=True)
    for stale in list(stem_dir.glob("*.html")) + list(OUT_DIR.glob("*.html")):
        stale.unlink()

    files: dict[Path, str] = {
        OUT_DIR / "index.html": render_index(posts, tag_counts),
        OUT_DIR / "tech.html": render_tech(posts),
        OUT_DIR / "reflections.html": render_reflections(posts),
        OUT_DIR / "tags.html": render_tags(posts, tag_counts),
        OUT_DIR / "about.html": render_about(),
        OUT_DIR / "design.html": render_design(),
        OUT_DIR / "404.html": render_notfound(),
    }
    for post in posts:
        files[OUT_DIR / "p" / f"{post['slug']}.html"] = render_post(post, posts)

    for path, content in files.items():
        path.write_text(content, encoding="utf-8")

    total_math = sum(post["math_count"] for post in posts)
    print(f"built {len(files)} pages for {len(posts)} posts "
          f"({len(tag_counts)} tags, {total_math} formulas)")
    print(f"output: {OUT_DIR}")
    for post in posts:
        print(f"  - {post['display_date']}  {post['title']}  ->  p/{post['slug']}.html")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
