#!/usr/bin/env python3
"""Render the local Markdown report as one self-contained HTML file."""

from __future__ import annotations

import base64
import mimetypes
import re
import sys
from pathlib import Path

sys.path.insert(0, r"C:\microeco_runtime\render_deps")
import markdown  # type: ignore  # noqa: E402


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "reports" / "microeco_amplicon_report.md"
OUTPUT = ROOT / "reports" / "microeco_amplicon_report.html"


CSS = r"""
:root {
  --ink: #17212b;
  --muted: #5f6f79;
  --accent: #0f766e;
  --accent-dark: #0b5c56;
  --accent-soft: #e7f5f2;
  --paper: #ffffff;
  --canvas: #f3f6f5;
  --line: #dbe5e2;
  --code: #eef3f2;
  --shadow: 0 10px 30px rgba(18, 50, 47, 0.08);
}
* { box-sizing: border-box; }
html { scroll-behavior: smooth; scroll-padding-top: 24px; }
body {
  margin: 0;
  color: var(--ink);
  background:
    radial-gradient(circle at 12% 4%, rgba(15, 118, 110, .09), transparent 28rem),
    var(--canvas);
  font-family: "Segoe UI", "Microsoft YaHei", "PingFang SC", "Noto Sans CJK SC", Arial, sans-serif;
  font-size: 16px;
  line-height: 1.78;
  -webkit-font-smoothing: antialiased;
}
.layout {
  width: min(1500px, calc(100% - 40px));
  margin: 0 auto;
  padding: 28px 0 60px;
  display: grid;
  grid-template-columns: 270px minmax(0, 1fr);
  gap: 28px;
  align-items: start;
}
.sidebar {
  position: sticky;
  top: 24px;
  max-height: calc(100vh - 48px);
  overflow: auto;
  padding: 20px 18px 22px;
  border: 1px solid var(--line);
  border-radius: 16px;
  background: rgba(255, 255, 255, .94);
  box-shadow: var(--shadow);
  backdrop-filter: blur(10px);
}
.toc-label {
  margin: 0 0 10px;
  color: var(--accent);
  font-size: .78rem;
  font-weight: 800;
  letter-spacing: .13em;
  text-transform: uppercase;
}
.toc > ul { margin: 0; padding: 0; list-style: none; }
.toc ul ul { margin: .2rem 0 .35rem .72rem; padding-left: .7rem; border-left: 2px solid var(--accent-soft); }
.toc li { margin: 2px 0; }
.toc a {
  display: block;
  padding: 5px 8px;
  border-radius: 7px;
  color: #3c4d56;
  font-size: .875rem;
  line-height: 1.42;
  text-decoration: none;
  transition: background .16s ease, color .16s ease, transform .16s ease;
}
.toc a:hover { color: var(--accent-dark); background: var(--accent-soft); transform: translateX(2px); }
.toc a.active { color: #fff; background: var(--accent); font-weight: 650; }
.content {
  min-width: 0;
  padding: clamp(26px, 4vw, 58px) clamp(24px, 5vw, 72px) 64px;
  border: 1px solid rgba(219, 229, 226, .9);
  border-radius: 20px;
  background: var(--paper);
  box-shadow: var(--shadow);
}
h1, h2, h3, h4 { color: #16332f; line-height: 1.3; font-weight: 720; }
h1 {
  margin: 0 0 1.25rem;
  padding-bottom: 1.1rem;
  border-bottom: 4px solid var(--accent);
  font-size: clamp(1.9rem, 3.3vw, 2.7rem);
  letter-spacing: -.025em;
}
h2 {
  margin: 3.1rem 0 1rem;
  padding-bottom: .55rem;
  border-bottom: 1px solid var(--line);
  font-size: clamp(1.45rem, 2.3vw, 1.9rem);
  color: var(--accent-dark);
}
h3 { margin: 2rem 0 .65rem; font-size: 1.22rem; color: #22443f; }
p { margin: .65rem 0 1rem; }
a { color: var(--accent-dark); text-decoration-thickness: .08em; text-underline-offset: .18em; }
a:hover { color: #064e49; }
strong { color: #102f2b; font-weight: 720; }
ul, ol { padding-left: 1.45rem; margin: .6rem 0 1.15rem; }
li { margin: .28rem 0; padding-left: .15rem; }
li::marker { color: var(--accent); font-weight: 700; }
blockquote {
  margin: 1.2rem 0;
  padding: .85rem 1rem;
  border-left: 4px solid var(--accent);
  border-radius: 0 9px 9px 0;
  background: var(--accent-soft);
  color: #264b46;
}
code {
  padding: .13em .38em;
  border-radius: 5px;
  background: var(--code);
  color: #174a44;
  font-family: "Cascadia Code", Consolas, monospace;
  font-size: .9em;
  overflow-wrap: anywhere;
}
pre {
  overflow: auto;
  padding: 1rem 1.1rem;
  border-radius: 12px;
  background: #132622;
  color: #e7f7f3;
}
pre code { padding: 0; background: transparent; color: inherit; }
hr { margin: 2.2rem 0; border: 0; border-top: 1px solid var(--line); }
.table-wrap {
  width: 100%;
  margin: 1.15rem 0 1.5rem;
  overflow-x: auto;
  border: 1px solid var(--line);
  border-radius: 12px;
}
table {
  width: 100%;
  border-collapse: collapse;
  border-spacing: 0;
  font-size: .925rem;
  line-height: 1.58;
}
thead { background: var(--accent); color: #fff; }
th { padding: .75rem .85rem; text-align: left; font-weight: 680; white-space: nowrap; }
td { padding: .72rem .85rem; border-top: 1px solid var(--line); vertical-align: top; }
tbody tr:nth-child(even) { background: #f7faf9; }
tbody tr:hover { background: #edf7f5; }
td:first-child { font-weight: 560; color: #213d39; }
img {
  display: block;
  max-width: 100%;
  height: auto;
  margin: 1.25rem auto .55rem;
  padding: 8px;
  border: 1px solid var(--line);
  border-radius: 13px;
  background: #fff;
  box-shadow: 0 8px 26px rgba(18, 50, 47, .1);
}
p:has(> img:only-child) {
  margin: 1.8rem 0 2.2rem;
  padding: .45rem;
  border-radius: 15px;
  background: #f7faf9;
}
p:has(> img:only-child) img { margin: 0 auto; }
.report-footer {
  margin-top: 3rem;
  padding-top: 1.2rem;
  border-top: 1px solid var(--line);
  color: var(--muted);
  font-size: .85rem;
}
.back-top {
  position: fixed;
  right: 24px;
  bottom: 24px;
  width: 42px;
  height: 42px;
  border: 0;
  border-radius: 50%;
  background: var(--accent);
  color: #fff;
  box-shadow: 0 5px 18px rgba(15, 118, 110, .35);
  cursor: pointer;
  font-size: 1.15rem;
  opacity: 0;
  pointer-events: none;
  transform: translateY(8px);
  transition: opacity .2s ease, transform .2s ease;
}
.back-top.show { opacity: 1; pointer-events: auto; transform: translateY(0); }
@media (max-width: 1000px) {
  .layout { width: min(100% - 24px, 920px); grid-template-columns: 1fr; padding-top: 14px; }
  .sidebar { position: static; max-height: 310px; }
  .content { padding: 30px 22px 46px; }
}
@media print {
  body { background: #fff; font-size: 11pt; }
  .layout { display: block; width: 100%; padding: 0; }
  .sidebar, .back-top { display: none; }
  .content { border: 0; border-radius: 0; box-shadow: none; padding: 0; }
  h2, h3 { break-after: avoid; }
  table, img, blockquote { break-inside: avoid; }
  img { max-height: 20cm; object-fit: contain; }
  a { color: inherit; text-decoration: none; }
}
"""


JS = r"""
(() => {
  const links = [...document.querySelectorAll('.toc a')];
  const pairs = links.map(a => {
    const id = decodeURIComponent(a.getAttribute('href').slice(1));
    return [a, document.getElementById(id)];
  }).filter(([, target]) => target);
  const setActive = id => {
    links.forEach(a => a.classList.toggle('active', decodeURIComponent(a.getAttribute('href').slice(1)) === id));
  };
  if ('IntersectionObserver' in window && pairs.length) {
    const observer = new IntersectionObserver(entries => {
      const visible = entries.filter(e => e.isIntersecting).sort((a, b) => a.boundingClientRect.top - b.boundingClientRect.top);
      if (visible.length) setActive(visible[0].target.id);
    }, { rootMargin: '-8% 0px -72% 0px', threshold: [0, 1] });
    pairs.forEach(([, target]) => observer.observe(target));
  }
  const button = document.querySelector('.back-top');
  const onScroll = () => button.classList.toggle('show', window.scrollY > 700);
  window.addEventListener('scroll', onScroll, { passive: true });
  button.addEventListener('click', () => window.scrollTo({ top: 0, behavior: 'smooth' }));
})();
"""


def embed_images(html: str, base_dir: Path) -> tuple[str, int]:
    pattern = re.compile(r'(<img\b[^>]*?\bsrc=")([^"]+)(")', re.IGNORECASE)
    count = 0

    def replace(match: re.Match[str]) -> str:
        nonlocal count
        src = match.group(2)
        if src.startswith(("data:", "http://", "https://")):
            return match.group(0)
        image_path = (base_dir / src).resolve()
        if not image_path.is_file():
            raise FileNotFoundError(f"Report image not found: {image_path}")
        mime = mimetypes.guess_type(image_path.name)[0] or "application/octet-stream"
        encoded = base64.b64encode(image_path.read_bytes()).decode("ascii")
        count += 1
        return f"{match.group(1)}data:{mime};base64,{encoded}{match.group(3)}"

    return pattern.sub(replace, html), count


def main() -> None:
    source_text = SOURCE.read_text(encoding="utf-8")
    md = markdown.Markdown(
        extensions=["tables", "fenced_code", "toc", "sane_lists", "attr_list"],
        extension_configs={"toc": {"toc_depth": "2-2", "title": ""}},
        output_format="html5",
    )
    body = md.convert(source_text)
    toc = md.toc
    body = re.sub(r"<table(\s[^>]*)?>", lambda m: f'<div class="table-wrap"><table{m.group(1) or ""}>', body)
    body = body.replace("</table>", "</table></div>")
    body, embedded_count = embed_images(body, SOURCE.parent)

    title_match = re.search(r"<h1[^>]*>(.*?)</h1>", body, re.DOTALL)
    page_title = re.sub(r"<[^>]+>", "", title_match.group(1)).strip() if title_match else SOURCE.stem
    html = f"""<!doctype html>
<html lang="zh-CN">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <meta name="color-scheme" content="light">
  <title>{page_title}</title>
  <style>{CSS}</style>
</head>
<body>
  <div class="layout">
    <aside class="sidebar" aria-label="报告目录">
      <div class="toc-label">Contents · 目录</div>
      {toc}
    </aside>
    <main class="content">
      {body}
      <footer class="report-footer">本地生成的单文件 HTML；所有报告插图已内嵌，可离线查看与打印。</footer>
    </main>
  </div>
  <button class="back-top" type="button" aria-label="返回顶部">↑</button>
  <script>{JS}</script>
</body>
</html>
"""
    OUTPUT.write_text(html, encoding="utf-8")
    ids = set(re.findall(r'id="([^"]+)"', html))
    anchors = re.findall(r'<a href="#([^"]+)"', html)
    broken_anchors = [anchor for anchor in anchors if anchor not in ids]
    image_sources = re.findall(r'<img[^>]+src="([^"]+)"', html)
    table_count = len(re.findall(r"<table(?:\s[^>]*)?>", html))
    wrapped_tables = html.count('class="table-wrap"')
    if broken_anchors:
        raise RuntimeError(f"Broken table-of-contents anchors: {broken_anchors}")
    if table_count != wrapped_tables:
        raise RuntimeError(f"Not all tables were wrapped: {table_count} vs {wrapped_tables}")
    if not image_sources or not all(src.startswith("data:image/") for src in image_sources):
        raise RuntimeError("The HTML still contains a non-embedded report image")
    print(f"Rendered: {OUTPUT}")
    print(f"Embedded images: {embedded_count}")
    print(f"HTML bytes: {OUTPUT.stat().st_size}")
    print(f"Tables: {table_count}; TOC links: {len(anchors)}; broken anchors: {len(broken_anchors)}")


if __name__ == "__main__":
    main()
