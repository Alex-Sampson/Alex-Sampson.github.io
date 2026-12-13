#!/usr/bin/env python3
"""Preview one course page locally, without Jekyll.

    python3 _tools/preview_course_page.py teaching/m431/lecture-01.html [port]

Then open http://127.0.0.1:4173/ and reload after each edit. The page is
rebuilt on every request and the browser is told not to keep copies.
This imitates the site layout (top bar, styles, background); it is not Jekyll.
"""
import functools, http.server, pathlib, re, sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
PAGE = ROOT / sys.argv[1]
PORT = int(sys.argv[2]) if len(sys.argv) > 2 else 4173
CDN = "https://cdn.jsdelivr.net/npm/katex@0.16.9/dist/"
FONTS = ("https://fonts.googleapis.com/css2?family=Source+Serif+4:opsz,wght@8..60,300;8..60,400;8..60,500;8..60,600"
         "&family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&display=swap")


def lecture_tree(course, here):
    """Stands in for _includes/lecture-tree.html."""
    data = (ROOT / "_data/notes" / f"{course}.yml").read_text()
    first = data.split("sections:\n", 1)[1].split('\n  - name:')[0]  # the lecture notes section
    items = []
    for n, entry in enumerate(first.split("      - label:")[1:], 1):
        field = dict(re.findall(r'^        (\w+): "(.*)"', entry, re.M))
        state = "here" if n == here else "past" if n < here else ""
        url = field.get("web") or f"/assets/teaching-materials/{course}/{field['file']}"
        tag = "" if "web" in field else ' <span class="pdf-tag">PDF</span>'
        mark = ' aria-current="page"' if n == here else ""
        items.append(f'<li class="{state}"><a class="plain" href="{url}"{mark}>{field["short"]}{tag}</a></li>')
    return f'<section class="lecture-tree"><h4>Lectures</h4><ol>{"".join(items)}</ol></section>'


def lecture_errata(course, here):
    """Stands in for _includes/lecture-errata.html."""
    head = (ROOT / "_data/notes" / f"{course}.yml").read_text().split("sections:\n", 1)[0]
    items = [re.search(r"'(.*)'", e)[1].replace("''", "'") for e in head.split("  - text: ")[1:] if f"lecture: {here}\n" in e]
    if not items:
        return ""
    js = (ROOT / "_includes/errata-open.js").read_text()
    lis = "".join(f"<li>{i}</li>" for i in items)
    return (f'<details class="errata" id="errata"><summary><span class="errata-title">Errata</span>'
            f'<span class="count">{len(items)} correction{"" if len(items) == 1 else "s"} to the PDF</span><span class="toggle"></span></summary>'
            f'<p>The original PDF of this lecture has these errors. This page already uses the corrected versions.</p>'
            f'<ul>{lis}</ul><p><a href="/teaching/{course}/#errata">Errata for the whole course</a></p></details><script>{js}</script>')


def lecture_course(course, here):
    """Stands in for _includes/lecture-course.html."""
    data = (ROOT / "_data/notes" / f"{course}.yml").read_text()
    slug = re.search(r'^slug: "(.*)"', data, re.M)[1]
    entry = data.split("sections:\n", 1)[1].split("      - label:")[here]
    pdf = re.search(r'file: "(.*)"', entry)[1]
    return (f'<section><h4>Course</h4><ul><li><a href="/teaching/{slug}/">All course notes</a></li>'
            f'<li><a href="/assets/teaching-materials/{course}/{pdf}">Original notes (PDF)</a></li></ul></section>')


def build(page=PAGE):
    _, front, body = page.read_text().split("---\n", 2)
    body = re.sub(r"\{\{ '([^']*)' \| relative_url \}\}", r"\1", body)
    body = re.sub(r'\{% include lecture-tree\.html id="(\w+)" n="(\d+)" %\}', lambda m: lecture_tree(m[1], int(m[2])), body)
    body = re.sub(r'\{% include lecture-errata\.html id="(\w+)" n="(\d+)" %\}', lambda m: lecture_errata(m[1], int(m[2])), body)
    body = re.sub(r'\{% include lecture-course\.html id="(\w+)" n="(\d+)" %\}', lambda m: lecture_course(m[1], int(m[2])), body)
    body = body.replace("{% raw %}", "").replace("{% endraw %}", "")
    if "{%" in body:
        return "<pre>This previewer does not understand other Liquid tags.</pre>"
    nav = re.findall(r'title: "(.*?)"\s+url: "(.*?)"', (ROOT / "_data/nav.yml").read_text())
    links = "".join(f'<a href="#" class="plain{" current" if t == "Teaching" else ""}">{t}</a>' for t, _u in nav)
    sheets = ["/assets/css/site.css", "/assets/css/motion.css"]
    sheets += re.findall(r"^extra_css:\s*(\S+)", front, re.M)
    css = "".join(f'<link rel="stylesheet" href="{s}">' for s in [FONTS, CDN + "katex.min.css", *sheets])
    return ('<!doctype html><html lang="en"><head><meta charset="utf-8">'
            f'<meta name="viewport" content="width=device-width,initial-scale=1">{css}</head>'
            '<body data-motion-bg="mesh"><header class="topbar"><div class="topbar-inner">'
            f'<a href="/" class="mono-mark plain">AS</a><nav class="topnav">{links}</nav></div></header>'
            f'{body}<script src="/assets/js/site.js"></script><script src="/assets/js/motion.js"></script>'
            f'<script src="{CDN}katex.min.js"></script></body></html>')


class Handler(http.server.SimpleHTTPRequestHandler):
    def end_headers(self):
        self.send_header("Cache-Control", "no-store, max-age=0")
        super().end_headers()

    def do_GET(self):
        path = self.path.split("?")[0]
        if path.startswith("/assets/"):
            del self.headers["If-Modified-Since"]
            return super().do_GET()
        lecture = re.fullmatch(r"/teaching/([\w-]+)/(lecture-\d+)/", path)  # links between lectures
        target = ROOT / "teaching" / lecture[1] / f"{lecture[2]}.html" if lecture else PAGE if path == "/" else None
        if target is None or not target.is_file():
            return self.send_error(404)
        page = build(target).encode()
        self.send_response(200)
        self.send_header("Content-Type", "text/html; charset=utf-8")
        self.send_header("Content-Length", str(len(page)))
        self.end_headers()
        self.wfile.write(page)


build()  # fail early if the page is missing
print(f"Previewing {sys.argv[1]} at http://127.0.0.1:{PORT}/")
http.server.ThreadingHTTPServer(("127.0.0.1", PORT), functools.partial(Handler, directory=str(ROOT))).serve_forever()
