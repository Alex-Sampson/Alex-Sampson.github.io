#!/usr/bin/env python3
"""Build the Talk Library decks and the encrypted drafts.

Public decks are copied into talks/<id>/ with the talk controls
(fullscreen + back) injected. Drafts are inlined into a single HTML file
each, encrypted with AES-256-GCM under a key derived from the drafts PIN
(PBKDF2-SHA256), and written to talks/drafts/<id>/deck.bin. The drafts
catalog (cards + previews) is encrypted the same way to talks/drafts/catalog.bin.

Plaintext draft sources never go in this repository. Keep them outside it
and pass their folder with --sources.

Usage:
  TALKS_PIN=xxxx python3 _tools/talks/build.py --sources /path/to/talk-sources

The sources folder holds:
  public/<id>.html             public decks (single-file HTML)
  drafts/<id>.html             draft decks or applets (single-file HTML)
  drafts/<id>.preview.html     optional title-slide preview for the draft card
  drafts/catalog.json          list of draft cards (see README.md)
"""
import argparse, base64, html, json, os, re, secrets, sys
from pathlib import Path
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cryptography.hazmat.primitives.kdf.pbkdf2 import PBKDF2HMAC
from cryptography.hazmat.primitives import hashes

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
TALKS = REPO / 'talks'
CRYPTO_JSON = REPO / '_data' / 'talks_crypto.json'
ITERATIONS = 600_000


def controls(back_href, back_label):
    css = (HERE / 'talk-controls.css').read_text()
    js = (HERE / 'talk-controls.js').read_text()
    style = f'<style id="talk-controls-style">{css}</style>'
    nav = f'''<nav id="talk-controls" aria-label="Talk controls">
<button type="button" aria-label="Enter fullscreen" title="Enter fullscreen" hidden>
  <span class="talk-control-icon" aria-hidden="true"><span class="talk-fullscreen-glyph"><span></span><span></span><span></span><span></span></span></span>
</button>
<a href="{back_href}" aria-label="{back_label}" title="{back_label}">
  <span class="talk-control-icon" aria-hidden="true"><span class="talk-back-glyph">×</span></span>
</a>
<span class="talk-control-status" role="status"></span>
</nav><script>(() => {{
{js}
}})();</script>'''
    return style, nav


def inject_controls(doc, back_href, back_label):
    style, nav = controls(back_href, back_label)
    doc = re.sub(r'</head>', lambda m: style + '</head>', doc, count=1, flags=re.I)
    doc = re.sub(r'<body([^>]*)>', lambda m: m.group(0) + nav, doc, count=1, flags=re.I)
    return doc


def title_preview(deck):
    """Title-slide preview for decks with <div id="stage"><section ...> (same as the old build)."""
    head = re.match(r'^[\s\S]*?</head>', deck, re.I)
    first = re.search(r'<div id="stage">\s*(<section\b[\s\S]*?</section>)', deck, re.I)
    if not head or not first:
        return None
    head = head.group(0).replace('</head>', '''<style>
#stage { transform: translate(-50%, -50%) scale(min(calc(100vw / 1280px), calc(100vh / 720px))); }
#stage > .slide { display: flex; }
</style></head>''')
    slide = re.sub(r'<aside class="notes">[\s\S]*?</aside>', '', first.group(1), flags=re.I)
    return f'{head}\n<body><div id="stage">{slide}</div></body></html>'


def derive_key(pin, salt):
    kdf = PBKDF2HMAC(algorithm=hashes.SHA256(), length=32, salt=salt, iterations=ITERATIONS)
    return kdf.derive(pin.encode())


def encrypt(key, data: bytes) -> bytes:
    iv = secrets.token_bytes(12)
    return iv + AESGCM(key).encrypt(iv, data, None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--sources', required=True, type=Path)
    ap.add_argument('--new-salt', action='store_true', help='rotate the salt (needed when the PIN changes)')
    args = ap.parse_args()
    pin = os.environ.get('TALKS_PIN')
    if not pin:
        sys.exit('Set TALKS_PIN in the environment.')

    # ---- public decks ----
    for src in sorted((args.sources / 'public').glob('*.html')):
        if src.name.endswith('.preview.html'):
            continue
        slug = src.stem
        out = TALKS / slug
        out.mkdir(parents=True, exist_ok=True)
        deck = src.read_text()
        (out / 'index.html').write_text(inject_controls(deck, '/talks/', 'Back to Talks'))
        custom = src.with_name(slug + '.preview.html')
        preview = custom.read_text() if custom.exists() else title_preview(deck)
        if preview:
            (out / 'preview.html').write_text(preview)
        print('public', slug)

    # ---- drafts ----
    if CRYPTO_JSON.exists() and not args.new_salt:
        meta = json.loads(CRYPTO_JSON.read_text())
        salt = base64.b64decode(meta['salt'])
    else:
        salt = secrets.token_bytes(16)
    key = derive_key(pin, salt)
    meta = {'salt': base64.b64encode(salt).decode(), 'iterations': ITERATIONS,
            'check': base64.b64encode(encrypt(key, b'talks-drafts')).decode()}
    CRYPTO_JSON.write_text(json.dumps(meta, indent=2) + '\n')

    ddir = args.sources / 'drafts'
    catalog = json.loads((ddir / 'catalog.json').read_text())
    out_root = TALKS / 'drafts'
    keep = set()
    for item in catalog:
        slug = item['id']
        keep.add(slug)
        doc = (ddir / f'{slug}.html').read_text()
        if item.get('kind', 'deck') == 'deck':
            doc = inject_controls(doc, '/talks/drafts/', 'Back to Drafts')
        out = out_root / slug
        out.mkdir(parents=True, exist_ok=True)
        (out / 'deck.bin').write_bytes(encrypt(key, doc.encode()))
        (out / 'index.html').write_text(LOADER.replace('{{TITLE}}', 'Draft'))
        prev = ddir / f'{slug}.preview.html'
        if prev.exists():
            item['preview'] = prev.read_text()
        print('draft', slug)
    (out_root / 'catalog.bin').write_bytes(encrypt(key, json.dumps(catalog).encode()))
    # drop drafts that are no longer in the catalog
    for d in out_root.iterdir():
        if d.is_dir() and d.name not in keep:
            for f in d.iterdir():
                f.unlink()
            d.rmdir()
            print('removed draft', d.name)


LOADER = '''---
layout: null
sitemap: false
---
<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="robots" content="noindex, nofollow">
<title>{{TITLE}} · Alex Sampson</title>
<style>
  body { margin: 0; min-height: 100svh; display: grid; place-items: center; background: #f7f3ee; color: #3a302a;
         font: 15px/1.5 "IBM Plex Sans", -apple-system, BlinkMacSystemFont, sans-serif; }
  a { color: inherit; }
</style>
</head>
<body>
<p id="draft-status" role="status">Unlocking draft…</p>
<script>window.TALKS_CRYPTO = {{ site.data.talks_crypto | jsonify }};</script>
<script src="/assets/js/drafts.js"></script>
<script>TalkDrafts.openDeck();</script>
</body>
</html>
'''

if __name__ == '__main__':
    main()
