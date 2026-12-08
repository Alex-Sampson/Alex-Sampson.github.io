# Talks build tool

`/talks/` (public library) and `/talks/drafts/` (PIN-locked drafts) are static
pages. This tool prepares the deck files they link to.

```
TALKS_PIN=<pin> python3 _tools/talks/build.py --sources <folder>
```

`<folder>` is kept **outside this repository** and holds:

- `public/<id>.html` — public decks. Copied to `talks/<id>/index.html` with
  the fullscreen + back controls added. A title-slide `preview.html` is made
  from the deck, or taken from `public/<id>.preview.html` if present.
  Add a matching entry to `_data/talks.yml` for the card.
- `drafts/<id>.html` — draft decks/applets as single self-contained HTML files,
  plus optional `drafts/<id>.preview.html`.
- `drafts/catalog.json` — the draft cards: `id`, `kind` (`deck` | `applet`),
  `group`, `title`, `description`, `meta` (list), `updated` (YYYY-MM-DD).

Drafts are encrypted (AES-256-GCM, key = PBKDF2-SHA256 of the PIN, 600k
iterations, salt in `_data/talks_crypto.json`) into `talks/drafts/<id>/deck.bin`
and `talks/drafts/catalog.bin`. Only ciphertext is committed. This keeps drafts
semi-private: a short PIN can be brute-forced by someone determined.

**Publishing a draft:** move `drafts/<id>.html` to `public/`, remove it from
`catalog.json`, add its card to `_data/talks.yml`, and rerun the tool.

**Changing the PIN:** rerun with the new `TALKS_PIN` and `--new-salt`.
