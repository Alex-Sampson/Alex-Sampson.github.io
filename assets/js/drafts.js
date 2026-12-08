/* drafts.js — PIN-unlocked drafts for /talks/drafts/.
   Draft decks are stored AES-256-GCM encrypted; the key is derived from the
   PIN with PBKDF2-SHA256 (salt + iterations in window.TALKS_CRYPTO). After a
   correct PIN the derived key is kept in localStorage for seven days. */
(function () {
  'use strict';
  var C = window.TALKS_CRYPTO;
  var STORE = 'talks-drafts-key';
  var DAYS = 7;
  var enc = new TextEncoder();
  // site root, worked out from this script's own address (assets/js/drafts.js)
  var ROOT = new URL('../../', document.currentScript.src);
  function at(path) { return new URL(path, ROOT).href; }

  function b64(s) { return Uint8Array.from(atob(s), function (c) { return c.charCodeAt(0); }); }
  function tob64(u8) { var s = ''; for (var i = 0; i < u8.length; i++) s += String.fromCharCode(u8[i]); return btoa(s); }

  async function derive(pin) {
    var base = await crypto.subtle.importKey('raw', enc.encode(pin), 'PBKDF2', false, ['deriveBits']);
    var bits = await crypto.subtle.deriveBits(
      { name: 'PBKDF2', hash: 'SHA-256', salt: b64(C.salt), iterations: C.iterations }, base, 256);
    return new Uint8Array(bits);
  }
  function importKey(raw) { return crypto.subtle.importKey('raw', raw, 'AES-GCM', false, ['decrypt']); }
  function decrypt(key, buf) {
    buf = new Uint8Array(buf);
    return crypto.subtle.decrypt({ name: 'AES-GCM', iv: buf.slice(0, 12) }, key, buf.slice(12));
  }
  function storedRaw() {
    try {
      var v = JSON.parse(localStorage.getItem(STORE));
      if (!v || v.exp < Date.now() || v.salt !== C.salt) return null;
      return b64(v.k);
    } catch (e) { return null; }
  }
  function store(raw) {
    try { localStorage.setItem(STORE, JSON.stringify({ k: tob64(raw), exp: Date.now() + DAYS * 864e5, salt: C.salt })); } catch (e) {}
  }
  function lock() { try { localStorage.removeItem(STORE); } catch (e) {} }
  async function currentKey() { var raw = storedRaw(); return raw ? importKey(raw) : null; }
  async function unlock(pin) {
    var raw = await derive(pin);
    var key = await importKey(raw);
    try { await decrypt(key, b64(C.check)); } catch (e) { return null; }
    store(raw);
    return key;
  }
  async function fetchPlain(url, key) {
    var r = await fetch(url, { cache: 'no-cache' });
    if (!r.ok) throw new Error('HTTP ' + r.status);
    return new TextDecoder().decode(await decrypt(key, await r.arrayBuffer()));
  }

  function esc(s) {
    return String(s).replace(/[&<>"']/g, function (c) {
      return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c];
    });
  }
  function fmtDate(iso) {
    return new Date(iso + 'T12:00:00').toLocaleDateString('en-US', { month: 'short', day: 'numeric', year: 'numeric' });
  }
  var APPLET_SVG = '<svg viewBox="0 0 240 135" fill="none" aria-hidden="true">' +
    '<rect width="240" height="135" fill="var(--paper-soft)"/>' +
    '<path d="M28 76c0-24 38-42 69-42 34 0 35 53 70 53 16 0 31-12 42-25" stroke="var(--accent)" stroke-width="2"/>' +
    '<path d="M28 76c30 18 50 23 77 22 34-2 37-49 70-49 13 0 25 6 34 13" stroke="var(--blue)" stroke-width="2"/></svg>';

  function card(item) {
    var href = at('talks/drafts/' + item.id + '/');
    var preview = item.preview
      ? '<iframe title="" tabindex="-1" sandbox srcdoc="' + esc(item.preview) + '"></iframe>'
      : '<span class="talk-illustration">' + APPLET_SVG + '</span>';
    var meta = (item.meta || []).map(function (m) { return '<span>' + esc(m) + '</span>'; }).join('') +
      (item.updated ? '<span>Updated <time datetime="' + esc(item.updated) + '">' + fmtDate(item.updated) + '</time></span>' : '');
    return '<li class="talk">' +
      '<a class="talk-preview plain" href="' + href + '" tabindex="-1" aria-hidden="true">' + preview + '</a>' +
      '<div class="talk-body">' +
      '<h4 class="talk-title"><a href="' + href + '">' + esc(item.title) + '</a><span class="draft-badge">Draft</span></h4>' +
      '<p class="talk-desc">' + esc(item.description || '') + '</p>' +
      '<div class="talk-meta">' + meta + '</div></div></li>';
  }

  function render(catalog, root) {
    var groups = [];
    catalog.forEach(function (item) {
      var g = item.group || 'Drafts';
      var found = groups.find(function (x) { return x.name === g; });
      if (!found) groups.push(found = { name: g, items: [] });
      found.items.push(item);
    });
    root.innerHTML = groups.map(function (g) {
      return '<section><h3 class="section-label in">' + esc(g.name) + '</h3><ul class="talk-list">' +
        g.items.map(card).join('') + '</ul></section>';
    }).join('') || '<p class="drafts-note">No drafts right now.</p>';
  }

  async function page() {
    var locked = document.querySelectorAll('[data-locked]');
    var unlocked = document.querySelectorAll('[data-unlocked]');
    var form = document.querySelector('.drafts-lock');
    var msg = form.querySelector('.msg');
    var root = document.querySelector('[data-catalog]');
    var next = new URLSearchParams(location.search).get('next');
    if (next && !/^[a-z0-9-]+$/.test(next)) next = null;

    function show(isUnlocked) {
      locked.forEach(function (el) { el.hidden = isUnlocked; });
      unlocked.forEach(function (el) { el.hidden = !isUnlocked; });
    }
    async function open(key) {
      if (next) { location.replace(at('talks/drafts/' + next + '/')); return; }
      try {
        render(JSON.parse(await fetchPlain(at('talks/drafts/catalog.bin'), key)), root);
        show(true);
      } catch (e) {
        lock(); show(false);
        msg.textContent = 'Could not load the drafts. Try the PIN again.';
      }
    }

    document.querySelector('[data-lock]').addEventListener('click', function () {
      lock(); root.innerHTML = ''; show(false); form.reset(); msg.textContent = '';
      form.querySelector('input').focus();
    });
    form.addEventListener('submit', async function (ev) {
      ev.preventDefault();
      var input = form.elements.namedItem('pin');
      var button = form.querySelector('button');
      button.disabled = true; msg.textContent = 'Checking…';
      var key = await unlock(input.value);
      button.disabled = false;
      if (!key) {
        msg.textContent = 'That PIN did not match.';
        input.select();
        form.classList.remove('shake'); void form.offsetWidth; form.classList.add('shake');
        return;
      }
      msg.textContent = '';
      input.value = '';
      await open(key);
    });

    var key = await currentKey();
    if (key) await open(key); else show(false);
  }

  async function openDeck() {
    var status = document.getElementById('draft-status');
    var slug = location.pathname.split('/').filter(function (s) { return s && s !== 'index.html'; }).pop();
    var key = await currentKey();
    if (!key) { location.replace(at('talks/drafts/') + '?next=' + encodeURIComponent(slug)); return; }
    try {
      var html = await fetchPlain(at('talks/drafts/' + slug + '/deck.bin'), key);
      document.open();
      document.write(html);
      document.close();
    } catch (e) {
      status.innerHTML = 'Could not open this draft. <a href="' + at('talks/drafts/') + '">Back to Drafts</a>';
    }
  }

  window.TalkDrafts = { page: page, openDeck: openDeck, lock: lock };
})();
