// Browser-only privacy screen. The Desk has its own verifier and never reads
// or stores the draft library's key. Local notes remain in their original store.
const sessionKey = 'research-desk:unlock:v1';
const week = 7 * 24 * 60 * 60 * 1000;
const salt = '9It1EBZ1braPGz2ZcGWIT/BR34Y=';
const verifier = 'Z0afUCSQy13/um2FWUg5EOOMOAa+Ysik3NyQejQIw9U=';
const encoder = new TextEncoder();
const base64 = bytes => btoa(String.fromCharCode(...new Uint8Array(bytes)));

async function derive(pin) {
  const key = await crypto.subtle.importKey('raw', encoder.encode(pin), 'PBKDF2', false, ['deriveBits']);
  return crypto.subtle.deriveBits({
    name: 'PBKDF2', hash: 'SHA-256', salt: encoder.encode(salt), iterations: 600000
  }, key, 256);
}

async function matches(bytes) {
  return base64(await crypto.subtle.digest('SHA-256', bytes)) === verifier;
}

async function restore() {
  try {
    const raw = localStorage.getItem(sessionKey);
    if (!raw) return null;
    const { token, expires } = JSON.parse(raw);
    const remaining = expires - Date.now();
    if (!Number.isSafeInteger(expires) || remaining <= 0 || remaining > week) return null;
    const bytes = Uint8Array.from(atob(token), c => c.charCodeAt(0));
    if (bytes.length === 32 && await matches(bytes) && localStorage.getItem(sessionKey) === raw) {
      return expires;
    }
  } catch { /* Invalid or unavailable storage requires a fresh PIN. */ }
  return null;
}

const gate = document.querySelector('#gate');
const desk = document.querySelector('#workspace');
const form = document.querySelector('#unlock');
const pin = document.querySelector('#pin');
const submit = form.querySelector('button');
const feedback = document.querySelector('#feedback');
const lock = document.querySelector('#lock');
const skip = document.querySelector('.skip');
let deadline = 0;
let timer;

function closeDesk() {
  clearTimeout(timer);
  deadline = 0;
  desk.hidden = lock.hidden = true;
  skip.href = '#pin';
  gate.hidden = false;
  pin.value = '';
  feedback.textContent = '';
  pin.focus();
}

// Keep the current page in memory while locked so even unsaved edits survive
// a lock or expiry. Do not load the app or read notes on a locked page visit.
async function openDesk(expires) {
  deadline = expires;
  timer = setTimeout(closeDesk, expires - Date.now());
  try {
    await import('./app.js');
  } catch {
    closeDesk();
    feedback.textContent = 'Could not load the desk. Reload the page to try again.';
    return;
  }
  if (!deadline) return;
  gate.hidden = true;
  desk.hidden = lock.hidden = false;
  skip.href = '#main';
  document.querySelector('#main').focus({preventScroll:true});
}

lock.onclick = () => {
  try { localStorage.removeItem(sessionKey); } catch {}
  closeDesk();
};
window.addEventListener('storage', event => {
  if (deadline && (event.key === sessionKey || event.key === null) && !event.newValue) closeDesk();
});
// Hide notes before a browser history snapshot, then recheck the session on return.
window.addEventListener('pagehide', event => {
  if (event.persisted) closeDesk();
});
window.addEventListener('pageshow', async event => {
  if (event.persisted) await start();
});
document.addEventListener('visibilitychange', () => {
  if (deadline && Date.now() >= deadline) closeDesk();
});

form.onsubmit = async event => {
  event.preventDefault();
  if (submit.disabled) return;
  submit.disabled = true;
  feedback.textContent = 'Checking…';
  try {
    const bytes = await derive(pin.value);
    pin.value = '';
    if (!await matches(bytes)) {
      feedback.textContent = 'That PIN did not match. Try again.';
      pin.focus();
      return;
    }
    const expires = Date.now() + week;
    try {
      localStorage.setItem(sessionKey, JSON.stringify({ token: base64(bytes), expires }));
    } catch { /* The desk also supports temporary sessions. */ }
    await openDesk(expires);
  } catch {
    feedback.textContent = 'Unable to check the PIN. Use HTTPS or localhost and try again.';
  } finally {
    submit.disabled = false;
  }
};

async function start() {
  submit.disabled = true;
  const expires = await restore();
  if (expires) await openDesk(expires);
  else pin.focus();
  submit.disabled = false;
}

await start();
