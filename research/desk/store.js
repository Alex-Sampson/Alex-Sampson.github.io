import { initialState, project, kinds, stages } from './project.js';
import { papers } from './catalog.js';

export const key = 'research-desk:v1:' + project.id;
const isString = x => typeof x === 'string';
const hasPaper = id => papers.some(p => p.id === id);
function validSettings(id, data) {
  const spec = project.experiments[id];
  if (!spec?.defaults || !data) return false;
  return Object.entries(spec.defaults).every(([k,v]) => typeof v === typeof data[k]) &&
    (id !== 'square' || ([4,8,16,32,64].includes(data.n) && [0,1,2,3,4].includes(data.step))) &&
    (id !== 'phase' || (Number.isInteger(data.phase) && data.phase >= 0 && data.phase < 64)) &&
    (id !== 'delay' || (Number.isInteger(data.degrees) && data.degrees >= 0 && data.degrees <= 180));
}

function valid(s) {
  return hasPaper(s.current) && Object.hasOwn(project.experiments,s.next) &&
    Object.hasOwn(project.experiments,s.lastLab) && isString(s.checkpoint) && isString(s.blocker) &&
    Object.keys(project.experiments).every(id => validSettings(id,s.settings[id])) &&
    Object.entries(s.reading).every(([id,r]) => hasPaper(id) && isString(r.text) &&
      kinds.includes(r.kind) && stages.includes(r.stage) && typeof r.include === 'boolean') &&
    Array.isArray(s.outline) && s.outline.every(b => isString(b.id) && kinds.includes(b.kind) &&
      isString(b.title) && isString(b.text) && (!b.run || (validSettings(b.run.lab,b.run.settings) &&
        isString(b.run.result) && isString(b.run.parameters) && isString(b.run.date))));
}

// Compare against the last read before each write so a stale tab cannot
// silently replace newer edits. Keep the in-memory export available on error.
export function openStore(warn) {
  let raw, writable = true;
  const state = initialState();
  function stop(message) {
    writable = false;
    warn(message + ' Changes here are temporary. Export Markdown before leaving.');
  }
  try {
    raw = localStorage.getItem(key);
    if (raw !== null) {
      const saved = JSON.parse(raw);
      if (!valid(saved)) throw new Error('Unsupported state');
      Object.assign(state, saved);
    }
  } catch {
    stop('Could not load local data. Existing data was left untouched.');
  }
  return { state, save() {
    if (!writable) return false;
    try {
      if (localStorage.getItem(key) !== raw) {
        stop('The saved copy changed in another tab. Reload to see it.');
        return false;
      }
      const next = JSON.stringify(state);
      localStorage.setItem(key,next);
      raw = next;
      return true;
    } catch {
      stop('Browser storage is unavailable or full.');
      return false;
    }
  }};
}

export function date(now = new Date()) {
  const local = now.getTime() - now.getTimezoneOffset()*60000;
  return new Date(local).toISOString().slice(0,10);
}

export function markdown(state) {
  const lines = ['# ' + project.title, '', 'Meeting brief · ' + date(), '',
    project.question, ''];
  for (const b of state.outline) {
    lines.push('## ' + (b.title || 'Observation') + ' · ' + b.kind, '');
    if (b.run) lines.push(b.run.date + ' · ' + project.experiments[b.run.lab].title, '',
      b.run.parameters, '', b.run.result, '');
    if (b.text) lines.push(b.text, '');
  }
  for (const p of papers) {
    const note = state.reading[p.id];
    if (note?.include && note.text.trim()) lines.push('## ' + note.kind + ' · ' + p.authors,
      '', '[' + p.title + '](' + p.url + ')', '', note.text, '');
  }
  const [a,b] = project.first.map(id => papers.find(p => p.id === id));
  lines.push('## Next experiment', '', project.experiments[state.next].title, '',
    '**Blocker** ' + state.blocker, '', '**Checkpoint** ' + state.checkpoint, '',
    '## References', '', ...[a,b].map(p => '- ' + p.authors + '. [' + p.title + '](' + p.url + ')'), '');
  return lines.join('\n');
}
