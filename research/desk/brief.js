// Pure helpers for reading threads and meetings. No storage or DOM access.
import { papers } from './catalog.js';

const filled = x => Boolean(x?.trim());

// A paper is a thread while it has something to return to. All three fields are
// optional. Finished papers appear only when a next step or blocker remains.
export function threads(state) {
  return papers.filter(p => {
    const r = state.reading[p.id];
    if (!r) return false;
    return filled(r.next) || filled(r.blocker) ||
      (r.stage !== 'Finished' && (r.stage === 'Reading' || filled(r.stopped)));
    // Last, so an extra stored field called paper cannot replace the catalog entry.
  }).map(paper => ({ ...state.reading[paper.id], paper }))
    .sort((a,b) => (b.touched ?? '').localeCompare(a.touched ?? ''));
}

// Two FNV-1a passes over everything a listener would see. This detects edits
// and is not a security measure.
export function fingerprint(...parts) {
  const text = JSON.stringify(parts);
  return [0x811c9dc5,0x01234567].map(seed => {
    let h = seed;
    for (let i = 0; i < text.length; i++) h = Math.imul(h ^ text.charCodeAt(i), 0x01000193) >>> 0;
    return h.toString(16).padStart(8,'0');
  }).join('');
}

// Order by name only. Extra fields are kept from other releases, and their
// values may not convert to text.
const byName = x => Object.keys(x).sort().map(k => [k,x[k]]);

// Prefixes keep an entry's ID from matching a reading note's.
export const entryItem = b => ({ id:'entry:'+b.id,
  mark:fingerprint(b.kind,b.title,b.text,b.paper ?? '',b.where ?? '',
    b.run ? [b.run.lab,byName(b.run.settings),b.run.parameters,b.run.result,b.run.date] : null),
  label:b.title.trim() || b.text.trim().slice(0,70) || 'Untitled entry' });

// Everything a meeting can cover: narrative entries and included reading notes.
export function items(state) {
  const notes = papers.flatMap(p => {
    const r = state.reading[p.id];
    // The brief shows the stopping point too, so a change there counts.
    const parts = [r?.text,r?.stopped,r?.next,r?.blocker].map(x => x ?? '');
    return r?.include && parts.some(filled) ? [{ id:'reading:'+p.id, mark:fingerprint(r.kind,...parts),
      label:'Reading note · '+p.authors }] : [];
  });
  return [...state.outline.map(entryItem), ...notes];
}

// A passage copied to the brief is an entry of its own. It stays there when its
// source note is excluded later, so say so wherever it matters.
export const fromExcluded = (state, b) => Boolean(b.from) && state.reading[b.from]?.include === false;

export const lastMeeting = state => state.meetings.at(-1);

// null until a first meeting is recorded, then New, Changed or Discussed.
export function status(state, item) {
  if (!state.meetings.length) return null;
  const m = state.meetings.findLast(m => Object.hasOwn(m.covered,item.id));
  if (!m) return { kind:'New' };
  return { kind:m.covered[item.id] === item.mark ? 'Discussed' : 'Changed', date:m.date };
}
export const pending = state => items(state).filter(x => status(state,x)?.kind !== 'Discussed');

export const linked = (state, id) => state.outline.filter(b => b.paper === id);

export function daysUntil(day, today) {
  return Math.round((Date.parse(day) - Date.parse(today)) / 86400000);
}

const arxivId = p => [p.url,p.alternate].map(u => u?.match(/arxiv\.org\/(?:abs|html|pdf)\/(.+)$/)?.[1]).find(Boolean);

export function noteName(p) {
  const id = arxivId(p);
  return (p.title + (id ? ' (' + id + ')' : '')).replace(/[\\/:*?"<>|#^[\]]/g,' ').replace(/\s+/g,' ').trim() + '.md';
}

// One paper as a vault-ready note. The free-form note comes first, verbatim.
// JSON strings are valid YAML double-quoted scalars.
export function paperNote(state, p) {
  const r = state.reading[p.id] ?? {};
  const id = arxivId(p);
  const lines = ['---', ...(id ? ['paper id: ' + JSON.stringify(id)] : []), 'title: ' + JSON.stringify(p.title),
    'authors: ' + JSON.stringify(p.authors.split(/, | & /)), 'url: ' + p.url,
    'progress: ' + (r.stage ?? 'Unread'), 'tags: []', '---', ''];
  if (filled(r.text)) lines.push(r.text, '');
  for (const [title,text] of [['Where I stopped',r.stopped],['Next step',r.next],['Blocker',r.blocker]]) {
    if (filled(text)) lines.push('## ' + title, '', text, '');
  }
  const entries = linked(state,p.id);
  if (entries.length) lines.push('## Brief entries', '');
  for (const b of entries) {
    lines.push('### ' + (b.title || 'Observation') + ' · ' + b.kind, '');
    if (filled(b.where)) lines.push('Location: ' + b.where, '');
    if (b.run) lines.push(b.run.date + ' · ' + b.run.parameters, '', b.run.result, '');
    if (b.text) lines.push(b.text, '');
  }
  return lines.join('\n');
}
