import { initialState, project, kinds, stages, version } from './project.js';
import { papers } from './catalog.js';
import { items, status, threads, lastMeeting } from './brief.js';

// The key keeps its original name so open tabs from the previous release still
// detect a conflict. The version field inside identifies the format.
export const key = 'research-desk:v1:' + project.id;
export const originalKey = key + ':before-v2';
export const replacedKey = key + ':before-restore';
// Each tab sets work aside under a key of its own, so tabs never compete.
export const unsavedPrefix = key + ':unsaved:';
const isString = x => typeof x === 'string';
const isObject = x => Boolean(x) && typeof x === 'object' && !Array.isArray(x);
const optional = x => x === undefined || isString(x);
const hasPaper = id => papers.some(p => p.id === id);
const isDate = x => isString(x) && /^\d{4}-\d{2}-\d{2}$/.test(x) &&
  !Number.isNaN(Date.parse(x)) && new Date(x).toISOString().startsWith(x);
// IDs appear in links, so they must survive encodeURIComponent.
const isId = x => { try { return isString(x) && Boolean(encodeURIComponent(x)); } catch { return false; } };
// Object.hasOwn alone would accept ["lag"] as "lag".
const isLab = x => isString(x) && Object.hasOwn(project.experiments,x);
const distinct = list => new Set(list.map(x => x.id)).size === list.length;

export function validSettings(id, data) {
  if (!isLab(id) || !isObject(data)) return false;
  const spec = project.experiments[id];
  const whole = (x,max) => Number.isInteger(x) && x >= 0 && x <= max;
  return Object.entries(spec.defaults).every(([k,v]) => typeof v === typeof data[k]) &&
    (id !== 'square' || ([4,8,16,32,64].includes(data.n) && whole(data.step,4))) &&
    (id !== 'phase' || whole(data.phase,63)) &&
    (id !== 'delay' || whole(data.degrees,180)) &&
    (id !== 'lag' || (whole(data.degrees,180) && data.degrees%5 === 0 && whole(data.start,63) && [2,3,4].includes(data.depth)));
}

// One check for loading and for backups, so whatever loads can be restored.
// Fields this release does not know are kept as they are.
function valid(s) {
  return s.version === version && hasPaper(s.current) && isLab(s.next) && isLab(s.lastLab) && isString(s.checkpoint) && isString(s.blocker) &&
    isObject(s.settings) && Object.keys(project.experiments).every(id => validSettings(id,s.settings[id])) &&
    isObject(s.reading) && Object.entries(s.reading).every(([id,r]) => hasPaper(id) && isObject(r) && isString(r.text) &&
      kinds.includes(r.kind) && stages.includes(r.stage) && typeof r.include === 'boolean' &&
      [r.stopped,r.next,r.blocker,r.touched].every(optional)) &&
    Array.isArray(s.outline) && s.outline.every(b => isObject(b) && isId(b.id) && kinds.includes(b.kind) &&
      isString(b.title) && isString(b.text) && optional(b.where) &&
      [b.paper,b.from].every(id => id === undefined || hasPaper(id)) &&
      (!b.run || (isObject(b.run) && validSettings(b.run.lab,b.run.settings) &&
        isString(b.run.result) && isString(b.run.parameters) && isString(b.run.date)))) && distinct(s.outline) &&
    (s.revision === undefined || (isObject(s.revision) && isString(s.revision.id) &&
      (s.revision.parent === null || isString(s.revision.parent)))) &&
    (s.nextMeeting === '' || isDate(s.nextMeeting)) &&
    (s.meetingDraft === null || (isObject(s.meetingDraft) && ['date','decided','next'].every(k => isString(s.meetingDraft[k])) &&
      Array.isArray(s.meetingDraft.skipped) && s.meetingDraft.skipped.every(isString))) &&
    Array.isArray(s.meetings) && s.meetings.every(m => isObject(m) && isId(m.id) && isDate(m.date) &&
      isString(m.decided) && isString(m.next) && isObject(m.covered) &&
      Object.values(m.covered).every(isString)) && distinct(s.meetings);
}

// Version 1 allowed any string as an entry ID and never referred to one
// elsewhere. Replace only IDs that are repeated or cannot appear in a link.
function repairIds(outline) {
  if (!Array.isArray(outline)) return outline;
  const taken = new Set(outline.map(b => b?.id)), seen = new Set();
  return outline.map((b,i) => {
    if (!isObject(b) || !isString(b.id) || (isId(b.id) && !seen.has(b.id))) {
      seen.add(b?.id);
      return b;
    }
    let id = 'entry-'+(i+1);
    while (taken.has(id)) id += '-b';
    taken.add(id);
    return {...b,id};
  });
}

// Fill in only what version 1 lacked. Anything ambiguous or newer is rejected
// with the stored bytes left alone, because a guess could erase work.
const added = ['meetings','nextMeeting','meetingDraft'];
export function migrate(saved) {
  if (!isObject(saved)) throw new Error('This is not Desk data.');
  if (Number.isInteger(saved.version) && saved.version > version) {
    throw new Error('This data comes from a newer version of the desk.');
  }
  let next = saved;
  if (!Object.hasOwn(saved,'version')) {
    if (added.some(k => Object.hasOwn(saved,k))) throw new Error('This data has meetings but no version, so it cannot be read safely.');
    next = {...saved, version, nextMeeting:'', meetingDraft:null, meetings:[], outline:repairIds(saved.outline),
      settings:isObject(saved.settings) ? {lag:{...project.experiments.lag.defaults},...saved.settings} : saved.settings};
  }
  if (!valid(next)) throw new Error('This is not complete Desk data.');
  return {...next, meetings:next.meetings.toSorted((a,b) => a.date.localeCompare(b.date))};
}

const peek = name => { try { return localStorage.getItem(name); } catch { return null; } };

function parse(text) {
  let special = false;
  let data;
  try {
    data = JSON.parse(text,(k,v) => { if (k === '__proto__') special = true; return v; });
  } catch { throw new Error('This file is not valid JSON.'); }
  if (special) throw new Error('This is not Desk data.');
  return data;
}

// Check a whole backup before anything is stored.
export const inspect = text => migrate(parse(text));

export function summary(s) {
  const count = (n,one,many) => n + ' ' + (n===1?one:many);
  return [count(Object.values(s.reading).filter(r => r.text.trim()).length,'reading note','reading notes'),
    count(s.outline.length,'brief entry','brief entries'), count(s.meetings.length,'meeting','meetings')].join(', ');
}

// The user's work, without where they last clicked or when it was saved.
function work(state) {
  const {activity,current,lastLab,revision,reading,...rest} = state;
  return JSON.stringify({...rest, reading:Object.entries(reading).filter(([,r]) => r.text || r.stopped || r.next ||
    r.blocker || r.stage !== stages[0] || r.kind !== kinds[0] || !r.include)});
}

// Each write first compares the stored text with this tab's last read. Browsers
// offer no atomic compare-and-write here, so two tabs writing at the same moment
// can both report success while only one copy stays. Each save therefore names
// the save it was built on. A tab whose save was not built upon treats its work
// as unsaved and sets it aside under a key of its own.
export function openStore(warn) {
  let raw = null, writable = true, legacy = false, unreadable = false, replaced = false;
  let mine = null, confirmed = null;
  const slot = unsavedPrefix + new Date().toISOString() + ':' + crypto.randomUUID();
  const state = initialState();
  const unsaved = () => !replaced && work(state) !== stored && work(state) !== confirmed;
  const changedElsewhere = () => localStorage.getItem(key) !== raw;
  function put(name, text) {
    localStorage.setItem(name,text);
    if (localStorage.getItem(name) !== text) throw new Error('Not stored');
  }
  // Keep unsaved work in this browser. Only this tab ever writes to its slot.
  function park() {
    if (unsaved()) put(slot,JSON.stringify(state));
  }
  // Look again instead of remembering, so the page never promises a lost copy.
  const held = () => peek(slot) === JSON.stringify(state);
  function tryPark() {
    try { park(); } catch { /* held() reports the outcome. */ }
  }
  function stop(message) {
    writable = false;
    tryPark();
    // The page reads held for the current outcome, since a copy can be removed.
    warn(message + ' Download a full backup before leaving.');
  }
  function conflict(value) {
    let parent;
    try { parent = JSON.parse(value).revision.parent; } catch { /* Not built on this tab's save. */ }
    if (mine !== null && parent !== mine) stored = null;
    stop('The saved copy changed in another tab. Reload to see it.');
  }
  let stored = work(state);
  try {
    raw = localStorage.getItem(key);
    if (raw !== null) {
      const saved = parse(raw);
      Object.assign(state, migrate(saved));
      legacy = !Object.hasOwn(saved,'version');
      stored = work(state);
    }
  } catch {
    unreadable = isString(raw);
    stop('Could not load local data. Existing data was left untouched.');
  }
  // Keep the exact version 1 bytes once, before anything replaces them.
  function keepOriginal() {
    if (legacy && localStorage.getItem(originalKey) === null) put(originalKey,raw);
  }
  // Set aside the exact current bytes and any unsaved work, then replace. If a
  // write fails, the desk and the earlier undo copy stay as they were.
  function swap(next, keepCopy) {
    if (changedElsewhere()) throw new Error('The saved copy changed in another tab. Reload this tab first.');
    // Without copies, only a backup file that was read back counts.
    if (!keepCopy && (unreadable || work(state) !== confirmed)) {
      throw new Error(unreadable ? 'The saved data is unreadable, so it needs an undo copy.' :
        'Choose the backup of the current desk to confirm it first.');
    }
    const earlier = localStorage.getItem(replacedKey);
    const full = () => Object.assign(new Error('Browser storage is unavailable or full.'),{full:!unreadable});
    if (keepCopy) {
      try { park(); } catch { throw full(); }
    }
    try {
      if (keepCopy) {
        keepOriginal();
        // A desk that was never saved is undone to its starting state.
        put(replacedKey,raw ?? JSON.stringify(initialState()));
      } else localStorage.removeItem(replacedKey);
      put(key,next);
    } catch {
      try {
        if (earlier === null) localStorage.removeItem(replacedKey);
        else localStorage.setItem(replacedKey,earlier);
      } catch { /* The desk itself is still intact. */ }
      throw full();
    }
    raw = next;
    replaced = true;
    writable = false; // The page must reload before it can save again.
  }
  return {
    state,
    restore(text, keepCopy = true) {
      swap(JSON.stringify({...inspect(text),revision:{id:crypto.randomUUID(),parent:null}}),keepCopy);
    },
    // Put back the exact earlier bytes. The copy they replace can be undone too.
    undoRestore(keepCopy = true) {
      const earlier = localStorage.getItem(replacedKey);
      if (earlier === null) throw new Error('There is no earlier copy.');
      swap(earlier,keepCopy);
    },
    // Everything on the desk, including unsaved edits and excluded notes. A
    // download can fail or be canceled, so making one never counts as saved.
    backup: () => JSON.stringify(state),
    // Reading the file back shows that it exists and holds the current work.
    confirm(text) {
      if (work(inspect(text)) !== work(state)) throw new Error('That file does not match the current desk. Download a new backup.');
      confirmed = work(state);
    },
    get unsaved() { return unsaved(); },
    // The exact stored text when this release could not read it.
    get unreadable() { return unreadable ? raw : null; },
    get replaced() { return peek(replacedKey); },
    // Work set aside by any tab, oldest first.
    get aside() {
      try {
        return Array.from({length:localStorage.length},(_,i) => localStorage.key(i))
          .filter(name => name.startsWith(unsavedPrefix)).sort()
          .map(name => ({name, date:name.slice(unsavedPrefix.length).split('T')[0], text:localStorage.getItem(name)}));
      } catch { return []; }
    },
    // True when everything in this tab is in its set-aside copy right now.
    get held() { return held(); },
    removeAside(name) {
      if (name.startsWith(unsavedPrefix)) localStorage.removeItem(name);
    },
    // Another tab wrote the desk. Stop here before more work is typed. If this
    // tab's copy is the one that stayed, it can continue.
    noticed() {
      try {
        const now = localStorage.getItem(key);
        if (writable && now !== raw) conflict(now);
      } catch { /* The next save reports it. */ }
    },
    save() {
      if (!writable) {
        if (!replaced) tryPark();
        return false;
      }
      const before = state.revision;
      try {
        if (changedElsewhere()) {
          conflict(localStorage.getItem(key));
          return false;
        }
        state.revision = {id:crypto.randomUUID(), parent:before?.id ?? null};
        const next = JSON.stringify(state);
        // Never store something the next visit could not read.
        let readable = false;
        try { readable = work(migrate(JSON.parse(next))) === work(state); } catch { /* Reported below. */ }
        if (!readable) {
          state.revision = before;
          stop('The desk holds a value it cannot store, so nothing was saved.');
          return false;
        }
        keepOriginal(); // If this fails, nothing is replaced.
        put(key,next);
        raw = next;
        stored = work(state);
        mine = state.revision.id;
        legacy = false;
        return true;
      } catch {
        state.revision = before;
        stop('Browser storage is unavailable or full.');
        return false;
      }
    }
  };
}

export function date(now = new Date()) {
  const local = now.getTime() - now.getTimezoneOffset()*60000;
  return new Date(local).toISOString().slice(0,10);
}

export function markdown(state) {
  const lines = ['# ' + project.title, '', 'Meeting brief · ' + date(), '',
    project.question, ''];
  const last = lastMeeting(state);
  if (last) {
    const all = items(state).map(x => ({...x, ...status(state,x)}));
    const list = kind => all.filter(x => x.kind === kind).map(x => '- ' + x.label.replaceAll('\n',' '));
    lines.push('## Since the meeting on ' + last.date, '');
    if (last.decided.trim()) lines.push('**Decided** ' + last.decided, '');
    if (last.next.trim()) lines.push('**Agreed next step** ' + last.next, '');
    for (const [title,kind] of [['New','New'],['Changed since discussed','Changed']]) {
      if (list(kind).length) lines.push('**' + title + '**', '', ...list(kind), '');
    }
  }
  const cite = p => '[' + p.title + '](' + p.url + ')';
  for (const b of state.outline) {
    lines.push('## ' + (b.title || 'Observation') + ' · ' + b.kind, '');
    const source = papers.find(p => p.id === b.paper);
    if (source || b.where?.trim()) lines.push('Source: ' +
      [source && source.authors + ', ' + cite(source), b.where?.trim()].filter(Boolean).join(' · '), '');
    if (b.run) lines.push(b.run.date + ' · ' + project.experiments[b.run.lab].title, '',
      b.run.parameters, '', b.run.result, '');
    if (b.text) lines.push(b.text, '');
  }
  for (const p of papers) {
    const note = state.reading[p.id];
    if (note?.include && note.text.trim()) lines.push('## ' + note.kind + ' · ' + p.authors,
      '', '[' + p.title + '](' + p.url + ')', '', note.text, '');
  }
  // The include switch covers the whole paper, so excluded threads stay out too.
  const open = threads(state).filter(t => t.include &&
    [t.stopped,t.next,t.blocker].some(x => x?.trim()));
  if (open.length) lines.push('## Reading threads', '');
  for (const t of open) {
    lines.push('### ' + t.paper.authors, '');
    for (const [title,text] of [['Stopped at',t.stopped],['Next step',t.next],['Blocker',t.blocker]]) {
      if (text?.trim()) lines.push('**' + title + '** ' + text, '');
    }
  }
  const cited = [...new Set([...project.first.slice(0,2), ...state.outline.flatMap(b => b.paper ?? [])])]
    .map(id => papers.find(p => p.id === id));
  lines.push('## Next experiment', '', project.experiments[state.next].title, '',
    '**Blocker** ' + state.blocker, '', '**Checkpoint** ' + state.checkpoint, '',
    '## References', '', ...cited.map(p => '- ' + p.authors + '. ' + cite(p)), '');
  return lines.join('\n');
}
