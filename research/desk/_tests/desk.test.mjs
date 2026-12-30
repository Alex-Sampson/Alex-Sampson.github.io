import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { project, initialState } from '../project.js';
import { key, originalKey, replacedKey, unsavedPrefix, openStore, markdown, inspect, migrate, summary } from '../store.js';
import { threads, items, status, pending, entryItem, paperNote, noteName, daysUntil, fromExcluded } from '../brief.js';
import { papers } from '../catalog.js';
import { area, lags, path, rmse, signature, signatureDistance, tolerance } from '../math.js';
import { labView, record, updateLab, evidence, phasePath } from '../lab.js';
import { delayPlot } from '../figures.js';

// Synthetic data in the format written by the first release.
const legacy = readFileSync(new URL('legacy-v1.json',import.meta.url),'utf8');
const quiet = () => {};

function memory(entries = {}) {
  const data = new Map(Object.entries(entries));
  const storage = {
    data, fail: null,
    getItem: k => data.has(k) ? data.get(k) : null,
    setItem(k,v) { if (storage.fail?.(k,v)) throw new Error('Quota exceeded'); data.set(k,String(v)); },
    removeItem: k => data.delete(k),
    key: i => [...data.keys()][i] ?? null,
    get length() { return data.size; }
  };
  Object.defineProperty(globalThis,'localStorage',{value:storage,configurable:true});
  return storage;
}
// Saves stamp a revision. Compare the work itself.
const plain = ({revision,...s}) => s;
const asides = storage => [...storage.data].filter(([k]) => k.startsWith(unsavedPrefix)).map(([,v]) => inspect(v));
function populated() {
  const s = migrate(JSON.parse(legacy));
  Object.assign(s.reading['gram-hankel'],{stopped:'Section 3',next:'Redo Eq. (7)',blocker:'Kernel choice',touched:'2026-12-20T10:00:00.000Z'});
  s.outline[0].paper = 'quantization';
  s.outline[0].where = 'Lemma 2';
  s.outline.push({id:'lag-run',kind:'Numerical evidence',title:'Lag',text:'',
    run:{lab:'lag',settings:{degrees:60,start:5,depth:4},parameters:'p',result:'r',date:'2026-12-20'}});
  s.nextMeeting = '2031-03-15';
  s.meetings.push({id:'m1',date:'2026-12-18',decided:'Synthetic decision',next:'Synthetic step',
    covered:{'entry:claim':entryItem(s.outline[0]).mark}});
  return s;
}

test('a populated version 1 desk migrates without losing a field or byte', () => {
  const storage = memory({[key]:legacy});
  const store = openStore(assert.fail);
  assert.equal(storage.getItem(key),legacy,'loading writes nothing');
  assert.equal(storage.data.size,1);
  const before = JSON.parse(legacy);
  const {version,meetings,nextMeeting,meetingDraft,...rest} = structuredClone(store.state);
  assert.deepEqual([version,meetings,nextMeeting,meetingDraft],[2,[],'',null]);
  assert.deepEqual(rest.settings.lag,project.experiments.lag.defaults);
  delete rest.settings.lag;
  assert.deepEqual(rest,before);
  assert.ok(store.save());
  assert.equal(storage.getItem(originalKey),legacy,'the original bytes are kept');
  const reopened = openStore(assert.fail);
  assert.deepEqual(reopened.state,store.state);
  reopened.state.blocker = 'Later edit';
  assert.ok(reopened.save());
  assert.equal(storage.getItem(originalKey),legacy);
});

test('a failed migration write leaves the version 1 bytes in place', () => {
  for (const blocked of [originalKey,key]) {
    const storage = memory({[key]:legacy});
    storage.fail = k => k === blocked;
    const warnings = [];
    assert.equal(openStore(w => warnings.push(w)).save(),false);
    assert.equal(storage.getItem(key),legacy);
    assert.equal(warnings.length,1);
  }
});

test('an open tab from before the update still detects the migrated copy', () => {
  memory({[key]:legacy});
  const a = openStore(assert.fail), warnings = [];
  const b = openStore(w => warnings.push(w));
  assert.ok(a.save());
  assert.equal(b.save(),false);
  assert.match(warnings[0],/another tab/);
});

test('a full backup restores everything, including exclusions and replay settings', () => {
  memory({[key]:JSON.stringify(populated())});
  const source = openStore(assert.fail);
  const file = source.backup();
  const target = memory({[key]:legacy});
  const store = openStore(assert.fail);
  store.restore(file);
  assert.equal(store.save(),false,'the old page cannot overwrite the restored copy');
  const after = openStore(assert.fail).state;
  assert.deepEqual(plain(after),populated());
  assert.equal(after.reading['gram-hankel'].include,false);
  assert.deepEqual(after.outline.at(-1).run.settings,{degrees:60,start:5,depth:4});
  assert.equal(target.getItem(replacedKey),legacy);
  assert.equal(target.getItem(originalKey),legacy);
  openStore(assert.fail).undoRestore();
  assert.equal(target.getItem(key),legacy,'undo returns the exact earlier bytes');
  openStore(assert.fail).undoRestore();
  assert.deepEqual(plain(openStore(assert.fail).state),populated(),'undo can itself be undone');
  // Version 1 text is accepted as a backup too.
  assert.deepEqual(inspect(legacy),migrate(JSON.parse(legacy)));
  assert.equal(summary(populated()),'2 reading notes, 4 brief entries, 1 meeting');
});

test('invalid files are rejected before any storage change', () => {
  const change = edit => { const s = populated(); edit(s); return JSON.stringify(s); };
  const cases = {
    'not valid JSON': ['','{',legacy.slice(0,-40),'# Markdown export'],
    'not Desk data': ['null','[]','3','"text"'],
    'This is not Desk data': [legacy.replace('{','{"__proto__":{"x":1},')],
    'newer version': [change(s => { s.version = 3; }), '{"version":99}'],
    'not complete Desk data': ['{}',change(s => { delete s.settings.lag; }),change(s => { s.version = '2'; }),
      change(s => { s.current = 'missing'; }),change(s => { s.outline[1].run.settings.n = 5; }),
      change(s => { s.outline[0].paper = 'missing'; }),change(s => { s.reading.elastic.stage = 'Skimmed'; }),
      change(s => { s.reading.elastic.next = 4; }),change(s => { s.meetings[0].date = 'soon'; }),
      change(s => { s.meetings[0].covered = {claim:1}; }),change(s => { s.outline[1].run.lab = 'toString'; }),
      change(s => { s.reading = null; }),change(s => { s.reading = []; }),change(s => { s.meetings[0].covered = []; }),
      change(s => { s.outline.push(s.outline[0]); }),change(s => { s.outline[0].id = '\ud800'; }),
      change(s => { s.meetings[0].date = '2026-02-31'; }),change(s => { s.nextMeeting = '2031-13-01'; }),
      change(s => { s.settings.lag.degrees = 17; }),change(s => { s.outline.at(-1).run.settings.degrees = 17; })],
    'no version': [change(s => { delete s.version; }),legacy.replace('{','{"meetings":[{"date":"2026-12-01"}],')]
  };
  for (const [message,files] of Object.entries(cases)) for (const file of files) {
    const storage = memory({[key]:legacy});
    const store = openStore(assert.fail);
    assert.throws(() => store.restore(file),e => e.message.includes(message),message+': '+file.slice(0,60));
    assert.deepEqual([...storage.data],[[key,legacy]]);
    assert.ok(store.save(),'the desk still works after a rejected file');
  }
});

test('quota failures and stale tabs leave the desk and earlier undo copy intact', () => {
  const file = JSON.stringify(populated());
  const current = JSON.stringify(migrate(JSON.parse(legacy)));
  for (const blocked of [replacedKey,key]) {
    const storage = memory({[key]:current,[replacedKey]:'earlier copy'});
    const store = openStore(assert.fail);
    storage.fail = (k,v) => k === blocked && v !== 'earlier copy';
    assert.throws(() => store.restore(file),/unavailable or full/);
    assert.deepEqual(Object.fromEntries(storage.data),{[key]:current,[replacedKey]:'earlier copy'});
    storage.fail = null;
    assert.ok(store.save());
  }
  const storage = memory({[key]:current});
  const stale = openStore(quiet), other = openStore(assert.fail);
  other.state.blocker = 'Newer edit';
  other.save();
  const newer = storage.getItem(key);
  assert.throws(() => stale.restore(file),/another tab/);
  storage.data.set(replacedKey,file);
  assert.throws(() => stale.undoRestore(),/another tab/);
  assert.equal(storage.getItem(key),newer);
});

test('unreadable data can be saved aside, replaced and put back', () => {
  const storage = memory({[key]:'{broken'});
  const store = openStore(quiet);
  assert.equal(store.unreadable,'{broken');
  assert.equal(store.save(),false);
  store.restore(JSON.stringify(populated()));
  assert.equal(storage.getItem(replacedKey),'{broken');
  openStore(assert.fail).undoRestore();
  assert.equal(storage.getItem(key),'{broken');
  memory();
  const fresh = openStore(assert.fail);
  assert.equal(fresh.unreadable,null);
  fresh.restore(legacy);
  openStore(assert.fail).undoRestore();
  assert.deepEqual(openStore(assert.fail).state,initialState());
});

test('threads are optional, ordered by recent work and respect exclusion', () => {
  const s = populated();
  assert.deepEqual(threads(s).map(t => t.paper.id),['gram-hankel']);
  s.reading.varishape.blocker = 'Still open';
  s.reading.varishape.touched = '2026-12-21T10:00:00.000Z';
  assert.deepEqual(threads(s).map(t => t.paper.id),['varishape','gram-hankel']);
  const md = markdown(s);
  assert.ok(md.includes('Still open'));
  for (const hidden of ['Redo Eq. (7)','Kernel choice','Synthetic excluded note']) assert.ok(!md.includes(hidden));
  assert.ok(md.includes('Lemma 2') && md.includes('https://arxiv.org/abs/1903.11196'));
});

test('meetings mark entries as new, changed or discussed', () => {
  const s = populated();
  const kind = id => status(s,items(s).find(x => x.id === id)).kind;
  assert.equal(kind('entry:claim'),'Discussed');
  assert.equal(kind('entry:lag-run'),'New');
  s.outline[0].text += ' revised';
  assert.equal(kind('entry:claim'),'Changed');
  assert.ok(!items(s).some(x => x.id === 'reading:gram-hankel'));
  assert.equal(pending(s).length,5);
  const md = markdown(s);
  for (const part of ['Since the meeting on 2026-12-18','Synthetic decision','Synthetic step','Changed since discussed']) assert.ok(md.includes(part));
  s.meetings = [];
  assert.equal(status(s,items(s)[0]),null);
  assert.ok(!markdown(s).includes('Since the meeting'));
  assert.equal(daysUntil('2031-03-15','2031-03-01'),14);
});

test('a downloaded paper note keeps the free-form text verbatim', () => {
  const s = populated();
  const p = papers.find(p => p.id === 'varishape');
  const md = paperNote(s,p);
  assert.ok(md.startsWith('---\npaper id: "2411.03475v1"\n'));
  assert.ok(md.includes('authors: ["Hartman","Bauer","Charon"]'));
  assert.ok(md.includes(s.reading.varishape.text));
  assert.ok(!md.includes('## Next step'),'unused optional fields leave no heading');
  for (const p of papers) assert.doesNotMatch(noteName(p),/[\\/:*?"<>|#^[\]]/);
  assert.ok(paperNote(s,papers.find(p => p.id === 'quantization')).includes('Synthetic claim'));
});

test('every experiment has related papers from the catalog', () => {
  assert.deepEqual(Object.keys(project.related),Object.keys(project.experiments));
  for (const id of Object.values(project.related).flat()) assert.ok(papers.some(p => p.id === id));
});

const near = (a,b,tol = 1e-10) => assert.ok(Math.abs(a-b) < tol,`${a} ≠ ${b}`);

test('signature levels satisfy closure, area, shuffle and reversal identities', () => {
  const points = path({phase:5,delay:40});
  const s = signature(points,4);
  s[1].forEach(x => near(x,0));
  near((s[2][1]-s[2][2])/2,area(points));
  const open = signature([[0,0],[2,0],[2,1]],3); // Closing edge returns to the start.
  near((open[2][1]-open[2][2])/2,1);
  // Shuffle: S^i S^jk = S^ijk + S^jik + S^jki.
  const at = (...w) => s[w.length][w.reduce((n,x) => 2*n+x,0)];
  for (const i of [0,1]) for (const j of [0,1]) for (const k of [0,1]) {
    near(at(i)*at(j,k),at(i,j,k)+at(j,i,k)+at(j,k,i));
  }
  // The reversed polygon has the antipode as its signature.
  const back = signature([points[0],...points.slice(1).reverse()],4);
  back.forEach((level,n) => level.forEach((x,word) => {
    const mirrored = parseInt(word.toString(2).padStart(n,'0').split('').reverse().join('')||'0',2);
    near(x,(-1)**n*s[n][mirrored]);
  }));
  near(signatureDistance(points,points,4),0);
});

test('signatures accept other dimensions', () => {
  // In R³ every coordinate plane reproduces its projected signed area.
  const p = [[0,0,0],[1,0,0],[1,1,2],[0,2,1]];
  const s = signature(p,3);
  assert.deepEqual(s.map(x => x.length),[1,3,9,27]);
  assert.ok(s.flat().every(Number.isFinite));
  for (const [i,j] of [[0,1],[0,2],[1,2]]) near((s[2][3*i+j]-s[2][3*j+i])/2,area(p.map(x => [x[i],x[j]])));
  near(rmse([[0,0,0]],[[0,0,1]]),1);
  assert.throws(() => area(p),/plane/);
  signature([[0],[2],[5]],3).slice(1).flat().forEach(x => near(x,0));
});

const A = 32*Math.sin(2*Math.PI/64);
const grid = Array.from({length:37},(_,i) => 5*i);

test('level three is fixed by area and start for the centered family only', () => {
  // S³ = −a [p,[e₁,e₂]] with p the starting point and a the signed area.
  const bracket = (a,[x,y]) => [0,-a*x,2*a*x,a*y,-a*x,-2*a*y,a*y,0];
  for (const delay of grid) for (let phase=0;phase<64;phase+=7) {
    const p = path({phase,delay});
    signature(p,3)[3].forEach((v,i) => near(v,bracket(area(p),p[0])[i]));
  }
  const moved = path().map(([x,y]) => [x+1,y]);
  assert.ok(Math.abs(signature(moved,3)[3][1]-bracket(area(moved),moved[0])[1]) > 1,'fails off center');
});

test('areas recover the lag on the whole grid at every start', () => {
  near(A,3.1365484905459393,1e-14);
  for (const degrees of grid) for (let start=0;start<64;start++) {
    const rows = lags({degrees,start,depth:2});
    rows.forEach((r,i) => {
      const d = (i?-1:1)*degrees, rad = d*Math.PI/180;
      near(r.signed,A*Math.cos(rad),1e-12);
      near(r.cross,A*Math.sin(rad),1e-12);
      near((((r.recovered-d)%360)+540)%360-180,0,1e-10);
    });
    near(rows[0].between,0); // Level two holds only the signed area.
    near(rows[0].distance,rows[1].distance);
  }
});

test('equal distances to the reference are not equal signatures', () => {
  const at = {phase:0,delay:45};
  const xyy = [45,-45].map(delay => signature(path({...at,delay}),3)[3][3]);
  near(xyy[0],-1.5682742453,1e-9);
  near(xyy[1],1.5682742453,1e-9);
  const [a,b] = lags({degrees:45,start:0,depth:3});
  near(a.distance,b.distance);
  assert.ok(a.between > 1);
  const text = record('lag',{degrees:45,start:0,depth:3}).result;
  assert.match(text,/signatures differ, but both are equally far/);
  assert.match(text,/do not mean equal signatures/);
});

test('direct comparison of ±δ on the grid matches the derivation', () => {
  const differs = [];
  for (const degrees of grid) for (let start=0;start<64;start++) {
    const three = lags({degrees,start,depth:3})[0].between;
    const line = degrees%90 === 0;
    // Level three adds area times the starting point.
    const same = line || start%32 === 16;
    if (same) near(three,0,1e-12); else differs.push(three);
    if (start%4 === 0) {
      const [a,b] = lags({degrees,start,depth:4});
      if (line) near(a.between,0,1e-12); else differs.push(a.between);
      if (start%16 === 0) near(a.distance,b.distance);
    }
  }
  // Nothing falls near the tolerance used for equality.
  assert.ok(Math.min(...differs) > 1e-2, String(Math.min(...differs)));
  assert.ok(tolerance > 1e-12 && tolerance < 1e-2);
});

test('±90° are distinct retraced lines with trivial closed signatures', () => {
  for (let phase=0;phase<64;phase+=3) for (const delay of [90,-90]) {
    signature(path({phase,delay}),4).slice(1).flat().forEach(x => near(x,0,1e-12));
  }
  assert.ok(Math.abs(path({phase:3,delay:90})[0][1]-path({phase:3,delay:-90})[0][1]) > 1);
  const [a,b] = lags({degrees:90,start:7,depth:4});
  near(a.cross,A,1e-12); near(b.cross,-A,1e-12);
  assert.match(record('lag',{degrees:90,start:7,depth:4}).result,/both closed signatures are trivial/);
  assert.match(record('lag',{degrees:180,start:7,depth:4}).result,/same path, which differs from the zero-lag path/);
  assert.match(record('lag',{degrees:0,start:7,depth:4}).result,/Both paths equal the zero-lag path/);
});

test('which lag is closer changes with the start and the depth', () => {
  const gap = (degrees,start,depth) => { const [a,b] = lags({degrees,start,depth}); return a.distance-b.distance; };
  assert.ok(gap(45,5,3) > 1 && gap(45,24,3) < -1);
  assert.ok(gap(135,8,3)*gap(135,8,4) < 0);
  for (const start of [0,5,24]) assert.match(record('lag',{degrees:45,start,depth:3}).parameters,/start index \d+/);
});

test('captions and labels claim a turning direction only when there is one', () => {
  const page = {};
  Object.defineProperty(globalThis,'document',{configurable:true,value:{querySelector:s => page[s] ??= {}}});
  for (const degrees of grid) {
    updateLab('lag',{degrees,start:3,depth:2});
    const line = degrees%180 === 0;
    const rows = lags({degrees,start:3,depth:2});
    assert.equal(Math.abs(rows[0].cross) < 1e-12,line);
    assert.equal(/no turning direction/.test(page['#caption'].textContent),line);
    assert.equal(/opposite directions/.test(page['#caption'].textContent),!line);
    assert.equal(/opposite directions/.test(delayPlot(rows,true,true)),!line);
  }
  delete globalThis.document;
});

test('the delayed samples alone determine the lag in this family', () => {
  for (const degrees of grid) for (const delay of [degrees,-degrees]) {
    const p = path({delay});
    const found = Math.atan2(-p[0][1],area(p)/A)*180/Math.PI;
    near((((found-delay)%360)+540)%360-180,0,1e-10);
    // The heights at phases 0 and π/2 are enough.
    near(p[0][1],-Math.sin(delay*Math.PI/180));
    near(p[16][1],Math.cos(delay*Math.PI/180));
    const heights = Math.atan2(-p[0][1],p[16][1])*180/Math.PI;
    near((((heights-delay)%360)+540)%360-180,0,1e-10);
    // Phase 0 alone gives the sign strictly between 0° and 180°, but not the lag.
    if (degrees%180) assert.equal(Math.sign(-p[0][1]),Math.sign(delay));
  }
  near(path({delay:30})[0][1],path({delay:150})[0][1]);
});

test('only exact integration of the square is recorded as established', () => {
  for (const id of Object.keys(project.experiments)) for (const exact of [true,90,'x',null,{}]) {
    const s = populated();
    Object.assign(s.settings[id],{exact});
    if (id === 'square' && typeof exact !== 'boolean') {
      assert.throws(() => inspect(JSON.stringify(s)));
      continue;
    }
    const settings = inspect(JSON.stringify(s)).settings[id];
    assert.equal(evidence(id,settings),id === 'square' ? 'Established result' : 'Numerical evidence');
    assert.deepEqual(settings.exact,exact,'the stored field is kept');
  }
  assert.equal(evidence('square',project.experiments.square.defaults),'Numerical evidence');
  // The page must use this rule instead of reading the field itself.
  const app = readFileSync(new URL('../app.js',import.meta.url),'utf8');
  assert.match(app,/kind:evidence\(id,settings\)/);
});

test('agreement is claimed only within tolerance and where starts coincide', () => {
  const text = (degrees,start,depth) => record('lag',{degrees,start,depth}).result;
  for (const degrees of grid) for (let start=0;start<64;start++) {
    if (degrees%180 === 0 || degrees === 90) continue;
    const claimed = /start at the same point/.test(text(degrees,start,3));
    assert.equal(claimed,start === 16 || start === 48);
    if (claimed) path({phase:start,delay:degrees})[0].forEach((x,k) => near(x,path({phase:start,delay:-degrees})[0][k]));
  }
  // Below tolerance the text must not say these distinct starts coincide.
  assert.match(text(1e-10,8,4),/within the 10⁻⁹ tolerance/);
  assert.doesNotMatch(text(1e-10,8,4),/At this index both paths start/);
});

test('controls always show the stored settings', () => {
  assert.match(labView('delay',{degrees:17}),/<option value="17" selected>/);
  const s = JSON.parse(legacy);
  s.settings.delay.degrees = 17;
  assert.equal(migrate(s).settings.delay.degrees,17,'legacy values are kept');
});

test('malformed stored data is reported, never saved as if it worked', () => {
  for (const edit of [s => { s.reading = []; }, s => { s.settings = []; }, s => { s.outline = {}; }, s => { s.outline[0] = []; }]) {
    for (const source of [JSON.parse(legacy),populated()]) {
      edit(source);
      const text = JSON.stringify(source);
      const storage = memory({[key]:text}), warnings = [];
      const store = openStore(w => warnings.push(w));
      assert.equal(warnings.length,1);
      assert.equal(store.save(),false);
      assert.deepEqual([...storage.data],[[key,text]]);
      assert.equal(store.unreadable,text);
    }
  }
});

test('malformed experiment identifiers are rejected everywhere', () => {
  const run = s => { s.outline[1].run = {lab:['lag'],settings:{degrees:17,start:0,depth:3},parameters:'p',result:'r',date:'2026-12-20'}; };
  for (const edit of [run, s => { s.next = ['square']; }, s => { s.lastLab = ['lag']; }, s => { s.current = ['elastic']; },
    s => { s.outline[0].kind = ['Conjecture']; }, s => { s.reading.elastic.stage = ['Unread']; }]) {
    const s = populated();
    edit(s);
    assert.throws(() => inspect(JSON.stringify(s)),/not complete Desk data/);
  }
});

test('a state the next visit could not read is never stored', () => {
  const current = JSON.stringify(populated());
  const storage = memory({[key]:current}), warnings = [];
  const store = openStore(w => warnings.push(w));
  store.state.settings.lag = {degrees:17,start:0,depth:3};
  assert.equal(store.save(),false);
  assert.match(warnings[0],/nothing was saved/);
  assert.equal(storage.getItem(key),current);
  assert.deepEqual(openStore(assert.fail).state,populated());
});

test('unsaved edits are set aside before a restore or undo, without trusting a download', () => {
  const current = JSON.stringify(populated());
  for (const action of [s => s.undoRestore(), s => s.restore(legacy)]) {
    const storage = memory({[key]:current,[replacedKey]:legacy});
    const store = openStore(quiet);
    storage.fail = () => true;
    store.state.reading.elastic.text = 'UNSAVED';
    assert.equal(store.save(),false);
    store.backup(); // As if the user canceled the download.
    assert.ok(store.unsaved,'a download alone does not count as saved');
    // Still full: nothing changes and the edits stay in the tab.
    assert.throws(() => action(store),/unavailable or full/);
    assert.deepEqual(Object.fromEntries(storage.data),{[key]:current,[replacedKey]:legacy});
    storage.fail = null;
    action(store);
    assert.equal(storage.getItem(replacedKey),current);
    assert.equal(asides(storage)[0].reading.elastic.text,'UNSAVED');
    const next = openStore(quiet);
    next.restore(next.aside[0].text);
    assert.equal(openStore(assert.fail).state.reading.elastic.text,'UNSAVED');
  }
});

test('two tabs that both fail to save each keep their own set-aside copy', () => {
  const current = JSON.stringify(populated());
  const storage = memory({[key]:current});
  const warnings = [];
  const a = openStore(w => warnings.push(w)), b = openStore(w => warnings.push(w));
  a.state.checkpoint = 'From A';
  b.state.checkpoint = 'From B';
  // The desk is too full to save. B sets its work aside in the middle of A's attempt.
  let raced = false;
  storage.setItem = function (k,v) {
    if (k === key) throw new Error('Quota exceeded');
    if (!raced) { raced = true; assert.equal(b.save(),false); }
    this.data.set(k,v);
  };
  assert.equal(a.save(),false);
  assert.deepEqual(asides(storage).map(s => s.checkpoint).sort(),['From A','From B']);
  assert.ok(a.held && b.held);
  assert.equal(warnings.length,2);
  assert.equal(storage.getItem(key),current);
  // Removing one copy leaves the other, and the tab stops claiming to hold it.
  const mine = a.aside.find(x => x.text.includes('From A'));
  b.removeAside(mine.name);
  assert.equal(a.held,false,'another tab removed it');
  assert.ok(a.unsaved,'so leaving still prompts');
  assert.ok(b.held);
  a.save();
  assert.ok(a.held,'the next edit sets it aside again');
  a.removeAside(key);
  assert.equal(storage.getItem(key),current,'only set-aside copies can be removed');
});

test('a copy that could not be set aside is never announced as kept', () => {
  const storage = memory({[key]:JSON.stringify(populated())}), warnings = [];
  const store = openStore(w => warnings.push(w));
  storage.fail = () => true;
  store.state.checkpoint = 'Only in this tab';
  assert.equal(store.save(),false);
  assert.equal(store.held,false);
  assert.ok(store.unsaved);
  assert.doesNotMatch(warnings[0],/set aside/);
});

test('moving between pages does not count as unsaved work', () => {
  const store = (memory({[key]:'{broken'}),openStore(quiet));
  store.state.activity = 'lab';
  store.state.lastLab = 'phase';
  store.state.reading.ito = {stage:'Unread',text:'',kind:'Assumption',include:true};
  assert.equal(store.unsaved,false);
  store.state.checkpoint += '.';
  assert.ok(store.unsaved);
});

test('large multibyte backups restore, and a tight quota has a safe way through', () => {
  const s = populated();
  s.reading.varishape.text = '∂Ω'.repeat(1_200_000);
  const big = JSON.stringify(s);
  const storage = memory();
  const size = () => [...storage.data].reduce((n,[k,v]) => n+k.length+v.length,0);
  storage.fail = (k,v) => size()-(storage.getItem(k)?.length ?? 0)+v.length > 4_500_000;
  storage.data.set(key,big);
  const store = openStore(assert.fail);
  const file = store.backup();
  assert.ok(new TextEncoder().encode(file).length > 5_000_000);
  assert.deepEqual(inspect(file),s);
  // Two copies of the desk do not fit. Nothing changes without a second choice.
  const again = openStore(quiet);
  assert.throws(() => again.restore(file),e => e.full === true);
  assert.deepEqual([...storage.data],[[key,big]]);
  assert.throws(() => again.restore(legacy,false),/confirm it first/);
  again.backup();
  assert.throws(() => again.restore(legacy,false),/confirm it first/,'making a file is not proof that it was kept');
  assert.throws(() => again.confirm(legacy),/does not match/);
  again.confirm(file);
  again.restore(legacy,false);
  assert.deepEqual(plain(openStore(assert.fail).state),migrate(JSON.parse(legacy)));
});

test('version 1 oddities are kept and only unusable IDs are replaced', () => {
  const s = JSON.parse(legacy);
  s.outline[1].id = 'claim';
  s.outline[2].id = '\ud800';
  s.note = {kept:true};
  const next = migrate(s);
  assert.deepEqual(next.outline.map(b => b.id),['claim','entry-2','entry-3']);
  assert.deepEqual(next.outline.map(({id,...b}) => b),s.outline.map(({id,...b}) => b));
  assert.deepEqual(next.note,{kept:true});
  next.outline.forEach(b => encodeURIComponent(b.id));
  assert.deepEqual(inspect(JSON.stringify(next)),next,'whatever loads can be restored');
});

test('supplemental fields survive and never break the brief', () => {
  const hostile = [{toString:null},{toString:null,valueOf:null},{toJSON:null},[[null]],{constructor:null,length:-1},null,1e999];
  const places = [s => s, s => s.settings, s => s.settings.lag, s => s.reading.varishape, s => s.outline[1], s => s.outline[1].run,
    s => s.outline[1].run.settings, s => s.outline.at(-1).run.settings, s => s.meetings[0], s => s.nested = {}];
  for (const value of hostile) for (const place of places) {
    const s = populated();
    Object.assign(place(s),{extra:value,another:value});
    const text = JSON.stringify(s);
    const storage = memory({[key]:legacy});
    openStore(assert.fail).restore(text);
    const store = openStore(assert.fail);
    assert.deepEqual(plain(store.state),JSON.parse(text),'nothing is dropped');
    assert.equal(new Set(items(store.state).map(x => x.id)).size,items(store.state).length);
    pending(store.state);
    threads(store.state);
    summary(store.state);
    assert.ok(markdown(store.state).includes('Synthetic claim'));
    for (const p of papers) paperNote(store.state,p);
    for (const b of store.state.outline) if (b.run) record(b.run.lab,b.run.settings);
    assert.ok(store.save());
    assert.deepEqual(plain(inspect(storage.getItem(key))),JSON.parse(text));
  }
  // Key order does not matter, but a changed extra value does.
  const run = (extra,flip) => ({id:'x',kind:'Conjecture',title:'',text:'',run:{lab:'delay',parameters:'',result:'',date:'',
    settings:flip ? {extra,degrees:5} : {degrees:5,extra}}});
  assert.equal(entryItem(run({toString:null})).mark,entryItem(run({toString:null},true)).mark);
  assert.notEqual(entryItem(run({toString:null})).mark,entryItem(run({toString:1})).mark);
});

test('a stored field called paper cannot replace the catalog entry', () => {
  for (const paper of [null,'x',7,{},{id:'ito',authors:null}]) {
    const s = populated();
    s.reading.ito = {stage:'Reading',include:true,kind:'Assumption',text:'note',next:'step',paper};
    const text = JSON.stringify(s);
    const storage = memory({[key]:legacy});
    openStore(assert.fail).restore(text);
    const store = openStore(assert.fail);
    const entry = papers.find(p => p.id === 'ito');
    assert.equal(threads(store.state).find(t => t.next === 'step').paper,entry);
    const brief = markdown(store.state);
    assert.ok(brief.includes(entry.authors) && brief.includes('step'));
    assert.ok(paperNote(store.state,entry).includes('note'));
    store.state.blocker = 'Later edit';
    assert.ok(store.save());
    assert.deepEqual(inspect(storage.getItem(key)).reading.ito.paper,paper,'the stored field is kept');
    assert.deepEqual(inspect(store.backup()).reading.ito.paper,paper);
  }
});

test('extra fields named like internal ones change nothing', () => {
  const sources = ['brief','store','lab','math','figures','app'].map(f => readFileSync(new URL('../'+f+'.js',import.meta.url),'utf8')).join('\n');
  // Every property name and every destructured or shorthand name in the code.
  const names = [...new Set([...sources.matchAll(/[.{,]\s*([A-Za-z_]\w*)/g)].map(m => m[1]))];
  assert.ok(names.length > 200 && ['paper','delay','mark'].every(n => names.includes(n)));
  // Fields each record really has, including optional ones left unset.
  const reading = ['stopped','next','blocker','touched'], entry = ['paper','where','from','run'];
  const places = [[s => s,['revision']],[s => s.settings],[s => s.reading['gram-hankel'],reading],[s => s.outline[1],entry],
    [s => s.outline[1].run],[s => s.meetings[0]],
    ...Object.keys(project.experiments).map(id => [s => s.settings[id]])];
  const show = s => [markdown(s),threads(s).map(t => t.paper.id),items(s).map(x => [x.id,x.label]),pending(s).map(x => x.id),
    summary(s),papers.map(p => paperNote(s,p)),phasePath(s.settings.phase)];
  const results = s => Object.keys(project.experiments).map(id => [record(id,s.settings[id]).result,evidence(id,s.settings[id])]);
  const original = populated(), expected = show(original), computed = results(original);
  for (const [place,known=[]] of places) for (const name of names) {
    if (known.includes(name) || Object.hasOwn(place(original),name)) continue;
    for (const value of [null,90,{toString:null}]) {
      const s = populated();
      place(s)[name] = value;
      const accepted = inspect(JSON.stringify(s));
      assert.deepEqual(show(accepted),expected,name);
      if (/settings/.test(place)) assert.deepEqual(results(accepted),computed,name);
    }
  }
});

test('coverage uses distinct keys and sees every visible change', () => {
  const s = populated();
  s.outline.push({id:'reading:varishape',kind:'Conjecture',title:'Collision',text:''});
  const ids = items(s).map(x => x.id);
  assert.equal(new Set(ids).size,ids.length);
  s.meetings.at(-1).covered = Object.fromEntries(items(s).map(x => [x.id,x.mark]));
  assert.equal(pending(s).length,0);
  for (const field of ['stopped','next','blocker']) {
    const t = structuredClone(s);
    t.reading.varishape[field] = 'Moved on';
    assert.deepEqual(pending(t).map(x => x.id),['reading:varishape']);
    t.reading.elastic[field] = 'Thread without a note';
    assert.ok(pending(t).some(x => x.id === 'reading:elastic'));
    t.reading['gram-hankel'][field] = 'Excluded';
    assert.ok(!items(t).some(x => x.id === 'reading:gram-hankel'));
  }
  const edits = [b => { b.paper = 'elastic'; },b => { b.where = 'Theorem 9'; },b => { b.kind = 'Refutation'; },
    b => { b.run.settings.start = 6; },b => { b.run.result = 'x'; },b => { b.run.parameters = 'x'; },b => { b.run.date = '2026-12-21'; }];
  for (const edit of edits) {
    const t = structuredClone(s), b = t.outline.find(b => b.id === 'lag-run');
    edit(b);
    assert.deepEqual(pending(t).map(x => x.id),['entry:lag-run']);
    assert.equal(status(t,entryItem(b)).kind,'Changed');
  }
});

test('meeting order does not depend on file order', () => {
  const s = populated();
  s.meetings.unshift({id:'m2',date:'2026-12-22',decided:'Latest',next:'',covered:{}});
  assert.deepEqual(inspect(JSON.stringify(s)).meetings.map(m => m.date),['2026-12-18','2026-12-22']);
});

test('a copied passage stays in the brief and is flagged when its note is excluded', () => {
  const s = populated();
  const b = {id:'copy',kind:'Assumption',title:'',text:'Copied passage',paper:'gram-hankel',from:'gram-hankel'};
  s.outline.push(b);
  assert.ok(fromExcluded(s,b));
  assert.ok(markdown(s).includes('Copied passage'));
  assert.ok(!markdown(s).includes('Synthetic excluded note'));
  assert.ok(items(s).some(x => x.id === 'entry:copy'));
  s.reading['gram-hankel'].include = true;
  assert.ok(!fromExcluded(s,b));
  assert.ok(!fromExcluded(s,s.outline[0]),'a hand-written entry is not flagged');
});

test('when two tabs save at once, the losing work is unsaved and set aside', () => {
  const start = JSON.stringify(populated());
  const storage = memory({[key]:start}), warnings = [];
  const a = openStore(() => warnings.push('a')), b = openStore(() => warnings.push('b'));
  a.state.blocker = 'From A';
  b.state.blocker = 'From B';
  // Force the window: B completes a save after A's comparison, before A's write.
  const read = storage.getItem;
  let raced = false;
  storage.setItem = function (k,v) {
    if (k === key && !raced) { raced = true; assert.ok(b.save()); }
    this.data.set(k,v);
  };
  assert.ok(a.save());
  assert.equal(inspect(read(key)).blocker,'From A','both reported success and A stayed');
  assert.equal(b.unsaved,false);
  b.noticed();
  assert.ok(b.unsaved);
  assert.equal(asides(storage)[0].blocker,'From B');
  a.noticed();
  assert.deepEqual(warnings,['b'],'the tab whose copy stayed can continue');
  b.state.checkpoint = 'Typed after the conflict';
  assert.equal(b.save(),false);
  assert.deepEqual(asides(storage).map(s => s.checkpoint),['Typed after the conflict']);
  assert.ok(b.held);
  assert.equal(inspect(read(key)).blocker,'From A');
});

test('a later tab that builds on this one does not look like a loss', () => {
  const storage = memory({[key]:JSON.stringify(populated())});
  const warnings = [];
  const a = openStore(w => warnings.push(w));
  a.state.blocker = 'First';
  a.save();
  const b = openStore(assert.fail);
  b.state.blocker = 'Second';
  b.save();
  a.noticed();
  assert.equal(warnings.length,1);
  assert.equal(a.unsaved,false);
  assert.equal(asides(storage).length,0);
});
