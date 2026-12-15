import test from 'node:test';
import assert from 'node:assert/strict';
import { papers } from '../catalog.js';
import { project, initialState } from '../project.js';
import { key, openStore, markdown } from '../store.js';

function fakeStorage(raw = null) {
  const storage = {
    getItem: name => name===key ? raw : null,
    setItem(name,value) { assert.equal(name,key); raw=value; }
  };
  Object.defineProperty(globalThis,'localStorage',{value:storage,configurable:true});
  return storage;
}

test('unique catalog, stable IDs and HTTPS destinations', () => {
  assert.equal(papers.length,19);
  assert.equal(new Set(papers.map(p=>p.id)).size,19);
  assert.equal(new Set(papers.map(p=>p.url)).size,19);
  assert.deepEqual(papers.filter(p=>p.group==='First pass').map(p=>p.id),project.first);
  for (const p of papers) {
    assert.equal(new URL(p.url).protocol,'https:');
    assert.ok(p.authors && p.prompt && p.title);
  }
});

test('reading and evidence persist independently of order and changed controls', () => {
  fakeStorage();
  const { state,save } = openStore(assert.fail);
  state.reading.varishape = {kind:'Assumption',text:'Fixed correspondence?',include:true,stage:'Reading'};
  state.reading.elastic = {kind:'Personal proof',text:'Excluded note',include:false,stage:'Finished'};
  state.outline.push({id:'sample',kind:'Numerical evidence',title:'Stationary square',text:'Example',
    run:{lab:'square',settings:{...state.settings.square},parameters:'n = 8',result:'0.03414452',date:'2026-12-14'}});
  state.outline.reverse();
  state.settings.square.n=64;
  assert.ok(save());
  const loaded = openStore(assert.fail).state;
  assert.equal(loaded.outline[0].run.settings.n,8);
  assert.deepEqual(loaded,state);
  const md = markdown(loaded);
  for (const part of ['Fixed correspondence?', 'Assumption','0.03414452','n = 8','Discussion question','https://arxiv.org/html/2411.03475v1']) {
    assert.ok(md.includes(part));
  }
  assert.ok(!md.includes('Excluded note'));
});

test('corrupt, blocked or conflicting storage warns without overwriting', () => {
  const warnings = [];
  const open = () => openStore(w => warnings.push(w));
  for (const raw of ['{', '{"outline":[]}', JSON.stringify({...initialState(),current:5})]) {
    const storage = fakeStorage(raw);
    assert.equal(open().save(),false);
    assert.equal(storage.getItem(key),raw);
  }
  fakeStorage().setItem = () => {throw new Error('Quota exceeded')};
  assert.equal(open().save(),false);
  const storage = fakeStorage();
  const a = open(), b = open();
  a.state.blocker = 'Updated elsewhere';
  a.save();
  assert.equal(b.save(),false);
  assert.ok(storage.getItem(key).includes('Updated elsewhere'));
  assert.equal(warnings.length,5);
});
