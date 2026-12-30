import { papers } from './catalog.js';
import { project, kinds, stages } from './project.js';
import { key, unsavedPrefix, openStore, validSettings, markdown, date, inspect, summary } from './store.js';
import { threads, entryItem, status, pending, lastMeeting, linked, daysUntil, fromExcluded, paperNote, noteName } from './brief.js';
import { curveFamily, squarePlot, phasePlot, delayPlot, traceFrame } from './figures.js';
import { delays, lags, square } from './math.js';
import { transport, player } from './player.js';
import { labView, updateLab, record, evidence, phasePath } from './lab.js';

const $ = selector => document.querySelector(selector);
const main = $('main');
const storage = $('#storage');
let ready = false;
const store = openStore(message => {
  $('#warning').innerHTML = '<p></p><p id="kept"></p><button type="button">Download full backup</button>';
  $('#warning p').textContent = message;
  $('#warning button').onclick = backup;
  // The storage panel itself is drawn once the store is ready.
  if (ready) showKept();
  storage.textContent = 'Temporary session';
});
const state = store.state;
ready = true;
say($('#kept'),'Changes here are temporary.');
const labs = project.experiments;
const paper = id => papers.find(p => p.id === id);
const first = project.first.map(paper);
const note = id => state.reading[id] ?? { stage: stages[0], text: '', kind: kinds[0], include: true };
const finished = p => note(p.id).stage === 'Finished';
const routes = ['Desk','Reading','Lab','Narrative'];
let animation;
let restoring = false;
const escape = value => String(value).replaceAll('&','&amp;').replaceAll('<','&lt;')
  .replaceAll('>','&gt;').replaceAll('"','&quot;');
const options = (values, selected) => values.map(v => `<option ${v===selected?'selected':''}>${v}</option>`).join('');

const uuid = () => crypto.randomUUID();
const short = p => p.authors.split(',')[0] + (p.authors.includes(',')?' et al.':'');
const external = (href,label) => `<a href="${href}" target="_blank" rel="noopener noreferrer">${label} ↗</a>`;
let query = '', filter = 'All papers', stage = 'All stages';
let undo;
let unseenOnly = false;
if (!storage.textContent) storage.textContent = 'Local to this browser';
const noticeKey = 'research-desk:notice';
let notice = null;
try {
  notice = sessionStorage.getItem(noticeKey);
  sessionStorage.removeItem(noticeKey);
} catch { /* The notice is optional. */ }

// Rewriting the same words would make a screen reader repeat them.
function say(element, text) {
  if (element && element.textContent !== text) element.textContent = text;
}
// Describe what is in storage now, not what was put there earlier.
function showKept() {
  const held = store.held;
  say(storage,held ? 'Not saved to the desk · Set aside under About local storage' : 'Temporary session');
  say($('#kept'),held ? 'Edits from this tab are set aside under About local storage.' : 'Changes here are temporary.');
  asideControls();
}

function save(activity) {
  if (activity) state.activity = activity;
  const saved = store.save();
  if (saved) say(storage,'Saved in this browser');
  else showKept();
}

function header(section) {
  for (const link of document.querySelectorAll('#sections a')) {
    const active = link.hash === '#' + section.toLowerCase();
    link.classList.toggle('current',active);
    if (active) link.setAttribute('aria-current','page');
    else link.removeAttribute('aria-current');
  }
  $('.export').hidden = section === 'Narrative';
  main.className = section === 'Desk' ? 'overview' : 'workspace';
  document.title = section + ' · Research desk · Alex Sampson';
}

function saveFile(text, name, type) {
  const url = URL.createObjectURL(new Blob([text],{type:type+';charset=utf-8'}));
  const a = document.createElement('a');
  a.href = url;
  a.download = name;
  a.click();
  setTimeout(()=>URL.revokeObjectURL(url),30000);
}
function download() {
  // Say so before the file exists, since it may be shared.
  if (carried() && !window.confirm(carriedLine(carried())+' Download the Markdown anyway?')) return;
  saveFile(markdown(state), project.id+'-'+date()+'.md', 'text/markdown');
  storage.textContent = 'Markdown downloaded. '+carriedLine(carried());
}
function backup() {
  saveFile(store.backup(), project.id+'-backup-'+date()+'.json', 'application/json');
}
$('.export').onclick = download;

// Full copies and restoration. Markdown is for reading and cannot do this.
$('#backup').onclick = backup;
$('#raw').hidden = store.unreadable === null;
$('#raw').onclick = () => saveFile(store.unreadable, project.id+'-unreadable-'+date()+'.txt', 'text/plain');
$('#unrestore').hidden = store.replaced === null;
// Each action validates first, reports the outcome, and reloads only on success.
let retry = null;
function replaceDesk(action, message, keepCopy = true) {
  $('#bare').hidden = true;
  try {
    action(keepCopy);
  } catch(e) {
    $('#backup-status').textContent = e.message+' Nothing was changed.'+(e.full ?
      ' There may not be room for an undo copy. To continue without one, download a full backup, then choose that file below to confirm it. Any earlier undo copy is removed as well.' : '');
    retry = e.full ? () => replaceDesk(action,message,false) : retry;
    $('#bare').hidden = !(e.full || !keepCopy);
    asideControls();
    return;
  }
  try { sessionStorage.setItem(noticeKey,message+(keepCopy?' · Undo is under About local storage':'')); } catch { /* The notice is optional. */ }
  location.reload();
}
$('#confirm-file').onchange = async e => {
  const file = e.target.files[0];
  $('#replace-bare').disabled = true;
  if (!file) return;
  try {
    store.confirm(await file.text());
    $('#replace-bare').disabled = false;
    $('#backup-status').textContent = 'That backup matches the current desk. You can now replace the desk without an undo copy.';
  } catch(error) {
    $('#backup-status').textContent = error.message+' Nothing was changed.';
  }
};
$('#replace-bare').onclick = () => retry();
function asideControls() {
  const list = store.aside;
  $('#aside').hidden = !list.length;
  $('#aside-list').innerHTML = list.map((x,i) => `<li>Tab opened ${escape(x.date)}, copy ${i+1}
    <button type="button" data-aside="save" aria-label="Download set-aside copy ${i+1}">Download</button>
    <button type="button" class="quiet" data-aside="remove" aria-label="Remove set-aside copy ${i+1}">Remove</button></li>`).join('');
  $('#aside-list').querySelectorAll('button').forEach((b,n) => {
    const x = list[Math.floor(n/2)];
    b.onclick = () => {
      if (b.dataset.aside==='save') return saveFile(x.text, project.id+'-set-aside-'+x.date+'-'+(Math.floor(n/2)+1)+'.json', 'application/json');
      if (!window.confirm('Remove this set-aside copy? This cannot be undone.')) return;
      store.removeAside(x.name);
      if ($('#kept')) showKept();
      else asideControls();
      $('#backup-status').textContent = 'The set-aside copy was removed.';
    };
  });
}
asideControls();
let chosen = null;
$('#restore-file').onchange = async e => {
  const file = e.target.files[0];
  const report = $('#backup-status');
  chosen = null;
  $('#restore').disabled = $('#bare').hidden = true;
  report.textContent = '';
  if (!file) return;
  try {
    let text;
    try { text = new TextDecoder('utf-8',{fatal:true}).decode(await file.arrayBuffer()); }
    catch { throw new Error('This file could not be read as text.'); }
    const next = inspect(text);
    if (e.target.files[0] !== file) return;
    chosen = text;
    $('#restore').disabled = false;
    report.textContent = `This backup has ${summary(next)}. It will replace the current desk, which has ${summary(state)}. ` +
      'You can undo this in the same browser until the next restore.';
  } catch(error) {
    report.textContent = error.message+' Nothing was changed.';
  }
};
$('#restore').onclick = () => replaceDesk(keep => store.restore(chosen,keep), 'Backup restored');
$('#unrestore').onclick = () => replaceDesk(keep => store.undoRestore(keep), 'Previous desk put back');
window.addEventListener('storage', e => {
  if (e.key === key || e.key === null) store.noticed();
  // Another tab may have added or removed a set-aside copy.
  if ($('#kept')) showKept();
  else if (e.key === null || e.key.startsWith(unsavedPrefix)) asideControls();
});
window.addEventListener('beforeunload', e => { if (store.unsaved) e.preventDefault(); });

// Entries copied from a note stay in the brief if that note is excluded later.
const carried = () => state.outline.filter(b => fromExcluded(state,b)).length;
const carriedLine = n => n ? `${n} brief ${n===1?'entry was':'entries were'} copied from a note you excluded. ${n===1?'It stays':'They stay'} in the narrative and Markdown until you remove ${n===1?'it':'them'}.` : '';

const plural = (n,word) => n+' '+word+(n===1?'':'s');
function meetingLine() {
  const parts = [];
  if (state.nextMeeting) {
    const days = daysUntil(state.nextMeeting,date());
    parts.push('Next meeting '+state.nextMeeting+' · '+(days>1?'in '+days+' days':days===1?'tomorrow':days===0?'today':'date has passed'));
  }
  if (state.meetings.length) parts.push(plural(pending(state).length,'item')+' new or changed since '+lastMeeting(state).date);
  return parts.join(' · ');
}
// Optional fields stay out of the way until they hold something.
const field = (title,text) => text?.trim() ? `<p><strong>${title}</strong> ${escape(text)}</p>` : '';

function resume() {
  const a = state.activity;
  if (a === 'narrative') return '<a href="#narrative">Continue the narrative →</a>';
  if (a === 'lab') return `<a href="#lab">Resume ${labs[state.lastLab].title.toLowerCase()} →</a>`;
  return `<a href="#reading">${a==='reading'?'Resume':'Read'} ${short(paper(state.current))} →</a>`;
}

function desk() {
  animation?.destroy();
  const id = state.next;
  const s = state.settings[id];
  const small = id==='square' ? squarePlot(square(s).steps[s.step%4],s.step,s.reverse,s.exact) :
    id==='phase' ? phasePlot(phasePath(s)) : id==='lag' ? delayPlot(lags(s),false,true) : delayPlot(delays(s.degrees));
  const current = paper(state.current);
  const target = first.includes(current) && !finished(current) ? current :
    first.find(p => !finished(p)) ?? first[0];
  const open = threads(state);
  const agreed = lastMeeting(state)?.next;
  main.innerHTML = `
    <div class="hero">
      <div>
        <div class="eyebrow">Current project</div>
        <h1>${project.title.replace(project.subtitle, `<em>${project.subtitle}</em>`)}</h1>
        <p>${project.question}</p>
      </div>
      <figure class="study">
        <canvas width="960" height="400" role="img" aria-label="A family of evolving closed curves with the current curve highlighted in garnet"></canvas>
        ${transport('Curve deformation')}
      </figure>
    </div>
    <div class="dashboard">
      <section>
        <div class="line"><h2 class="eyebrow">Next experiment</h2><button class="quiet" id="choose">Change</button></div>
        <div class="next">
          <div><h3>${labs[id].title}</h3><p>${project.instructions[id]}</p>
          <a class="primary plain" href="#lab/${id}">Open in lab <span>→</span></a></div>
          <div class="mini">${small}</div>
        </div>
      </section>
      <section>
        <div class="line"><h2 class="eyebrow">First pass</h2><span class="counter">${first.filter(finished).length} / ${first.length} read</span></div>
        <div class="progress">${first.map(p=>`<span class="${finished(p)?'done':note(p.id).stage==='Reading'?'started':''}"></span>`).join('')}</div>
        <h3>${short(target)}</h3><p class="paper-title">${target.title}</p>
        <a class="more" href="#reading/${target.id}">${finished(target)?'Review paper':note(target.id).stage==='Reading'?'Continue reading':'Open reading guide'} →</a>
      </section>
    </div>
    <section class="checkpoint">
      <div class="line"><h2 class="eyebrow">Project notes</h2><button class="quiet" id="edit">Edit notes</button></div>
      <div class="pair">
        <div><h3>Where I stopped</h3><p>${escape(state.checkpoint)||'No checkpoint yet.'}</p>${resume()}</div>
        <div><h3>Open blocker</h3><p>${escape(state.blocker)||'No blocker recorded.'}</p></div>
      </div>
    </section>
    <section class="checkpoint" id="threads">
      <div class="line"><h2 class="eyebrow">Reading threads</h2><a class="more" href="#narrative">${meetingLine() || 'Plan a meeting'} →</a></div>
      ${field('Agreed at the last meeting',agreed)}
      ${open.length?`<ul>${open.map(t=>`<li>
        <div class="line"><a href="#reading/${t.paper.id}">${short(t.paper)}</a><small>${t.stage}${t.blocker?.trim()?' · Blocked':''}</small></div>
        ${field('Stopped at',t.stopped)}${field('Next',t.next)}${field('Blocker',t.blocker)}
        ${[t.stopped,t.next,t.blocker].some(x=>x?.trim())?'':'<p>No stopping point recorded.</p>'}</li>`).join('')}</ul>`:
        '<p>Papers you are reading appear here. Each can keep its own stopping point, next step and blocker.</p>'}
    </section>`;
  const draw = curveFamily($('.study canvas'));
  animation = player($('.study .transport'), {
    frames: 360, duration: 15000, initial: 105, draw
  });
  $('#choose').onclick = () => {
    $('#choose').outerHTML = `<form id="pick"><select id="choose" aria-label="Next experiment">${Object.entries(labs).map(([k,l]) =>
      `<option value="${k}" ${k===id?'selected':''}>${l.title}</option>`).join('')}</select><button>Set</button></form>`;
    $('#choose').focus();
    $('#pick').onsubmit = e => {
      e.preventDefault();
      state.next = $('#choose').value;
      save();
      desk();
      $('#choose').focus();
    };
  };
  $('#edit').onclick = () => {
    $('.pair').innerHTML = ['checkpoint','blocker'].map((key,i)=>`
      <label>${i?'Open blocker':'Where I stopped'}<textarea rows="3" data-key="${key}">${escape(state[key])}</textarea></label>`).join('');
    $('.pair').oninput = e => {
      state[e.target.dataset.key] = e.target.value;
      save();
    };
    $('.pair textarea').focus();
    $('#edit').textContent = 'Done';
    $('#edit').onclick = () => { desk(); $('#edit').focus(); };
  };
}

function reading(id) {
  const p = paper(id);
  state.current = id;
  const r = state.reading[id] ??= note(id);
  save('reading');
  const thread = [['stopped','Where I stopped','Section, equation or line'],['next','Next step','What to do when you return'],
    ['blocker','Blocker','What is in the way']];
  const tests = Object.keys(labs).filter(k => project.related[k].includes(id));
  const groups = ['All papers',...new Set(papers.map(p=>p.group))];
  main.innerHTML = `
    <div class="line title"><h1>Reading</h1><span class="counter" id="count"></span></div>
    <div class="filters">
      <input type="search" aria-label="Search papers" placeholder="Search titles, authors or prompts" value="${escape(query)}">
      <select aria-label="Reading group">${options(groups,filter)}</select>
      <select aria-label="Filter by progress">${options(['All stages',...stages],stage)}</select>
    </div>
    <div class="library">
      <aside><div class="line"><div id="matches" role="status"></div>
        <button class="quiet" id="jump">Go to selected paper →</button></div>
        <div id="papers"></div></aside>
      <article class="reader" tabindex="-1">
        <div class="eyebrow">${p.group} · ${String(papers.indexOf(p)+1).padStart(2,'0')}</div>
        <h2>${p.title}</h2><p>${p.authors}</p>
        <div class="actions">${external(p.url,'Open paper')}${p.alternate?external(p.alternate,'arXiv'):''}
          <label>Progress <select id="stage">${options(stages,r.stage)}</select></label></div>
        <details class="thread" ${thread.some(([k])=>r[k]?.trim())?'open':''}><summary>Pick up where I left off (optional)</summary>
          ${thread.map(([k,name,hint])=>`<label>${name}<textarea rows="1" data-thread="${k}" placeholder="${hint}">${escape(r[k]??'')}</textarea></label>`).join('')}
        </details>
        <h3>Reading prompt</h3><p>${p.prompt}</p>
        <div class="line"><label for="note">Local note</label><select id="kind" aria-label="Note type">${options(kinds,r.kind)}</select></div>
        <textarea rows="5" id="note" placeholder="Record an assumption, argument or question…">${escape(r.text)}</textarea>
        <label><input type="checkbox" id="include" ${r.include?'checked':''}> Include this note and its stopping point in the narrative and Markdown</label>
        <p id="carried" class="hint" role="status"></p>
        <div class="actions"><button id="extract" aria-describedby="extract-help">Add to brief +</button>
          <button class="quiet" id="paper-note">Download this paper’s note ↓</button>
          <span id="extracted" role="status"></span></div>
        <p id="extract-help" class="hint">Select part of the note to copy that passage into the brief as its own entry. With nothing selected, this adds an empty entry linked to the paper. The note itself is never changed. The entry is separate, so it appears in the narrative and Markdown even if you exclude this note.</p>
        <div id="linked"></div>
        <div class="actions">${tests.length?tests.map((k,i)=>`<a class="${i?'':'primary '}plain" href="#lab/${k}">Test in lab: ${labs[k].title} →</a>`).join(''):
          `<a class="primary plain" href="#lab/${state.next}">Test in lab →</a>`}
          <a href="#narrative">View narrative</a></div>
      </article>
    </div>`;
  function list() {
    const matches = papers.filter(p => (filter===groups[0] || p.group===filter) &&
      (stage==='All stages' || note(p.id).stage===stage) &&
      [p.authors,p.title,p.prompt].join(' ').toLowerCase().includes(query.trim().toLowerCase()));
    $('#count').textContent = papers.filter(finished).length+' / '+papers.length+' finished';
    $('#matches').textContent = matches.length ? matches.length+(matches.length===1?' paper':' papers') : 'No matches. Change the filters.';
    $('#papers').innerHTML = matches.map(x=>`<a class="plain" href="#reading/${x.id}" ${x===p?'aria-current="page"':''}>
      <span>${short(x)} <small>${note(x.id).stage}</small></span>${x.title}</a>`).join('');
    const current = $('#papers [aria-current]');
    if (current && query==='') $('#papers').scrollTop = current.offsetTop - 5;
  }
  list();
  function entries() {
    const own = linked(state,id);
    $('#linked').innerHTML = own.length ? `<h3>In the brief from this paper</h3><ul>${own.map(b=>`<li>
      <a href="#narrative/${escape(encodeURIComponent(b.id))}">${escape(entryItem(b).label)}</a>
      <small>${b.kind}${b.where?.trim()?' · '+escape(b.where):''}</small></li>`).join('')}</ul>` : '';
    const n = state.outline.filter(b => b.from === id).length;
    $('#carried').textContent = r.include || !n ? '' :
      `This note is excluded, but ${plural(n,'brief entry').replace(/entrys$/,'entries')} copied from it ${n===1?'stays':'stay'} in the narrative and Markdown.`;
  }
  entries();
  // Any real edit marks the thread as recent. Opening a paper does not.
  function touch() {
    r.touched = new Date().toISOString();
    save('reading');
  }
  function begin() {
    if (r.stage!=='Unread') return;
    r.stage = 'Reading';
    $('#stage').value = r.stage;
    list();
  }
  $('.thread').oninput = e => {
    r[e.target.dataset.thread] = e.target.value;
    if (e.target.value.trim()) begin();
    touch();
  };
  $('#extract').onclick = () => {
    const box = $('#note');
    const text = box.value.slice(box.selectionStart,box.selectionEnd).trim();
    const b = {id:uuid(),kind:r.kind,title:'',text,paper:id,...(text?{from:id}:{})};
    state.outline.push(b);
    touch();
    entries();
    $('#extracted').innerHTML = `${text?'Passage':'Empty entry'} added${r.include?'':' and will be exported, although this note is excluded'}. <a href="#narrative/${b.id}">Edit in narrative →</a>`;
  };
  $('#paper-note').onclick = () => saveFile(paperNote(state,p),noteName(p),'text/markdown');
  const [search,group,progress] = document.querySelectorAll('.filters > *');
  search.oninput = () => { query = search.value; list(); };
  group.onchange = () => { filter = group.value; list(); };
  progress.onchange = () => { stage = progress.value; list(); };
  $('#stage').onchange = e => { r.stage = e.target.value; touch(); list(); };
  $('#kind').onchange = e => { r.kind = e.target.value; touch(); };
  $('#include').onchange = e => { r.include = e.target.checked; save('reading'); entries(); };
  $('#note').oninput = e => {
    r.text = e.target.value;
    if (r.text.trim()) begin();
    touch();
  };
  $('#jump').onclick = () => $('.reader').focus();
  $('#papers').onclick = e => {
    if (e.target.closest('a')?.hash === location.hash) $('.reader').focus();
  };
}

function lab(id, autoplay = true) {
  animation?.destroy();
  state.lastLab = id;
  save('lab');
  const settings = state.settings[id];
  main.innerHTML = labView(id,settings);
  let run = updateLab(id,settings);
  const mesh = id === 'square';
  animation = player($('.transport'), {
    frames: mesh ? 5 : 64, duration: mesh ? 6250 : 6400,
    initial: mesh ? settings.step : 0, autoplay, smooth: !mesh,
    draw(frame, fraction) {
      if (mesh) {
        const [a,b] = square(settings).steps[frame%4];
        $('#plot').innerHTML = squarePlot([a,b],frame,settings.reverse,settings.exact);
        return `Mesh ${frame+1} / 5 · (${a}, ${b})`;
      }
      traceFrame($('#plot'),frame,fraction);
      return 'Sample ' + (frame+1) + ' / 64';
    },
    commit(frame) {
      if (!mesh || settings.step === frame) return;
      settings.step = frame;
      run = updateLab(id, settings);
      save('lab');
    }
  });
  $('#settings').oninput = e => {
    const input = e.target;
    settings[input.name] = input.type === 'checkbox' ? input.checked : +input.value;
    save('lab');
    $('#saved').textContent = '';
    run = updateLab(id, settings);
    animation.refresh(mesh ? settings.step : 0);
  };
  $('#reset').onclick = () => {
    state.settings[id] = {...labs[id].defaults};
    lab(id, false);
    $('#reset').focus();
  };
  $('#capture').onclick = () => {
    animation.pause();
    state.outline.push({
      id:uuid(), kind:evidence(id,settings),
      title:labs[id].title, text:'', run:{...run,date:date()}
    });
    save('narrative');
    $('#saved').innerHTML = 'Observation added. <a href="#narrative">View narrative →</a>';
  };
}

// A record keeps its text as captured. Point out when the lab now disagrees.
function matches(run) {
  const now = record(run.lab,run.settings);
  return now.parameters === run.parameters && now.result === run.result;
}

function badge(b) {
  const s = status(state,entryItem(b));
  return s ? s.kind+(s.date?' · '+s.date:'') : '';
}

function meetings() {
  const last = lastMeeting(state);
  return `<section class="meetings" aria-labelledby="meetings-title">
    <div class="line"><h2 id="meetings-title">Meetings</h2>
      <label>Next meeting <input type="date" id="next-meeting" value="${state.nextMeeting}"></label></div>
    <p id="meeting-line" role="status">${meetingLine()}</p>
    ${last?`<h3>Last meeting · ${last.date}</h3>
      <label>Decided<textarea rows="2" data-last="decided">${escape(last.decided)}</textarea></label>
      <label>Agreed next step<textarea rows="2" data-last="next">${escape(last.next)}</textarea></label>`:
      '<p class="hint">After a meeting, record what was covered. The brief then marks what is new or changed for the next one.</p>'}
    <div class="actions"><button id="record">Record a meeting</button>
      ${last?'<button class="quiet" id="drop-meeting">Remove last record</button>':''}</div>
    <form id="meeting-form" hidden></form>
    ${state.meetings.length>1?`<details><summary>Earlier meetings</summary>${state.meetings.slice(0,-1).toReversed().map(m=>
      `<h3>${m.date}</h3>${field('Decided',m.decided)}${field('Agreed next step',m.next)}`).join('')}</details>`:''}
  </section>`;
}

function meetingControls() {
  $('#next-meeting').onchange = e => {
    // Ignore partial or five-digit years, which the store would reject.
    if (e.target.value && !/^\d{4}-/.test(e.target.value)) return;
    state.nextMeeting = e.target.value;
    save('narrative');
    $('#meeting-line').textContent = meetingLine();
  };
  for (const box of document.querySelectorAll('[data-last]')) box.oninput = () => {
    lastMeeting(state)[box.dataset.last] = box.value;
    save('narrative');
  };
  if ($('#drop-meeting')) $('#drop-meeting').onclick = () => {
    undo = {meeting:state.meetings.pop()};
    save('narrative');
    narrative();
    $('#undo').focus();
  };
  // The draft lives with the desk, so editing entries or reloading keeps it.
  $('#record').onclick = () => {
    const today = date();
    state.meetingDraft ??= {date:state.nextMeeting && state.nextMeeting<today?state.nextMeeting:today,decided:'',next:'',skipped:[]};
    save('narrative');
    meetingForm();
    $('#meeting-form').elements.date.focus();
  };
  if (state.meetingDraft) meetingForm();
}

function meetingForm() {
  const form = $('#meeting-form');
  const draft = state.meetingDraft;
  const open = pending(state);
  form.hidden = false;
  $('#record').hidden = true;
  form.innerHTML = `<label>Date <input type="date" name="date" required max="${date()}" value="${escape(draft.date)}"></label>
    <fieldset><legend>Discussed</legend>${open.map(x=>`<label><input type="checkbox" name="covered" value="${escape(x.id)}" ${draft.skipped.includes(x.id)?'':'checked'}> ${escape(x.label)}</label>`).join('') || '<p>Nothing new or changed.</p>'}</fieldset>
    <p class="hint">Uncheck anything you did not reach. It stays marked as new or changed.</p>
    <label>Decided<textarea name="decided" rows="2">${escape(draft.decided)}</textarea></label>
    <label>Agreed next step<textarea name="next" rows="2">${escape(draft.next)}</textarea></label>
    <div class="actions"><button class="primary">Save meeting</button><button type="button" class="quiet" id="cancel">Discard draft</button></div>`;
  form.oninput = () => {
    for (const name of ['date','decided','next']) draft[name] = form.elements[name].value;
    draft.skipped = [...form.querySelectorAll('[name=covered]:not(:checked)')].map(x => x.value);
    save('narrative');
  };
  $('#cancel').onclick = () => {
    undo = {draft};
    state.meetingDraft = null;
    save('narrative');
    narrative();
    $('#undo').focus();
  };
  form.onsubmit = e => {
    e.preventDefault();
    // Cover the entries as they read now, including edits made while the form
    // was open. Anything added since the form was drawn stays new.
    const shown = new Set([...form.querySelectorAll('[name=covered]:checked')].map(x => x.value));
    const covered = Object.fromEntries(pending(state).filter(x => shown.has(x.id)).map(x => [x.id,x.mark]));
    const {date:day,decided,next} = draft;
    state.meetings.push({id:uuid(),date:day,decided,next,covered});
    // Keep the list chronological when an older meeting is added late.
    state.meetings.sort((a,b) => a.date.localeCompare(b.date));
    state.meetingDraft = null;
    if (state.nextMeeting && state.nextMeeting<=day) state.nextMeeting = '';
    save('narrative');
    narrative();
    $('#record').focus();
  };
}

function narrative(id) {
  if (!state.meetings.length) unseenOnly = false;
  const included = papers.filter(p => note(p.id).include && note(p.id).text.trim());
  const open = threads(state).filter(t => t.include && [t.stopped,t.next,t.blocker].some(x=>x?.trim()));
  main.innerHTML = `<div class="notebook">
    <div class="line title"><h1>Meeting brief</h1><button class="quiet" id="export">Export Markdown ↓</button></div>
    <p>${project.question}</p>
    ${carried()?`<p class="hint">${carriedLine(carried())}</p>`:''}
    <div class="actions"><button class="primary" id="new">Add observation +</button>
      ${undo?`<button id="undo" class="quiet">${undo.draft?'Restore discarded draft':'Undo removal'}</button>`:''}
      ${state.meetings.length?`<label><input type="checkbox" id="unseen" ${unseenOnly?'checked':''}> Only new or changed</label>`:''}</div>
    <div id="outline">${state.outline.map((b,i)=>`
      <section ${unseenOnly && status(state,entryItem(b)).kind==='Discussed'?'hidden':''}>
        <div class="line">
          <select aria-label="Evidence type ${i+1}" data-field="kind">${options(kinds,b.kind)}</select>
          <small class="badge">${badge(b)}</small>
          ${fromExcluded(state,b)?'<small class="flag">Copied from an excluded note · still exported</small>':''}
          <div class="reorder">
            <button aria-label="Move entry ${i+1} up" data-do="up" ${!i||unseenOnly?'disabled':''}>↑</button>
            <button aria-label="Move entry ${i+1} down" data-do="down" ${i===state.outline.length-1||unseenOnly?'disabled':''}>↓</button>
            <button data-do="remove">Remove</button>
          </div>
        </div>
        <input type="text" aria-label="Entry title ${i+1}" data-field="title" value="${escape(b.title)}" placeholder="Observation title">
        ${b.run?`<div class="record"><small>${escape(b.run.date)} · ${labs[b.run.lab].title}</small>
          <p>${escape(b.run.parameters)}</p><p>${escape(b.run.result)}</p>
          ${matches(b.run)?'':'<p class="hint">This recorded text differs from what these settings give now. Restore the settings in the lab to compare.</p>'}
          <button class="quiet" data-do="replay">Restore settings in lab →</button></div>`:''}
        <textarea rows="3" aria-label="Entry text ${i+1}" data-field="text" placeholder="Add interpretation…">${escape(b.text)}</textarea>
        <details class="source" ${b.paper||b.where?.trim()?'open':''}><summary>Source (optional)</summary>
          <label>Paper <select data-field="paper" aria-label="Source paper ${i+1}"><option value="">None</option>${papers.map(p=>
            `<option value="${p.id}" ${p.id===b.paper?'selected':''}>${p.authors} · ${p.title}</option>`).join('')}</select></label>
          <label>Location <input type="text" data-field="where" aria-label="Source location ${i+1}" value="${escape(b.where??'')}" placeholder="Section, equation or lemma"></label>
          <a class="source-link" ${b.paper?`href="#reading/${b.paper}"`:'hidden'}>Open reading note →</a></details>
      </section>`).join('')}</div>
    ${meetings()}
    ${included.length?'<h2>Reading notes</h2>':''}
    ${included.map(p=>`<article><h3>${note(p.id).kind} · ${p.authors}</h3>
      <p>${escape(note(p.id).text)}</p><a href="#reading/${p.id}">Edit reading note →</a></article>`).join('')}
    ${open.length?`<h2>Reading threads</h2>${open.map(t=>`<article><h3>${t.paper.authors}</h3>${field('Stopped at',t.stopped)}${field('Next step',t.next)}${field('Blocker',t.blocker)}
      <a href="#reading/${t.paper.id}">Edit thread →</a></article>`).join('')}`:''}
    <h2>Next experiment</h2><h3>${labs[state.next].title}</h3>
    <p>Blocker · ${escape(state.blocker)}</p><p>Checkpoint · ${escape(state.checkpoint)}</p>
    <a href="#desk">Edit on desk →</a>
    <h2>References</h2>${first.slice(0,2).map(p=>`<p>${p.authors}. ${external(p.url,p.title)}</p>`).join('')}
    </div>`;
  const blocks = [...document.querySelectorAll('#outline section')];
  function refresh(i) {
    save('narrative');
    narrative();
    const target = document.querySelectorAll('#outline section')[i]?.querySelector('input') ?? $('#new');
    target.focus();
    target.scrollIntoView({block:'center'});
  }
  $('#export').onclick = download;
  meetingControls();
  if ($('#unseen')) $('#unseen').onchange = e => {
    unseenOnly = e.target.checked;
    narrative();
    $('#unseen').focus();
  };
  $('#new').onclick = () => {
    state.outline.push({id:uuid(),kind:'Open question',title:'',text:''});
    refresh(state.outline.length-1);
  };
  if (undo) $('#undo').onclick = () => {
    const {i,b,meeting,draft} = undo;
    undo = null;
    if (draft) {
      state.meetingDraft ??= draft;
      save('narrative');
      narrative();
      $('#meeting-form').elements.date.focus();
      return;
    }
    if (meeting) {
      state.meetings.push(meeting);
      state.meetings.sort((a,b) => a.date.localeCompare(b.date));
      save('narrative');
      narrative();
      $('#record').focus();
      return;
    }
    state.outline.splice(i,0,b);
    refresh(i);
  };
  blocks.forEach((el,i) => {
    const b = state.outline[i];
    el.oninput = e => {
      const {field:name} = e.target.dataset;
      if (name==='paper' && !e.target.value) delete b.paper;
      else b[name] = e.target.value;
      if (name==='paper') {
        const link = el.querySelector('.source-link');
        link.hidden = !b.paper;
        link.href = '#reading/'+(b.paper ?? '');
      }
      save('narrative');
      el.querySelector('.badge').textContent = badge(b);
      $('#meeting-line').textContent = meetingLine();
    };
    el.onclick = e => {
      const action = e.target.dataset.do;
      if (!action) return;
      if (action==='replay') {
        if (!validSettings(b.run.lab,b.run.settings)) return;
        state.settings[b.run.lab] = {...b.run.settings};
        restoring = true;
        location.hash = 'lab/'+b.run.lab;
        return;
      }
      state.outline.splice(i,1);
      if (action==='remove') {
        undo = {i,b};
        save('narrative');
        narrative();
        $('#undo').focus();
      } else {
        const to = action==='up'?i-1:i+1;
        state.outline.splice(to,0,b);
        refresh(to);
      }
    };
  });
  const target = blocks[state.outline.findIndex(b => encodeURIComponent(b.id)===id)];
  if (!target) return false;
  target.hidden = false;
  target.querySelector('textarea').focus();
  target.scrollIntoView({block:'center'});
  return true;
}

function route(event) {
  animation?.destroy();
  animation = null;
  const [name,id] = location.hash.slice(1).split('/');
  const section = routes.find(x=>x.toLowerCase()===name) ?? 'Desk';
  header(section);
  let placed = false;
  if (section==='Reading') reading(paper(id)?id:state.current);
  else if (section==='Lab') lab(Object.hasOwn(labs,id)?id:state.lastLab, !restoring);
  else if (section==='Narrative') placed = narrative(id);
  else desk();
  restoring = false;
  if (placed) return;
  window.scrollTo(0,0);
  if (event) {
    const focus = section==='Reading' && id ? $('.reader') : main;
    focus.focus({preventScroll:true});
    if (focus!==main && matchMedia('(max-width: 760px)').matches) focus.scrollIntoView({block:'start'});
  }
}
window.addEventListener('hashchange',route);
route();
// Opening a page may save navigation, so show the restore outcome afterwards.
if (notice) storage.textContent = notice;
else if (store.aside.length) storage.textContent = 'Edits were set aside earlier. See About local storage.';
