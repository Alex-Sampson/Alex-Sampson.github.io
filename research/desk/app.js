import { papers } from './catalog.js';
import { project, kinds, stages } from './project.js';
import { openStore, markdown, date } from './store.js';
import { curveFamily, squarePlot, phasePlot, delayPlot, traceFrame } from './figures.js';
import { path, delays, square } from './math.js';
import { transport, player } from './player.js';
import { labView, updateLab } from './lab.js';

const $ = selector => document.querySelector(selector);
const main = $('main');
const storage = $('#storage');
const store = openStore(message => {
  $('#warning').textContent = message;
  storage.textContent = 'Temporary session';
});
const state = store.state;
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
if (!storage.textContent) storage.textContent = 'Local to this browser';

function save(activity) {
  if (activity) state.activity = activity;
  if (store.save()) storage.textContent = 'Saved in this browser';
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

function download() {
  const url = URL.createObjectURL(new Blob([markdown(state)],{type:'text/markdown;charset=utf-8'}));
  const a = document.createElement('a');
  a.href = url;
  a.download = project.id + '-' + date() + '.md';
  a.click();
  setTimeout(()=>URL.revokeObjectURL(url),30000);
}
$('.export').onclick = download;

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
    id==='phase' ? phasePlot(path(s)) : delayPlot(delays(s.degrees));
  const current = paper(state.current);
  const target = first.includes(current) && !finished(current) ? current :
    first.find(p => !finished(p)) ?? first[0];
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
        <h3>Reading prompt</h3><p>${p.prompt}</p>
        <div class="line"><label for="note">Local note</label><select id="kind" aria-label="Note type">${options(kinds,r.kind)}</select></div>
        <textarea rows="5" id="note" placeholder="Record an assumption, argument or question…">${escape(r.text)}</textarea>
        <label><input type="checkbox" id="include" ${r.include?'checked':''}> Include in narrative and Markdown</label>
        <div class="actions"><a class="primary plain" href="#lab/${state.next}">Test in lab →</a>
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
  const [search,group,progress] = document.querySelectorAll('.filters > *');
  search.oninput = () => { query = search.value; list(); };
  group.onchange = () => { filter = group.value; list(); };
  progress.onchange = () => { stage = progress.value; list(); };
  $('#stage').onchange = e => { r.stage = e.target.value; save('reading'); list(); };
  $('#kind').onchange = e => { r.kind = e.target.value; save('reading'); };
  $('#include').onchange = e => { r.include = e.target.checked; save('reading'); };
  $('#note').oninput = e => {
    r.text = e.target.value;
    if (r.text.trim() && r.stage==='Unread') {
      r.stage = 'Reading';
      $('#stage').value = r.stage;
      list();
    }
    save('reading');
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
      id:uuid(), kind:settings.exact?'Established result':'Numerical evidence',
      title:labs[id].title, text:'', run:{...run,date:date()}
    });
    save('narrative');
    $('#saved').innerHTML = 'Observation added. <a href="#narrative">View narrative →</a>';
  };
}

function narrative() {
  const included = papers.filter(p => note(p.id).include && note(p.id).text.trim());
  main.innerHTML = `<div class="notebook">
    <div class="line title"><h1>Meeting brief</h1><button class="quiet" id="export">Export Markdown ↓</button></div>
    <p>${project.question}</p>
    <div class="actions"><button class="primary" id="new">Add observation +</button>
      ${undo?'<button id="undo" class="quiet">Undo removal</button>':''}</div>
    <div id="outline">${state.outline.map((b,i)=>`
      <section>
        <div class="line">
          <select aria-label="Evidence type ${i+1}" data-field="kind">${options(kinds,b.kind)}</select>
          <div class="reorder">
            <button aria-label="Move entry ${i+1} up" data-do="up" ${!i?'disabled':''}>↑</button>
            <button aria-label="Move entry ${i+1} down" data-do="down" ${i===state.outline.length-1?'disabled':''}>↓</button>
            <button data-do="remove">Remove</button>
          </div>
        </div>
        <input type="text" aria-label="Entry title ${i+1}" data-field="title" value="${escape(b.title)}" placeholder="Observation title">
        ${b.run?`<div class="record"><small>${escape(b.run.date)} · ${labs[b.run.lab].title}</small>
          <p>${escape(b.run.parameters)}</p><p>${escape(b.run.result)}</p>
          <button class="quiet" data-do="replay">Restore settings in lab →</button></div>`:''}
        <textarea rows="3" aria-label="Entry text ${i+1}" data-field="text" placeholder="Add interpretation…">${escape(b.text)}</textarea>
      </section>`).join('')}</div>
    ${included.length?'<h2>Reading notes</h2>':''}
    ${included.map(p=>`<article><h3>${note(p.id).kind} · ${p.authors}</h3>
      <p>${escape(note(p.id).text)}</p><a href="#reading/${p.id}">Edit reading note →</a></article>`).join('')}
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
  $('#new').onclick = () => {
    state.outline.push({id:uuid(),kind:'Open question',title:'',text:''});
    refresh(state.outline.length-1);
  };
  if (undo) $('#undo').onclick = () => {
    const {i,b} = undo;
    undo = null;
    state.outline.splice(i,0,b);
    refresh(i);
  };
  blocks.forEach((el,i) => {
    const b = state.outline[i];
    el.oninput = e => {
      b[e.target.dataset.field] = e.target.value;
      save('narrative');
    };
    el.onclick = e => {
      const action = e.target.dataset.do;
      if (!action) return;
      if (action==='replay') {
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
}

function route(event) {
  animation?.destroy();
  animation = null;
  const [name,id] = location.hash.slice(1).split('/');
  const section = routes.find(x=>x.toLowerCase()===name) ?? 'Desk';
  header(section);
  if (section==='Reading') reading(paper(id)?id:state.current);
  else if (section==='Lab') lab(Object.hasOwn(labs,id)?id:state.lastLab, !restoring);
  else if (section==='Narrative') narrative();
  else desk();
  restoring = false;
  window.scrollTo(0,0);
  if (event) {
    const focus = section==='Reading' && id ? $('.reader') : main;
    focus.focus({preventScroll:true});
    if (focus!==main && matchMedia('(max-width: 760px)').matches) focus.scrollIntoView({block:'start'});
  }
}
window.addEventListener('hashchange',route);
route();
