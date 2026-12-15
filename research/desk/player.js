// Display time is independent of the samples used in an experiment.
export function transport(label) {
  return `<div class="transport" role="group" aria-label="${label}">
    <button type="button" data-move="-1" aria-label="Previous frame" title="Previous frame (←)">‹</button>
    <button type="button" class="play"></button>
    <button type="button" data-move="1" aria-label="Next frame" title="Next frame (→)">›</button>
    <span class="position" aria-live="off"></span>
  </div>`;
}

export function player(panel, { frames, duration, draw, initial = 0, autoplay = true, commit, smooth = false }) {
  const reduce = matchMedia('(prefers-reduced-motion: reduce)');
  const button = panel.querySelector('.play');
  const position = panel.querySelector('.position');
  const listeners = new AbortController();
  const options = { signal: listeners.signal };
  let frame = initial, running = false, previous = null, job;
  function render(fraction = 0) {
    const text = draw(frame, fraction);
    if (position.textContent !== text) position.textContent = text;
  }
  function tick(now) {
    if (previous === null) previous = now;
    const period = duration / frames;
    const elapsed = Math.floor((now - previous) / period);
    if (elapsed > 0) {
      previous += elapsed * period;
      frame = (frame + elapsed) % frames;
    }
    if (elapsed || smooth) render(smooth ? (now-previous)/period : 0);
    job = requestAnimationFrame(tick);
  }
  function play(on) {
    running = on;
    cancelAnimationFrame(job);
    previous = null;
    button.innerHTML = on ? '<span aria-hidden="true">Ⅱ</span> Pause' : '<span aria-hidden="true">▶</span> Play';
    if (on && !document.hidden) job = requestAnimationFrame(tick);
  }
  function pause() {
    play(false);
    commit?.(frame);
    render();
  }
  function seek(index) {
    frame = (index + frames) % frames;
    pause();
  }
  button.onclick = () => running ? pause() : play(true);
  for (const step of panel.querySelectorAll('[data-move]')) {
    step.onclick = () => seek(frame + Number(step.dataset.move));
  }
  panel.onkeydown = e => {
    const targets = { ArrowLeft: frame-1, ArrowRight: frame+1, Home: 0, End: frames-1 };
    if (Object.hasOwn(targets,e.key)) {
      e.preventDefault();
      seek(targets[e.key]);
    }
  };
  const theme = new MutationObserver(() => { if (!running) render(); });
  theme.observe(document.documentElement, { attributes:true, attributeFilter:['data-theme'] });
  document.addEventListener('visibilitychange', () => play(running), options);
  reduce.addEventListener('change', () => { if (reduce.matches) pause(); }, options);
  render();
  play(autoplay && !reduce.matches);
  return {
    pause,
    refresh(index = 0) {
      frame = index;
      previous = null;
      render();
    },
    destroy() {
      cancelAnimationFrame(job);
      theme.disconnect();
      listeners.abort();
    }
  };
}
