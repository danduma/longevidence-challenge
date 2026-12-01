// Scroll reveals and small state machines for the explainer. No dependencies.
const reduce = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
document.documentElement.classList.add('js');
if (reduce) document.querySelectorAll('svg').forEach(svg => svg.pauseAnimations && svg.pauseAnimations());

const bar = document.querySelector('.progress i');
const onScroll = () => {
  const h = document.documentElement;
  bar.style.transform = `scaleX(${h.scrollTop / Math.max(1, h.scrollHeight - h.clientHeight)})`;
};
document.addEventListener('scroll', onScroll, {passive: true});
onScroll();

const io = new IntersectionObserver(entries => {
  for (const e of entries) {
    if (!e.isIntersecting) continue;
    e.target.classList.add('in');
    io.unobserve(e.target);
    if (e.target.matches('[data-pipeline]')) runPipeline(e.target);
    if (e.target.matches('[data-budget]')) runBudget(e.target);
  }
}, {threshold: 0.2, rootMargin: '0px 0px -8% 0px'});

document.querySelectorAll('[data-reveal],[data-stagger],[data-pipeline],[data-budget]').forEach(el => {
  if (el.matches('[data-stagger]')) [...el.children].forEach((c, i) => c.style.setProperty('--i', i));
  io.observe(el);
});

function runPipeline(root) {
  const stages = [...root.querySelectorAll('.stages li')];
  const bins = [...root.querySelectorAll('.bin i')];
  if (reduce) { stages.forEach(s => s.classList.add('on')); bins.forEach(b => b.classList.add('on')); return; }
  let step = 0, dropped = 0;
  const tick = () => {
    if (step < stages.length) {
      stages[step].classList.add('on');
      // ideas fall out at the early, cheap stages
      if ([1, 3, 4].includes(step)) for (let k = 0; k < (step === 1 ? 3 : 2) && dropped < bins.length; k++) bins[dropped++].classList.add('on');
      step++;
      setTimeout(tick, 650);
    }
  };
  tick();
}

function runBudget(root) {
  const count = root.querySelector('.count');
  const ticks = [...root.querySelectorAll('.ticks li')];
  const meter = root.querySelector('.meter i');
  const finish = () => root.classList.add('done');
  if (reduce) { count.textContent = '5'; ticks.forEach(t => t.classList.add('on')); meter.style.transform = 'scaleX(1)'; finish(); return; }
  let n = 0;
  const tick = () => {
    if (n >= ticks.length) return finish();
    ticks[n].classList.add('on');
    n++;
    count.textContent = String(n);
    meter.style.transform = `scaleX(${n / ticks.length})`;
    setTimeout(tick, 700);
  };
  setTimeout(tick, 400);
}
