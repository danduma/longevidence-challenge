// Copy buttons on server-rendered pages: <button data-copy="text">. Clicking the text selects all of it.
document.querySelectorAll('[data-copy]').forEach(btn => {
  if (!btn.dataset.copy) return;
  const label = btn.textContent;
  btn.addEventListener('click', async () => {
    try { await navigator.clipboard.writeText(btn.dataset.copy); btn.textContent = 'Copied'; }
    catch { getSelection().selectAllChildren(btn.parentElement.querySelector('.copy-text')); btn.textContent = 'Press ⌘C'; }
    setTimeout(() => { btn.textContent = label; }, 1800);
  });
});
document.querySelectorAll('.copy-text').forEach(el => el.addEventListener('click', () => {
  if (getSelection().isCollapsed) getSelection().selectAllChildren(el);
}));
