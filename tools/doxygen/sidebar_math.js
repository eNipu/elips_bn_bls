// Doxygen adds entries to the left sidebar as it is opened, after MathJax has
// drawn the page, so a formula in a heading would stay there as TeX source.
// Draw those entries when they appear. Doxyfile_101 puts this in every page
// (MATHJAX_CODEFILE).
window.addEventListener('load', () => {
  const tree = document.getElementById('nav-tree');
  if (!tree) return;
  const draw = () => {
    const raw = [...tree.querySelectorAll('.label a')].filter(a => a.textContent.includes('\\('));
    if (raw.length) MathJax.startup.promise = MathJax.startup.promise.then(() => MathJax.typesetPromise(raw));
  };
  document.getElementById('MathJax-script').addEventListener('load', draw);
  new MutationObserver(() => { if (window.MathJax.typesetPromise) draw(); }).observe(tree, { childList: true, subtree: true });
});
