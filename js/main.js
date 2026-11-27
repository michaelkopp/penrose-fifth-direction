import { initHero } from './hero.js';
import { initTwoTiles, initCutProject, initCompare } from './explainers.js';
import { initPentagrid } from './pentagrid.js';
import { initFifth, initLadder, initLimit } from './fifth.js';
import { initPainter } from './painter.js';
import { initRoof } from './roof3d.js';
import { initGlass } from './glass.js';

// Start each interactive piece when it comes near the screen.
const lazy = [
  ['two-tiles', initTwoTiles], ['cp-canvas', initCutProject], ['cmp', initCompare], ['pg-grid', initPentagrid], ['fd-canvas', initFifth],
  ['ladder', initLadder], ['lim-pent', initLimit], ['pt-canvas', initPainter], ['roof-canvas', initRoof], ['gs-canvas', initGlass],
];
function start(fn, id) {
  try { fn(); } catch (err) { console.error('could not start', id, err); }
}
initHero();
if ('IntersectionObserver' in window) {
  const io = new IntersectionObserver(entries => {
    for (const en of entries) {
      if (!en.isIntersecting) continue;
      const item = lazy.find(([id]) => id === en.target.id);
      io.unobserve(en.target);
      if (item) start(item[1], item[0]);
    }
  }, { rootMargin: '400px 0px' });
  for (const [id] of lazy) { const el = document.getElementById(id); if (el) io.observe(el); }
} else {
  for (const [id, fn] of lazy) start(fn, id);
}
