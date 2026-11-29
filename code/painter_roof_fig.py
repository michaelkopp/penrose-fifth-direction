"""paper/fig/fig_painter_roof.jpg: Wieringa's roof (left), the painter's roof (middle) and the level roof (right), with
lam = 0.15, over the five-fold Penrose disc (gamma_k = 1/5), the tiles within radius 11 of the centre.  Each rhombus
of the two folded roofs is drawn as the two triangles of its short diagonal, the diagonal as a brass line.  Shading: a distant light
32 degrees above the horizon plus a little light from above.  Drawn by painter_roof.html in headless Chrome
(needs playwright and Chrome, as render_roofs.py)."""
import os, json, asyncio, threading, functools, http.server, tempfile
import numpy as np
from PIL import Image, ImageChops
from sculpt import penrose_disc
from painter_roof import stars_of, LEVEL, LAM

HERE = os.path.dirname(os.path.abspath(__file__))
CHROME = os.environ.get('CHROME', '/usr/bin/google-chrome')
E = np.array([[np.cos(2 * np.pi * k / 5), np.sin(2 * np.pi * k / 5)] for k in range(5)])
FAT, THIN = np.array([0.86, 0.80, 0.68]), np.array([0.55, 0.63, 0.82])
RMAX = 11.0


def scene(tiles, h, folded):
    """h: the height of the lattice point K; folded: draw every tile as the two triangles of its short diagonal"""
    P3 = lambda K: np.array([*(K @ E), h(K)])
    sa, se = np.radians(255), np.radians(32)
    S = np.array([np.cos(se) * np.cos(sa), np.cos(se) * np.sin(sa), np.sin(se)])
    tris, cols, lines = [], [], []
    for t in tiles:
        x = t @ E
        if np.hypot(*x.mean(0)) > RMAX: continue
        long02 = np.linalg.norm(x[0] - x[2]) > np.linalg.norm(x[1] - x[3])
        fat = min(np.linalg.norm(x[0] - x[2]), np.linalg.norm(x[1] - x[3])) > 1.0
        for c in ([(0, 1, 3), (1, 2, 3)] if long02 else [(0, 1, 2), (0, 2, 3)]) if folded else [(0, 1, 2), (0, 2, 3)]:
            V = [P3(t[i]) for i in c]
            n = np.cross(V[1] - V[0], V[2] - V[0]); n /= np.linalg.norm(n); n = n if n[2] > 0 else -n
            lit = 0.28 * (0.6 + 0.4 * n[2]) + 0.9 * max(0, n @ S)
            tris.append([v.tolist() for v in V]); cols.append(np.clip((FAT if fat else THIN) * lit, 0, 1).tolist())
        for k in range(4): lines.append([P3(t[k]).tolist(), P3(t[(k + 1) % 4]).tolist(), 0])
        d = (1, 3) if long02 else (0, 2)
        if folded: lines.append([P3(t[d[0]]).tolist(), P3(t[d[1]]).tolist(), 1])
    return dict(tris=tris, cols=cols, lines=lines)


async def render(folder, names, outs):
    from playwright.async_api import async_playwright
    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *a): pass
    srv = http.server.ThreadingHTTPServer(('127.0.0.1', 0), functools.partial(Quiet, directory=folder))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    async with async_playwright() as p:
        b = await p.chromium.launch(executable_path=CHROME, args=['--no-sandbox', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'])
        for nm, out in zip(names, outs):
            pg = await b.new_page(viewport={'width': 1700, 'height': 1200})
            await pg.goto(f'http://127.0.0.1:{srv.server_address[1]}/painter_roof.html?d={nm}')
            await pg.wait_for_function("document.getElementById('st').textContent == 'done'", timeout=60000)
            await (await pg.query_selector('#c')).screenshot(path=out); await pg.close()
        await b.close()
    srv.shutdown()


if __name__ == '__main__':
    tiles = np.asarray(penrose_disc(30.0)['tiles'], int)
    star = stars_of(tiles)
    lev = lambda K: LEVEL.get(star.get(tuple(K)), 0)
    roofs = (('flat.json', lambda K: K.sum() / 2, False), ('painter.json', lambda K: K.sum() / 2 + LAM * lev(K), True),
             ('level.json', lambda K: LAM * lev(K), True))
    with tempfile.TemporaryDirectory() as tmp:
        with open(os.path.join(HERE, 'painter_roof.html')) as f: open(os.path.join(tmp, 'painter_roof.html'), 'w').write(f.read())
        for nm, h, folded in roofs: json.dump(scene(tiles, h, folded), open(os.path.join(tmp, nm), 'w'))
        outs = [os.path.join(tmp, nm.replace('.json', '.png')) for nm, _, _ in roofs]
        asyncio.run(render(tmp, [nm for nm, _, _ in roofs], outs))
        ims = [Image.open(o).convert('RGB') for o in outs]
    bg = ims[0].getpixel((5, 5))
    def crop(im):
        box = ImageChops.difference(im, Image.new('RGB', im.size, bg)).convert('L').point(lambda v: 255 if v > 12 else 0).getbbox()
        return im.crop((max(0, box[0] - 20), max(0, box[1] - 20), min(im.width, box[2] + 20), min(im.height, box[3] + 20)))
    ims = [crop(im) for im in ims]
    H = max(im.height for im in ims); gap = 30
    out_im = Image.new('RGB', (sum(im.width for im in ims) + gap * 2, H), bg); x = 0
    for im in ims: out_im.paste(im, (x, (H - im.height) // 2)); x += im.width + gap
    out = os.path.join(os.path.dirname(HERE), 'paper', 'fig', 'fig_painter_roof.jpg')
    out_im.save(out, quality=92)
    print(out, out_im.size)
