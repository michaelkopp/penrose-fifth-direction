"""paper/fig/fig_painter_roof.jpg: Wieringa's roof (left) and the painter's roof with alpha = 0.35 (right) over the
five-fold Penrose disc (gamma_k = 1/5), the tiles within radius 13.5 of the centre.  Each rhombus of the painter's
roof is drawn as the two triangles of its short diagonal, the diagonal as a brass line.  Shading: a distant light
32 degrees above the horizon plus a little light from above.  Drawn by painter_roof.html in headless Chrome
(needs playwright and Chrome, as render_roofs.py)."""
import os, json, asyncio, threading, functools, http.server, tempfile
import numpy as np
from PIL import Image, ImageChops
from sculpt import penrose_disc

HERE = os.path.dirname(os.path.abspath(__file__))
CHROME = os.environ.get('CHROME', '/usr/bin/google-chrome')
E = np.array([[np.cos(2 * np.pi * k / 5), np.sin(2 * np.pi * k / 5)] for k in range(5)])
E2 = E[[(2 * k) % 5 for k in range(5)]]
FAT, THIN = np.array([0.86, 0.80, 0.68]), np.array([0.55, 0.63, 0.82])
RMAX = 13.5


def scene(tiles, alpha):
    h = lambda K: K.sum() / 2 - alpha * ((K @ E2) @ (K @ E2))       # gamma_k = 1/5: y(K) = -sum K_k e_{2k}
    P3 = lambda K: np.array([*(K @ E), h(K)])
    sa, se = np.radians(255), np.radians(32)
    S = np.array([np.cos(se) * np.cos(sa), np.cos(se) * np.sin(sa), np.sin(se)])
    tris, cols, lines = [], [], []
    for t in tiles:
        x = t @ E
        if np.hypot(*x.mean(0)) > RMAX: continue
        long02 = np.linalg.norm(x[0] - x[2]) > np.linalg.norm(x[1] - x[3])
        fat = min(np.linalg.norm(x[0] - x[2]), np.linalg.norm(x[1] - x[3])) > 1.0
        for c in ([(0, 1, 3), (1, 2, 3)] if long02 else [(0, 1, 2), (0, 2, 3)]):
            V = [P3(t[i]) for i in c]
            n = np.cross(V[1] - V[0], V[2] - V[0]); n /= np.linalg.norm(n); n = n if n[2] > 0 else -n
            lit = 0.28 * (0.6 + 0.4 * n[2]) + 0.9 * max(0, n @ S)
            tris.append([v.tolist() for v in V]); cols.append(np.clip((FAT if fat else THIN) * lit, 0, 1).tolist())
        for k in range(4): lines.append([P3(t[k]).tolist(), P3(t[(k + 1) % 4]).tolist(), 0])
        d = (1, 3) if long02 else (0, 2)
        if alpha > 0: lines.append([P3(t[d[0]]).tolist(), P3(t[d[1]]).tolist(), 1])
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
    with tempfile.TemporaryDirectory() as tmp:
        with open(os.path.join(HERE, 'painter_roof.html')) as f: open(os.path.join(tmp, 'painter_roof.html'), 'w').write(f.read())
        for a, nm in ((0.0, 'flat.json'), (0.35, 'folded.json')):
            json.dump(scene(tiles, a), open(os.path.join(tmp, nm), 'w'))
        outs = [os.path.join(tmp, 'flat.png'), os.path.join(tmp, 'folded.png')]
        asyncio.run(render(tmp, ['flat.json', 'folded.json'], outs))
        A, B = (Image.open(o).convert('RGB') for o in outs)
        im = Image.new('RGB', (A.width + B.width + 20, A.height), A.getpixel((5, 5)))
        im.paste(A, (0, 0)); im.paste(B, (A.width + 20, 0))
    bg = Image.new('RGB', im.size, im.getpixel((5, 5)))
    box = ImageChops.difference(im, bg).convert('L').point(lambda v: 255 if v > 12 else 0).getbbox()
    box = (max(0, box[0] - 30), max(0, box[1] - 30), min(im.width, box[2] + 30), min(im.height, box[3] + 30))
    out = os.path.join(os.path.dirname(HERE), 'paper', 'fig', 'fig_painter_roof.jpg')
    im.crop(box).save(out, quality=92)
    print(out, im.crop(box).size)
