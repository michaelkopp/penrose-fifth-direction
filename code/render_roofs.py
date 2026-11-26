"""Still pictures of the roofs, drawn by the website's 3D viewer (js/roof3d.js) in headless Chrome, so that they
show the same perspective, sunlight, cast shadows and sky light as the interactive viewer:
  img/relief_pyramid.webp, paper/fig/fig_pyramid.jpg   the steepest pentagonal pyramid, height 20 (16 775 faces)
  img/sculpt_staircase.webp                            three turns of the staircase
  paper/fig/fig_sculpt.jpg                             (a) the staircase, (b) the Penrose disc
Needs playwright (pip install playwright) and Chrome; WebGL runs on SwiftShader.  Run export_roofs.py first."""
import os, sys, json, asyncio, threading, functools, http.server
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CHROME = os.environ.get('CHROME', '/usr/bin/google-chrome')


def big_pyramid(fn):
    from sculpt import pyramid
    from export_roofs import enc_roof
    json.dump(enc_roof(pyramid(40.0, 0.9, 3.0)), open(fn, 'w'), separators=(',', ':'))


def serve():
    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *a): pass
    h = functools.partial(Quiet, directory=ROOT)
    srv = http.server.ThreadingHTTPServer(('127.0.0.1', 0), h)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv.server_address[1]


async def shoot(port, shots):
    from playwright.async_api import async_playwright
    async with async_playwright() as p:
        b = await p.chromium.launch(executable_path=CHROME, args=['--no-sandbox', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'])
        for data, model, out in shots:
            pg = await b.new_page(viewport={'width': 2200, 'height': 1200}, device_scale_factor=2)
            await pg.goto(f'http://127.0.0.1:{port}/code/render_roofs.html?d={data}&m={model}', wait_until='networkidle')
            await pg.wait_for_function("/panels/.test(document.getElementById('roof-status').innerText)", timeout=120000)
            await pg.wait_for_timeout(1500)
            await (await pg.query_selector('#roof-canvas')).screenshot(path=out)
            print(out, await pg.evaluate("document.getElementById('roof-status').innerText"), flush=True)
            await pg.close()
        await b.close()


def crop(fn, pad=24):
    im = Image.open(fn).convert('RGB'); a = np.asarray(im).astype(int)
    m = np.abs(a - a[:, 20:21]).sum(2) > 40                      # differs from the background of its row
    m[:, :10] = m[:, -10:] = False; m[:5] = m[-5:] = False
    cols, rows = np.nonzero(m.sum(0) > 3)[0], np.nonzero(m.sum(1) > 3)[0]
    return im.crop((cols[0] - pad, rows[0] - pad, cols[-1] + pad, rows[-1] + pad))


def sculpt_figure(a, b, fn):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    wa, wb = a.width / a.height, b.width / b.height                 # widths at equal height
    fig = plt.figure(figsize=(9.0, 9.0 * 1.0 / (wa + wb) + 0.3))
    h = 1 - 0.3 / fig.get_figheight()
    for k, (im, x0, w, lab) in enumerate(((a, 0, wa / (wa + wb), '(a)'), (b, wa / (wa + wb), wb / (wa + wb), '(b)'))):
        ax = fig.add_axes([x0 + 0.005, 0, w - 0.01, h]); ax.imshow(im); ax.axis('off')
        fig.text(x0 + 0.005, h + 0.005, lab, fontsize=11, family='serif', va='bottom')
    fig.savefig(fn, dpi=300, pil_kwargs={'quality': 90}); plt.close(fig)


if __name__ == '__main__':
    sys.path.insert(0, HERE)
    tmp = os.path.join(HERE, 'roof_renders'); os.makedirs(tmp, exist_ok=True)
    if not os.path.exists(os.path.join(tmp, 'big_pyramid.json')):
        big_pyramid(os.path.join(tmp, 'big_pyramid.json'))
    port = serve()
    shots = [('roof_renders/big_pyramid.json', 'pyramid', os.path.join(tmp, 'pyramid.png')),
             ('../data/roof_staircase.json', 'staircase', os.path.join(tmp, 'staircase.png')),
             ('../data/roof_disc.json', 'disc', os.path.join(tmp, 'disc.png'))]
    asyncio.run(shoot(port, shots))
    pyr, st, disc = (crop(s[2]) for s in shots)
    pyr.save(os.path.join(ROOT, 'img', 'relief_pyramid.webp'), quality=86, method=6)
    pyr.save(os.path.join(ROOT, 'paper', 'fig', 'fig_pyramid.jpg'), quality=90)
    st.save(os.path.join(ROOT, 'img', 'sculpt_staircase.webp'), quality=86, method=6)
    sculpt_figure(st, disc, os.path.join(ROOT, 'paper', 'fig', 'fig_sculpt.jpg'))
    for nm, im in (('relief_pyramid', pyr), ('sculpt_staircase', st)):
        print(nm, im.size)
