# Code

Python 3 with numpy and matplotlib (Pillow for the web images); gcc for the flip simulation. Random seeds are
fixed. Run the commands in this folder.

| script | what it does |
|---|---|
| `multigrid.py` | dual of a pentagrid f_k(x) = x.e_k + gamma_k + h_k(x) by Newton's method from the flat crossings (optionally along a homotopy); validity check |
| `atlas.py`, `penrose_atlas.pkl` | vertex masks, the 62 Penrose vertex stars and the Penrose 1-maps |
| `gp_atlas.py` | vertex stars of the generalised Penrose tilings (`atlas0_masks.txt`, `atlas0_gp_masks.txt`) |
| `paint_calib.py` | tone curves of the generalised Penrose tilings, `paint_calib.npz` (Table 1 of the paper) |
| `paint.py` | painting with c: `python3 paint.py picture.png 240 both` renders an image file |
| `paint_fig.py` | test chart, rosette and tone curve figures (`--check` runs the validity check) |
| `paint_limits.py` | resolution, ramps and the pentagon of admissible gradients |
| `paint_lines.py` | the inked grid lines at small c |
| `paint_relief.py` | the dome and the steepest pentagonal pyramid |
| `vortex.py` | the index vortex (`winding` w, logarithmic term kappa); `python3 vortex.py 100 0.3` checks one vortex |
| `vortex_anneal.sh`, `vortex_anneal.py`, `vxa_runs.py`, `vortex_anneal_fig.py`, `vortex_anneal_large.py`, `flipmc.c`, `mcio.py`, `atlas_codes.txt` | annealing of the vortex by Metropolis flips (about 20 minutes on two cores) |
| `sculpt.py` | golden-rhombus roofs: hinge statistics, node types, angle defects, rhombohedra, STL export and renders |
| `export_roofs.py` | roof data for the website's 3D viewer (`../data/`) |
| `render_roofs.py`, `render_roofs.html` | pictures of the pyramid, the staircase and the disc drawn by the website's 3D viewer in headless Chrome (needs playwright) |
| `make_web_images.py` | the website's other images (`../img/`) |
| `painter_roof.py` | the painter's roof and the level roof: short diagonals versus SciPy's Delaunay triangulation, the configurations of vertex stars at the corners of the tiles, folds of every tile, shapes of the faces, all integer level rules, folds inside the decagons, the folded rhombic icosahedron, the painter's sphere, and Lang and Hayes's Rhombonia over the same tiling (needs scipy) |
| `glass_figs.py`, `glass_figs.html` | the pictures of the glass section of the website: the lifted roof, decagon, rhombic icosahedron and painter's sphere, the Delaunay triangles, Wieringa's roof, the painter's roof and the 6-triangle roof (`../img/glass_*.webp`; needs playwright; arguments `lift`, `decagon`, `roofs`, `delaunay` make only those pictures) |
| `painter_roof_fig.py`, `painter_roof.html` | Figure 8 of the paper, `../paper/fig/fig_painter_roof.jpg` (needs playwright, as `render_roofs.py`) |

    python3 paint_calib.py 6        # paint_calib.npz (about a minute)
    python3 paint_fig.py --check    # paint_tone, paint_sphere_*, paint_rosette_*
    python3 paint_limits.py
    python3 paint_relief.py --check
    python3 -c "import vortex; vortex.figure()"
    ./vortex_anneal.sh
    python3 vortex_anneal_large.py
    python3 sculpt.py               # sculpt_*.png/.pdf/.stl, hinge chart, rhombohedra
    python3 export_roofs.py
    python3 render_roofs.py         # relief_pyramid, sculpt_staircase, fig_pyramid, fig_sculpt
    python3 make_web_images.py
    python3 painter_roof.py         # checks for Section 5.5 (about 15 seconds)
    python3 painter_roof_fig.py     # fig_painter_roof.jpg
    python3 glass_figs.py           # img/glass_*.webp
