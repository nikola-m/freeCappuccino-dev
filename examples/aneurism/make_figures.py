#!/usr/bin/env python3
"""
make_figures.py - figures of a steady solution of the aneurysm case (needs numpy and pyvista).

  python3 make_figures.py [case_dir [step [output_dir]]]       default: . 600 images
"""
import os, sys, numpy as np, pyvista as pv
pv.OFF_SCREEN = True
args = sys.argv[1:]
case, step, out = args + ['.', '600', 'images'][len(args):]
os.makedirs(out, exist_ok=True)
w = pv.read(f'{case}/vtk/{step}/boundary/wall.3.vtp'); w.points *= 1000
vol = pv.read(f'{case}/vtk/{step}/interior.vtu'); vol.points *= 1000
U = vol.cell_data['U']
vc = vol.copy(); vc.point_data.clear(); vc = vc.cell_data_to_point_data()
speed = np.linalg.norm(vc.point_data['U'],axis=1); vc['speed'] = speed; vc.set_active_vectors('U')
caps = {n: pv.read(f'{case}/vtk/{step}/boundary/{n}.vtp') for n in ('INF1','INF2','PRO1','PRO2','PRO3')}
for c in caps.values(): c.points *= 1000
roi = np.array([-12,19.5,78.])
bar = dict(vertical=True, position_x=0.9, position_y=0.12, height=0.6, width=0.05, title_font_size=26, label_font_size=22, color='black', n_labels=5, fmt='%.2g')
def labels(p, names=True):
    pts = [caps[n].center for n in caps]
    txt = [n + (' (in)' if n[0]=='I' else ' (out)') for n in caps]
    p.add_point_labels(pts, txt, font_size=22, text_color='black', shape_color='white', shape_opacity=0.75, always_visible=True, show_points=False)
def cam(p, d, focus=None, zoom=1.0):
    f = np.array(focus if focus is not None else w.center)
    p.camera_position = [tuple(f+np.array(d)/np.linalg.norm(d)*200), tuple(f), (0,0,1)]
    p.camera.parallel_projection = True
    p.reset_camera() if focus is None else None
    if focus is None: p.camera.zoom(zoom)
    else: p.camera.parallel_scale = zoom
views = [(0.15,-1,0.2), (-0.15,1,0.2)]
def pair(name, draw, title, focus=None, zoom=1.0):
    p = pv.Plotter(off_screen=True, shape=(1,2), window_size=(2200,1300), border=False)
    for i,d in enumerate(views):
        p.subplot(0,i); p.set_background('white'); draw(p, i)
        cam(p, d, focus, zoom)
        p.add_text(('front view (from -y)','back view (from +y)')[i], position='lower_edge', font_size=12, color='black')
        if i == 0: p.add_text(title, position='upper_left', font_size=16, color='black')
    p.enable_anti_aliasing('ssaa'); p.screenshot(f'{out}/{name}.png'); p.close()

# 1 streamlines
inward = []
for n in ('INF1','INF2'):
    c = caps[n].cell_centers().points[::3]
    nrm = caps[n].compute_normals(cell_normals=True)['Normals'].mean(0); nrm/=np.linalg.norm(nrm)
    if np.dot(w.center - c.mean(0), nrm) < 0: nrm = -nrm
    inward.append(c + 0.25*nrm)
src = pv.PolyData(np.vstack(inward))
sl = vc.streamlines_from_source(src, vectors='U', integration_direction='forward', max_length=600, initial_step_length=0.2, max_step_length=0.5, terminal_speed=1e-6, max_steps=20000)
def d1(p,i):
    p.add_mesh(w, color='lightgray', opacity=0.13)
    p.add_mesh(sl.tube(radius=0.08), scalars='speed', cmap='turbo', clim=(0,0.8), scalar_bar_args=dict(bar, title='|U| [m/s]'), show_scalar_bar=(i==1))
    labels(p)
pair('flow_streamlines', d1, 'Steady flow: streamlines from both inlets')
# 2 WSS
def d2(p,i):
    p.add_mesh(w, scalars='WSSmag', preference='cell', cmap='turbo', clim=(0.1,20), log_scale=True, smooth_shading=False,
               scalar_bar_args=dict(bar, title='WSS [Pa]'), show_scalar_bar=(i==1), below_color='navy', above_color='darkred')
    labels(p)
pair('wall_shear_stress', d2, 'Steady flow: wall shear stress (log scale)')
# 3 aneurysm close-up: low WSS and pressure
p = pv.Plotter(off_screen=True, shape=(1,2), window_size=(2200,1200), border=False)
d = (0.15,-1,0.2)
p.subplot(0,0); p.set_background('white')
p.add_mesh(w, scalars='WSSmag', preference='cell', cmap='viridis', clim=(0,1), scalar_bar_args=dict(bar, title='WSS [Pa]'))
con = w.cell_data_to_point_data().contour([0.4], scalars='WSSmag')
p.add_mesh(con, color='white', line_width=6)
cam(p,d,roi,18); p.add_text('Aneurysm: WSS, white line = 0.4 Pa', position='upper_left', font_size=16, color='black')
p.subplot(0,1); p.set_background('white')
r = w.extract_cells(np.linalg.norm(w.cell_centers().points-roi,axis=1)<9.5)
lo,hi = np.percentile(r.cell_data['p'],[1,99])
p.add_mesh(w, scalars='p', preference='cell', cmap='coolwarm', clim=(lo,hi), scalar_bar_args=dict(bar, title='p [Pa]', fmt='%.0f', n_labels=6))
cam(p,d,roi,18); p.add_text('Aneurysm: wall pressure (sac range)', position='upper_left', font_size=16, color='black')
p.enable_anti_aliasing('ssaa'); p.screenshot(f'{out}/aneurysm_closeup.png'); p.close()
