"""Draw the manuscript spectra, interaction controls and SI validation figure from archived data."""
from pathlib import Path
from datetime import datetime
import sys, json, hashlib, shutil
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import ConnectionPatch, Rectangle
from matplotlib import patheffects
import adsorbate_figure_style as style

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'figures'
DATA = ROOT/'data/supplement'
QA = OUT
BLUE, TEAL, ORANGE, GREY = '#215E91', '#168276', '#C86C36', '#8D969C'
INK, LIGHT = '#263541', '#E2E7EA'
SYM = r'$\nu(\mathrm{A}_1)$'
ASYM = r'$\nu(\mathrm{E})$'
BEND_A = r'$\delta(\mathrm{A}_1)$'
BEND_E = r'$\delta(\mathrm{E})$'
BEND = r'$\delta$'
mpl.rcParams.update({'font.family':'serif','font.serif':['Times New Roman'],
    'font.size':8,'axes.labelsize':8.5,'xtick.labelsize':8,'ytick.labelsize':8,
    'mathtext.fontset':'custom','mathtext.rm':'Times New Roman',
    'mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold',
    'mathtext.default':'regular','pdf.fonttype':42,'svg.fonttype':'none',
    'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,
    'axes.labelcolor':INK,'text.color':INK,'xtick.color':INK,'ytick.color':INK,
    'xtick.major.width':.65,'ytick.major.width':.65,'xtick.major.size':3,
    'ytick.major.size':3,'legend.frameon':False,'lines.linewidth':1.35,
    'savefig.facecolor':'white'})
for p in (OUT,DATA,QA):p.mkdir(parents=True,exist_ok=True)
def src(p):
    return Path(p)

def tag(fig,ax,letter,title,color=INK):
    box=ax.get_position(); y=box.y1+.025
    fig.text(box.x0,y,letter,fontsize=10,fontweight='bold',va='bottom',color=color)
    fig.text(box.x0+.029,y,title,fontsize=9,fontweight='bold',va='bottom',color=color)

def save(fig,name,axes,contract,out=OUT,exemptions=(),row_groups=None,column_groups=None):
    fig.canvas.draw()
    fig.savefig(out/f'{name}.pdf')
    fig.savefig(out/f'{name}.svg')
    fig.savefig(out/f'{name}.png',dpi=600)
    contract['dimensions_mm']=[round(v*25.4,3) for v in fig.get_size_inches()]
    plt.close(fig)

def panel_grid(fig):
    x=(.105,.602); y=(.633,.145)
    return [fig.add_axes([left,bottom,.359,.277]) for bottom in y for left in x]

def embedded_axis(parent,bounds):
    axis=parent.inset_axes(bounds,zorder=6,facecolor='white')
    axis.tick_params(labelsize=7,length=2,pad=1.3,width=.55)
    for edge in axis.spines.values():
        edge.set_linewidth(.55)
        edge.set_color('#778990')
    return axis


def source_box(axis, xbounds, ybounds, color, linestyle='-', halo=False):
    x0,x1=xbounds
    y0,y1=ybounds
    box=Rectangle((x0,y0),x1-x0,y1-y0,fill=False,edgecolor=color,
                  linewidth=.8,linestyle=linestyle,zorder=4)
    if halo:
        box.set_path_effects([patheffects.withStroke(linewidth=1.6,foreground='white')])
    axis.add_patch(box)


def link_detail(parent, inset, source_corner, inset_anchor, color):
    for spine in inset.spines.values():
        spine.set_visible(True)
        spine.set_edgecolor(color)
    connector=ConnectionPatch(source_corner,inset_anchor,'data','axes fraction',
                              axesA=parent,axesB=inset,color=color,linewidth=.55,
                              zorder=2,clip_on=False)
    parent.add_artist(connector)


def fig2():
    harmonic = pd.read_csv(src(DATA/'harmonic-consistency.csv'))
    forces = pd.read_csv(src(DATA/'directional-force-consistency.csv'))
    refinements = json.loads(src(DATA/'refinement.json').read_text())['comparisons']
    design = json.loads(src(DATA/'update-nodes.json').read_text())
    modes = harmonic.set_index('mode_one_based').sort_index()
    assert modes.index.tolist() == list(range(1, 67))

    style.apply_style()
    blue, red, ink, gray = style.MEASURED, style.BRIGHT, style.INK, style.CONTROL
    fig = plt.figure(figsize=(183/25.4, 118/25.4))
    a,b,c,d = [fig.add_axes([left, bottom, .354, .272])
               for bottom in (.629, .116) for left in (.105, .615)]
    for axis, letter, title in zip((a,b,c,d), 'abcd', (
        'Harmonic frequencies', 'Projected forces', 'Energy-level convergence', 'Surface environments'
    )):
        bounds = axis.get_position()
        style.panel_heading(fig, bounds.x0, bounds.y1+(.060 if axis in (a,b) else .041), letter, title)
        axis.tick_params(labelsize=8)

    a.patch.set_visible(False)
    a.axhspan(-1, 1, color='#EDF0F2', zorder=0)
    a.axhline(0, color='#A3ACB2', lw=.65)
    other = modes.loc[:60]
    a.scatter(other.DFT_cm1, other.error_cm1, s=13, color='#83919B',
              edgecolors='white', linewidths=.25, zorder=3)
    families = [([61], 'D'), ([62,63], 'o'), ([64], 'D'), ([65,66], 'o')]
    for ids, marker in families:
        selected = modes.loc[ids]
        a.scatter(selected.DFT_cm1, selected.error_cm1, s=21, marker=marker,
                  color=blue, edgecolors='white', linewidths=.3, zorder=3)
    a.set(xscale='log', xlim=(10, 4500), ylim=(-4.6, 7.5),
          xlabel='DFT wavenumber (cm$^{-1}$)', ylabel='Wavenumber error (cm$^{-1}$)')
    a.set_xticks([20,100,500,3000], ['20','100','500','3000'])
    a.set_yticks([-4,-2,0,2,4])
    a.minorticks_off()
    extreme = modes.loc[modes.error_cm1.abs().idxmax()]
    point = extreme.DFT_cm1, extreme.error_cm1
    a.scatter(*point, s=45, marker='s', facecolors='none', edgecolors=gray, linewidths=.8, zorder=4)
    a.annotate('Mode 58', point, xytext=(-6,0), textcoords='offset points', va='center',
               ha='right', color=ink, fontsize=7.5)
    # In the two magnifications the horizontal coordinate remains the DFT wavenumber.
    labels = {61:-1, 62:-1, 63:1, 64:-1, 65:1, 66:1}
    for title, left, groups, xlim, xticks, ylim, yticks, anchor in [
        ('Bends', .12, families[:2], (995,1620), (1100,1500), (-1.85,-.28), (-1.6,-.6), 0),
        ('Stretches', .652, families[2:], (2540,3610), (2800,3300), (-.264,-.179), (-.25,-.19), 1)
    ]:
        zoom = embedded_axis(a, [left,.756,.327,.266])
        zoom.set(xscale='log', xlim=xlim, ylim=ylim, yticks=yticks)
        zoom.set_xticks(xticks, [str(x) for x in xticks])
        zoom.minorticks_off()
        zoom.tick_params(labelsize=7, pad=1, length=1.8)
        zoom.set_title(title, color=ink, fontsize=8, pad=4)
        all_ids = []
        for ids, marker in groups:
            group = modes.loc[ids]
            all_ids.extend(ids)
            zoom.scatter(group.DFT_cm1, group.error_cm1, marker=marker, s=10,
                         color=blue, edgecolors='white', linewidths=.2, zorder=3)
            for mode, row in group.iterrows():
                side = labels[mode]
                zoom.annotate(str(mode), (row.DFT_cm1,row.error_cm1),
                              xytext=(3.3*side,0), textcoords='offset points',
                              ha='left' if side>0 else 'right', va='center', color=ink, fontsize=7)
        data = modes.loc[all_ids]
        source_y = data.error_cm1.min()-.48, data.error_cm1.max()+.48
        source_box(a, xlim, source_y, blue)
        link_detail(a, zoom, (xlim[anchor],source_y[1]), (1,.50), '#869BA9')

    columns = ['s1','s2','A','E1','E2','B1','B2','B3']
    values = forces[columns].to_numpy()
    assert values.shape == (6,8)
    diverging = LinearSegmentedColormap.from_list('signed_forces', [blue, '#F9F9F8', red], N=257)
    im = b.imshow(values, cmap=diverging, vmin=-2, vmax=2, interpolation='nearest', aspect='auto')
    b.set_xticks(np.arange(8), [r'$s_1$',r'$s_2$','64','65','66','61','62','63'])
    b.set_yticks(np.arange(6), forces.configuration.str.removeprefix('D'))
    b.set_ylabel('Fit geometry')
    for col,label in ((.125,'Collective'),(.435,'Stretch'),(.81,'Bend')):
        b.text(col,1.035,label,transform=b.transAxes,ha='center',va='bottom',fontsize=7.6)
    b.tick_params(length=0, pad=3)
    for spine in b.spines.values():
        spine.set_visible(False)
    for x in (1.5,4.5):
        b.axvline(x, color='white', lw=2)
    cbax = fig.add_axes([.629,.542,.123,.011], label='force-colorbar')
    cb = fig.colorbar(im, cax=cbax, orientation='horizontal', ticks=[-2,0,2])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=7.5, pad=1.4, length=1.8)
    fig.text(.773,.547, 'Force error (meV)', va='center', fontsize=8, color=ink)

    ranks = np.arange(1,11)
    c.axvspan(9.60,10.40, color='#E6EDF2', zorder=0)
    c.axhline(0, color='#9CA6AC', lw=.65, zorder=1)
    for row, offset, marker, fill, edge, label in zip(
        refinements, [-.10,.10], ['o','D'], [blue,'white'], [blue,gray], ['Finer integration grid','Larger basis']
    ):
        changes = np.asarray(row['ordered_gap_changes_cm1'])[ranks]
        assert abs(changes[-1]-row['A_gap_change_cm1'])<1.e-8
        c.scatter(ranks+offset, changes, marker=marker, facecolors=fill, edgecolors=edge, linewidths=.9,
                  s=17, label=label, zorder=3)
    c.set(xlim=(.48,10.52), ylim=(-1.32,.64), xlabel='Excited-state rank', ylabel='Gap change (cm$^{-1}$)')
    c.set_xticks([1,3,5,7,10])
    c.set_yticks([-1,-.5,0,.5])
    c.legend(loc='upper left', bbox_to_anchor=(.015,1.015), ncol=2, fontsize=8, handlelength=1.0,
             handletextpad=.18, columnspacing=.48, borderpad=.1)

    signed = np.array([row['A_gap_difference_cm1'] for row in design['rows']])
    delta = np.sort(np.abs(signed))
    assert len(delta)==design['compared_states']==115 and np.isclose(delta[-1], design['maximum_A_difference_cm1'])
    cumulative = np.arange(1,len(delta)+1)/len(delta)
    dx, dy = np.r_[0,delta], np.r_[0,cumulative]
    d.fill_between(dx, 0, dy, step='post', color='#EAF0F4', edgecolor='none')
    d.step(dx, dy, where='post', color=blue, lw=1.45)
    d.scatter(delta[-1], 1, s=16, color=blue, zorder=3)
    d.set(xlim=(0,.331), ylim=(0,1.09), xlabel='Absolute stretch shift (cm$^{-1}$)',
          ylabel='Fraction of environments')
    d.set_xticks([0,.1,.2,.3], ['0','0.1','0.2','0.3'])
    d.set_yticks([0,.25,.5,.75,1], ['0','0.25','0.5','0.75','1'])

    pd.DataFrame({'absolute_change_cm1':delta,'cumulative_fraction':cumulative}).to_csv(
        OUT/'environment-node-sensitivity.csv', index=False)
    pd.DataFrame([{'refinement':q['name'], 'change_cm1':q['A_gap_change_cm1'],
                   'squared_state_overlap':q['A_overlap_squared']} for q in refinements]).to_csv(
        OUT/'reference-refinement.csv', index=False)
    save(fig,'figure-2-validation',[a,b,c,d],{
        'rows':{'harmonic':66,'directional':48,'refinements':2,'environments':115},
        'statistical_role':'Reference/development forces and wavenumbers; paired node-design differences at recorded conditions',
        'largest_absolute_error_cm1':float(modes.error_cm1.abs().max())})

def fig3():
    """Matched coordinate maps for the symmetric stretch / asymmetric bend pair."""
    from matplotlib.colors import LogNorm, SymLogNorm, Normalize
    from matplotlib.ticker import NullLocator, LogFormatterMathtext

    with np.load(src(DATA/'stretch-bend-coordinate-maps.npz')) as archive:
        m = {key: archive[key] for key in archive.files}

    style.apply_style()
    fig = plt.figure(figsize=(183/25.4, 153/25.4))
    width = .253
    height = width*183/153
    axes = [fig.add_axes([x, y, width, height]) for y in (.640, .145)
            for x in (.083, .385, .687)]
    titles = ['Stretch–bend potential', 'Ground state', 'Stretch-bright state',
              'Local shift contributions', 'Overtones, coupling off', 'Overtones, coupling on']
    q = m['nodes']
    lim = q[-1]
    grid = m['grid']
    for i,(axis,title) in enumerate(zip(axes,titles)):
        axis.set(xlim=(-lim,lim), ylim=(-lim,lim), xticks=[-4,-2,0,2,4], yticks=[-4,-2,0,2,4])
        for spine in axis.spines.values():
            spine.set_visible(True)
            spine.set_linewidth(.50)
            spine.set_color('#425152')
        axis.tick_params(direction='out', length=2.1, pad=1.5, labelsize=8,
                         labelleft=(i%3==0),labelbottom=(i>=3))
        if i%3==0:
            axis.set_ylabel('Asymmetric bend',labelpad=2.4)
        if i>=3:
            axis.set_xlabel('Symmetric stretch',labelpad=1.0,fontsize=8.5)
        pos = axis.get_position()
        style.panel_heading(fig, pos.x0+.004, pos.y1+(.054 if i>=3 else .030), chr(97+i), title)

    signed = style.continuous_scale('signed_energy', style.DIVERGING)
    prob_cmap = style.continuous_scale('probability', style.TEAL_SCALE)
    intensity_cmap = style.continuous_scale('optical_weight', style.WARM_SCALE)
    potential_norm = SymLogNorm(linthresh=3, linscale=.7, vmin=-600, vmax=50)
    # Linear interpolation between the actual parent-grid vertices, within their convex hull.
    from scipy.interpolate import RegularGridInterpolator
    dense = np.linspace(-lim,lim,241)
    xy = np.stack(np.meshgrid(dense, dense, indexing='ij'), axis=-1)
    surface = RegularGridInterpolator((q,q),m['pair_slice_meV'])(xy)
    # Anchor the neutral hue exactly at zero even for an asymmetric energy range.
    potential_cmap = LinearSegmentedColormap.from_list(
        'pair_potential', [(0,style.DIVERGING[0]),(.18,style.DIVERGING[1]),(.36,style.DIVERGING[2]),
                           (float(potential_norm(0)),style.DIVERGING[3]),(.82,style.DIVERGING[5]),(1,style.DIVERGING[-1])])
    potential = axes[0].pcolormesh(dense,dense,surface.T,shading='auto',rasterized=True,
                                   norm=potential_norm,cmap=potential_cmap)
    axes[0].contour(dense,dense,surface.T,levels=[-200,-50,-10,10,30],
                    colors='#384759',linewidths=.42,linestyles='solid',alpha=.55)
    px,py = np.meshgrid(q[1:-1],q[1:-1])
    axes[0].scatter(px,py,s=2.3,color='#344756',alpha=.62,linewidths=0)

    prob_norm = Normalize(0,.12)
    for ax,key in zip(axes[1:3],('ground','bright')):
        probability = ax.pcolormesh(grid,grid,m[key].T,shading='auto',cmap=prob_cmap,
                                    norm=prob_norm,rasterized=True)
        ax.contour(grid,grid,m[key].T,levels=[.02,.05,.08],colors=style.INK,
                   linewidths=.46,linestyles='solid',alpha=.78)

    shift = axes[3].pcolormesh(q,q,m['gap_grid'].T,shading='nearest',rasterized=True,
                               cmap=signed,norm=TwoSlopeNorm(vmin=-3.5,vcenter=0,vmax=3.5))
    for ax,label in zip(axes[3:],(r'Net shift $-12.01$ cm$^{-1}$',
                                  r'$\Sigma I = 4.79\times10^{-5}$',r'$\Sigma I = 0.07737$')):
        pos = ax.get_position()
        fig.text(pos.x0+.009,pos.y1+.014,label,va='baseline',fontsize=8,color='#405360')
    view = np.r_[-lim, grid[np.abs(grid)<lim], lim]
    view_xy = np.stack(np.meshgrid(view,view,indexing='ij'),axis=-1)
    intensity_norm = LogNorm(1e-7,1e-2,clip=True)
    for ax,key in zip(axes[4:],('overtone_off','overtone_on')):
        weighted = ax.pcolormesh(grid,grid,m[key].T,cmap=intensity_cmap,norm=intensity_norm,
                                 shading='auto',rasterized=True)
        levels = [v for v in (1e-6,1e-3) if m[key].min()<v<m[key].max()]
        visible = RegularGridInterpolator((grid,grid),m[key])(view_xy)
        ax.contour(view,view,visible.T,levels=levels,colors=style.INK,linewidths=.46,
                   linestyles='solid',alpha=.66)

    def legend_strip(left,y,w,artist,ticks,label,log=False):
        bar = fig.colorbar(artist,cax=fig.add_axes([left,y,w,.012]),
                           orientation='horizontal',ticks=ticks,
                           format=LogFormatterMathtext() if log else None)
        if not log:
            bar.set_ticklabels([f'{v:g}'.replace('-','−') for v in ticks])
        bar.ax.xaxis.set_minor_locator(NullLocator())
        bar.outline.set_linewidth(.35)
        bar.ax.tick_params(labelsize=7.5,pad=1,length=2.0)
        bar.set_label(label,fontsize=8,labelpad=1)
    legend_strip(.083,.598,width,potential,[-500,-50,-5,0,5,50],'Coupling potential (meV)')
    legend_strip(.479,.598,.365,probability,[0,.03,.06,.09,.12],'Probability density')
    legend_strip(.083,.060,width,shift,[-3,-1.5,0,1.5,3],r'Contribution per node (cm$^{-1}$)')
    legend_strip(.479,.060,.365,weighted,[1e-7,1e-6,1e-5,1e-4,1e-3,1e-2],
                 'Intensity-weighted density',log=True)
    save(fig,'figure-3-anharmonicity',axes,{
        'content':'All panels use the symmetric stretch and the first asymmetric-bend component in mode-specific oscillator-basis widths (0.90 and 0.85 of the harmonic zero-point amplitudes).',
        'sources':'Archival six-mode on/off eigenvectors, pair potential and projected overtone strengths; see export_stretch_bend_maps.py.',
        'finite_shift_cm1':float(m['gap_grid'].sum()),'overtone_strengths':m['optical_sums'].tolist(),
        'ranges':'Identical linear probability scales (b,c) and identical logarithmic optical scales (e,f). All integrals use full coordinate support.'},
        row_groups=[['a','b','c'],['d','e','f']],column_groups=[['a','d'],['b','e'],['c','f']])


if __name__ == '__main__':
    fig2()
    fig3()
