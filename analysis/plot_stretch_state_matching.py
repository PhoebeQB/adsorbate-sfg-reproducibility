"""Stretch potentials, quantum probability and two independent matched-transition controls."""
import json

import matplotlib as mpl
import numpy as np
import pandas as pd
from numpy.polynomial.hermite_e import hermegauss
from scipy.interpolate import PchipInterpolator
from matplotlib.colors import LinearSegmentedColormap, SymLogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator

import redesign_numerical_figures as layout
from redesign_numerical_figures import DATA, ROOT, plt, save, src


def main():
    qa = ROOT / 'figures'
    qa.mkdir(parents=True,exist_ok=True)
    layout.QA = qa
    cache = DATA
    with np.load(src(cache/'stretch-cuts.npz')) as d:
        symmetric = d['pure_A']
        quadratic = symmetric - d['A_nonquadratic']
        asymmetric = d['pure_E'][:,4]
        pair = d['A_E'][:,:,4]
        scale = d['scales'][0]
    # SI S5 uses stretch oscillator widths of 0.90 times their harmonic zero-point amplitudes.
    width_ratio = .90
    reference = pd.read_csv(src(DATA/'pes_samples.csv'))
    mode = reference.query('mode_number == 64 and x == 1').iloc[0]
    np.testing.assert_allclose(scale/mode.Q_sqrt_amu_A,width_ratio,rtol=2e-6)
    nodes = hermegauss(9)[0]*width_ratio
    zero = len(nodes)//2
    np.testing.assert_allclose(pair[zero],0,atol=2e-12)
    np.testing.assert_allclose(pair[:,zero],0,atol=2e-12)
    with np.load(src(DATA/'stretch-bend-coordinate-maps.npz')) as d:
        grid = d['grid']; x = grid*width_ratio
        probabilities = [np.trapezoid(d[k],x=grid,axis=1)/width_ratio for k in ('ground','bright')]
    assert np.all(np.diff(x) > 0)
    for p in probabilities:
        np.testing.assert_allclose(np.trapezoid(p,x=x),1,atol=2e-7)
    controls = pd.read_csv(src(DATA/'anharmonic-controls.csv')).set_index('effect')
    match = json.loads(src(DATA/'AE-matched-state-observables.json').read_text(encoding='utf-8'))
    self_row, pair_row = controls.loc['A self anharmonicity'], controls.loc['A–E pair']
    full = self_row.full_cm1
    freqs = np.array([self_row.control_cm1,full,pair_row.control_cm1])
    np.testing.assert_allclose(freqs[[1,2]],[match['reference_gap_cm1'],match['matched_pair_gap_cm1']])
    shifts = full - freqs[[0,2]]
    np.testing.assert_allclose(shifts,[self_row.shift_cm1,pair_row.shift_cm1])

    ink, ground, bright, grey = '#243548','#397772','#9a442e','#6a7180'
    fig = plt.figure(figsize=(183/25.4,142/25.4))
    left, right = .099, .575
    upper_left = fig.add_axes([left,.535,.300,.386],zorder=-1)
    upper_left.set_axis_off()
    prob = fig.add_axes([left,.778,.300,.142])
    well = fig.add_axes([left,.535,.300,.204])
    field = fig.add_axes([right,.535,.300,.386])
    levels = fig.add_axes([.124,.105,.752,.238])
    def heading(x,y,letter,title):
        fig.text(x-.044,y,letter,weight='bold',fontsize=11,va='baseline',color=ink)
        fig.text(x,y,title,weight='bold',fontsize=10,va='baseline',color=ink)
    heading(left,.958,'a','Excitation along the symmetric stretch')
    heading(right,.958,'b','Coupling between the stretches')
    heading(left,.386,'c','Matched stretch transition')
    for ax in (prob,well,field,levels):
        ax.tick_params(length=2.5,pad=2.3,labelsize=8)
        ax.spines[['left','bottom']].set_color('#829198')

    qlabel = r'Symmetric stretch ($Q_{\rm s}/q_{0,\rm s}$)'
    limit = nodes[-1]
    for p,color,label,style in zip(probabilities,[ground,bright],['Ground','Stretch-bright'],['-','--']):
        shown = np.r_[-limit,x[np.abs(x)<limit],limit]
        visible = np.interp(shown,x,p)
        prob.fill_between(shown,0,visible,color=color,alpha=.13,lw=0)
        prob.plot(shown,visible,color=color,ls=style,lw=1.40,label=label)
    prob.set(xlim=(-limit,limit),ylim=(0,.47),yticks=[0,.2,.4],ylabel='Probability\ndensity',xticks=[])
    prob.legend(loc='lower right',bbox_to_anchor=(1.01,1.015),ncol=2,columnspacing=1.0,fontsize=7.4,handlelength=1.35,
                handletextpad=.38,labelspacing=.17,borderpad=.15)
    fine = np.linspace(-limit,limit,401)
    cut = PchipInterpolator(nodes,symmetric)(fine)
    parabola = np.polynomial.Polynomial.fit(nodes,quadratic,2)
    np.testing.assert_allclose(parabola(nodes),quadratic,atol=3e-10)
    harmonic = parabola(fine)
    well.fill_between(fine,cut,harmonic,color='#dfb99a',alpha=.55,linewidth=0)
    well.plot(fine,harmonic,color=grey,ls=(0,(3,2)),lw=1.1,label='Quadratic')
    well.plot(fine,cut,color=ink,lw=1.35,label='Anharmonic')
    well.scatter(nodes,symmetric,s=10,color=ink,edgecolor='white',linewidth=.32,zorder=4)
    well.set(xlim=(-limit,limit),ylim=(-.04,2.25),xticks=[-4,-2,0,2,4],yticks=[0,1,2],
             xlabel=qlabel,ylabel='Potential (eV)')
    well.legend(loc='upper center',bbox_to_anchor=(.52,1.0),fontsize=7.3,
                handlelength=1.45,handletextpad=.34,labelspacing=.2,borderpad=.18)

    # Colour encodes only the interaction. Equal-height contours compare two total potentials.
    colours = LinearSegmentedColormap.from_list('pair',
        ['#233867','#39698e','#9bc2ce','#fcf9ef','#e9b780','#c17050','#8f4140'])
    signed = SymLogNorm(linthresh=.040,vmin=-3.4,vmax=3.4)
    def interpolate(field_values):
        # Shape-preserving interpolation is used only to render contours between native nodes.
        along_stretch = PchipInterpolator(nodes,field_values,axis=0)
        np.testing.assert_allclose(along_stretch(nodes),field_values,atol=1e-12)
        return PchipInterpolator(nodes,along_stretch(fine),axis=1)(fine).T
    separated = symmetric[:,None]+asymmetric[None,:]
    field_map = field.pcolormesh(fine,fine,interpolate(pair),norm=signed,cmap=colours,
                                shading='auto',rasterized=True)
    contour_energy = .65
    for potential,style in ((separated,'dashed'),(separated+pair,'solid')):
        field.contour(fine,fine,interpolate(potential),levels=[contour_energy],linestyles=style,
                      colors=ink,linewidths=1.)
    field.set(xlim=(-limit,limit),ylim=(-limit,limit),xticks=[-4,-2,0,2,4],yticks=[-4,-2,0,2,4],
              xlabel=qlabel,ylabel=r'Asymmetric stretch ($Q_{\rm e}/q_{0,\rm e}$)')
    for spine in field.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(.5)
    bar = fig.colorbar(field_map,cax=fig.add_axes([.901,.557,.013,.34]),ticks=[-3,-.3,0,.3,3])
    bar.set_ticklabels(['−3','−0.3','0','0.3','3'])
    bar.ax.yaxis.set_minor_locator(NullLocator())
    bar.ax.tick_params(length=2,pad=1.5,labelsize=7.5)
    bar.set_label('Pair energy (eV)',fontsize=8,labelpad=2)
    keys=[Line2D([],[],color=ink,ls=style,lw=1) for style in ('solid','dashed')]
    field.legend(keys,['Coupled','Independent'],loc='upper center',bbox_to_anchor=(.50,-.19),
                 ncol=2,fontsize=7.5,columnspacing=1,handlelength=1.7,handletextpad=.4,borderpad=.1)

    wave = np.linspace(2790., 2970., 5401)
    sigma = 4 / np.sqrt(8*np.log(2))
    styles = ((grey, '--', 'Quadratic symmetric stretch'), (bright, '-', 'Full six-mode potential'),
              (ground, ':', 'Stretch–stretch coupling off'))
    for center, (color, style, name) in zip(freqs, styles):
        profile = np.exp(-.5*((wave-center)/sigma)**2)
        levels.plot(wave, profile/profile.max(), color=color, ls=style, lw=1.5, label=name)
    levels.set(xlim=(wave[0],wave[-1]), ylim=(-.03,1.12), yticks=[0,.5,1.],
               ylabel='Normalized profile', xlabel=r'Wavenumber (cm$^{-1}$)')
    levels.legend(frameon=False, ncol=3, loc='lower center', bbox_to_anchor=(.50,1.0),
                  fontsize=7.0, columnspacing=.85, handlelength=1.5)
    with mpl.rc_context({'savefig.dpi':600}):
        save(fig,'figure-1-stretch-matching',[upper_left,field,levels],{
            'observables':'Marginal probabilities; single-mode and stretch-pair cut energies; two independent finite gaps.',
            'reference':'At fixed reference environment and angular momentum; each control tracks its own lower and upper endpoints.',
            'style_reference':'Surendralal et al., JCTC 10.1021/acs.jctc.3c00997, Figs. 2–3 (contours and cuts); Nat. Commun. 10.1038/s41467-022-30262-2, Fig. 4 (shared scales).',
            'stretch_coordinate_in_q0':width_ratio,'contour_level_eV':contour_energy,
            'transitions_cm1':freqs.tolist(),'matched_shifts_cm1':shifts.tolist()},
            row_groups=[['a','b']],column_groups=[])


if __name__ == '__main__':
    main()
