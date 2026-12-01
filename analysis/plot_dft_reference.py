"""Reference-structure heights, atom-projected Gamma modes and direct PBE energy cuts."""
import json
import sys
from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd
from scipy.interpolate import CubicHermiteSpline

import redesign_numerical_figures as layout
from redesign_numerical_figures import DATA, ROOT, plt, save, src

from molden import parse_cp2k_molden_vib
QA = ROOT/'figures'

def reference():
    mol = parse_cp2k_molden_vib(src(DATA/'reference.mol'))
    scan = json.loads(src(DATA/'DFT-reference-input.json').read_text(encoding='utf-8'))
    m, n, fixed, cell = (np.asarray(scan[k]) for k in ('masses_amu','numbers','fixed_mask','cell_A'))
    xyz = np.asarray(mol['positions_A'])
    np.testing.assert_allclose(xyz,scan['positions_A'],atol=1e-6,rtol=0)
    assert list(mol['symbols']) == scan['symbols']
    u = np.asarray(mol['cartesian_displacements'])*np.sqrt(m)[None,:,None]
    u /= np.sqrt(np.sum(u*u,axis=(1,2)))[:,None,None]
    np.testing.assert_allclose(u.reshape(66,-1)@u.reshape(66,-1).T,np.eye(66),atol=5e-5)
    np.testing.assert_allclose(u[:,fixed],0,atol=1e-10)
    np.testing.assert_allclose(u[-3:]/np.sqrt(m)[None,:,None],scan['cartesian_mode_per_Q_A'],atol=3e-6)
    species = np.column_stack([np.sum(u[:,n==z]**2,axis=(1,2)) for z in (1,6,78)])
    np.testing.assert_allclose(species.sum(0),[9,3,54],atol=5e-4)
    np.testing.assert_allclose(species.sum(1),1,atol=1e-10)
    w = np.asarray(mol['frequencies_cm1'])
    np.testing.assert_allclose(w,pd.read_csv(src(DATA/'harmonic-consistency.csv')).DFT_cm1,atol=1e-6,rtol=0)
    top = np.flatnonzero(n==78)[np.argsort(xyz[n==78,2])[-9:]]
    carbon = xyz[n==6][0]
    i = np.argmin(np.linalg.norm(xyz[top]-carbon,axis=1))
    bound = xyz[top[i]]
    rel = xyz[top]-bound
    heights = xyz[top,2]-np.delete(xyz[top,2],i).mean()
    ch = np.linalg.norm(xyz[n==1]-carbon,axis=1)
    info = dict(top_site_Pt_one_based=int(top[i]+1),height_above_other_eight_A=float(heights[i]),
                C_Pt_A=float(np.linalg.norm(bound-carbon)),CH_mean_A=float(ch.mean()),
                CH3_min_weight_six=float(species[60:,:2].sum(1).min()),
                internal_mode_wavenumbers_cm1=w[60:].tolist())
    table = pd.DataFrame(species,columns=['H_weight','C_weight','Pt_weight'])
    table.insert(0,'wavenumber_cm1',w)
    table.insert(0,'mode_one_based',np.arange(1,len(w)+1))
    table.to_csv(QA/'DFT-harmonic-mode-character.csv',index=False,float_format='%.12g')
    return w,species,rel,heights,carbon-bound,xyz[n==1]-bound,cell,info


def main():
    QA.mkdir(exist_ok=True,parents=True)
    layout.QA = QA
    w,weights,rel,heights,carbon,hydrogen,cell,info = reference()
    scans = pd.read_csv(src(DATA/'pes_samples.csv'))
    ink, teal, orange, grey = '#243548','#176c67','#a44d31','#647585'
    fig = plt.figure(figsize=(183/25.4,77/25.4))
    def title(x,y,letter,name):
        fig.text(x-.036,y,letter,fontsize=11,fontweight='bold',color=ink)
        fig.text(x,y,name,fontsize=9.8,fontweight='bold',color=ink)
    title(.120,.92,'a','DFT stretch potentials')
    title(.582,.92,'b','Harmonic vibrations')
    energy=fig.add_axes([.11,.204,.329,.622])
    for k,color,ls,marker,label in [(64,teal,'-','o',r'$\nu(\mathrm{A}_1)$'),
            (65,orange,'--','^',r'$\nu(\mathrm{E})$, 1'),
            (66,grey,':','s',r'$\nu(\mathrm{E})$, 2')]:
        rows=scans[scans.mode_number==k].sort_values('x')
        x=rows.x.to_numpy()
        # Use the energy and force samples of the original one-dimensional DFT cuts.
        ev_cm=8065.544005
        y=rows.delta_energy_cm1.to_numpy()/ev_cm
        dy=rows.dV_dx_cm1.to_numpy()/ev_cm
        xx=np.linspace(-4,4,301)
        energy.plot(xx,CubicHermiteSpline(x,y,dy)(xx),color=color,ls=ls,lw=1.45)
        mask=np.abs(x)<=4
        energy.plot(x[mask],y[mask],ls='none',marker=marker,mfc='white',mec=color,
                    ms=3.9,mew=.92,label=label)
    energy.set(xlim=(-4.2,4.2),ylim=(-.05,2.25),xticks=[-4,-2,0,2,4],yticks=[0,1,2],
        xlabel=r'Normal displacement ($Q/q_0$)',ylabel='Energy (eV)')
    energy.legend(loc='upper center',ncol=1,fontsize=7.5,labelspacing=.20,
                  handlelength=1.1,handletextpad=.35,borderpad=.1)
    grid=np.linspace(0,3200,3201)
    sigma=14.
    kernel=np.exp(-.5*((grid[:,None]-w)/sigma)**2)/(sigma*np.sqrt(2*np.pi))*100
    methyl=kernel@weights[:,:2].sum(1)
    pt=kernel@weights[:,2]
    hi=fig.add_axes([.585,.538,.368,.288])
    lo=fig.add_axes([.585,.204,.368,.237],sharex=hi)
    for ax,rho,color in [(hi,methyl,teal),(lo,pt,grey)]:
        ax.fill_between(grid,0,rho,color=color,alpha=.26,lw=0)
        ax.plot(grid,rho,color=color,lw=1.20)
        ax.set_xlim(0,3200)
        ax.tick_params(labelsize=7.5,pad=2)
    hi.set_ylim(0,7.2)
    hi.set_yticks([0,5])
    lo.set_ylim(0,pt.max()*1.09)
    lo.set_yticks([0,30] if pt.max()>30 else [0,15])
    hi.tick_params(axis='x',bottom=False,labelbottom=False)
    lo.set(xticks=np.arange(0,3100,1000),xlabel=r'Harmonic wavenumber (cm$^{-1}$)')
    fig.text(.504,.52,'Modes per 100 cm$^{-1}$',rotation=90,ha='center',va='center',fontsize=8)
    lo.text(.094,.72,'Pt',transform=lo.transAxes,color=grey,fontweight='bold',fontsize=8)
    hi.text(.073,.71,r'CH$_3$',transform=hi.transAxes,color=teal,fontweight='bold',fontsize=8)
    for xpos,txt in [(1280,'Bending'),(2930,'Stretching')]:
        hi.text(xpos,6.5,txt,fontsize=7.5,ha='center')
    for ax in (energy,hi,lo):
        ax.spines[['left','bottom']].set_color('#7a8c93')
    contract={'observables':'Fixed-coordinate DFT energy cuts and mass-projected Gamma harmonic modes.'}
    envelope=fig.add_axes([.585,.204,.368,.622],zorder=-2); envelope.set_axis_off()
    save(fig,'figure-S1-dft-vibrations',[energy,envelope],contract,row_groups=[['a','b']],column_groups=[])
    info['smoothing_sigma_cm1']=sigma

if __name__=='__main__':
    main()
