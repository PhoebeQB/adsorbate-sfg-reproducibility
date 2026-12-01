"""Five surface views from the actual atop structure, saved trajectory, and DFT Hessian."""
import json
import sys
import numpy as np
from PIL import Image, ImageOps
from scipy.ndimage import gaussian_filter, distance_transform_edt
from scipy.interpolate import RegularGridInterpolator
from matplotlib import colors
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

import redesign_numerical_figures as layout
from redesign_numerical_figures import DATA, ROOT, plt, save, src
from plot_dft_reference import QA, parse_cp2k_molden_vib

def harmonic_restraint():
    # Minimize the harmonic energy, in the full mobile Cartesian space, at fixed C-Pt xy offset.
    ref=json.loads(src(DATA/'DFT-reference-input.json').read_text())
    mol=parse_cp2k_molden_vib(src(DATA/'reference.mol'))
    mass=np.array(ref['masses_amu'])
    d=np.asarray(mol['cartesian_displacements'])
    d=d/np.sqrt(np.sum(d**2*mass[None,:,None],axis=(1,2)))[:,None,None]
    omega=np.asarray(mol['frequencies_cm1'])
    assert np.min(omega)>0
    # 1 sqrt(eV/u/Angstrom^2)/(2 pi c) expressed in cm^-1 (CODATA constants).
    from scipy.constants import electron_volt, atomic_mass, c
    conversion=np.sqrt(electron_volt/(atomic_mass*1.e-20))/(2*np.pi*c*100)
    k=(omega/conversion)**2
    B=(d[:,45,:2]-d[:,40,:2]).T
    compliance=(B/k)@B.T
    K=np.linalg.inv(compliance)
    opt=(B.T/k[:,None])@K
    np.testing.assert_allclose(B@opt,np.eye(2),atol=2e-12)
    np.testing.assert_allclose(opt.T@(k[:,None]*opt),K,atol=2e-12)
    return K,np.asarray(mol['positions_A'])[45,:2]-np.asarray(mol['positions_A'])[40,:2]

def main():
    layout.QA=QA
    QA.mkdir(parents=True,exist_ok=True)
    with np.load(src(DATA/'atop-8ps-coordinates.npz')) as raw:
        # Each fs after the common t=0 origin contributes unit weight, split between branches.
        rel=raw['relative_CHHH_A'][1:]; time=raw['time_fs'][1:]
    assert np.array_equal(time,np.arange(1,8001)) and rel.shape==(8000,2,4,3)
    carbon=rel[:,:,0].reshape(-1,3)
    step=.04
    xe=np.arange(-.58,.581,step); ye=np.arange(-.46,.461,step)
    x=(xe[1:]+xe[:-1])/2; y=(ye[1:]+ye[:-1])/2
    X,Y=np.meshgrid(x,y)
    def histogram(vals):
        return np.histogram2d(carbon[:,0],carbon[:,1],bins=(xe,ye),weights=vals)[0].T*.5
    count=histogram(None)
    # Every weighted geometry lies inside the map before masking.
    np.testing.assert_allclose(count.sum(),8000)
    smooth=lambda v: gaussian_filter(v,1.,mode='constant')
    blurred=smooth(count)
    p=blurred/(8000*step**2)
    z=np.divide(smooth(histogram(carbon[:,2])),blurred,out=np.zeros_like(p),where=blurred>0)
    # Smooth the sampling support as well as the conditional numerator and denominator.
    # Withhold bins more than one bin from a visit and all sparse height estimates.
    valid=(blurred>=6)&(distance_transform_edt(count==0)<=1)
    K,origin=harmonic_restraint()
    xf=np.linspace(x[0],x[-1],171); yf=np.linspace(y[0],y[-1],141)
    XX,YY=np.meshgrid(xf,yf)
    pos=np.stack((XX-origin[0],YY-origin[1]),axis=-1)
    pts=np.stack((YY,XX),axis=-1)
    def display(v):
        return RegularGridInterpolator((y,x),v)(pts)
    local_n=display(blurred)
    near=display(distance_transform_edt(count==0))<=1
    dense=(local_n>=6)&near
    local_z=display(smooth(histogram(carbon[:,2])))/np.maximum(local_n,1e-10)
    local_p=display(p)
    E=500*np.einsum('...i,ij,...j->...',pos,K,pos) # eV to meV, factor 1/2
    r=np.linalg.norm(carbon[:,:2],axis=1)
    meta={'C_Pt_lateral_force_constants_eV_per_A2':K.tolist(),'reference_xy_A':origin.tolist(),
        'xy_radius_quantiles_50_95_A':np.quantile(r,[.50,.95]).tolist(),
        'dt_fs':1,'n_timepoints':len(time),'paired_branches_per_time':2,'bin_A':step,
        'max_P_per_angstrom2':float(p.max()),'analytic_meV_map_max':float(E.max()),
        'conditional_height_min_max_shown_A':[float(local_z[dense].min()),float(local_z[dense].max())],
        'height_mask_frame_equivalents':6,'fraction_points_in_height_mask':float(count[valid].sum()/8000)}
    np.savez_compressed(QA/'atop-map-values.npz',x_centres_A=x,y_centres_A=y,count_frame_equivalents=count,
        density_per_A2=p,mean_C_height_A=np.where(valid,z,np.nan),height_mask=valid,
        display_x_A=xf,display_y_A=yf,display_density_per_A2=np.where((local_n>=.65)&near,local_p,np.nan),
        display_mean_height_A=np.where(dense,local_z,np.nan),harmonic_energy_meV=E,K_eV_per_A2=K)
    ink='#263746'; rust='#ab582e'; teal='#126c67'
    fig=plt.figure(figsize=(183/25.4,140/25.4))
    def title(xpos,ypos,tag,txt):
        fig.text(xpos,ypos,tag,color=ink,weight='bold',fontsize=11)
        fig.text(xpos+.030,ypos,txt,color=ink,weight='bold',fontsize=9.4)
    title(.050,.949,'a','Methyl on Pt(111)')
    title(.518,.949,'b','Motion about the atop site')
    at=fig.add_axes([.051,.568,.408,.345])
    im=Image.open(src(DATA/'atop-space-filling.tif'))
    panel_ratio=(.408*183)/(.345*140)
    at.imshow(np.asarray(ImageOps.fit(im,(im.width,round(im.width/panel_ratio)))),aspect='auto')
    at.set_axis_off()
    at.plot([.74,.74+2/9.2],[.075,.075],color='white',lw=1.3,transform=at.transAxes)
    at.text(.85,.101,'2 Å',transform=at.transAxes,color='white',ha='center',fontsize=7.2)
    at.text(.035,.055,'Pt',transform=at.transAxes,color='white',size=8.5,weight='bold')
    cloud=fig.add_axes([.543,.568,.400,.345])
    cloud.set_facecolor('#f4f5f2')
    # Thin deterministically for the point view only; the density maps use every stored time.
    show=rel[::8,0] # one branch; the partnered branch is indistinguishable at this scale
    for ix in (1,2,3):
        cloud.scatter(show[:,ix,0],show[:,ix,1],s=1.2,c=rust,alpha=.32,lw=0,rasterized=True)
    cloud.scatter(show[:,0,0],show[:,0,1],s=1.7,c=teal,alpha=.47,lw=0,rasterized=True)
    cloud.add_patch(Rectangle((x[0],y[0]),x[-1]-x[0],y[-1]-y[0],fill=False,
                              ec=ink,ls=(0,(3,2)),lw=.75))
    cloud.set(xlim=(-2.24,2.24),ylim=(-1.48,1.48),xticks=[-2,-1,0,1,2],yticks=[-1,0,1],
              xlabel=r'$x$ (Å)',ylabel=r'$y$ (Å)')
    cloud.set_aspect('equal',adjustable='box')
    cloud.legend(handles=[Line2D([],[],marker='o',ls='none',color=c,ms=4,label=t)
                         for c,t in [(teal,'C'),(rust,'H')]],loc='upper right',fontsize=7.6,ncol=2,
                         borderpad=.2,handlelength=.6,columnspacing=.65,handletextpad=.4)
    title(.050,.459,'c','Lateral probability density')
    title(.369,.459,'d','Harmonic adsorption well')
    title(.688,.459,'e','Mean carbon height')
    locs=[.076,.390,.705]; axs=[]; cbars=[]
    density_colors=['#f3f3ed','#dbe7e2','#a8d1c2','#65aca3','#287d83','#1e4f69','#182f4b']
    energy_colors=['#fbf5dd','#f2d598','#dc9c66','#b86455','#85405d','#523a64','#342c51']
    height_colors=['#385e82','#6897a9','#b8d3cf','#f0efde','#f0cb97','#d59463','#a75840']
    for left in locs:
        axis=fig.add_axes([left,.193,.244,.214])
        axis.set(xlim=(x[0],x[-1]),ylim=(y[0],y[-1]),xticks=[-.4,0,.4],yticks=[-.4,0,.4],
                 xlabel=r'$x$ (Å)')
        axis.set_aspect('equal',adjustable='box')
        axis.set_facecolor('#f4f5f3')
        axs.append(axis)
    for ax in (cloud,*axs):
        ax.tick_params(pad=1.6,length=2.5,labelsize=7.4)
        ax.spines[['top','right']].set_visible(True)
        for sp in ax.spines.values():sp.set_color('#a5afad');sp.set_linewidth(.55)
    axs[0].set_ylabel(r'$y$ (Å)')
    for ax in axs[1:]: ax.tick_params(labelleft=False)
    pmax=np.ceil(p.max())
    specs=[(XX,YY,np.ma.masked_where((local_n<.65)|~near,local_p),np.linspace(0,pmax,17),density_colors,'Density (Å$^{-2}$)'),
           (XX,YY,E,np.linspace(0,25*np.ceil(E.max()/25),21),energy_colors,'Energy (meV)'),
           (XX,YY,np.ma.masked_where(~dense,local_z),np.linspace(np.floor(local_z[dense].min()*100)/100,
             np.ceil(local_z[dense].max()*100)/100,17),height_colors,'C above Pt (Å)')]
    for i,(ax,(xx,yy,zz,levels,palette,label)) in enumerate(zip(axs,specs)):
        cmap=colors.LinearSegmentedColormap.from_list('map'+str(i),palette)
        field=ax.contourf(xx,yy,zz,levels=levels,cmap=cmap,corner_mask=False)
        iso=levels[3:-1:4]
        ax.contour(xx,yy,zz,levels=iso,colors='white',alpha=.65,linewidths=.45,corner_mask=False)
        ax.plot(0,0,marker='+',ms=7,mew=1.7,c=ink,zorder=9)
        ax.plot(0,0,marker='+',ms=6,mew=.8,c='white',zorder=10)
        cbax=fig.add_axes([locs[i]+.024,.088,.196,.012])
        cb=fig.colorbar(field,cax=cbax,orientation='horizontal',ticks=np.linspace(levels[0],levels[-1],3))
        cb.outline.set_linewidth(.35);cb.ax.tick_params(pad=1,length=1.8,labelsize=7.3)
        cb.set_label(label,labelpad=1.6,fontsize=8)
    save(fig,'figure-1-dft-reference',axs,{'fields':'8-ps paired Q=0 trajectory density and height, DFT harmonic lateral energy'},
         row_groups=[['a','b','c']],column_groups=[])
if __name__=='__main__':
    main()
