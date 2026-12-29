# Local atlas rendering based on FLT MRI utilities. Never uses another cohort's estimates.
import os,sys
from pathlib import Path
project=Path(__file__).resolve().parents[2]
tools=Path(os.getenv("FLT_MRI_TOOLS",project.parent/"dose"/".tools"))
sys.path[:0]=[str(tools/n) for n in ("enigma_packages","ENIGMA","mri_plot_packages")]
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
# Compatibility with this project's ENIGMA version and NumPy 2 / Matplotlib 3.10.
if not hasattr(np, 'string_'): np.string_ = np.bytes_
if not hasattr(np, 'unicode_'): np.unicode_ = np.str_
if not hasattr(matplotlib.cm, 'get_cmap'):
    matplotlib.cm.get_cmap = lambda name=None, lut=None: matplotlib.colormaps.get_cmap(name or 'viridis').resampled(lut or 256)

# FreeSurfer aparc order, omitting unknown and corpuscallosum.
DK = '''bankssts caudalanteriorcingulate caudalmiddlefrontal cuneus entorhinal
fusiform inferiorparietal inferiortemporal isthmuscingulate lateraloccipital
lateralorbitofrontal lingual medialorbitofrontal middletemporal parahippocampal
paracentral parsopercularis parsorbitalis parstriangularis pericalcarine postcentral
posteriorcingulate precentral precuneus rostralanteriorcingulate rostralmiddlefrontal
superiorfrontal superiorparietal superiortemporal supramarginal frontalpole
temporalpole transversetemporal insula'''.split()
CORTEX = [h+'_'+r for h in ('lh','rh') for r in DK]
import nibabel as nib
from scipy.ndimage import gaussian_filter, binary_fill_holes, label
from skimage.measure import marching_cubes
import vtk
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
KEYS='ar_l ar_r atr_l atr_r cgc_l cgc_r cgh_l cgh_r cst_l cst_r fma fmi ifo_l ifo_r ilf_l ilf_r mcp ml_l ml_r ptr_l ptr_r slf_l slf_r str_l str_r unc_l unc_r'.split()
BASE='https://www.fmrib.ox.ac.uk/ukbiobank/group_means/ukb/'
NAMES=['TractsSummed_Tracts1-27.nii.gz','T1_T2FLAIR_fMRI.nii.gz']
MASK_URL='https://raw.githubusercontent.com/Washington-University/HCPpipelines/master/global/templates/MNI152_T1_1mm_brain_mask.nii.gz'

def mesh(a,affine,level,step=2):
    vertices,faces,_,_=marching_cubes(a,level=level,step_size=step)
    vertices=nib.affines.apply_affine(affine,vertices)
    pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(vertices,deep=True))
    cells=vtk.vtkCellArray()
    cells.ImportLegacyFormat(numpy_to_vtk(np.c_[np.full(len(faces),3),faces].ravel().astype(np.int64),deep=True,array_type=vtk.VTK_ID_TYPE))
    poly=vtk.vtkPolyData();poly.SetPoints(pts);poly.SetPolys(cells)
    smooth=vtk.vtkWindowedSincPolyDataFilter();smooth.SetInputData(poly);smooth.SetNumberOfIterations(15)
    smooth.SetPassBand(.12);smooth.BoundarySmoothingOff();smooth.NormalizeCoordinatesOn();smooth.Update()
    normals=vtk.vtkPolyDataNormals();normals.SetInputConnection(smooth.GetOutputPort());normals.SplittingOff();normals.Update()
    result=vtk.vtkPolyData();result.DeepCopy(normals.GetOutput());return result

def actor(poly,color,opacity=1):
    mapper=vtk.vtkPolyDataMapper();mapper.SetInputData(poly);mapper.ScalarVisibilityOff()
    a=vtk.vtkActor();a.SetMapper(mapper);p=a.GetProperty();p.SetColor(*color[:3]);p.SetOpacity(opacity)
    p.SetAmbient(.25);p.SetDiffuse(.75);p.SetSpecular(.16);p.SetSpecularPower(20)
    return a

BETA_LIMIT=.02
def render(brain,meshes,rows,direction,size=(1200,1000)):
    win=vtk.vtkRenderWindow();win.SetOffScreenRendering(1);win.SetSize(*size);win.SetMultiSamples(0);win.SetAlphaBitPlanes(1)
    ren=vtk.vtkRenderer();ren.SetBackground(1,1,1);win.AddRenderer(ren)
    ren.SetUseDepthPeeling(1);ren.SetMaximumNumberOfPeels(100);ren.SetOcclusionRatio(.1)
    ren.AddActor(actor(brain,(.76,.79,.82),.09))
    for _,r in rows.iterrows():
        color=TRACT_CMAP(TRACT_NORM(r.beta))
        ren.AddActor(actor(meshes[r.atlas_key],color,.98))
    cam=ren.GetActiveCamera();center=np.array([0,-18,10]);direction=np.asarray(direction,float)
    cam.SetFocalPoint(*center);cam.SetPosition(*(center+direction/np.linalg.norm(direction)*450))
    cam.SetViewUp(*( (0,1,0) if abs(direction[2])>abs(direction[0])+abs(direction[1]) else (0,0,1)))
    cam.ParallelProjectionOn();cam.SetParallelScale(105);ren.ResetCameraClippingRange()
    win.Render();f=vtk.vtkWindowToImageFilter();f.SetInput(win);f.SetInputBufferTypeToRGB();f.ReadFrontBufferOff();f.Update()
    im=f.GetOutput();w,h,_=im.GetDimensions();array=vtk_to_numpy(im.GetPointData().GetScalars()).reshape(h,w,3)[::-1].copy()
    win.Finalize();return array

from enigmatoolbox.plotting import plot_cortical
from enigmatoolbox.utils.parcellation import parcel_to_surface
from nibabel.processing import resample_from_to
from matplotlib.patches import Rectangle
from matplotlib.cm import ScalarMappable
out=project/'analysis/13_individual/mri'
cache=out/'atlas_cache'
cache.mkdir(exist_ok=True)
atlas=tools/'mri_atlases/ukb_tracts27'
df=pd.read_csv(out/'mri_results.csv')
df=df[df.model.eq('primary') & df.family.isin(['ThicknessDK','FA27','MD27'])].copy()
labels={'p20644':'Coffee, no sugar','p20643':'Coffee, sugar','p20735':'Tea, no sugar','p20734':'Tea, sugar','coffee_delta':'Coffee difference','tea_delta':'Tea difference','edu_degree':'University degree','edu_age':'Leaving age'}
assert not df.duplicated(['exposure','family','atlas_key']).any()
assert df.status.eq('ok').all() and len(df)==120*len(labels)
sig=df[df.q_domain<.05]
sig.to_csv(cache/'coloured_regions.csv',index=False)
def limit(x):
    return max(.01,np.ceil(x.beta.abs().max()*1000)/1000)
if '--compose' not in sys.argv:
    for e in labels:
        d=df[(df.exposure==e)&(df.family=='ThicknessDK')].set_index('atlas_key')
        assert len(d)==66 and set(d.index)<=set(CORTEX)
        b=d.beta.where(d.q_domain<.05).reindex(CORTEX).to_numpy(float)
        l=limit(d)
        plot_cortical(array_name=parcel_to_surface(b,'aparc_fsa5',fill=np.nan),surface_name='fsa5',cmap='RdBu_r',
              color_bar=False,color_range=(-l,l),nan_color=(.87,.87,.87,1),size=(1800,410),
              screenshot=True,filename=str(cache/(e+'.png')),transparent_bg=False,interactive=False,offscreen=True)
        print('Cortex',e,flush=True)
    assert [line.split()[0] for line in (atlas/'structureList.source.txt').read_text().splitlines() if line.strip()]==KEYS
    im=nib.load(atlas/NAMES[0]);bg=nib.load(atlas/NAMES[1])
    assert im.shape==(182,218,182,28) and np.allclose(im.affine,bg.affine)
    bm=resample_from_to(nib.load(atlas/'MNI152_T1_1mm_brain_mask.nii.gz'),(bg.shape[:3],bg.affine),order=0)
    mask=(bm.get_fdata()>.5)&(np.asarray(bg.dataobj[...,0])>45)
    labs,n=label(mask);cnt=np.bincount(labs.ravel());cnt[0]=0
    brain=mesh(gaussian_filter((labs==cnt.argmax()).astype(np.float32),1),bg.affine,.5)
    meshes={}
    arr=np.asarray(im.dataobj)
    for i,k in enumerate(KEYS,1):
        if k not in set(sig.atlas_key):continue
        a=arr[...,i].astype(np.float32)
        assert a.max()>1000
        x=nib.affines.apply_affine(im.affine,np.argwhere(a>a.max()*.15)).mean(0)[0]
        assert not (k.endswith('_l') and x>=0 or k.endswith('_r') and x<=0)
        meshes[k]=mesh(gaussian_filter(a,.7),im.affine,1000)
    TRACT_CMAP=plt.get_cmap('RdBu_r')
    for e in labels:
        d=sig[(sig.exposure==e)&(sig.family!='ThicknessDK')]
        l=limit(d)
        TRACT_NORM=TwoSlopeNorm(vmin=-l,vcenter=0,vmax=l)
        for fam in ('FA27','MD27'):
            assert set(df[(df.exposure==e)&(df.family==fam)].atlas_key)==set(KEYS)
            plt.imsave(cache/(e+fam+'.png'),render(brain,meshes,d[d.family==fam],(-1,-.35,.18),size=(780,650)))
        print('Tracts',e,flush=True)
plt.rcParams.update({'font.family':'Arial','pdf.fonttype':42})
fig=plt.figure(figsize=(12,14))
def box(x,y,w,h,fill,edge='none'):
    fig.add_artist(Rectangle((x,y),w,h,transform=fig.transFigure,facecolor=fill,edgecolor=edge,lw=.45,zorder=3))
def text(x,y,s,**kw): fig.text(x,y,s,ha='center',va='center',**kw)
box(.056,.951,.93,.032,'#E3EAF0')
for xx,title in zip([.366,.754,.908],['Cortical thickness','Fractional anisotropy','Mean diffusivity']):
    text(xx,.967,title,fontsize=10)
for i,(e,name) in enumerate(labels.items()):
    y=.951-(i+1)*.113
    co=('#39699E','#328450','#39699E','#328450','#B96B35','#B96B35','#5C5980','#5C5980')[i]
    box(.018,y,.038,.113,co)
    text(.037,y+.0565,name.replace(', ','\n').replace(' difference','\ndifference').replace('University degree','University\ndegree'),rotation=90,fontsize=8.8,color='white',weight='bold')
    for x,w,tag in [(.056,.62,''),(.676,.155,'FA27'),(.831,.155,'MD27')]:
        ax=fig.add_axes([x,y+.025,w,.086]);ax.imshow(plt.imread(cache/(e+tag+'.png')));ax.axis('off')
    for x,ll in [(.366,limit(df[(df.exposure==e)&(df.family=='ThicknessDK')])),(.831,limit(sig[(sig.exposure==e)&(sig.family!='ThicknessDK')]))]:
        ca=fig.add_axes([x-.077,y+.014,.154,.006])
        cb=fig.colorbar(ScalarMappable(norm=Normalize(-ll,ll),cmap='RdBu_r'),cax=ca,orientation='horizontal',ticks=[-ll,0,ll])
        cb.outline.set_visible(False);cb.ax.tick_params(labelsize=7,pad=1,length=0)
    box(.056,y,.93,.113,'none','#828A90')
text(.5,.027,'Primary models   |   MRI SD per predictor SD or degree vs no degree   |   Coloured regions: domain BH q < 0.05   |   Scales vary by row',fontsize=9)
text(.5,.013,'Difference = liking with sugar minus liking without sugar. Cortical parcels and tracts are shown on reference anatomy.',fontsize=8)
for ext in ['pdf','png']: fig.savefig(out/('mri_anatomy.'+ext),dpi=260)
plt.close(fig)
