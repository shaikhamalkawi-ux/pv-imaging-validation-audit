"""Figure-only audit updates. Numerical sources are P12 / R244 ledgers and locked supplementary tables. No new fits."""
from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image
R=Path(__file__).resolve().parent.parent; D=R/'audit/inputs'; F=R/'figures'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.titleweight':'bold','axes.labelsize':9,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#667785','savefig.facecolor':'white'})
blue='#205b79'; orange='#b85e2a'; gray='#a0aeb8'; dark='#283642'; teal='#187b79'; light='#e6edf2'; violet='#7867a2'
def save(fig,name):fig.savefig(F/name,dpi=300,bbox_inches='tight',pad_inches=.06);plt.close(fig)
# Fig 1: P11 S6, Table S10. Four mutually exclusive categories, not independent observations.
counts=np.array([[476,13,17,21],[27,8,6,0]]); assert (counts.sum(1)==[527,41]).all();assert (counts[:,2:].sum(1)==[38,6]).all();assert (counts[:,1:].sum(1)==[51,14]).all()
pd.DataFrame(counts,index=['ELPVPower','UCF'],columns=['correct','wrong_neither','wrong_MSE_only','wrong_both']).to_csv(D/'assignment_count_crosswalk.csv')
fig=plt.figure(figsize=(6.4,3.75));gs=fig.add_gridspec(2,2,height_ratios=[1,1.05],hspace=.85,wspace=.40)
for j,(title,I,P) in enumerate([('Overlap',(0,4),(2,6)),('Disjoint',(0,2),(4,6))]):
 ax=fig.add_subplot(gs[0,j]);a,b=I;c,d=P;ov=max(0,min(b,d)-max(a,c));mse=(b-a)*(d-c)
 ax.set_title(('(a) ' if j==0 else '(b) ')+title,loc='left');ax.hlines(1,a,b,color=blue,lw=3);ax.scatter([a,b],[1,1],color=blue,s=20);ax.hlines(0,c,d,color=orange,lw=3);ax.scatter([c,d],[0,0],color=orange,s=20)
 if ov:ax.axvspan(max(a,c),min(b,d),color=blue,alpha=.11)
 ax.set_xlim(-.25,6.25);ax.set_ylim(-.45,1.45);ax.set_yticks([0,1],['Predicted','Measured'] if j==0 else ['','']);ax.set_xticks(range(7));ax.set_xlabel(f'Extra MAE = {ov}; extra MSE = {mse}');ax.grid(axis='x',color=light);ax.set_axisbelow(True)
ax=fig.add_subplot(gs[1,:]);ax.set_title('(c) Wrong ordering can be invisible to one or both losses',loc='left');names=['ELPVPower (527)','UCF (41)'];left=np.zeros(2)
cols=[blue,gray,violet,orange];labels=['Correct order','Wrong: neither penalty','Wrong: MSE only','Wrong: both penalties']
for k,(col,label) in enumerate(zip(cols,labels)):
 w=100*counts[:,k]/counts.sum(1);ax.barh(names,w,left=left,color=col,height=.38,label=label)
 for i in range(2):
  if counts[i,k]:ax.text(left[i]+w[i]/2,i,str(counts[i,k]),va='center',ha='center',color=dark if k==1 else 'white',fontsize=7.1 if w[i]<4 else 8.1)
 left+=w
ax.invert_yaxis();ax.set_xlim(0,100);ax.set_xlabel('Share of evaluated pair occurrences (%)');ax.legend(loc='upper center',bbox_to_anchor=(.5,-.42),ncol=2,frameon=False,fontsize=8,handlelength=1.2,columnspacing=1.5)
save(fig,'Figure_01_assignment_geometry.pdf')
# Fig 9: explicit metric scales and arrows; keep all six values and highlight, no composite score.
z=pd.read_csv(D/'infinity_loss_readback.csv');order=[('full_raw','ExtraTrees'),('center80_raw','ExtraTrees'),('full_normalized','ExtraTrees'),('full_raw','Ridge_10'),('center80_raw','Ridge_10'),('full_normalized','Ridge_10')];z=z.set_index(['representation','model']).loc[order].reset_index();assert len(z)==6
labels=['Extra Trees | full','Extra Trees | crop','Extra Trees | normalized','Ridge | full','Ridge | crop','Ridge | normalized'];y=np.arange(6)
fig,axs=plt.subplots(2,2,figsize=(6.65,5.0));fig.subplots_adjust(left=.27,right=.98,top=.92,bottom=.16,wspace=.25,hspace=.60)
for ax,key,title,unit in zip(axs.flat,['ordered_MAE','own_assigned_MAE','fixed_N_MAE_regret','fixed_N_MSE_regret'],['(a) Unordered magnitude MAE','(b) Own-endpoint assigned MAE','(c) Fixed-N MAE regret','(d) Fixed-N MSE regret'],['pp','pp','pp','pp²']):
 n=z[key+'_N'].to_numpy();rc=z[key+'_RC'].to_numpy();ax.axhspan(.55,1.45,color='#f4e8d6',alpha=.8)
 for i,(a,b) in enumerate(zip(n,rc)):
  ax.plot([a,b],[i,i],color=teal if b<a else orange,lw=1.6,zorder=2);ax.scatter(a,i,marker='o',s=30,facecolor='white',edgecolor=blue,lw=1.1,zorder=3);ax.scatter(b,i,marker='s',s=25,color=dark,zorder=4)
 ax.set_yticks(y,labels if ax in [axs[0,0],axs[1,0]] else ['']*6);ax.set_ylim(5.6,-.6);ax.set_xlim(left=0);ax.set_title(title,loc='left',fontsize=9.0);ax.set_xlabel(unit+' (lower is better)');ax.grid(axis='x',color=light);ax.set_axisbelow(True);ax.tick_params(axis='y',length=0)
 # exact highlighted values in caption-like panel subline, separate from data points
 fmt='.3f' if key in ['ordered_MAE','own_assigned_MAE'] else '.6f';ax.text(.02,-.34,f'Crop, Extra Trees: {n[1]:{fmt}} → {rc[1]:{fmt}}',transform=ax.transAxes,fontsize=7.4,ha='left')
fig.legend(handles=[Line2D([0],[0],marker='o',color='none',markerfacecolor='white',markeredgecolor=blue,label='N: without EL'),Line2D([0],[0],marker='s',color='none',markerfacecolor=dark,markeredgecolor=dark,label='RC: with EL'),Line2D([0],[0],color=teal,label='Lower'),Line2D([0],[0],color=orange,label='Higher')],loc='lower center',bbox_to_anchor=(.5,.005),ncol=4,frameon=False,fontsize=8)
save(fig,'Figure_P12_infinity_all_metrics.pdf')
# Fig 12: replace metric cards with the exact reconstructed final prediction/interval/measurement set.
a=pd.read_csv(D/'precision_requirements.csv');a=a[(a['mode']=='metadata')&(a.tau_W_slot==1)&a.informative];assert len(a)==15
b=pd.read_csv(D/'sandia_stress_table.csv');c=pd.read_csv(D/'sandia_failure_trajectory.csv');c=c[c.step==5].sort_values(['selected','estimate_W','module_id']).reset_index(drop=True);assert len(c)==23 and c.selected.sum()==5 and c.oracle.sum()==5 and (~c.covered).sum()==5 and (c.selected==~c.covered).all() and (c.selected==(c['mode']=='low')).all();assert not (c.selected&c.oracle).any()
fig=plt.figure(figsize=(6.6,5.8));gs=fig.add_gridspec(2,2,height_ratios=[1.38,1.2],hspace=.98,wspace=.38);ax=fig.add_subplot(gs[0,0]);i=0
for group in ['module_grouped','make_grouped']:
 t=a[a.protocol==group].sort_values('largest_uniform_radius_W');x=np.arange(i,i+len(t));i+=len(t)
 ax.vlines(x,t.largest_uniform_radius_W,t.inner_max_radius_W,color='#c3cdd5',lw=.9);ax.scatter(x,t.largest_uniform_radius_W,marker='o',c=blue,s=19,zorder=3);ax.scatter(x,t.inner_q90_radius_W,marker='^',c=orange,s=23,zorder=3);ax.scatter(x,t.inner_max_radius_W,marker='s',c=dark,s=19,zorder=3)
ax.axvline(4.5,ls='--',lw=.7,color=gray);ax.set_yscale('log');ax.set_xticks([2,9.5],['Module\n5 batches','Make\n10 batches']);ax.set_ylabel('Absolute error radius (W)');ax.set_title('(a) Accuracy needed for 1 W/slot',loc='left',fontsize=9.2);ax.grid(axis='y',color=light,which='major');ax.legend(handles=[Line2D([0],[0],marker='o',color='none',markerfacecolor=blue,markeredgecolor=blue,label='Required limit'),Line2D([0],[0],marker='^',color='none',markerfacecolor=orange,markeredgecolor=orange,label='Inner 90th percentile'),Line2D([0],[0],marker='s',color='none',markerfacecolor=dark,markeredgecolor=dark,label='Inner maximum')],loc='upper left',bbox_to_anchor=(0,-.29),frameon=False,fontsize=7.4)
ax=fig.add_subplot(gs[0,1]);names=['Reference-aware metadata','Width-gated, low first','Witness, low first'];t=b.set_index('policy').loc[names];x=np.arange(3);w=.36
for off,group,col,label in [(-w/2,'module',blue,'Module holdout'),(w/2,'make',orange,'Make holdout')]:
 bars=ax.bar(x+off,t['R_'+group],width=w,color=col,label=label)
 for rect,nn in zip(bars,t['I_'+group]):ax.text(rect.get_x()+rect.get_width()/2,rect.get_height()+.1,str(nn),ha='center',fontsize=8)
ax.set_xticks(x,['No EL','Width-gated','Ungated']);ax.set_ylim(0,5);ax.set_ylabel('Observed regret (W/slot)');ax.set_title('(b) Regret and image count',loc='left',fontsize=9.2);ax.legend(loc='upper left',frameon=False,fontsize=7.5);ax.grid(axis='y',color=light);ax.set_axisbelow(True);ax.text(.5,-.24,'Numbers above bars: image inputs',ha='center',transform=ax.transAxes,fontsize=7.5)
ax=fig.add_subplot(gs[1,:]);x=np.arange(23);ax.axvspan(17.5,22.5,color='#f6e9df',zorder=0)
ax.vlines(x,c.lower_W,c.upper_W,color=np.where(c.selected,orange,gray),lw=2,alpha=.95);ax.scatter(x,c.estimate_W,marker='_',s=38,color=dark,zorder=3);ax.scatter(x[c.covered & ~c.oracle],c.loc[c.covered & ~c.oracle,'truth_W'],marker='o',s=15,c=blue,zorder=4);ax.scatter(x[c.oracle],c.loc[c.oracle,'truth_W'],marker='D',s=30,c=teal,zorder=5);ax.scatter(x[~c.covered],c.loc[~c.covered,'truth_W'],marker='x',s=38,c=orange,zorder=5)
ax.set_xlim(-.6,22.6);ax.set_ylim(-24,82);ax.set_ylabel('Signed deficit (W)');ax.set_title('(c) Final make-12 intervals and measured deficits (23 modules)',loc='left',fontsize=9.3);ax.set_xticks([8.5,20],['18 metadata-only modules','5 selected, low EL']);ax.grid(axis='y',color=light);ax.set_axisbelow(True);ax.text(.015,.98,'Bound 0; observed regret 3.006 W/slot\n18/23 covered; 0/5 top slots matched',transform=ax.transAxes,va='top',ha='left',fontsize=8.1,bbox=dict(fc='white',ec='none',alpha=.95))
handles=[Line2D([0],[0],color=gray,lw=2,label='Final interval'),Line2D([0],[0],marker='_',color=dark,ls='none',label='Estimate'),Line2D([0],[0],marker='o',color=blue,ls='none',label='Measured, covered'),Line2D([0],[0],marker='D',color=teal,ls='none',label='Measured top 5'),Line2D([0],[0],marker='x',color=orange,ls='none',label='Measured, outside')];ax.legend(handles=handles,loc='upper center',bbox_to_anchor=(.5,-.22),frameon=False,ncol=3,fontsize=7.1,columnspacing=1.0,handlelength=1.2)
save(fig,'Figure_S02_inspection_precision.pdf')
# Fig S7: one image, four archived predictions, AND all 855-observation aggregate on a separate axis.
y=1.8525;pred=[1.955683,2.056463,2.127326,2.044585];v=np.abs(np.array(pred)-y);assert np.allclose(v,[.103183,.203963,.274826,.192085]);agg=np.array([.182945,.236292,.263517,.239928]);assert (v[1]>v[0]) and (v[3]<v[2]) and (agg[1]>agg[0]) and (agg[3]<agg[2]);pd.DataFrame({'scope':['case']*4+['aggregate']*4,'context':['known','known','withheld','withheld']*2,'EL':[False,True]*4,'MAE_or_absolute_error':[*v,*agg]}).to_csv(D/'mateo_context_plot_values.csv',index=False)
im=np.asarray(Image.open(D/'P2C7.5S6.tiff'));assert im.shape==(400,400) and im.dtype==np.uint16
fig=plt.figure(figsize=(6.6,3.35));fig.subplots_adjust(left=.025,right=.985,top=.88,bottom=.26);gs=fig.add_gridspec(1,3,width_ratios=[1,1.22,1.22],wspace=.49);ax=fig.add_subplot(gs[0,0]);ax.imshow(im,cmap='gray',vmin=0,vmax=65535);ax.axis('off');ax.set_title('(a) P2C7.5S6\nCell label 2, mask 6',fontsize=9);ax.text(.5,-.15,'Measured: 1.8525\nsource power units',ha='center',va='top',transform=ax.transAxes,fontsize=8)
for j,(vals,title) in enumerate([(v,'(b) Selected case'),(agg,'(c) All 855 observations')],1):
 ax=fig.add_subplot(gs[0,j]);x=np.arange(2);w=.35
 for off,vs,col,label in [(-w/2,vals[::2],blue,'No EL'),(w/2,vals[1::2],orange,'With EL')]:
  bars=ax.bar(x+off,vs,w,color=col,label=label)
  for rect,n in zip(bars,vs):ax.text(rect.get_x()+rect.get_width()/2,n+.008,f'{n:.3f}',ha='center',fontsize=7.6)
 ax.set_ylim(0,.34);ax.set_xticks(x,['Mask\nsupplied','Mask\nwithheld']);ax.set_ylabel('Absolute error' if j==1 else 'Equal-label MAE');ax.set_title(title,fontsize=9);ax.grid(axis='y',color=light);ax.set_axisbelow(True)
fig.legend(handles=[Patch(color=blue,label='No EL'),Patch(color=orange,label='With EL')],loc='lower center',bbox_to_anchor=(.64,.005),ncol=2,frameon=False,fontsize=8)
save(fig,'Figure_S08_mateo_context_effect.pdf')
print('PASS: four figures rebuilt; original physical image and all science retained.')
