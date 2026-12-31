from pathlib import Path
import json, math, os
os.chdir(Path(__file__).resolve().parent)
import pandas as pd, matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Wedge,Patch
from matplotlib.transforms import Bbox
from matplotlib.textpath import TextToPath
d=json.load(open('aggregate.json'))
A=pd.DataFrame(d['atlas']);B=pd.DataFrame(d['ici'])
A.to_csv('atlas_site_audit.tsv',sep='\t',index=False)
B.to_csv('ici_harmonization.tsv',sep='\t',index=False)
A['cancer']=A.oncotree.replace({'CCRCC':'ccRCC','COADREAD':'CRC'})
cfg=json.load(open('style.json'))
for w in ['normal','bold']:fm.findfont(fm.FontProperties(family='Arial',weight=w),fallback_to_default=False)
mpl.rcParams.update({'font.family':'Arial','font.size':cfg['size'],'pdf.fonttype':42,'svg.fonttype':'none','text.color':'#23313C','svg.hashsalt':'radial31'})
for df,key,name in [(A,'origin','01A_Atlas_radial_composition'),(B,'response','01B_ICI_radial_composition')]:
 colors=cfg[key]
 x=df.pivot_table(index='cancer',columns=key,values='n',aggfunc='sum',fill_value=0).reindex(columns=colors,fill_value=0).astype(int)
 x['n']=x.sum(axis=1);x=x.sort_values('n',ascending=False,kind='stable')
 assert x.n.sum()==df.n.sum()
 x.to_csv(name+'.tsv',sep='\t')
 fig=plt.figure(figsize=(8,8),dpi=144);ax=fig.add_axes([0,0,1,1],xlim=(-288,288),ylim=(-288,288),aspect='equal');ax.axis('off')
 r=cfg['radius_pt'];base=r*cfg['hole'];scale=(r-base)/x.n.max();step=360/len(x);half=step*cfg['fill']/2
 items=[];labels=[]
 for i,(c,row) in enumerate(x.iterrows()):
  angle=90-step*i;t=math.radians(angle);v=math.cos(t);w=math.sin(t);lo=base
  for k,col in colors.items():
   if not row[k]:continue
   width=scale*row[k];lo+=width
   items.append(ax.add_patch(Wedge((0,0),lo,angle-half,angle+half,width=width,facecolor=col,edgecolor='white',lw=cfg['line_pt'])))
  if key=='origin':
   rot=90 if angle==90 else (angle+90)%180-90
   direction=1 if math.cos(math.radians(angle-rot))>0 else -1
   offset=lo+4
   for string,weight,ink in [(c,'bold','#24313D'),('n='+str(row.n),'normal','#485968')]:
    prop=fm.FontProperties(family='Arial',size=cfg['size'],weight=weight)
    length=TextToPath().get_text_width_height_descent(string,prop,False)[0]
    dist=offset+length/2
    labels.append(ax.text(v*dist,w*dist,string,ha='center',va='center',rotation=rot,fontproperties=prop,color=ink))
    offset+=length+3.2
  else:
   dist=lo+6+abs(w)*8
   align='center' if abs(v)<.25 else ('left' if v>0 else 'right')
   for j,string in enumerate([c,'n='+str(row.n)]):
    labels.append(ax.text(v*dist,w*dist+5-j*10,string,ha=align,va='center',weight=['bold','normal'][j],color=['#24313D','#485968'][j]))
 items+=labels
 fig.canvas.draw()
 def bounds():return Bbox.union([o.get_window_extent(fig.canvas.get_renderer()) for o in items]).transformed(ax.transData.inverted())
 b=bounds()
 legend=ax.legend(handles=[Patch(color=colors[k],label=k,lw=0) for k in colors if x[k].sum()],loc='upper center',bbox_to_anchor=((b.x0+b.x1)/2,b.y0-13),bbox_transform=ax.transData,ncol=4,frameon=False,handlelength=1,handletextpad=.5,columnspacing=1.6,borderaxespad=0,borderpad=0)
 items.append(legend);fig.canvas.draw();b=bounds().padded(8).transformed(ax.transData).transformed(fig.dpi_scale_trans.inverted())
 for ext in ['pdf','svg','png']:fig.savefig(name+'.'+ext,dpi=600,bbox_inches=b,facecolor='white')
 print(name,len(x),x.sum().to_dict(),b.width*25.4,b.height*25.4)
 plt.close(fig)
