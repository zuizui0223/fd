import matplotlib.pyplot as plt, numpy as np,pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib as mpl
mpl.rcParams.update({'pdf.fonttype':42,'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'xtick.major.size':0,'ytick.major.size':0,'font.family':'DejaVu Sans'})
N='#16344b';T='#007970';R='#b04c23';G='#536674'
mpl.rcParams.update({'text.color':N,'xtick.color':G,'ytick.color':N,'axes.labelcolor':N})
book=PdfPages('FD_Figures.pdf')
def start(n,title,h=5.6):
 global f,num
 num=n;f=plt.figure(figsize=(8.6,h))
 f.text(.04,.935,str(n).zfill(2),size=14,color=T,weight='bold')
 f.text(.105,.935,title,size=14,weight='bold')
def lab(x,y,s):f.text(x,y,s,size=11,weight='bold')
def end(note):
 f.text(.04,.024,note,size=9,color=G)
 f.savefig('figures/Figure_%d.pdf'%num);book.savefig(f);plt.close(f)
def axis(pos,labs,lim,ticks,xlab):
 a=f.add_axes(pos);a.set(xlim=lim,xticks=ticks,yticks=range(len(labs)),yticklabels=labs,ylim=(len(labs)-.45,-.55),xlabel=xlab)
 a.grid(axis='x',color='#e0e6e9');a.set_axisbelow(True)
 if lim[0]<=0:a.axvline(0,c='#9bacb7',lw=1)
 return a
def dot(a,i,x,l=None,h=None,c=T):
 if l!=None:a.plot([l,h],[i,i],lw=2,c=c)
 a.scatter(x,i,s=50,c=c,edgecolors='white',lw=.7,zorder=4)
start(1,'Matching the same plants across sites')
for j in range(2):
 x=.04+.49*j
 lab(x,.818,['A   Recorded pairing','B   Exchanged pairing'][j])
 a=f.add_axes([x,.50,.415,.275]);a.set(xlim=(0,1),ylim=(0,1));a.axis('off')
 for k,X in enumerate([.18,.82]):
  a.text(X,.89,'Site '+str(k+1),ha='center',color=G)
  for i,Y in enumerate([.61,.20]):
   a.text(X,Y,'Plant '+('AB'[i]),ha='center',va='center',weight='bold',color=[T,R][i],bbox=dict(boxstyle='round,pad=.42',fc=['#e1f2ee','#fceae0'][i],ec='none'))
 for i,Y in enumerate([.61,.20]):a.plot([.29,.71],[Y,[.61,.20][i^j]],color=N,lw=1.6,ls=['-','--'][j],zorder=-1)
lab(.04,.442,'C   Mean distance between the bee species on paired plants')
a=axis([.22,.164,.71,.234],['Recorded','Exchanged'],(0,.84),[0,.2,.4,.6,.8],'Mean absolute difference in log₂ ITD')
for i,x in enumerate([.558,.694]):
 a.barh(i,x,height=.48,color=[T,N][i]);a.text(x+.014,i,str(x),va='center',weight='bold')
end('Each plant label represents its set of bees after shared species were removed. The four sets stay fixed.')
d=pd.read_csv('FD_18_surveys.csv').sort_values('difference',ascending=False)
assert len(d)==18 and d.matched_contexts.sum()==909
start(2,'The match depends on the alternative plant',8)
lab(.04,.86,'A   Reduction in distance when plant identities match')
a=axis([.305,.682,.61,.15],['All pairs','Different genera','Same genus'],(-8,37),[-5,0,10,20,30],'Reduction relative to exchanged pairs (%)')
for i,(x,l,h) in enumerate([(19.6,13.8,25.6),(20.1,14.1,26.5),(.2,-5,6.1)]):
 dot(a,i,x,l,h,[N,T,R][i]);a.text(h+1,i,f'{x:.1f}%',va='center')
lab(.04,.582,'B   Difference in matching gain within the same focal context')
a=axis([.305,.133,.605,.408],['Survey '+s.split('_')[0] for s in d.study_id]+['Pooled estimate'],(-.15,.575),[-.1,0,.1,.2,.3,.4,.5],'Different genus minus same genus (log₂ ITD units)')
a.tick_params(axis='y',labelsize=8.7)
for i,r in enumerate(d.itertuples()):
 a.plot([0,r.difference],[i,i],color='#8aa4b0');a.scatter(r.difference,i,c=T if r.difference>0 else R,s=24,zorder=3)
 a.text(.59,i,str(r.matched_contexts),va='center',size=8.5,ha='center')
a.text(.59,-1,'Contexts',ha='center',size=8.5);a.text(.59,18,'909',ha='center',va='center',weight='bold',size=9)
a.axhline(17.5,c=G,lw=.6);dot(a,18,d.difference.mean(),.033728,.159766,N)
end('A uses all 23,633 quartets. B uses 909 matched contexts in 18 equally weighted surveys. Bars show 95% intervals.')
start(3,'How much of the match survives within-genus exchange?',6.7)
lab(.04,.844,'A   Bee sizes reassigned among species in the same genus')
a=axis([.325,.605,.61,.20],['Observed','Genus expectation','Residual'],(-.05,.19),[-.05,0,.05,.10,.15],'Matching gain (log₂ ITD units)')
for i,x in enumerate([.136224,.127285,.008939]):
 if i<2:a.barh(i,x,height=.45,color=[N,T][i])
 else:dot(a,i,x,-.029378,.044471,R)
 a.text(max(.05,x+.006),i,f'{x:.4f}',va='center')
lab(.04,.482,'B   One bee genus removed at a time')
z=pd.read_csv('deletions.csv').sort_values('gain')
a=axis([.325,.146,.61,.28],[],(.065,.185),[.08,.10,.12,.14,.16,.18],'Matching gain after deletion (log₂ ITD units)')
a.set_ylim(-4,56);a.axvline(.136224,color=N,ls='--',lw=1)
for i,r in enumerate(z.itertuples()):
 a.scatter(r.gain,i,c=R if r.excluded=='Bombus' else T,s=21)
 if r.excluded in ['Bombus','Lasioglossum','Apis']:
  a.text(r.gain,i+3.6 if i!=51 else i-6,r.excluded,style='italic',ha='center',size=9)
a.set_yticks([0,24,51],['1','25','52']);a.set_ylabel('Rank by gain')
end('The residual bar shows crossed sensitivity. The dashed line marks the observed gain with all 52 genera.')
start(4,'Similar sizes and shared vulnerability',6.1)
lab(.04,.833,'A   Distance to the nearest surviving bee species')
a=axis([.36,.604,.56,.196],['Observed links','Genus counts fixed','Degrees fixed'],(0,.6),[0,.1,.2,.3,.4,.5],'Mean gap (log₂ ITD units)')
for i,x in enumerate([.363891,.367673,.466249]):
 a.barh(i,x,height=.49,color=[T,'#6aa8a1',N][i]);a.text(x+.01,i,f'{x:.3f}',va='center')
lab(.04,.46,'B   Probability that a plant loses all recorded visitors')
a=axis([.36,.164,.56,.25],['Independent loss','Genus loss · degrees fixed','Genus loss · observed links'],(0,38),[0,10,20,30],'Complete loss (%)')
for i,x in enumerate([15.8,26.4,29.3]):
 a.barh(i,x,height=.44,color=[N,'#cb957c',R][i]);a.text(x+.65,i,f'{x:.1f}%',va='center')
end('A assumes loss of one bee and 50% loss risk for each other species. B sets all marginal risks to 50%.')
book.close()
