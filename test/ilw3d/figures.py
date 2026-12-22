"""Static scientific figures from retained numerical evidence, without launching a solver."""
from pathlib import Path
import os
import sys
import math
import numpy as np

assert Path.cwd()==Path(__file__).resolve().parent
out=Path(sys.argv[1])
assert out.parent==Path('.') and out.name not in ('.','..')
out.mkdir()
dest=out/'result'
dest.mkdir()
os.environ.update(MPLCONFIGDIR=str((out/'mpl').resolve()),TMPDIR=str(out.resolve()))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager,FontProperties
from matplotlib.ticker import FixedLocator,NullLocator

font=next((Path(f) for f in ('/System/Library/Fonts/STHeiti Medium.ttc',
            '/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc') if Path(f).is_file()),None)
if font:
    fontManager.addfont(font)
    plt.rcParams['font.family']=[FontProperties(fname=font).get_name(),'DejaVu Sans']
ink,muted,grid='#182D41','#465D70','#DFE7EC'
teal,blue,orange='#007B71','#355BAD','#B45216'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':muted,'ytick.color':muted,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
                     'axes.spines.bottom':False,'axes.axisbelow':True,'xtick.major.size':0,'ytick.major.size':0,
                     'font.size':12,'axes.labelpad':10,'xtick.major.pad':9,'ytick.major.pad':8,'legend.frameon':False})
def setup(title,subtitle):
    fig=plt.figure(figsize=(12,5.75))
    fig.text(.056,.92,title,size=20)
    fig.text(.056,.85,subtitle,size=12,color=muted)
    return fig

def finish(fig,name):
    fig.savefig(dest/name,dpi=145,facecolor='white')
    plt.close(fig)

source=Path('kernels.txt').read_text()
def curve(path,kind):
    text=source.split(path+'/result/metrics.txt\n')[1].split('\n\n')[0]
    data=[s.split() for s in text.splitlines() if s.startswith('bound sphere '+str(kind)+' r 5 ')]
    assert len(data)==5
    return np.array([float(d[-1]) for d in data])
fig=setup('五阶壁面重构的局部黏性残差','首个流体点  /  六面 Central6 通量散度  /  动量和能量最大绝对误差  /  无量纲')
ax=fig.add_axes([.09,.19,.55,.57])
ax.set_yscale('log')
ax.set_ylim(5.e-11,1.e-2)
ax.set_yticks(10.**np.arange(-10,-1))
ax.yaxis.set_minor_locator(NullLocator())
ax.set_xticks(range(5),['0.04','0.02','0.01','0.005','0.0025'])
ax.set_xlabel('网格间距 h  （每次减半）')
ax.grid(axis='y',color=grid)
ax.plot(range(5),.00013/32.**np.arange(5),'--',color=muted,linewidth=1.5)
ax.text(.18,1.3e-6,'参考斜率 5',color=muted,fontsize=11)
fig.text(.70,.71,'末次减半的实测阶数',size=13,color=muted)
for i,(kind,tag,name,c,marker) in enumerate([(0,'bound','平壁',blue,'o'),(1,'bound','球面',teal,'s'),(1,'translated','平移球面',orange,'x')]):
    yy=curve('finalKernels/'+tag,kind)
    ax.plot(range(5),yy,color=c,lw=2 if i<2 else 1.4,ls='-' if i<2 else ':',marker=marker,
            markersize=[11,7,8][i],mec=c,mfc='white',mew=1.8)
    y=.605-.105*i
    ax.plot([.7],[y+.008],color=c,marker=marker,ms=9,mfc='white',mew=2,transform=fig.transFigure,clip_on=False)
    fig.text(.723,y,name,color=c,size=14)
    fig.text(.93,y,f'{math.log2(yy[-2]/yy[-1]):.3f}',color=c,size=15,ha='right')
fig.text(.70,.26,'三条曲线在细网格上接近重合。',size=11,color=muted)
fig.text(.70,.20,'虚线每细化一级下降 32 倍。',size=11,color=muted)
finish(fig,'stencil.png')

source=Path('frames.txt').read_text()
def frames(case):
    block=source.split('\nfinalOpen/'+case+'\n')[1].split('\nfinal')[0].splitlines()[1:]
    return np.array([[float(x) for x in s.split()] for s in block if s])
fig=setup('平均背压与正入射脉冲的返回波','两个独立的直通道对照  /  目标压力 100000 Pa  /  两端使用相同的重构方法')
ax=fig.add_axes([.09,.19,.37,.49])
ax.set_yscale('log')
ax.set_ylim(4,1600)
ax.set_yticks([5,10,30,100,300,1000],['5','10','30','100','300','1000'])
ax.yaxis.set_minor_locator(NullLocator())
ax.set_xlim(-.01,.79)
ax.grid(axis='y',color=grid)
ax.set_xlabel('时间  （ms）')
fig.text(.055,.74,'出口均压高出目标的数值  （Pa）',size=14)
for name,c,m,label in [('biasFree',muted,None,'未反馈'),('bias',blue,'o','Linear'),('biasILW',teal,'x','ILW5')]:
    v=frames(name)
    ax.plot(1e3*v[:,0],v[:,17]-100000.,color=c,lw=1.6,marker=m,ms=6,mfc='white',mew=1.5,label=label,
            ls='--' if not m else '-' if m=='o' else ':')
ax.legend(fontsize=10,ncol=3,loc='lower left',columnspacing=.9,handletextpad=.45,bbox_to_anchor=(-.08,-.36))
ax=fig.add_axes([.689,.19,.237,.49])
fig.text(.54,.74,'返回窗口的最大压差  （Pa）',size=14)
ax.set_xscale('log')
ax.set_xlim(.17,230)
ax.set_xticks([.2,1,10,100],['0.2','1','10','100'])
ax.xaxis.set_minor_locator(NullLocator())
ax.set_ylim(-.5,4.5)
ax.grid(axis='x',color=grid)
ax.set_xlabel('1.75 至 2.60 ms 的 4 帧峰值')
ax.set_yticks([4,3,2,1,0],['逐点静压','Linear 加反馈','ILW5 加反馈','Linear','ILW5'])
for i,(name,c) in enumerate([('static',muted),('meanPulse',blue),('meanPulseILW',teal),('outgoing',blue),('outgoingILW',teal)]):
    v=frames(name)
    values=v[(v[:,0]>.00175)&(v[:,0]<.0026),20]
    assert len(values)==4
    peak=max(values)
    ax.plot(peak,4-i,'s' if i in (1,2) else 'o',color=c,ms=9)
    ax.annotate(f'{peak:.3f}',(peak,4-i),xytext=(10,0),textcoords='offset points',va='center',color=c,size=11)
fig.text(.54,.043,'偏压组弛豫时间 0.15 ms，脉冲组 5 ms。',size=11,color=muted)
finish(fig,'outlet.png')
