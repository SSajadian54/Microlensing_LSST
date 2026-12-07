##Elahi be omid to 
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib import rcParams
from matplotlib.figure import Figure
#from IPython.display import display, Math
import math
import pylab
from matplotlib import cm
from matplotlib import colors
from matplotlib import gridspec
import matplotlib.gridspec as gridspec
from matplotlib.ticker import FormatStrFormatter
from matplotlib.ticker import (MultipleLocator, FormatStrFormatter, AutoMinorLocator)
import pandas as pd 
import seaborn as sns
cmap=plt.get_cmap('viridis')
mpl.rc('font',**{'family':'serif','serif':['Palatino']})
mpl.rc('text', usetex=True)
mpl.rcParams['axes.labelsize'] = 20
mpl.rcParams['xtick.labelsize'] = 20
mpl.rcParams['ytick.labelsize'] = 20
mpl.rcParams['axes.titlesize'] = 20
mpl.rcParams["font.size"] = 11.5
mpl.rcParams["font.family"] = "sans-serif"
mpl.rcParams["font.sans-serif"] = ["Computer Modern Sans"]
mpl.rcParams["text.usetex"] = True
mpl.rcParams["text.latex.preamble"] = r"\usepackage{cmbright}"
mpl.rcParams['text.usetex'] = True
from scipy.interpolate import make_interp_spline, BSpline
import warnings
warnings.filterwarnings("ignore")

from matplotlib import cm
from matplotlib import colors
cm=colors.ListedColormap(['purple', 'blue', 'darkgreen','yellowgreen', 'orange', 'red', 'k', 'c','m','olive', 'navy', 'pink'])



#############################################################################################################


tit=['Counter', 'Flag_lensing', 'N_longitude', 'N_latitude', 'latitude', 'longitude', 'right_ascention', 'declination', 
    'struc_lens', 'Lens_mass', 'Lens_distance', 'lens_velocity', 'struct_source', 'source_mass','source_dsitance', 'source_velosity', 'logT', 'cl', 'Rstar', 'age',
    'tE(days)', 'RE/AU', 't0', 'murel(mas/days)', 'Vt', 'u0', 'opt*1e6',  'teta_E(mas)', 'pi_E', 'Ro_star', 'FWHM(days)', 
    'Mab_*(u-band)','Mab_*(g-band)','Mab_*(r-band)','Mab_*(i-band)','Mab_*(z_band)', 'Mab_*(y-band)',
    'Map_*(u-band)','Map_*(g-band)','Map_*(r-band)', 'Map_*(i-band)','Map_*(z-band)', 'Map_*(y-band)', 
    'mag_base(u-band)', 'mag_base(g_band)','mag_base(r-band)','mag_base(i-band)','mag_base(z-band)',
    'mag_base(y-band)',
    'blend[u-band]','blend[g-band]','blend[r-band]','blend[i-band]','blend[z-band]','blend[y-band]' ,
    'Extinction[u-band]','Extinction[g-band]', 'Extinction[r-band]', 'Extinction[i-band]','Extinction[z-band]','Extinction[y-band]',
    'nsbl[u-band]','nsbl[g-band]','nsbl[r-band]','nsbl[i-band]','nsbl[z-band]', 'nsbl[y-band]', 
    'N_data','dchiLN', 'Rostart','Nstart','deltao' , 'murel1', 'murel2', 
    'xi', 'detectF[u]','detectF[g]','detectF[r]','detectF[i]', 
    'detectF[z]','detectF[y]', 'ErtE', 'Erfb', 'ErpiE', 'ErtetE','Erml', 'Erdl', 'Ermul', 'Ermus', 'Erros' ,
    'catg', 'errM', 'errA', 'Mi1', 'Mi2', 'sepa', 'dchiPN', 'dchiAN', 'npeak', 'mus1', 'mus2',  'mul1', 'mul2', 'errMag']



#########################################################################################################################3


nam4=[r"$Mass$",r"$Distance$", r"$\log_{10}[T]$", r"$CL$", r"$Rstar$", r"$Age$", r"$u$",r"$g$",r"$r$",r"$i$",r"$z$",r"$y$"]

pd.options.display.precision = 3
df= pd.read_csv("./files/lc/MONTsave.dat",sep=" ",skipinitialspace=True,header=None,usecols=[13,14,16,17,18,19,31,32,33,34,35,36],names=nam4)
corrM = df.corr()
fig, ax = plt.subplots(figsize=(10,8))
corrM.style.background_gradient(cmap='coolwarm').format(precision=4)
df.style.format("{:.3f}")
ax=sns.heatmap(corrM, annot=True, xticklabels=nam4, yticklabels=nam4, annot_kws={"size":13.5},square=True,linewidth=1.0, cbar_kws={"shrink":.99}, linecolor="k",fmt=".3f", cbar=True, vmax=1, vmin=-1, center=0.0, robust=True)#ax=None,
cbar=ax.collections[0].colorbar
cbar.ax.tick_params(labelsize=17.5, pad=0.0)
plt.xticks(rotation=35,horizontalalignment='right',fontweight='light', fontsize=15)
plt.yticks(rotation=0, horizontalalignment='right',fontweight='light', fontsize=15)
plt.title(r"$\rm{Correlation}~\rm{Matrix}$", fontsize=17)
pd.set_option('display.precision', 3)
fig.tight_layout()
plt.savefig("./files/Lensing/CorrelationThinD.jpg",dpi=200)
print("**** Correlation matrix was calculated ******** ")

#########################################################################################################################3

f0=open("./files/lc/MONTsave.dat","r")
nw=int(sum(1 for line in f0))
par=np.zeros((nw , 104))
par =np.loadtxt("./files/lc/MONTsave.dat") 

det=np.zeros((nw,104))
k1=int(0)
for i in range(nw): 
    if(par[i,1]==1):  
        det[k1,:]=par[i,:]
        k1=k1+1
      
print(nw, k1, k1*100.0/nw, det[:k1,0]  , det[0,0] )
par[:,20]=np.log10(par[:,20])
par[:,29]=np.log10(par[:,29])
det[:k1,20]=np.log10(det[:k1,20])
det[:k1,29]=np.log10(det[:k1,29])
for i in range(104):
    plt.clf()
    plt.clf()
    fig=plt.figure(figsize=(8,6))
    ax1=plt.gca()    
    plt.hist(par[:, i],30,histtype='bar',ec='r',facecolor='r',alpha=0.3,rwidth=1.5)
    plt.hist(det[:int(k1),i],30,histtype='bar',ec='g',facecolor='g',alpha=0.3,rwidth=1.5)
    ax1.set_xlabel(tit[i], fontsize=18, labelpad=0.1)
    #yvals=ax1.get_yticks()
    #ax1.set_yticklabels(['{:.2f}'.format(1.0*x*(1.0/nw)) for x in yvals]) 
    #yvals = ax1.get_yticks()
    #ax1.set_ylim([ np.min(yvals), np.max(yvals) ])
    plt.yticks(fontsize=18, rotation=0)
    plt.xticks(fontsize=18, rotation=0)
    ax1.set_ylabel(r"$\rm{Normalized}~\rm{Distribution}$",fontsize=18,labelpad=0.1)
    #plt.grid("True")
    #plt.grid(linestyle='dashed')
    fig= plt.gcf()
    fig.tight_layout()
    fig.savefig("./files/Lensing/Histo{0:d}.jpg".format(i),dpi=200)    
print(">>>>>>>>>>>>>>Histograms were plotted <<<<<<<<<<<<<<<<<<<<<<")   
print("************************************************************")   



#########################################################################################################################3

col=[]
for i in range(nw): 
    col.append(cm(int(par[i,17])) )

for i in range(6): 
    plt.cla()
    plt.clf()
    fig=plt.figure(figsize=(8,6))
    ax1=fig.add_subplot(111)
    plt.scatter(par[:,13], par[:,31+i], marker="o", s=24.2,  c=col, alpha=1.0)
    plt.xlabel(r"$Mass Source$", fontsize=18)
    plt.ylabel(str(tit[31+i]), fontsize=18)
    #plt.xscale('log')
    fig=plt.gcf()
    fig.tight_layout()
    fig.savefig("./files/Lensing/Scatter{0:d}.jpg".format(i), dpi=200)
                
#########################################################################################################################3


for i in range(6): 
    plt.cla()
    plt.clf()
    fig=plt.figure(figsize=(8,6))
    ax1=fig.add_subplot(111)
    plt.scatter(par[:,14], par[:,55+i], marker="o", s=24.2,  c='c', alpha=1.0)
    plt.xlabel(r"$Source distance $", fontsize=18)
    plt.ylabel(str(tit[55+i]), fontsize=18)
    #plt.xscale('log')
    fig=plt.gcf()
    fig.tight_layout()
    fig.savefig("./files/Lensing/ScatterDExtinction{0:d}.jpg".format(i), dpi=200)
      
      
         
for i in range(6): 
    plt.cla()
    plt.clf()
    fig=plt.figure(figsize=(8,6))
    ax1=fig.add_subplot(111)
    plt.scatter(par[:,14], par[:,43+i], marker="o", s=24.2,  c='c', alpha=1.0)
    plt.xlabel(r"$Source distance $", fontsize=18)
    plt.ylabel(str(tit[43+i]), fontsize=18)
    #plt.xscale('log')
    fig=plt.gcf()
    fig.tight_layout()
    fig.savefig("./files/Lensing/ScatterDMbase{0:d}.jpg".format(i), dpi=200)
         

      
for i in range(6): 
    plt.cla()
    plt.clf()
    fig=plt.figure(figsize=(8,6))
    ax1=fig.add_subplot(111)
    plt.scatter(par[:,13], par[:,37+i], marker="o", s=24.2,  c='c', alpha=1.0)
    plt.xlabel(r"$Source Mass $", fontsize=18)
    plt.ylabel(str(tit[37+i]), fontsize=18)
    #plt.xscale('log')
    fig=plt.gcf()
    fig.tight_layout()
    fig.savefig("./files/Lensing/ScatterDMapB{0:d}.jpg".format(i), dpi=200)
         








