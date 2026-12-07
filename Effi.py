#Elahi be omid to 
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
from scipy.signal import savgol_filter
from mobgap.data_transform import SavgolFilter
########################################################################################################################

Mjupiter=1.89813*pow(10.0,27.0);
Msun=1.98892*pow(10.,30);
eps =float(0.00000006567576675555995)
gg=121
########################################################################################################################

Eff=np.zeros((gg+1, 24))
efft=np.zeros((gg+1,24))
#l.NdtE(0),NstE(1), NdMl(2), NsMl(3), Ndpi(4), Nspi(5), Ndu0(6), Nsu0(7), Ndmb(8), Nsmb(9),Ndfb(10), Nsfb(11), Ndmu(12),Nsmu(13), Nhalo(14), Nhalo(15), Ndisk(16), Ndisk(17), ndteBD(18) ,nsteBD(19), ndteMS(20), nsteMS(21), ndteBH(22), nsteBH(23)
for i in range(5): 
    efft=np.loadtxt("./files/EfB{0:d}.dat".format(i+1))
    Eff[:,:]+= efft
fil5=open("./files/EfB0.dat","w")             
np.savetxt(fil5, Eff.reshape((-1,24)),
fmt="%.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f")  
fil5.close()
input("Enter a number ")   



########################################################################################################################


parm=[r"$t_{\rm{E}}(\rm{days})$", r"$M_{\rm{l}}(M_{\odot})$", r"$\log_{10}[\pi_{\rm{rel}}(\rm{mas})]$", r"$u_{0}$", r"$m_{\rm{base}}(\rm{mag}), r-\rm{band}$", r"$f_{\rm{b}}$", r"$\mu_{\rm{rel}}(\rm{mas}/\rm{years})$", r"$t_{\rm{E}}(\rm{days})$"]##8


efft=np.zeros((gg+1,24))
efft=np.loadtxt("./files/EfB1.dat")
param=np.zeros((10,gg,2))
tE_min=1.0;
tE_max=2500;
Ml_min=16.0*Mjupiter/Msun;
Ml_max=98.0;
pi_min=np.log10(1.0/8.5-1.0/9.0); ##pi_rel
pi_max=np.log10(1.0/0.05-1.0/9.0);  
u0_min=0.0; 
u0_max=1.0;
mb_min=15.1+0.5;##baseline magnitude in r-LSST band 
mb_max=24.0-0.5;  
fb_min=0.0; 
fb_max=1.0;  
mu_min=1.0;#///mu_relative (mas/years)
mu_max=100.0;  

for i in range(gg): 
    param[0,i,0:2]=float(tE_min+(tE_max-tE_min)*i/gg),  float(efft[i,0] *100.0/efft[i,1])
    param[1,i,0:2]=float(Ml_min+(Ml_max-Ml_min)*i/gg),  float(efft[i,2] *100.0/efft[i,3])
    param[2,i,0:2]=float(pi_min+(pi_max-pi_min)*i/gg),  float(efft[i,4] *100.0/efft[i,5])
    param[3,i,0:2]=float(u0_min+(u0_max-u0_min)*i/gg),  float(efft[i,6] *100.0/efft[i,7])
    param[4,i,0:2]=float(mb_min+(mb_max-mb_min)*i/gg),  float(efft[i,8] *100.0/efft[i,9])
    param[5,i,0:2]=float(fb_min+(fb_max-fb_min)*i/gg),  float(efft[i,10]*100.0/efft[i,11])
    param[6,i,0:2]=float(mu_min+(mu_max-mu_min)*i/gg),  float(efft[i,12]*100.0/efft[i,13])
    param[7,i,0:2]=float(tE_min+(tE_max-tE_min)*i/gg),  float(efft[i,18]*100.0/efft[i,19])
    param[8,i,0:2]=float(tE_min+(tE_max-tE_min)*i/gg),  float(efft[i,20]*100.0/efft[i,21])
    param[9,i,0:2]=float(tE_min+(tE_max-tE_min)*i/gg),  float(efft[i,22]*100.0/efft[i,23])
    
print("Detection efficiency for Halo-lensing: ", float(efft[0,14]*100.0/efft[0,15]))    
print("Detection efficiency for Disk-lensing: ", float(efft[0,16]*100.0/efft[0,17]))    

Savg=savgol_filter(param[0,:,1], 31, 2,  mode='interp')


fil5=open("./files/Effiplots/EffiLSST3F700.txt","w")             
for i in range(gg):
    sav=np.array([ param[0,i,0], param[0,i,1] , Savg[i]  ])        
    np.savetxt(fil5, sav.reshape((-1,3)), fmt="%.5f   %.2f   %.2f")  
fil5.close()

########################################################################################################################

#l.NdtE(0),NstE(1), NdMl(2), NsMl(3), Ndpi(4), Nspi(5), Ndu0(6), Nsu0(7), Ndmb(8), Nsmb(9),Ndfb(10), Nsfb(11), Ndmu(12),Nsmu(13), Nhalo(14), Nhalo(15), Ndisk(16), Ndisk(17), ndteBD(18) ,nsteBD(19), ndteMS(20), nsteMS(21), ndteBH(22), nsteBH(23)
    
for i in range(8): 
    plt.cla()
    plt.clf()
    fig=plt.figure(figsize=(8,6))
    if(i<7):
        plt.plot(param[i,:,0], param[i,:,1],"k-", lw=1.6)
    if(i==0):    
        plt.plot(param[i,:,0], Savg,"r-", lw=1.6)  
    else: 
        plt.plot(param[0,:,0], param[0,:,1],"k-",  lw=2.6, label=r"$\rm{Total}~\rm{lenses}$")
        plt.plot(param[0,:,0], param[7,:,1],"g--", lw=1.1, label=r"$\rm{Brown}~\rm{Dwarfs}$")
        plt.plot(param[0,:,0], param[8,:,1],"r:",  lw=1.1, label=r"$\rm{Main}~\rm{Sequences}$")
        plt.plot(param[0,:,0], param[9,:,1],"m.-", lw=1.1, label=r"$\rm{Black}~\rm{Holes}$")
    plt.xlabel(str(parm[i]),fontsize=18)
    plt.ylabel(r"$\varepsilon_{\rm{L}}[\%]$",fontsize=18)
    plt.grid("True")
    plt.grid(linestyle='dashed')
    if(i==7): 
        plt.legend()
        plt.legend(loc='best',fancybox=True, shadow=False, prop={"size":16},framealpha=0.65)
    fig= plt.gcf()
    fig.tight_layout()
    fig.savefig("./files/Effiplots/Effi3FB{0:d}.jpg".format(i),dpi=200) 

########################################################################################################################
'''
effi2= np.zeros((121,2))### two filters detectable 
effi2= np.loadtxt("./files/Effiplots/EffiLSST2F.txt")


effi3= np.zeros((121,2))### three filters detectable 
effi3= np.loadtxt("./files/Effiplots/EffiLSST3F.txt")


effi4= np.zeros((121,2))### four filters detectable 
effi4= np.loadtxt("./files/Effiplots/EffiLSST4F.txt")


plt.cla()
plt.clf()
fig=plt.figure(figsize=(8,6))
plt.plot(effi2[:,0], effi2[:,1], "k-", lw=2.0)
plt.plot(effi3[:,0], effi3[:,1], "r-", lw=2.0)
plt.plot(effi4[:,0], effi4[:,1], "b-", lw=2.0)
plt.xlabel(r"$t_{\rm{E}}(\rm{days})$",fontsize=18)
plt.ylabel(r"$\varepsilon_{\rm{L}, \rm{Rubin}}[\%]$",fontsize=18)
plt.grid("True")
plt.grid(linestyle='dashed')
plt.text(250.0,50.0, r"$\rm{For}~\rm{sources}~\rm{detectable}~\rm{in}~\rm{at}~\rm{least}~2~\rm{filters}$", color='k', fontsize=18)
plt.text(250.0,40.0, r"$\rm{For}~\rm{sources}~\rm{detectable}~\rm{in}~\rm{at}~\rm{least}~3~\rm{filters}$", color='r', fontsize=18)
plt.text(250.0,30.0, r"$\rm{For}~\rm{sources}~\rm{detectable}~\rm{in}~\rm{at}~\rm{least}~4~\rm{filters}$", color='b', fontsize=18)
plt.xlim(0.1,2480.0)
plt.ylim(17.0, 100.0)
fig= plt.gcf()
fig.tight_layout()
fig.savefig("./files/Effiplots/Effiplot.jpg",dpi=200) 
'''
########################################################################################################################



















