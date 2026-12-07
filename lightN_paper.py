import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib import rcParams
from matplotlib.figure import Figure
from numpy import conj
import pylab
from matplotlib import cm
from matplotlib import colors
cm=colors.ListedColormap(['purple', 'blue', 'darkgreen','yellowgreen', 'orange', 'red'])
from matplotlib import gridspec
import matplotlib.gridspec as gridspec
from matplotlib.ticker import FormatStrFormatter
from matplotlib.ticker import (MultipleLocator, FormatStrFormatter, AutoMinorLocator)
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
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
plt.rcParams["axes.titleweight"] = "bold"
plt.rcParams["axes.titlesize"] = 14

import os

plt.rcParams.update({
    "text.usetex": True,
    "text.latex.preamble": r"\usepackage{bm}"})

########################################################################################################
Mab=np.zeros((6));  Map=np.zeros((6));  magb=np.zeros((6));  blend=np.zeros((6))
Ai=np.zeros((6));   nsbl=np.zeros((6));  detectF=np.zeros((6));  



yr=float(365.2425)
eps= float(0.00000000005463263454624313654)
stat=''; 


f0=open("./files/lc/MONTsave.dat","r")
nw=sum(1 for line in f0)
par=np.zeros((nw , 105))
par =np.loadtxt("./files/lc/MONTsave.dat") 
DetF=0
########################################################################################################
for ij in range(nw):
    i=ij+0
    
    numt, FFG, nl1, nl2, lat, lon, right, decli = par[i,0:8]
    strucl, Ml, Dl, vl, strucs, mass,Ds, vs, logT, cl, Rstar, age = par[i,8:20]
    tE, RE, t0, murel, Vt, u0, opt,  tetE, piE, ros, FWHM =     par[i,20:31]
    Mab[0],Mab[1],Mab[2],Mab[3],Mab[4], Mab[5],Map[0],Map[1],Map[2], Map[3],Map[4], Map[5] =  par[i,31:43]
    magb[0], magb[1],magb[2],magb[3],magb[4],magb[5],blend[0],blend[1],blend[2],blend[3],blend[4],blend[5]=  par[i,43:55] 
    Ai[0],Ai[1], Ai[2], Ai[3],Ai[4],Ai[5],nsbl[0],nsbl[1],nsbl[2],nsbl[3],nsbl[4], nsbl[5] = par[i,55:67]
    ndw,dchiLN, Rostart,Nstart,deltao , murel1, murel2 = par[i,67:74]
    xi, detectF[0],detectF[1],detectF[2],detectF[3] = par[i,74:79]
    detectF[4],detectF[5], ErtE, Erfb, ErpiE, ErtetE,Erml, Erdl, Ermul, Ermus, Erros= par[i,79:90]
    catg, errM, errA, Mi1, Mi2, sepa, dchiPN, dchiAN, npeak, mus1, mus2,  mul1, mul2, errMag, Fpeak= par[i,90:]
    numt=int(numt)
    xi=float(xi*np.pi/180.0)##radian 
    DeltaT= np.sqrt(4.0+u0*u0)*tetE#[mas]
    pirel=float(1.0/Dl-1.0/Ds)
    mus=np.sqrt(mus1*mus1+mus2*mus2)
    mul=np.sqrt(mul1*mul1+mul2*mul2)
    mbs=magb[2]##float(magb1+magb2)*0.5
    fb= blend[2]## float( fbl1+ fbl2)*0.5
    if(FFG==1):         
        DetF+=1
        stat=r"$\rm{Detected}$"; 
    if(FFG==0): 
        stat=r"$\rm{Not}~\rm{detected}$"
    print("\nHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH")
    print("Counter: ",numt,   i+1, FFG, ndw, dchiLN, lon, lat, Fpeak)
    print("tE", tE,  tetE,  piE,   Dl,  Ds,  Ml,  u0, Vt,   errA, errMag, errM)
    print("HHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH")
    #######################READING FILES ######################################
    
    #filepath1="./files/lc/magC{0:d}.dat".format(numt)
    #filepath2="./files/lc/datC{0:d}.dat".format(numt)
    
    if(numt%1==0 and numt>0):
        #tim,s.def1c,s.def2c,As0,As1,s.pos1b,s.pos2b,s.pos1c,s.pos2c,s.def1a,s.def2a,l.pos1,l.pos2);#13
        f2=open("./files/lc/magC{0:d}.dat".format(numt),"r")
        nm=sum(1 for line in f2) 
        f1=open("./files/lc/datC{0:d}.dat".format(numt),"r")
        nr=sum(1 for line in f1)
        if(nr>1 and nm>1):  
            mag=np.zeros((nm,13))  
            mag= np.loadtxt("./files/lc/magC{0:d}.dat".format(numt))
            #tim,As1 ,deltaA, s.pos1c , s.pos2c, s.def1c ,s.def2c ,errs,fi
            dat=np.zeros((nr,9)); 
            dat= np.loadtxt("./files/lc/datC{0:d}.dat".format(numt))
            ############################################################################################
            plt.clf()
            plt.cla()
            fig=plt.figure(figsize=(8,6))
            for j in range(nr): 
                nc=int(dat[j,8])
                plt.errorbar(dat[j,0],dat[j,1],yerr=dat[j,2], fmt=".",markersize=7.5,color=cm(nc),ecolor=cm(nc), elinewidth=0.3,capsize=0,alpha=0.65)
            plt.plot(mag[:,0], mag[:,3], "k-", lw=2.10, label=r"$\rm{Lensing}$")
            plt.plot(mag[:,0], mag[:,4], "b--",lw=2.10, label=r"$\rm{Lensing}+\rm{parallax}$")  
            plt.xlabel(r"$\rm{time(days)}$", fontsize=18)
            plt.plot(mag[0,0], mag[0,3], "wo", markersize=0.01, label=r"$\Delta\chi^{2}_{\rm{n}}=$"+str(int(dchiLN))+r"$,~N_{\rm{data}}=$"+str(int(ndw))+
            '\n'+r"$(l, b)=($"+str(round(lon,1))+',~'+str(round(lat,1))+')' )
            plt.ylabel(r"$\rm{Magnification},~r-\rm{band}$", fontsize=18)
            plt.xticks(fontsize=17, rotation=0)
            plt.yticks(fontsize=17, rotation=0)
            plt.ylim([np.min(mag[:,3:5])-np.mean(dat[:,2])*4.0 ,  np.max(mag[:,3:5])+np.mean(dat[:,2])  ])
            plt.xlim(0.0,10.0*yr)
            plt.title(
            r"$M_{\rm{l}}(M_{\odot})=$"+str(round(Ml,1))+ r"$,~D_{\rm{l}}(\rm{kpc})=$"+str(round(Dl,1))+
            r"$,~D_{\star}(\rm{kpc})=$"+str(round(Ds,1))+r"$,~u_{0}=$"+str(round(u0,1))+
            r"$,~\rho_{\star}=$"+str(round(ros,4))+ r"$,~t_{\rm{E}}\rm{(days)}=$"+str(round(tE,1))+'\n'+
            r"$t_{0}(\rm{days})=$"+str(round(t0,1))+r"$,~\bm{\pi}_{\rm{E}}=($"+str(round(piE*np.cos(xi),2))+',~'+str(round(piE*np.sin(xi),2))+')'+
            r"$,~m_{\rm{base}}\rm{(mag)}=$"+str(round(mbs,1))+ r"$,~\sigma_{\rm{m}}\rm{(mag)}=$"+str(round(errMag,2)),fontsize=13.5, color="k")
            plt.legend()
            plt.legend(loc='best',fancybox=True, shadow=False,prop={"size":14}, framealpha=0.65)
            fig=plt.gcf()
            fig.tight_layout()
            if(FFG>0):fig.savefig("./files/Lensing/LC{0:d}.jpg".format(numt),    dpi=200)
            else:      fig.savefig("./files/NotLensing/LC{0:d}.jpg".format(numt),dpi=200)
            ############################ TRAJECTORY ########################################################
            #tim,s.def1c,s.def2c,As0,As1,s.pos1b,s.pos2b,s.pos1c,s.pos2c,s.def1a,s.def2a,l.pos1,l.pos2);#13
            #        #tim,As1 ,deltaA, s.pos1c , s.pos2c, s.def1c ,s.def2c ,errs,fi
            xs0, ys0= -u0*tetE*np.sin(xi), u0*tetE*np.cos(xi)
            timh= mag[:,0]
            pos1s= xs0 +mus1*(timh-t0)  
            pos2s= ys0 +mus2*(timh-t0)   
            pos1l= mul1*(timh-t0)  
            pos2l= mul2*(timh-t0) 
            lst1= mag[:,5]-mag[:,11]
            lst2= mag[:,6]-mag[:,12]
            ################################################################################################
            plt.clf()
            plt.cla()
            fig=plt.figure(figsize=(8,6))
            for j in range(nr): 
                nc=abs(int(dat[j,8]))
                plt.errorbar(dat[j,3],dat[j,4],yerr=dat[j,7],xerr=dat[j,7],fmt=".", markersize=6.5, color=cm(nc),ecolor=cm(nc),elinewidth=0.1, capsize=0,alpha=0.45)
            plt.plot(pos1s, pos2s,":", color='b',lw=0.95)
            plt.plot(mag[:,7] ,mag[:,8],"-", color='b',lw=1.85,label=r"$\rm{Source}(\rm{Deflected})$",alpha=1.0)
            plt.plot(mag[:,5] ,mag[:,6],"-", color='c',lw=1.85,label=r"$\rm{Source}(\rm{Undeflected})$",alpha=1.0)
            plt.plot(pos1l, pos2l,":", color='m',lw=0.95)
            plt.plot(mag[:,11],mag[:,12] ,"-", color='m',lw=1.95, label=r"$\rm{Lens}$", alpha=1.0)# LENS+Parallax
            plt.plot(mag[:,1], mag[:,2],"-", color='k',lw=1.85, label=r"$\rm{Deflection}$") 
            plt.plot(mag[:,9],mag[:,10],":",color='k', lw=0.95)
            plt.plot(lst1[:], lst2[:],"-",color='peru',lw=1.85, label=r"$\rm{Lens}-\rm{Source}(\rm{Undeflected})$")
            plt.plot(0.0,0.0, "*", color='darkgreen', markersize=4.0)
            
            #np.xmin([])
            
            plt.xlabel(r"$\rm{x~position}(\rm{mas})$", fontsize=17)
            plt.ylabel(r"$\rm{y~position}(\rm{mas})$", fontsize=17,labelpad=0.01)
            plt.xticks(fontsize=17, rotation=0)
            plt.yticks(fontsize=17, rotation=50)
            plt.title(r"$u_{0}=$"+str(round(u0,2))+r"$,~\theta_{\rm{E}}(\rm{mas})=$"+str(round(tetE,2))+
            r"$,~\Delta\theta_{0}(\rm{mas})=$"+str(round(DeltaT,2))+r"$,~\sigma_{\rm{A}}\rm{(mas)}=$"+str(round(errA,2))+'\n'+
            #r"$,~\pi_{\rm{rel}}\rm{(mas)}=$"+str(round(pirel,2))
            r"$\delta_{t_{\rm{E}}}=$"+str(round(ErtE,3))+ 
            r"$,~\delta_{\theta_{\rm{E}}}=$"+str(round(ErtetE,2))+ 
            r"$,~\delta_{\rho_{\star}}=$"+rf"${Erros:.1e}$"+
            r"$,~\delta_{\pi_{\rm{E}}}=$"+str(round(ErpiE,2))+ 
            r"$,~\delta_{M_{\rm{l}}}=$"+str(round(Erml,2))+ 
            r"$,~\delta_{D_{\rm{l}}}=$"+str(round(Erdl,2)),fontsize=15.5, color="k")
            plt.xlim(-50.0,40.0)
            plt.ylim(-30.0,20.0)
            plt.legend()
            plt.legend(loc='best',fancybox=True, shadow=False, prop={"size":13},framealpha=0.65)
            fig=plt.gcf()
            fig.tight_layout()
            if(FFG>0):fig.savefig("./files/Lensing/Traj{0:d}.jpg".format(numt),dpi=200)
            else:     fig.savefig("./files/NotLensing/Traj{0:d}.jpg".format(numt),dpi=200)
            ########################### DEFLECTION #########################################################  
            '''
            #tim,s.def1c,s.def2c,As0,As1,s.pos1b,s.pos2b,s.pos1c,s.pos2c,s.def1a,s.def2a,l.pos1,l.pos2);#13
            #tim,As1 ,deltaA, s.pos1c , s.pos2c, s.def1c ,s.def2c ,errs,fi
            plt.clf()
            plt.cla()
            fig=plt.figure(figsize=(8,6))
            for j in range(nr): 
                nc=abs(int(dat[j,8]))
                plt.errorbar(dat[j,5],dat[j,6],yerr=dat[j,7],xerr=dat[j,7], fmt=".", markersize=6.2, color=cm(nc),ecolor=cm(nc),elinewidth=0.1, capsize=0,alpha=0.75)
            plt.plot(mag[:,1], mag[:,2], "-",color='k',lw=1.5,label=r"$\rm{Deflection}$") 
            plt.plot(mag[:,9], mag[:,10],":",color='k',lw=1.2)
            plt.xlim([np.min(mag[:,1])*2.0 , np.max(mag[:,1])*2.0 ])
            plt.ylim([np.min(mag[:,2])*2.0 , np.max(mag[:,2])*2.0 ])
            plt.plot(0.0,0.0, "*", color='darkgreen', markersize=4.0)
            plt.xlabel(r"$\rm{x-Deflection}(\rm{mas})$", fontsize=17)
            plt.ylabel(r"$\rm{y-Deflection}(\rm{mas})$", fontsize=17)
            plt.xticks(fontsize=17, rotation=0)
            plt.yticks(fontsize=17, rotation=0)
            plt.title(r"$u_{0}=$"+str(round(u0,2))+r"$,~\theta_{\rm{E}}(\rm{mas})=$"+str(round(tetE,2))+
            r"$,~\Delta\theta_{0}(\rm{mas})=$"+str(round(DeltaT,2))+r"$,~\sigma_{\rm{A}}\rm{(mas)}=$"+str(round(errA,2))+'\n'+
            #r"$,~\pi_{\rm{rel}}\rm{(mas)}=$"+str(round(pirel,2))
            
            r"$\delta_{t_{\rm{E}}}=$"+str(round(ErtE,3))+ 
            r"$,~\delta_{\theta_{\rm{E}}}=$"+str(round(ErtetE,2))+ 
            r"$,~\delta_{\rho_{\star}}=$"+rf"${Erros:.1e}$"+
            r"$,~\delta_{\pi_{\rm{E}}}=$"+str(round(ErpiE,2))+ 
            r"$,~\delta_{M_{\rm{l}}}=$"+str(round(Erml,2))+ 
            r"$,~\delta_{D_{\rm{l}}}=$"+str(round(Erdl,2)),fontsize=15.5, color="k")
            plt.grid("True")
            plt.grid(linestyle='dashed')
            plt.legend()
            plt.legend(loc='best',fancybox=True, shadow=True)
            plt.legend(prop={"size":13.0})
            fig=plt.gcf()
            fig.tight_layout()
            if(FFG>0):fig.savefig("./files/Lensing/DefL{0:d}.jpg".format(numt),dpi=200)
            else:     fig.savefig("./files/NotLensing/DefL{0:d}.jpg".format(numt),dpi=200)
            '''
    print( "**** Lightcurve was plotted, No:  ",  numt, DetF)
        
        #######################################################################        
        
        
