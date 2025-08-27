import os, sys, json
import numpy as np
import datetime, pickle

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as colors
import matplotlib.ticker as ticker
from mpl_toolkits.axes_grid1 import make_axes_locatable
from scipy import interpolate
from sklearn.linear_model import LinearRegression

import mylib.MLS_lib as MLS
import mylib.Tonga_ana as Ta
import mylib.common_lib as comlib
from plot_libs import *
   

####################
# 2022
#####################

removeN2O=False
allzm, glevs, levs, nday, mmname, clats, alt = MLS.comb_TaerWV( removeN2O=removeN2O, iband=5,
               start_it='202001', end_it='202007', addWV=True, datadir='../Tonga_volcano/data/'  )
if removeN2O:
   lab=''
else:
   lab='N2O'   

# 5 days smooth
alldata = comlib.smo_timeseries( allzm, nday, smo_day = 1)
#alldata = allzm
print(f' nday = {nday}')

#######

# ----------------------------
# plot filled lines at different latitude regions
cho_lat = [[-30,-10],[-45,-35],[-50,-40]]
range_lat = clats[(clats <= 0) & (clats >= -70)]
aermax  = [2.5, 2.5, 2.5]
ndenmax = [4,4,4]
deltanden = [1,1,1]
wvmin   = [3, 3,3]
wvmax   = [10, 10, 10]
deltawv = [1, 1,1]  
N2Omin   = [-40, -30,-30]
N2Omax   = [40, 30,30]
deltaN2O = [20, 10,10]  
#cho_pres = [68, 46, 32, 21, 15, 10]
pres_flag = (glevs['Temperature'] <= 220) & (glevs['Temperature'] >= 9) 
cho_pres = glevs['Temperature'][pres_flag]
xday    = np.arange(nday)
botpres = [215,215]
nlag    = 45
deltalag= 1
lagcorr = dict()
fit_T   = dict()
allname = ['H2O','Aer']
if 'N2O' in alldata.keys():
   allname.append( 'N2O' )

for i in range(len(cho_lat)*len(cho_pres)):   
   fit_T[i] = dict()

glidx = []
if len(levs) < len(glevs['Temperature']):
   for ilev in levs:
      glidx.append( np.argmin(np.abs(glevs['Temperature']-ilev)) )
print('match lev idx:', len(glevs['Temperature'][glidx]), len(levs))
pres_flag = (glevs['Temperature'][glidx] <= 101) & (glevs['Temperature'][glidx] >= 20) 
cho_pres = glevs['Temperature'][glidx][pres_flag]

ompsaer= np.full( alldata['Tanom'].shape, np.nan ) 

for ic in range(len(range_lat)):
   zidx   = np.argmin(np.abs(clats - range_lat[ic]))
   Mlidx = np.where(pres_flag == True)[0]
   useMLS = alldata['Temperature'][:,zidx,:][:,glidx][:,Mlidx]
   if ic == 1:
      print( alldata['Temperature'][:,zidx,:][20,:] ) 
      
   for idd in range(nday):
      intpaer, altT = Ta.omps_pres( alldata['aer'][idd,zidx,:] * 1e3, alt, useMLS[idd,:], glevs['Temperature'][glidx][Mlidx] )
      if idd == 100:
         print(idd, glevs['Temperature'][glidx][Mlidx], altT)
      ompsaer[idd,zidx,pres_flag] = intpaer   


for ic in range(len(cho_lat)):
   fig, axes = plt.subplots(nrows=len(cho_pres), ncols=1, figsize=(8,2.2*len(cho_pres)))
   zidx   = np.where((clats >= cho_lat[ic][0]) & (clats <= cho_lat[ic][1]))[0] 
   
   for il in range(len(cho_pres)):
      lidxT  = np.argmin(np.abs(levs - cho_pres[il]))
      lidxH2O= np.argmin(np.abs(glevs['H2O'] - cho_pres[il]))

      # a. Tanom
      mean1   = np.nanmean(alldata['Tanom'][:,zidx,lidxT],axis=1)
      std1    = np.nanstd(alldata['Tanom'][:,zidx,lidxT],axis=1)
      print('max:', ic, mean1.shape, np.nanmax(mean1))
      print(np.nanmax(ompsaer),)
      
#       axes[il] = Ta.plt_timeseries_fillx( axes[il], xday, mean1, y1=mean1-std1, y2=mean1+std1, color='r',
#                  xticks=xday[::30], xticklabel=mmname, xminor=5, 
#                  ylims=[-ndenmax[ic],ndenmax[ic]], yticks=np.arange(-ndenmax[ic],ndenmax[ic]+deltanden[ic],deltanden[ic]), 
#                  ylabel=r'$\Delta$T (K)',xlabel='Days after 1 Dec 2021', 
#                  title=r'Evolution at {:.0f} hPa (~{:.1f} km) in latitudes {:d}$^\circ$-{:d}$^\circ$'.format(
#                  cho_pres[il], altT[lidxaer], cho_lat[ic][0], cho_lat[ic][1]) )
#       axes[il].axhline( y=0, color='k', lw=0.3, ls='-' )  
#       for ix in [20, 43, 45]:
#          axes[il].axvline( x=ix, color='k', linewidth=0.8, linestyle='--')         
#       axes[il].yaxis.label.set_color('r') 
#       axes[il].tick_params(axis='y', colors='r')  
#       axes[il].spines['left'].set_color('r')   


      # b1. ompsaer
      ax2     = axes[il]
      mean2   = np.nanmean(ompsaer[:,zidx,lidxT],axis=1)
      std2    = np.nanstd(ompsaer[:,zidx,lidxT],axis=1)
      # mean2[160:165] = np.nan
#       std2[160:165] = np.nan
      #print(ompsaer)
      ax2 = Ta.plt_timeseries_fillx( ax2, xday, mean2, y1=mean2-std2, y2=mean2+std2, color='b',alpha=0.15,
                 ylims=[0,aermax[ic]], yticks=np.arange(0.,3.6,0.5), ylabel=r'$\beta_{997}$ (10$^{-3}$km$^{-1}$)', 
                 title=r'Evolution at {:.0f} hPa (~{:.1f} km) in latitudes {:d}$^\circ$-{:d}$^\circ$'.format(
                 cho_pres[il], altT[il], cho_lat[ic][0], cho_lat[ic][1]) )
      axes[il].axhline( y=0, color='k', lw=0.3, ls='-' )  
#       for ix in [20, 43, 45]:
#          axes[il].axvline( x=ix, color='k', linewidth=0.8, linestyle='--')               
      ax2.yaxis.label.set_color('b') 
      ax2.tick_params(axis='y', colors='b')  
      ax2.spines['right'].set_color('b')   

      # b2. WV
      ax3     = axes[il].twinx()
      #ax3.spines['right'].set_position(('axes',1.12))
      wvmean  = np.nanmean(alldata['H2O'][:,zidx,lidxH2O],axis=1) * 1e6
      wvstd   = np.nanstd(alldata['H2O'][:,zidx,lidxH2O],axis=1) * 1e6
      print(np.nanmax(wvmean))
      ax3 = Ta.plt_timeseries_fillx( ax3, xday, wvmean, y1=wvmean-wvstd, y2=wvmean+wvstd, color='g',
                 xticks=None, ylims=[wvmin[ic],wvmax[ic]], ylabel=r'H$_2$O VMR (ppmv)',alpha=0.15,
                 yticks=np.arange(wvmin[ic],wvmax[ic]+deltawv[ic],deltawv[ic]), )
      ax3.yaxis.label.set_color('g') 
      ax3.tick_params(axis='y', colors='g')  
      ax3.spines['right'].set_color('g')   
      
      # b3. N2O     
      if ~removeN2O:
         ax4     = axes[il].twinx()
         ax4.spines['right'].set_position(('axes',1.12))
         N2Omean  = np.nanmean(alldata['N2O'][:,zidx,lidxT],axis=1)
         N2Ostd   = np.nanstd(alldata['N2O'][:,zidx,lidxT],axis=1)
         print(np.nanmax(wvmean))
         ax4 = Ta.plt_timeseries_fillx( ax4, xday, N2Omean, y1=N2Omean-N2Ostd, y2=N2Omean+N2Ostd, color='c',
                 ylims=[N2Omin[ic],N2Omax[ic]], ylabel=r'$\Delta$N$_2$O VMR (ppbv)',alpha=0.15,
                 yticks=np.arange(N2Omin[ic],N2Omax[ic]+deltaN2O[ic],deltaN2O[ic]), 
                 xticks=xday[::30], xticklabel=mmname, xminor=5, xlabel='Days after 1 Dec 2021', )
         ax4.axhline( y=0, color='k', lw=0.3, ls='-' )          
         ax4.yaxis.label.set_color('c') 
         ax4.tick_params(axis='y', colors='c')  
         ax4.spines['right'].set_color('c')
#     

      # multi-variable regression 
     
      # valid flag
      flag1 = ~np.isnan(mean1)
      flag2 = ~np.isnan(mean2 - mean2[0])
      flag3 = ~np.isnan(wvmean - wvmean[0])
      flag  = np.logical_and( np.logical_and( flag1, flag2 ), flag3 )
      if ~removeN2O:
         flag4 = ~np.isnan(N2Omean)
         flag  = np.logical_and( flag, flag4 )
      
      
      # linear regression
      if len(np.where(flag==True)[0]) > 2: 
      
        # simple lag correlation
        day0 = 0
        if len(np.where(flag==True)[0]) > day0: 
           xdata = dict()
           xdata['H2O'] = wvmean[flag][day0:]
           if ~removeN2O:
              xdata['N2O'] = N2Omean[flag][day0:]
           xdata['Aer'] = mean2[flag][day0:]
           ydata = mean1[flag][day0:]
           for key in ['H2O','Aer']:
              lagcorr[key] = np.full( nlag, np.nan )
           for ilag in range(nlag):
              lagcorr['H2O'][ilag] = sca.lagcorr_func( xdata['H2O'], ydata, ilag*deltalag )  
              lagcorr['Aer'][ilag] = sca.lagcorr_func( xdata['Aer'], ydata, ilag*deltalag )
              #lagcorr['Aer'][ic,il,ilag] = sca.lagcorr_func( xdata['Aer'], ydata, 0 )    
                   
           # only the current time step
           #X = np.vstack( (ompsaer[:,zidx,lidxT][flag], alldata['H2Oanom'][:,zidx,lidxH2O][flag]*1e6) )
           #y = np.reshape( alldata['Tanom'][:,zidx,lidxT][flag], (-1,1) )
        
           # past time step with maxlag day
           X, y, allmaxt, nt = Ta.comb_Xy( xdata, ydata, lagcorr, deltalag, nidx=1 )
                
           reg = LinearRegression().fit(X.T, y)
           print('score, coef:', cho_lat[ic], cho_pres[il], reg.score(X.T, y), reg.coef_, reg.intercept_)
           
           for ik in range(len(allname)):
              fit_T[ic*len(cho_pres)+il][allname[ik]] = reg.coef_[0][ik] * X[ik,:]
           fit_T[ic*len(cho_pres)+il]['xday'] = xday[flag][day0:][allmaxt:allmaxt+nt]
           fit_T[ic*len(cho_pres)+il]['obs'] = mean1
           fit_T[ic*len(cho_pres)+il]['interc'] = reg.intercept_[0]
           fit_T[ic*len(cho_pres)+il]['all']    = reg.predict(X.T)[:,0]

   plt.tight_layout()
   plt.savefig( 'img/MLS&omps_Tanom_timeseries_DectoNovc_lines'+lab+'_reg'+str(ic+1)+'.png', dpi=300 )
   print('successfully save png for reg', ic+1)
   plt.close()  
   
   
   #########
   # plot single level: 100 hPa
   ilev  = 100
   d0    = 3
   de    = d0+89
   
   # read fit results
   fitdata = np.load( '../data/MLS&omps_AerTanom_timeseries.npz')
   fitT    = fitdata['fit_Tanom_Aer']
   #reglat  = fitdata['reglat']
   cho_pres= fitdata['lev_pres']
            
   fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(7,3))
   zidx   = np.where((clats >= cho_lat[ic][0]) & (clats <= cho_lat[ic][1]))[0] 
   
   il = np.argmin( np.abs(cho_pres - 100) )
   lidxT  = np.argmin(np.abs(levs - cho_pres[il]))

   # a1. fit Tanom from aer
   axes.plot( xday, fitT[:,ic,il], color='k', label=r'fitted $\Delta$T from '+r'$\beta_{OMPS,997}$' )
   axes.set_xlim([d0, de])
   axes.set_xticks( xday[d0:de:15] )
   axes.set_xticklabels( xday[d0:de:15]-d0 )
   axes.set_ylim([-ndenmax[ic]*0.5,ndenmax[ic]]) 
   axes.set_yticks(np.arange(-ndenmax[ic]*0.5,ndenmax[ic]+deltanden[ic],deltanden[ic]))
   axes.xaxis.set_minor_locator(ticker.MultipleLocator(1))

   
   # a2. MLS Tanom
   mean1   = np.nanmean(alldata['Tanom'][:,zidx,lidxT],axis=1)
   std1    = np.nanstd(alldata['Tanom'][:,zidx,lidxT],axis=1)
   print('max:', ic, mean1.shape, np.nanmax(mean1))
   print(np.nanmax(ompsaer),)
      
   axes = Ta.plt_timeseries_fillx( axes, xday, mean1, y1=mean1-std1, y2=mean1+std1, color='r',
                 xticks=xday[d0:de:15], xticklabel=xday[d0:de:15]-d0, xminor=1, label='MLS Obs',
                 ylims=[-ndenmax[ic]*0.5,ndenmax[ic]], yticks=np.arange(-ndenmax[ic]*0.5,ndenmax[ic]+deltanden[ic],deltanden[ic]), 
                 ylabel=r'$\Delta$T (K)',xlabel='Days after pyroCb event', xlims=[d0,de],
                 title=r'Evolution at {:.0f} hPa (~{:.1f} km) in latitudes {:d}$^\circ$-{:d}$^\circ$'.format(
                 cho_pres[il], altT[il], cho_lat[ic][0], cho_lat[ic][1]) )
   axes.axhline( y=0, color='k', lw=0.3, ls='-' )         
   axes.yaxis.label.set_color('r') 
   axes.tick_params(axis='y', colors='r')  
   axes.spines['left'].set_color('r')   
   
   
   # a3. HR from GC
#    aveTdata = np.load('../Tonga_volcano/data/MLS_Tprof_climatology_daily.npz')
#    aveTprof = aveTdata['Tprof'] 
#    Tlevs = aveTdata['Tlevs'] 
#    days  = aveTdata['days']
#    clats = aveTdata['clats']
   # (1, len(days), nlat, nlev)
   cates = ['1p6_In_rg25_sm15_mrat15_','1p6_Ex_rg25_sm15_mrat15_','1p6_Ex_rg10_sm15_mrat15_']
   cname = ['InMix pyroCb','ExMix pyroCb','LT smoke']
   clrs  = ['magenta','g','gold']
   for icate in range(len(cates)):
      HRdata = np.load('../data/ANYSO_TRprof_reg{:d}-{:d}_'.format( np.abs(cho_lat[ic][1]), np.abs(cho_lat[ic][0]) )
                       +cates[icate]+'.npz' )
      GC_HR = HRdata['TR_SW']
      zprof = HRdata['zprof']
      GCxday = HRdata['xday']
   
      # interpolate
      xgrid, ygrid = np.meshgrid( GCxday, zprof )
      print(xgrid.shape, GC_HR.shape)
      rbf = interpolate.LinearNDInterpolator(np.column_stack((xgrid.ravel(), ygrid.ravel())), GC_HR.T.ravel())
      newx, newy = np.meshgrid( GCxday, np.array([altT[il]]) )
      intpHR = rbf( np.column_stack((newx.ravel(), newy.ravel())) )  
      Tanom_HR = []
      for idd in GCxday:
        Tanom_HR.append( np.sum(intpHR[:idd+1]) )   
   	         
      axes.plot( GCxday+d0, Tanom_HR, color=clrs[icate], label=r'$\Delta$T from '+cname[icate] )
      axes.set_xlim([d0, de])
      axes.set_xticks( xday[d0:de:15] )
      axes.set_xticklabels( xday[d0:de:15]-d0 )
      axes.set_ylim([-ndenmax[ic]*0.5,ndenmax[ic]]) 
      axes.set_yticks(np.arange(-ndenmax[ic]*0.5,ndenmax[ic]+deltanden[ic],deltanden[ic]))
      axes.xaxis.set_minor_locator(ticker.MultipleLocator(1))
   
   axes.legend(loc='lower center', fontsize='small',ncol=3)

   # b1. ompsaer
#    ax2     = axes.twinx()
#    mean2   = np.nanmean(ompsaer[:,zidx,lidxT],axis=1)
#    std2    = np.nanstd(ompsaer[:,zidx,lidxT],axis=1)
#       # mean2[160:165] = np.nan
# #       std2[160:165] = np.nan
#       #print(ompsaer)
#    ax2 = Ta.plt_timeseries_fillx( ax2, xday, mean2, y1=mean2-std2, y2=mean2+std2, color='b',alpha=0.15, ls='--',
#                  xticks=xday[d0:de:15], xticklabel=xday[d0:de:15]-d0, xminor=1, xlims=[d0,de], 
#                  ylims=[0,aermax[ic]], yticks=np.arange(0.,3.6,0.5), ylabel=r'$\beta_{997}$ (10$^{-3}$km$^{-1}$)', 
#                  title=r'Evolution at {:.0f} hPa (~{:.1f} km) in latitudes {:d}$^\circ$-{:d}$^\circ$'.format(
#                  cho_pres[il], altT[il], cho_lat[ic][0], cho_lat[ic][1]) )
# #       for ix in [20, 43, 45]:
# #          axes[il].axvline( x=ix, color='k', linewidth=0.8, linestyle='--')               
#    ax2.yaxis.label.set_color('b') 
#    ax2.tick_params(axis='y', colors='b')  
#    ax2.spines['right'].set_color('b')   

   plt.tight_layout()
   plt.savefig( 'img/MLS&omps_Tanom100hPa_timeseries_lines'+lab+'_reg'+str(ic+1)+'.png', dpi=300 )
   print('successfully save png for reg', ic+1)
   plt.close()  
   

# plot fitting result
colors = ['g','b','c']
ndenmax = [8,15,15]
deltanden = [2,3,3]

for ic in range(len(cho_lat)):
   fig, axes = plt.subplots(nrows=len(cho_pres), ncols=1, figsize=(6.3,2.2*len(cho_pres)))
      
   for il in range(len(cho_pres)):
      if len(list(fit_T[ic*len(cho_pres)+il].keys())) == 0:
         print('No data for ', cho_pres[il], cho_lat[ic] )
         continue
      xday0 = np.arange(len(fit_T[ic*len(cho_pres)+il]['obs'])) 
      #axes[il] = Ta.plt_timeseries_fillx( axes[il], xday0, fit_T[ic*len(cho_pres)+il]['obs'], color='r',
      #           xticks=xday[::30], xticklabel=mmname, xminor=5, label='Obs', 
      #           ylims=[-ndenmax[ic],ndenmax[ic]], yticks=np.arange(-ndenmax[ic],ndenmax[ic]+deltanden[ic],deltanden[ic]), 
      #           ylabel=r'$\Delta$T (K)',xlabel='Days after 1 Dec 2021', 
      #           )
      axes[il] = Ta.plt_timeseries_fillx( axes[il], fit_T[ic*len(cho_pres)+il]['xday'], fit_T[ic*len(cho_pres)+il]['all'], color='k',
                 xticks=xday[::30], xticklabel=mmname, xminor=5, label='Fitted', 
                 ylims=[-ndenmax[ic],ndenmax[ic]], yticks=np.arange(-ndenmax[ic],ndenmax[ic]+deltanden[ic],deltanden[ic]), 
                 ylabel=r'$\Delta$T (K)',xlabel='Days after 1 Dec 2021', 
                 )
      axes[il].axhline( y=0, color='k', lw=0.3, ls='-' )  
      
      allfit = 0
      for ik in range(len(allname)):
         allfit = allfit + np.abs(fit_T[ic*len(cho_pres)+il][allname[ik]]  )
      allfit = allfit + np.abs(fit_T[ic*len(cho_pres)+il]['interc'])    
         
      for ik in range(len(allname)):
         perc = np.nanmean( np.abs(fit_T[ic*len(cho_pres)+il][allname[ik]]) / allfit ) *100
         axes[il] = Ta.plt_timeseries_fillx( axes[il], fit_T[ic*len(cho_pres)+il]['xday'], 
                 fit_T[ic*len(cho_pres)+il][allname[ik]], color=colors[ik], label=allname[ik]+', {:.1f}%'.format(perc),
                 xticks=xday[::30], xticklabel=mmname, xminor=5, ylims=[-ndenmax[ic],ndenmax[ic]], 
                 yticks=np.arange(-ndenmax[ic],ndenmax[ic]+deltanden[ic],deltanden[ic]),
                 ylabel=r'$\Delta$T (K)',xlabel='Days after 1 Dec 2021',  
                 title=r'Evolution at {:.0f} hPa (~{:.1f} km) in latitudes {:d}$^\circ$-{:d}$^\circ$'.format(
                 cho_pres[il], altT[il], cho_lat[ic][0], cho_lat[ic][1]) )
             
      
      
      
      #axes[il] = Ta.plt_timeseries_fillx( axes[il], fit_T[ic*len(cho_pres)+il]['xday'], 
      #           allfit, color='k', label='All',
      #           xticks=xday[::30], xticklabel=mmname, xminor=5, ylims=[-ndenmax[ic],ndenmax[ic]], 
      #           yticks=np.arange(-ndenmax[ic],ndenmax[ic]+deltanden[ic],deltanden[ic]), )
                 
#       for ix in [20, 43, 45]:
#          axes[il].axvline( x=ix, color='k', linewidth=0.8, linestyle='--')         
      axes[il].legend(ncol=2) 

   plt.tight_layout()
   plt.savefig( 'img/MLS&omps_fitTanom_timeseries_DectoNovc_lines'+lab+'_reg'+str(ic+1)+'.png', dpi=300 )
   plt.close()  
      
