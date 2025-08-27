import os, sys
from datetime import datetime, timedelta
from netCDF4  import num2date, date2index, date2num
from scipy import interpolate
from matplotlib.ticker import MultipleLocator

sys.path.append('/Users/xchen224/anaconda3/envs/xcpy/lib/python3.7/site-packages/mylib/')
from plot_libs import *
import GCpylib as Gpy
import SAGE3_lib as Slib


############
datadir = '/Dedicated/jwang-data/shared_satData/SAGEIII/'
#GCrundir1= '/Dedicated/jwang-data2/xchen/GC/PyroCb/du_ANYSO_merra2_2by2.5/OutputDir/du_phase2/'
GCrundir= '/Dedicated/jwang-data2/xchen/GC/PyroCb/af_ANYSO_merra2_2by2.5/OutputDir/'
yydir   = '2020'
region  = [-180,180,-90,-20]
GCwav    = 550

times = ['Jan','Feb','Mar']
categ = ['1p6_Ex_rg25_sm15_mrat15_','1p6_In_rg25_sm15_mrat15_','1p6_Ex_rg10_sm15_mrat15_','1p6_Baseline_']
#clabels = ['Strat. injection', 'BL injection']
clabels = ['ExMix pyroCb', 'InMix pyroCb', 'LT smoke', 'Baseline']

allflux = dict() 
allmass = dict()
nday    = dict()
for ic, icate in enumerate(categ):

  nday[clabels[ic]] = 0
  allmass[clabels[ic]] = dict()
  allflux[clabels[ic]] = dict()
  
  for it in times:

    # read smoke mass 
    mass = np.load('../data/ANYSO_FU_region_smokemass_'+icate+it+'.npz')
    #mass = np.load('../data/ANYSO_FU_region_smokemass_1p6_In_rg25_mrat15_'+it+'.npz')

    with open('../data/ANYSO_RF_region_daily_'+icate+it+'.json','r') as f:
       flux = json.load(f)

    #print( icate, it, len(mass['total']))
     
    if icate == '1p6_':
       nday[clabels[ic]] += len(mass['total'])  
    else:
       if it == times[-1]:
          # This is for incorrect data size, needs to be updated later !!!           
          nday[clabels[ic]] = len(mass['total'])           
    
    if it == times[0]:
#        for key in ['total','strat']:
#           allmass[clabels[ic]][key] = mass[key]
       for key1 in flux.keys():
          allflux[clabels[ic]][key1] = dict()
          for key2 in flux[key1].keys():      
             allflux[clabels[ic]][key1][key2] = np.array(flux[key1][key2])
          
    else:
#        for key in ['total','strat']:
#           allmass[clabels[ic]][key] = np.append( allmass[clabels[ic]][key], mass[key] )   
       for key1 in flux.keys():
          for key2 in flux[key1].keys():      
             allflux[clabels[ic]][key1][key2] = np.append( allflux[clabels[ic]][key1][key2], np.array(flux[key1][key2]) ) 
             
             #print(icate, it, key1, key2, allflux[clabels[ic]][key1][key2])  
  
    #print( len(allflux[clabels[ic]][key1][key2]) )
  print(icate, nday[clabels[ic]])        



##############
specs           = ['smoke']
fluxname        = list(allflux[clabels[0]][specs[0]].keys())
print(fluxname, specs)

#colors = plt.cm.jet(np.linspace(0.2,0.8,len(categ)))
colors = ['g','magenta','gold','gray']

# ---------------------------
# plot daily mean GC aer mass time series
lstyle    = ['-',':']
#nday = int(nday/4)   
vmins = [-2., -3.,  -2.5, -3.5, -0.05, -2.5,]
vmaxs = [0.1, 0.05, 0.1,    0.1, 0.01, 0.1,]


for ik, key2 in enumerate(fluxname):
   fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(6,3)) 
   vmax = []
   vmin = []
   for ic in range(len(clabels)):
      xday  = np.arange(int(nday[clabels[ic]]/4))
      print('xday:', xday[-1])
      color = colors[ic]   
      for iv in range(len(specs)): 
         axes.plot( xday, allflux[clabels[ic]][specs[iv]][key2], c=color, linewidth=1.2, 
                    linestyle='-', label=clabels[ic] ) 
         vmax.append( np.nanmax(allflux[clabels[ic]][specs[iv]][key2]) ) 
         vmin.append( np.nanmin(allflux[clabels[ic]][specs[iv]][key2]) ) 
         
   print(key2, 'mix diff (%):', (allflux[clabels[0]][specs[iv]][key2] - allflux[clabels[1]][specs[iv]][key2])/
                            allflux[clabels[0]][specs[iv]][key2] * 100 )
   print(key2, 'size diff (%):', (allflux[clabels[0]][specs[iv]][key2] - allflux[clabels[2]][specs[iv]][key2])/
                            allflux[clabels[2]][specs[iv]][key2] * 100 )                               

   print(vmin, vmax)           
   axes.set_ylim([vmins[ik],vmaxs[ik]]) 
   axes.set_xlim([-1,len(xday)+1]) 

#for idd in xday[:nday:15]:
#    axes.axvline(idd, color='k', ls='--', lw = 0.5) 

   bdname = key2.split('_')[0]
   levname= key2.split('_')[1]
   if bdname.startswith('C'):
      bdname = bdname[1:] 
    
   axes.legend(fontsize='medium',ncol=2) 
   axes.set_ylabel(bdname + r' RF (W/m$^2$)')
   axes.set_xticks(xday[:len(xday):15])
   axes.set_xlabel('Days after PyroCb event')   
   axes.xaxis.set_minor_locator(MultipleLocator(1)) 
   axes.set_title('Smoke '+bdname+' Radiative forcing at '+levname+r' averaged in 20$^{\circ}$S-70$^{\circ}$S')               
   plt.tight_layout()
   plt.savefig( '../img/GC_'+key2+'_region_time_series_comp_01-03.png', dpi=300 )
   plt.close() 

#sys.exit()
##################
# Heating rate
  
#nday  = dict()
allTR = dict()
bd    = ['SW','LW']
TRalt = dict()
TR40 = dict()
TRmm = dict()

for ib in bd:
   allTR[ib] = dict()
   TRalt[ib] = dict()
   TR40[ib] = dict()
   TRmm[ib] = dict()
  
for ic in range(len(categ)-1):
  
#   if ic < 2:
#      allt = times[-1:]
#   else:
#      allt = times
  allt = times[-1:]   
  nday = 0   
        
  for it in allt:

    # read TR
    TRdata = np.load('../data/ANYSO_TR_region_daily_'+categ[ic]+it+'.npz')
    z_prof = TRdata['z_prof']
    inday  = int(TRdata[bd[0]].shape[0] / len(z_prof))
    zidx   = ((z_prof >= 12) & (z_prof <= 18))
    latidx = ((TRdata['lat'] >=-45) & (TRdata['lat'] <= -35))
    ilat   = np.argmin( np.abs(TRdata['lat']+40) )

    for ib in bd:
       data3D = TRdata[ib].reshape(inday,len(z_prof),len(TRdata['lat']))
       if nday == 0:
          allTR[ib][ic] = np.nanmean(data3D[:,zidx,:], axis=1)
          TRalt[ib][ic] = np.nanmean(data3D[:,:,latidx], axis=2)
          TR40[ib][ic]  = data3D[:,:,ilat]
          TRmm[ib][ic]  = np.nanmean(data3D, axis=0)
       else:
          allTR[ib][ic] = np.vstack((allTR[ib][ic], np.nanmean(data3D[:,zidx,:], axis=1)))
          TRalt[ib][ic] = np.vstack((TRalt[ib][ic], np.nanmean(data3D[:,:,latidx], axis=2)))
          TR40[ib][ic]  = np.vstack((TR40[ib][ic], data3D[:,:,ilat]))

    nday  += inday

  print('nday for TR:', nday)
  #TRalt['SW'][ic][TRalt['SW'][ic]<0] = 0.0
  TR40['SW'][ic][TR40['SW'][ic]<0] = 0.0
  TRmm['SW'][ic][TRmm['SW'][ic]<0] = 0.0

for ib in bd:
   allTR[ib]['delta'] = allTR[ib][1] - allTR[ib][0]
   TRalt[ib]['delta'] = TRalt[ib][1] - TRalt[ib][0]
   TR40[ib]['delta'] = TR40[ib][1] - TR40[ib][0]
   TRmm[ib]['delta'] = TRmm[ib][1] - TRmm[ib][0]
   
   allTR[ib]['deltaperc'] = ( allTR[ib][1] - allTR[ib][0] ) / allTR[ib][0] * 100
   TRalt[ib]['deltaperc'] = ( TRalt[ib][1] - TRalt[ib][0] ) / TRalt[ib][0] * 100
   TR40[ib]['deltaperc'] = ( TR40[ib][1] - TR40[ib][0] ) / TR40[ib][0] * 100
   TRmm[ib]['deltaperc'] = ( TRmm[ib][1] - TRmm[ib][0] ) /  TRmm[ib][0] * 100
   
   allTR[ib]['delta2'] = allTR[ib][0] - allTR[ib][2]
   TRalt[ib]['delta2'] = TRalt[ib][0] - TRalt[ib][2]
   TR40[ib]['delta2'] = TR40[ib][0] - TR40[ib][2]
   TRmm[ib]['delta2'] = TRmm[ib][0] - TRmm[ib][2]

   allTR[ib]['deltaperc2'] = ( allTR[ib][0] - allTR[ib][2] ) / allTR[ib][2] * 100
   TRalt[ib]['deltaperc2'] = ( TRalt[ib][0] - TRalt[ib][2] ) / TRalt[ib][2] * 100
   TR40[ib]['deltaperc2'] = ( TR40[ib][0] - TR40[ib][2] ) / TR40[ib][2] * 100
   TRmm[ib]['deltaperc2'] = ( TRmm[ib][0] - TRmm[ib][2] ) /  TRmm[ib][2] * 100

# ---------------------------
# plot daily zonal mean TR time series

for ikey in ['delta', 'delta2', 'deltaperc', 'deltaperc2']:

 lstyle    = ['-',':']
 vmaxs = [0.06, 0.004]
 cmap   = plt.cm.RdBu_r
 xday  = np.arange(nday)

 fig, axes = plt.subplots(nrows=2, ncols=1, figsize=(6,6))
 iax  = 0
 for i, ib in enumerate(bd):
   #imax = np.max(np.abs(allTR[ib]))
   imax = vmaxs[i]
   img = Gpy.plot_zonal_prof( fig, axes[iax], xday, TRdata['lat'], allTR[ib][ikey].T, 
                                 imax*(-1), imax, cmap, extend='both',
                                 cbar=True, clabel='HR (K/d)', ylims=[-70,-20], ylabel=r'Latitude ($\circ$)', 
                                 xlabel='Days after pyroCb event', xticks=xday[::15],
                                 title='Smoke '+ib+' heating rate averaged in 12-18 km' )   
   iax += 1

 plt.tight_layout()
 plt.savefig( '../img/GC_TR_12-18km_region_time_series_'+ikey+'_01-03.png', dpi=300 )
 plt.close()

# ---------------------------
# plot daily zonal mean TR time series
# lstyle    = ['-',':']
# vmins = [-1, -2.5,  -0.005, -0.001, -1, -2.5,]
# vmaxs = [0.5, 0.05, 0.07,    0.032, 0.5, 0.05,]
# cmap   = plt.cm.RdBu_r
# xday  = np.arange(nday)
 if 'perc' not in ikey:
   imax  = [0.031, 0.002]
   imid  = [0.006, 0.001]
   deltav0= [0.002,0.001]
   deltav1= [0.005,0.001]
   deltav = [0.01,0.001]
   
#  elif ikey == 'delta2':
#    imax  = [0.024, 0.002]
#    imid  = [0.008, 0.001]
#    deltav0= [0.002,0.001]
#    deltav1= [0.004,0.001]
#    deltav = [0.01,0.001]  
   
 else:
   imax  = [100, 100]
   imid  = [20, 20]
   deltav0= [10,10]
   deltav1= [10,10]
   deltav = [10,10]

 levels = dict()
 for i in range(len(bd)):
     levels0 = np.arange(imax[i]*(-1), imid[i]*(-1), deltav1[i])
     levels1 = np.arange(imid[i]*(-1), imid[i], deltav0[i])
     levels2 = np.arange(imid[i], imax[i]+deltav1[i]*0.5, deltav1[i])
     levels[i] = np.append( np.append(levels0,levels1), levels2 )
     print(bd[i], levels[i])



 fig, axes = plt.subplots(nrows=2, ncols=1, figsize=(6,6))
 iax  = 0
 
 if 'perc' in ikey:
   iclab = r'$\Delta$' + 'HR (%)'
 else:
   iclab = r'$\Delta$' + 'HR (K/d)'  
   
 for i, ib in enumerate(bd):
   #imax = np.max(np.abs(allTR[ib]))
   img = Gpy.plot_zonal_prof_contour( fig, axes[iax], xday, TRdata['lat'], allTR[ib][ikey].T,
                                 imax[i]*(-1), imax[i], cmap, deltav=deltav[i], extend='both',
                                 yticks=np.arange(-70,-19,10), levels=levels[i],
                                 cbar=True, clabel=iclab, ylims=[-70,-20], ylabel=r'Latitude ($\circ$)',
                                 xlabel='Days after pyroCb event', xticks=xday[::15],
                                 title='Smoke '+ib+' heating rate averaged in 12-18 km' )
   iax += 1

 plt.tight_layout()
 plt.savefig( '../img/GC_TR_12-18km_region_time_series_'+ikey+'01-03b.png', dpi=300 )
 plt.close()


# ---------------------------
# plot daily 40-50S mean TR time series
 cmap   = plt.cm.RdBu_r
 xday  = np.arange(nday)
#imax  = [0.32, 0.01]
#deltav= [0.04,0.001]

 fig, axes = plt.subplots(nrows=2, ncols=1, figsize=(7,6))
 iax  = 0
 #TRalt['SW'][TRalt['SW']<0] = 0.0
 for i, ib in enumerate(bd):
   #imax = np.max(np.abs(allTR[ib]))
   img = Gpy.plot_zonal_prof_contour( fig, axes[iax], xday, TRdata['z_prof'], TRalt[ib][ikey].T,
                                 imax[i]*(-1), imax[i], cmap, deltav=deltav[i], extend='both', levels=levels[i],
                                 cbar=True, clabel=iclab, ylims=[10,25], ylabel='Altitude (km)',
                                 xlabel='Days after pyroCb event', xticks=xday[::15],yticks=np.arange(10,26,5),
                                 title='Smoke '+ib+r' heating rate averaged in 40$^{\circ}$S-50$^{\circ}$S' )
   iax += 1

 plt.tight_layout()
 plt.savefig( '../img/GC_TR_35-45S_alt_time_series_'+ikey+'01-03b.png', dpi=300 )
 plt.close()

