import os, sys, pickle
import datetime
from scipy import stats
from matplotlib.ticker import MultipleLocator

sys.path.append('/Users/xchen224/anaconda3/envs/xcpy/lib/python3.7/site-packages/mylib/')
from plot_libs import *
import MLS_lib as MLS
import GCpylib as Gpy


############

add_strs = ['1p6_In_rg25_sm15_mrat15','1p6_Ex_rg25_sm15_mrat15']
#add_strs = ['1p6_Ex_rg25_sm15_mrat15','1p6_Ex_rg10_sm15_mrat15']
comp = False
if comp:
   alltype = dict.fromkeys(add_strs)

for ic in range(len(add_strs)):

 add_str = add_strs[ic]
 
 mms    = np.arange(7) # months
 allmm  = dict()
 allmm['region_RF'] = dict()
 allmm['zm_RF'] = dict()
 allmm['TR']    = dict()
 mmnames = []

 for im in mms:
   im_str = '{:0>2d}'.format(im+1)
   itime = datetime.datetime(2020,im+1,1)
   mmnames.append( itime.strftime('%B') )
   with open('../data/ANYSO_FLdata_region_mm'+im_str+'_'+add_str+'.pickle', 'rb') as f:
      data0 = pickle.load(f)
      
   if im == 0:
      lats = data0['lat']
      z_prof = data0['z_prof'] 
      specs  = list(data0['region_RF'].keys())
      for key in data0['region_RF'].keys():
         allmm['region_RF'][key] = dict()
         allmm['zm_RF'][key] = dict()
         fluxnames = list(data0['region_RF'][key].keys())
         for key2 in data0['region_RF'][key].keys():
            allmm['region_RF'][key][key2] = []
            allmm['region_RF'][key][key2].append( data0['region_RF'][key][key2] )
            allmm['zm_RF'][key][key2] = np.reshape( data0['zm_RF'][key][key2], (1, len(lats)))
      
      for key in data0['TR'].keys():
         allmm['TR'][key] = np.reshape( data0['TR'][key], (1, data0['TR'][key].shape[0], data0['TR'][key].shape[1]))
         
   else:
      for key in data0['region_RF'].keys():
         for key2 in data0['region_RF'][key].keys():
            allmm['region_RF'][key][key2].append( data0['region_RF'][key][key2] )
            zmdata = np.reshape( data0['zm_RF'][key][key2], (1, len(lats)))
            allmm['zm_RF'][key][key2] = np.concatenate( (allmm['zm_RF'][key][key2], zmdata), axis=0 )
                  
      for key in data0['TR'].keys():
         TRdata = np.reshape( data0['TR'][key], (1, data0['TR'][key].shape[0], data0['TR'][key].shape[1]))
         allmm['TR'][key] = np.concatenate( (allmm['TR'][key], TRdata), axis=0 )
         

 nlat    = len(lats)
 print(mmnames)
 
 if comp:
   alltype[add_str] = allmm

 for isp in specs:
 
   print('start ',isp, add_str)

   # A. plot radiative flux time series  
   fig, axes = plt.subplots(nrows=int(len(fluxnames)/2), ncols=2, figsize=(10,2.6*int(len(fluxnames)/2)))
   axs       = axes.flatten()
   cmap = plt.cm.RdBu_r #plt.cm.bwr
   cmap.set_bad('w')
   
#    if isp == 'smoke':
#       print( isp, add_str, allmm['zm_RF'][isp][fluxnames[0]] )
#       if ic == 1:
#          sys.exit() 
      
   for il in range(len(fluxnames)):
      varname = fluxnames[il]
      xday = np.arange(allmm['zm_RF'][isp][varname].shape[0])
      print('start ',varname)
      if 'SW' in varname:
         vmin = -1
         vmax = 1
         levels = np.arange(-2, 2.2, 0.4)
         wavstr = 'SW'
      elif 'net' in varname:
         vmin = -1
         vmax = 1
         levels = np.arange(-2, 2.2, 0.4)
         wavstr = 'Net'
      else:  
         vmin = np.nanmin(allmm['zm_RF'][isp][varname])  
         vmax = np.nanmax(allmm['zm_RF'][isp][varname])  
         imax = np.max(np.abs(np.array([vmin,vmax])))
         delta = imax*2/10
         if imax == 0.0:
            continue
         print( allmm['zm_RF'][isp][varname])
         levels = np.arange(-imax, imax+delta/2, delta)  
         wavstr = ''
      print( levels[0], levels[-1])   
         
      MLS.plot_timeseries( axs[il], xday, lats, allmm['zm_RF'][isp][varname], 
                              yticks=np.arange(-60,-19,20), ylims=[-65,-20], 
                              cbar=True, xticks=xday,xticklabel=mmnames,
                              vmin=levels[0], vmax=levels[-1], cmap=cmap,levels=levels,
                              title=varname.replace('_',' ')+' radiative forcing', 
                              ylabel=r'Latitude ($\circ$)', extend='both',
                              cbar_ylabel=wavstr+r' RF (Wm$^{-2}$)', set_xminor=False, plt_lines=True)                                            
                                          
   plt.tight_layout() 
   plt.savefig('../img/GC_FLRF_'+isp+'_zonal_monb_'+add_str+'.png',format='png', dpi=300 )      
   plt.close()   


#####################
# delta
if comp:

  for isp in ['smoke']:

   # A1. plot radiative flux time series  
   fig, axes = plt.subplots(nrows=int(len(fluxnames)/2), ncols=2, figsize=(10,2.6*int(len(fluxnames)/2)))
   axs       = axes.flatten()
   cmap = plt.cm.RdBu_r #plt.cm.bwr
   cmap.set_bad('w')
   
#    if isp == 'smoke':
#       print( isp, add_str, allmm['zm_RF'][isp][fluxnames[0]] )
#       if ic == 1:
#          sys.exit() 
      
   for il in range(len(fluxnames)):
      varname = fluxnames[il]
      xday = np.arange(allmm['zm_RF'][isp][varname].shape[0])
      if 'SW' in varname:
         vmin = -1
         vmax = 1
         if 'rg10' in add_strs[1]:
            levels = np.arange(-0.5, 0.6, 0.1)
         else:   
            levels = np.arange(-0.05, 0.052, 0.01)
         wavstr = 'SW'
      elif 'net' in varname:
         vmin = -1
         vmax = 1
         levels = np.arange(-0.05, 0.052, 0.01)
         wavstr = 'Net'
      else:  
         vmin = np.nanmin(allmm['zm_RF'][isp][varname])  
         vmax = np.nanmax(allmm['zm_RF'][isp][varname])  
         imax = np.max(np.abs(np.array([vmin,vmax])))
         delta = imax*2/10
         levels = np.arange(-imax, imax+delta/2, delta)  
         wavstr = ''
      print(varname, levels[0], levels[-1])  
      
      pltdata = alltype[add_strs[0]]['zm_RF'][isp][varname] - alltype[add_strs[1]]['zm_RF'][isp][varname] 
         
      MLS.plot_timeseries( axs[il], xday, lats, pltdata, 
                              yticks=np.arange(-60,-19,20), ylims=[-70,-20], 
                              cbar=True, xticks=xday,xticklabel=mmnames,
                              vmin=levels[0], vmax=levels[-1], cmap=cmap,levels=levels,
                              title=varname.replace('_',' ')+' radiative forcing', 
                              ylabel=r'Latitude ($\circ$)', extend='both',
                              cbar_ylabel=wavstr+r' $\Delta$RF (Wm$^{-2}$)', set_xminor=False, plt_lines=True)                                            
                                          
   plt.tight_layout() 
   plt.savefig('../img/GC_FLRF_'+isp+'_zonal_monb_delta_'+add_strs[0][4:]+'.png',format='png', dpi=300 )      
   plt.close()   
   
   
