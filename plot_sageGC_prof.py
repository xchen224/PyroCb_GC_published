import os, sys
from datetime import datetime, timedelta
from netCDF4  import num2date, date2index, date2num
from scipy import interpolate
from matplotlib.ticker import MultipleLocator

sys.path.append('/Users/xchen224/anaconda3/envs/xcpy/lib/python3.7/site-packages/mylib/')
from plot_libs import *
import GCpylib as Gpy
import SAGE3_lib as Slib



def pltmesh_timeseries( axes, x, y, z, cmap, vmin, vmax, deltav, 
                      **kwargs):
   
   ext  = kwargs.get( 'extend', 'max')
   pad  = kwargs.get( 'pad', 0.03)
   xlabel = kwargs.get( 'xlabel', None) 
   ylabel = kwargs.get( 'ylabel', None) 
   clabel = kwargs.get( 'clabel', None)
   title  = kwargs.get( 'title', None)
   ylim   = kwargs.get( 'ylim', [np.nanmin(y), np.nanmax(y)])
   xlim   = kwargs.get( 'xlim', [np.nanmin(x), np.nanmax(x)])
   yticks = kwargs.get( 'yticks', np.arange(ylim[0], ylim[1], (ylim[1]-ylim[0])/10) )
   xticks = kwargs.get( 'xticks', np.arange(xlim[0], xlim[1], (xlim[1]-xlim[0])/10) )
   pltline = kwargs.get( 'pltline', False)
   
   img  = axes.pcolormesh( x, y, z, cmap=cmap, vmin=vmin, vmax=vmax )  
   if pltline:
      axes.plot( x[0,:],  kwargs.get( 'h', None), 'o-', color='magenta', markersize=2.5, 
                 label='tropopause' )  
      axes.legend( loc='upper right', bbox_to_anchor=(1, 1.2) ) 
          
#pos1 = axes.get_position()
#pos1a = [pos1.x0, pos1.y0-pos1.height*0.05, pos1.width, 0.02]
#ax_cb = fig.add_axes( pos1a )
   cbar = fig.colorbar(img, shrink=0.98, pad=pad, extend=ext, ticks=np.arange(vmin, vmax+deltav, deltav))  #cax=ax_cb, orientation='horizontal'
   cbar.ax.set_yticklabels(['{:.1f}'.format(x) for x in np.arange(vmin, vmax+deltav, deltav)])
   cbar.ax.set_ylabel( clabel ) 
   axes.set_ylim(ylim) 
   axes.set_yticks(yticks) 
   axes.set_xticks(xticks)
   axes.set_xlabel(xlabel) 
   axes.set_ylabel(ylabel)  
   axes.set_title(title)   
   axes.xaxis.set_minor_locator(MultipleLocator(1))  
   axes.yaxis.set_minor_locator(MultipleLocator(1))       
 
   return img

############
yydir   = '2020'
region  = [-180,180,-70,-20]



######################
# find GC grid box where SAGE locates in
# get aer_prof npz

addstrs   = ['1p6emis_0.016BCpyrex_0.10rg_520_', '1p6emis_0.016BCpyrex_0.25rg_520_','1p6emis_0.016BCpyr_0.25rg_520_']
casenames = ['Non-pyroCb','ExMix pyroCb','InMix pyroCb']
ncase     = len(addstrs)
mGC = dict()

for ic in range(ncase):
   mGC[ic] = dict()
   addstr = addstrs[ic]
   filename = '../data/ext_prof_location_'+addstr+'20-70S_01-03.npz'
   data     = np.load( filename )
   GC       = data['GC_smoke']
   BCmext   = data['GCext_BC']
   OCmext   = data['GCext_OC']
   GC_trpp  = data['GC_trpp']

   if ic == 0:
      sage     = data['sage_prof']
      sageAE   = data['sage_AEprof']
      alt      = data['alt']
      z_prof   = data['z_prof']
      nday     = len(data['npoint'])
      GCwav    = int(addstr.split('_')[-2])
      sagetrpp = data['sage_trpp']
   np_arr0  = data['npixel']
   useidx   = data['use_time']
   print(data['npixel'], data['npoint'], len(data['npoint']), useidx, len(GC_trpp), len(sagetrpp))
 
   GCall = 0
   for key in data.keys():
      if key.startswith('GC_') and 'trpp' not in key:
         print(key)
         GCall += np.copy(data[key])
# GCall = data['GC_PSC'] + data['GC_smoke']

   # define arrays
   npGC_arr   = np.zeros( nday )
   npGC_arr[useidx] = np_arr0
   npS_arr    = data['npoint']
   allGCtrpp = np.full(nday, np.nan)
   allGCtrpp[useidx] = np.array(GC_trpp)
   allsagetrpp = np.full(nday, np.nan)
   allsagetrpp[useidx] = np.array(sagetrpp)
   print(npGC_arr, np.sum(np_arr), GC.shape, sage.shape)
   mean_mext  = dict()

   for idd in range(len(npGC_arr)):
   
      # get profile for the current day
      if idd == 0:
         start_idx = 0
      else:
         start_idx = int(np.sum(npGC_arr[:idd-1]) )  
      GC_prof_idd  = GC[start_idx:start_idx+int(npGC_arr[idd]),:]
      GCall_prof_idd = GCall[start_idx:start_idx+int(npGC_arr[idd]),:]
      BCmext_idd  = BCmext[start_idx:start_idx+int(npGC_arr[idd]),:]
      OCmext_idd  = OCmext[start_idx:start_idx+int(npGC_arr[idd]),:]
      msmoke_idd = data['GCm_smoke'][start_idx:start_idx+int(npGC_arr[idd]),:]
   
      if idd == 0:
         start_idx = 0
      else:
         start_idx = np.sum(npS_arr[:idd-1])  
      sage_prof_idd   = sage[start_idx:start_idx+npS_arr[idd],:]
      sageAE_prof_idd = sageAE[start_idx:start_idx+npS_arr[idd],:]
         
      # mean for each day
      GC_ext_prof   = np.nanmean(GC_prof_idd, axis=0)
      sage_ext_prof = np.nanmean(sage_prof_idd, axis=0)
      sage_AE_prof  = np.nanmean(sageAE_prof_idd, axis=0)
      GCall_ext_prof= np.nanmean(GCall_prof_idd, axis=0)
      GCBCmext      = np.nanmean(BCmext_idd, axis=0)
      GCOCmext      = np.nanmean(OCmext_idd, axis=0)
      smokemass     = np.nanmean(msmoke_idd, axis=0)
   
      # save mean data
      if (idd == 0):
         mGC[ic]['smoke_prof']    = GC_ext_prof.reshape(1,-1)
         mGC[ic]['all_prof']      = GCall_ext_prof.reshape(1,-1)
         mean_sageprof       = sage_ext_prof.reshape(1,-1)
         mean_sageAE         = sage_AE_prof.reshape(1,-1)
         mean_mext['BC']     = GCBCmext.reshape(1,-1)
         mean_mext['OC']     = GCOCmext.reshape(1,-1)
         mean_msmoke         = smokemass.reshape(1,-1)
         
      else:
         mGC[ic]['smoke_prof']    = np.vstack((mGC[ic]['smoke_prof'], GC_ext_prof.reshape(1,-1))) 
         mGC[ic]['all_prof']      = np.vstack((mGC[ic]['all_prof'], GCall_ext_prof.reshape(1,-1))) 
         mean_sageprof       = np.vstack((mean_sageprof, sage_ext_prof.reshape(1,-1))) 
         mean_sageAE         = np.vstack((mean_sageAE, sage_AE_prof.reshape(1,-1)))
         mean_mext['BC']     = np.vstack((mean_mext['BC'], GCBCmext.reshape(1,-1)))
         mean_mext['OC']     = np.vstack((mean_mext['OC'], GCOCmext.reshape(1,-1)))
         mean_msmoke         = np.vstack((mean_msmoke, smokemass.reshape(1,-1)))
      

# ---------------------------
# plot daily mean profile time series
   if GCwav == 1020:
      vmax  = 2.4 #0.0025
      vmax0 = 2.4 #0.0025
      deltav= 0.2
      print( mean_sageprof[62:66,:]*1000)
   #sys.exit()
   else:   
      vmax  = 6 #0.0025
      vmax0 = 6 #0.0025
      deltav= 0.5
   fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(9,3))
   cmap  = plt.cm.jet
   cmap.set_bad('lightgray',1)
   xday  = np.arange(nday)
   xx, yy = np.meshgrid( xday, z_prof )
   img  = pltmesh_timeseries( axes, xx, yy, mGC[ic]['smoke_prof'].T*1000, cmap, 0, vmax0, deltav,
                              pad=0.01, extend='max', clabel=r'$k_{'+str(GCwav)+'}$ (10$^{-3}$km$^{-1}$)',
                              ylim=[15,30], yticks=np.arange(15,31,5), xticks=xday[:nday:15],
                              xlabel='Days after PyroCb event', ylabel='Altitude (km)',
                              title='GC simulated smoke profile (daily averaged)' )
   plt.tight_layout()
   plt.savefig( '../img/GC_smoke_location_prof_daily_mean_'+addstr+'.png', dpi=300 )
   plt.close() 

   fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(9,3))
   cmap  = plt.cm.jet
   cmap.set_bad('lightgray',1)
   xday  = np.arange(nday)
   xx, yy = np.meshgrid( xday, z_prof )
   img  = pltmesh_timeseries( axes, xx, yy, mGC[ic]['all_prof'].T*1000, cmap, 0, vmax0, deltav,
                              pad=0.01, extend='max', clabel=r'$k_{'+str(GCwav)+'}$ (10$^{-3}$km$^{-1}$)',
                              ylim=[15,30], yticks=np.arange(15,31,5), xticks=xday[:nday:15],
                              xlabel='Days after PyroCb event', ylabel='Altitude (km)',
                              title='GC simulated total aerosols profile (daily averaged)' )
   plt.tight_layout()
   plt.savefig( '../img/GC_allaer_location_prof_daily_mean_'+addstr+'.pdf', dpi=300 )
   plt.close() 


   fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(9,3))
   cmap  = plt.cm.jet
   cmap.set_bad('lightgray',1)
   xday  = np.arange(nday)
   xx, yy = np.meshgrid( xday, z_prof )
   img  = pltmesh_timeseries( axes, xx, yy, mGC[ic]['all_prof'].T*1000, cmap, 0, vmax0, deltav,
                              pltline=True, h=allGCtrpp,
                              pad=0.01, extend='max', clabel=r'$k_{'+str(GCwav)+'}$ (10$^{-3}$km$^{-1}$)',
                              ylim=[8,25], yticks=np.arange(10,26,5), xticks=xday[:nday:15],
                              xlabel='Days after PyroCb event', ylabel='Altitude (km)',
                              title='GC simulated total aerosols profile (daily averaged)' )
   print(allGCtrpp)                                
                      
   plt.tight_layout()
   plt.savefig( '../img/GC_allaer_location_prof_daily_mean_trpp_'+addstr+'.pdf', dpi=300 )
   plt.close() 
   #sys.exit()


##
# SAGEIII
fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(9,3))
cmap  = plt.cm.jet
cmap.set_bad('lightgray',1)
xday  = np.arange(nday)
xx, yy = np.meshgrid( xday, alt )
img  = pltmesh_timeseries( axes, xx, yy, mean_sageprof.T*1000, cmap, 0, vmax0, deltav,
                              pad=0.01, extend='max', clabel=r'$k_{'+str(GCwav)+'}$ (10$^{-3}$km$^{-1}$)',
                              ylim=[15,30], yticks=np.arange(15,31,5), xticks=xday[:nday:15],
                              xlabel='Days after PyroCb event', ylabel='Altitude (km)',
                              title='SAGEIII aerosol profile (daily averaged)' )      
plt.tight_layout()
plt.savefig( '../img/SAGE3_smoke_location_prof_daily_mean_'+str(GCwav)+'.pdf', dpi=300 )
plt.close() 


fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(9,3))
cmap  = plt.cm.jet
cmap.set_bad('lightgray',1)
xday  = np.arange(nday)
xx, yy = np.meshgrid( xday, alt )
img  = pltmesh_timeseries( axes, xx, yy, mean_sageprof.T*1000, cmap, 0, vmax0, deltav,
                              pltline=True, h=allsagetrpp,
                              pad=0.01, extend='max', clabel=r'$k_{'+str(GCwav)+'}$ (10$^{-3}$km$^{-1}$)',
                              ylim=[8,25], yticks=np.arange(10,26,5), xticks=xday[:nday:15],
                              xlabel='Days after PyroCb event', ylabel='Altitude (km)',
                              title='SAGEIII aerosol profile (daily averaged)' )       
plt.tight_layout()
plt.savefig( '../img/SAGE3_smoke_location_prof_daily_mean_trpp_'+str(GCwav)+'.pdf', dpi=300 )
plt.close() 


fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(9,3))
cmap  = plt.cm.jet
cmap.set_bad('lightgray',1)
cmap.set_over('w',1)
if GCwav == 520:
   mask = (mean_sageprof < 1.5e-3 )
else:
   mask = (mean_sageprof < 3e-4 )   
mean_sageAE[mask] = 999
xday  = np.arange(nday)
xx, yy = np.meshgrid( xday, alt )
img  = pltmesh_timeseries( axes, xx, yy, mean_sageAE.T, cmap, 1.3, 2.2, 0.1,
                              pltline=True, h=allsagetrpp,  
                              pad=0.01, extend='min', clabel=r'AE$_{520-1020}$',
                              ylim=[8,25], yticks=np.arange(10,26,5), xticks=xday[:nday:15],
                              xlabel='Days after PyroCb event', ylabel='Altitude (km)',
                              title='SAGEIII AE profile (daily averaged)' )      
plt.tight_layout()
plt.savefig( '../img/SAGE3_AE_location_prof_daily_mean.pdf', dpi=300 )
plt.close() 

