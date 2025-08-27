import os, sys
import datetime
from scipy import stats
from matplotlib.ticker import MultipleLocator

sys.path.append('/Users/xchen224/anaconda3/envs/xcpy/lib/python3.7/site-packages/mylib/')
from plot_libs import *
import MLS_lib as MLS


############




# ---------------------------------------
# C. Monthly EBAF data
startyy = 2005

days    = np.arange(12) # months
years   = np.arange(2005,2023)


data0    = np.load( '../data/CERES_EBAF_fluxanom_detrend_monthly_mean.npz' )
lats    = data0['lats']
all_vars = list(data0.keys())
all_vars.remove('lats')
print(all_vars)
nlat    = len(lats)

yynday  = 12
sxidx   = (startyy - 2005)*yynday
exidx   = (2022 - 2005)*yynday +3
print('idx:', sxidx, exidx,len(all_vars))

atm_vars  = ['TPW','SST']

# C1. plot detrend anomaly zonal distribution time series at different pressures   
fig, axes = plt.subplots(nrows=len(all_vars), ncols=1, figsize=(12,2*len(all_vars)))
axs       = axes.flatten()
cmap = plt.cm.bwr
cmap.set_bad('w')
      
for il in range(len(all_vars)):
      varname = all_vars[il]
      print(varname,data0[varname])
      xday = np.arange(data0[varname].shape[0])
      if varname in atm_vars:
         vmin = -1
         vmax = 1
         delta= 0.2         
      else:
         vmin = -5
         vmax = 5.1
         delta= 1
      if varname == 'SW':
         vmin = -3
         vmax = 3
         levels = np.arange(-3, 3.1, 0.5)
      else:    
         levels = np.arange(vmin, vmax, delta)  
      MLS.plot_timeseries( axs[il], xday[sxidx:exidx], lats, data0[varname][sxidx:exidx,:], 
                              yticks=np.arange(-40,1,20), ylims=[-50,0], 
                              cbar=True, xticks=xday[sxidx:exidx:12],xticklabel=np.arange(startyy,2023),
                              vmin=vmin, vmax=vmax, cmap=cmap,levels=levels,
                              title='Detrended TOA '+varname+' flux anomaly', 
                              ylabel=r'Latitude ($\circ$)', 
                              cbar_ylabel= varname+r' $\Delta$Flux (Wm$^{-2}$)', set_xminor=True, plt_lines=True)                                            
                                          
plt.tight_layout() 
plt.savefig('../img/CERES_EBAF_allanom_detrend_zonal_mon_allyears.png',format='png', dpi=300 )      
plt.close()   

# C1b. Adjust latitude range for ANYSO event
startyy2 = 2020 
sxidx2   = (startyy2 - 2005)*yynday
exidx2   = (startyy2 - 2005)*yynday + 7
fig, axes = plt.subplots(nrows=len(all_vars), ncols=1, figsize=(5,2.6*len(all_vars)))
axs       = axes.flatten()
cmap = plt.cm.RdBu_r #plt.cm.bwr
cmap.set_bad('w')
mmnames = []
for im in range(7):
   im_str = '{:0>2d}'.format(im+1)
   itime = datetime.datetime(2020,im+1,1)
   mmnames.append( itime.strftime('%B') )
      
for il in range(len(all_vars)):
      varname = all_vars[il]
      print(varname,data0[varname])
      xday = np.arange(data0[varname].shape[0])
      if varname in atm_vars:
         vmin = -1
         vmax = 1
         delta= 0.2         
      else:
         vmin = -5
         vmax = 5.1
         delta= 1
      if varname == 'SW':
         vmin = -3.5
         vmax = 3.5
         levels = np.arange(-3.5, 3.6, 0.5)
      else:    
         levels = np.arange(vmin, vmax, delta)  

      MLS.plot_timeseries( axs[il], xday[sxidx2:exidx2], lats, data0[varname][sxidx2:exidx2,:]*(-1), 
                              yticks=np.arange(-60,-19,20), ylims=[-65,-20], extend='both',
                              cbar=True, xticks=xday[sxidx2:exidx2:1],xticklabel=mmnames,
                              vmin=vmin, vmax=vmax, cmap=cmap,levels=levels,
                              title='CERES TOA '+varname+' radiative flux anomaly', 
                              ylabel=r'Latitude ($\circ$)', 
                              cbar_ylabel= varname+r' RF (Wm$^{-2}$)', set_xminor=False, plt_lines=True)                                            
                                          
plt.tight_layout() 
plt.savefig('../img/CERES_EBAF_allanom_detrend_zonal_mon_2020_ANYSO.pdf',format='pdf', dpi=300 )      
plt.close()   

