import os, sys, pickle
import datetime

sys.path.append('/Users/xchen224/anaconda3/envs/xcpy/lib/python3.7/site-packages/mylib/')
from plot_libs import *
import CERES_lib as Clib
import MLS_lib as MLS
from scipy import stats

#######

def find_day_filename( filename ):
    '''
    extract date and time from filename
    '''
    
    time_info = filename.split('_')[-3]
    yy        = int(time_info[:4])
    day       = int(time_info[5:9])
    time      = int(time_info[10:])
          
    return yy, day, time
        
############
#region  = [100,-165,-35,-5]
#region  = [-30,-160,-45,5]
#plt_region = [-30,200, -45,5]
#lon_0 = 85
region  = [-180,180,-40,0]
plt_region = [0,360, -40,0]
lon_0 = 180
p_eqdc  = [85, -30, 30000000, 6000000]
#laea    = {'lat_ts':-60,'lat_0':-90,'lon_0':-90, 'bdlat':-0.1}
laea = {'lat_ts':-80,'lat_0':-25,'lon_0':85, 'width':22000000,'height':4500000}
#vol_pos = [184.62, -20.57]
vol_pos = [-175.38, -20.57]
alldata = dict()


datadir = '/Dedicated/jwang-data/shared_satData/CERES/EBAF-TOA/'
#datadir = '/Dedicated/jwang-data/shared_satData/CERES/SSF1deg/Monthly/'
days    = np.arange(12) 
years   = np.arange(2005,2023)
all_dd  = dict()
ave_dd  = dict()
anom_zonal  = dict()
y_dd  = dict()
glb_mean = dict()

for i, iday in enumerate(days):
   
   for j, yy in enumerate(years):
   
      itime  = datetime.datetime(yy,iday+1,1)
      day_str= itime.strftime('%Y%m')
      print('start ', day_str)
  
      files = glob.glob( datadir + 'CERES_EBAF-TOA_Ed4.1_Subset_'+day_str+'-*.nc' )
      #files = glob.glob( datadir + 'CERES_SSF1deg-Month_Aqua-MODIS_Ed4.1_Subset_'+day_str+'-*.nc' )
      if len(files) == 0:
         print('No file for '+day_str)
         continue
         
      # read each nc file
      idata = Clib.read_nc( files[0], prefix=['toa','solar'] )   
      #print(list(idata.keys()))
      lats  = idata['lat']
      lons  = idata['lon']
      geo_vars = ['lat','lon','time']
      flux_vars = []
      for key in idata.keys():
         if key not in geo_vars:
            idata[key][idata[key] < -900] = np.nan
         if key in geo_vars or (key == 'aux_ocean_mon'):
            continue
         elif 'all' in key and ('solar' not in key):
            continue
         elif 'alb' in key or ('num' in  key):
            continue      
         flux_vars.append( key )
      #print(flux_vars)
      nlat  = len(lats)
      nlon  = len(lons)
      
      if (j == 0):
        for key in flux_vars:
            y_dd[key] = np.full( (len(years), nlat, nlon), np.nan)   
            print('initialize y_dd ',iday+1, yy, key)
        if (i == 0):
         for key in flux_vars:
            all_dd[key] = np.full( (len(years), len(days), nlat, nlon), np.nan)
            ave_dd[key] = np.full( (1, len(days), nlat, nlon), np.nan)
            glb_mean[key] = np.full( (len(years), len(days)), np.nan )
            print('initialize ave_dd ',iday+1, yy, key)
  
      for key in flux_vars:
         if ('sw' in key) or ('net' in key):
            y_dd[key][j,:,:] = idata[key][0,:,:] # idata['toa_solar_all_mon'][0,:,:] - 
         elif 'lw' in key:
            y_dd[key][j,:,:] = idata[key][0,:,:]   
         elif 'solar' in key:
            y_dd[key][j,:,:] = idata['solar_mon'][0,:,:]   
         else:
            y_dd[key][j,:,:] = idata[key][0,:,:]  
         all_dd[key][j,i,:,:] = y_dd[key][j,:,:]
#          neg  = np.where(y_dd[key][j,:,:] < 0)
#          if len(neg[0]) > 0:
#             print(key, i, j, lats[neg[0]], lons[neg[1]], idata['toa_solar_all_mon'][0,:,:][neg], idata[key][0,:,:][neg])
#             sys.exit()
         glb_mean[key][j,i]  = np.nanmean(y_dd[key][j,:,:])
         
      #all_dd['aux_ocean_mon'][j,i,:,:] = idata['aux_ocean_mon'][0,:,:] 
      #glb_mean['toa_sw_num_obs_all_mon'][j,i] = np.nansum(idata['toa_sw_num_obs_all_mon'][0,:,:])
         
    
   for key in flux_vars:   
      ave_dd[key][0,i,:,:] = np.nanmean( y_dd[key], axis=0 )
      

print(np.where(np.isnan(ave_dd[key]))[3])
for key in flux_vars:
 print(key)
 for i in days:
   print('average:', i+1, np.nanmin(ave_dd[key][0,i,:,:]), np.nanmax(ave_dd[key][0,i,:,:]) )


print('global mean:')
for key in flux_vars:
   if 'lw' in key or ('precipw' in key):
      glb_anom = np.reshape( glb_mean[key] - np.tile(np.nanmean(glb_mean[key], axis=0, keepdims=True), (len(years),1)), (-1,1))
      fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(10,2))
      axes.plot( np.arange(len(glb_anom)), glb_anom, marker='o', lw=1.2)
      axes.set_xticks( np.arange(len(glb_anom))[::12] )
      axes.set_xticklabels( np.arange(2005,2023) )
      axes.set_ylabel('LW Flux')
      axes.set_title( key )
      plt.tight_layout() 
      plt.savefig('img/CERES_EBAF_glbanom_'+key+'_allyears.png',format='png', dpi=300 )      
      plt.close() 
      print(key, np.nanmean(glb_mean[key], axis=0))
   elif 'sw' in key:
      glb_anom = np.reshape( glb_mean[key] - np.tile(np.nanmean(glb_mean[key], axis=0, keepdims=True), (len(years),1)), (-1,1))
      fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(10,2))
      axes.plot( np.arange(len(glb_anom)), glb_anom, marker='o', lw=1.2)
      axes.set_xticks( np.arange(len(glb_anom))[::12] )
      axes.set_xticklabels( np.arange(2005,2023) )
      axes.set_ylabel('SW Flux')
      axes.set_title( key )
      plt.tight_layout() 
      plt.savefig('img/CERES_EBAF_glbanom_'+key+'_allyears.png',format='png', dpi=300 )      
      plt.close() 
      print(key, np.nanmean(glb_mean[key], axis=0))
      

# zonal mean
lons[lons<0] += 360
lon2D, lat2D = np.meshgrid( lons, lats )
print('2d lat:', lat2D)
for key in flux_vars:
#    
#    # ENSO mask
#    for inum in Nino_reg.keys():
#       lat_idx = (lat2D >= Nino_reg[inum][2]) & (lat2D <= Nino_reg[inum][3])
#       lon_idx = (lon2D >= Nino_reg[inum][0]) & (lon2D <= Nino_reg[inum][1])
#       mask    = (lat_idx & lon_idx)
#       all_dd[key][:,:,mask] = np.nan
#      
#    # land mask
#    all_dd[key][all_dd['aux_ocean_mon'] < 95] = np.nan 
#    
#    # too little obs num
#    avenum  = np.nanmean( glb_mean['toa_sw_num_obs_all_mon'], axis=0, keepdims=True )
#    anomnum = glb_mean['toa_sw_num_obs_all_mon'] - np.tile( avenum, (len(years),1) )
#    mask    = (np.abs(anomnum) > 0.2*np.tile( avenum, (len(years),1) ))
#    print(np.where(mask))
#    all_dd[key][mask,:,:] = np.nan
   
   anom_dprof = all_dd[key] - np.tile( ave_dd[key], (len(years),1,1,1) )
   anom_dd3D  = np.reshape( anom_dprof, (-1,nlat, nlon) )   #
   anom_zonal[key] = np.nanmean( anom_dd3D, axis=2 )
   #anom_zonal[key] = np.reshape( anom_dprof, (-1,nlat) ) 
   #print(anom_zonal[key][:,90])

# plot zonal mean  
fig, axes = plt.subplots(nrows=len(flux_vars), ncols=1, figsize=(12,2*len(flux_vars)))
axs       = axes.flatten()
cmap = plt.cm.bwr
cmap.set_bad('w')
sxidx = 0
exidx = anom_zonal[flux_vars[0]].shape[0]
startyy = 2005
      
for il in range(len(flux_vars)):
      varname = flux_vars[il]
      print(varname,)
      xday = np.arange(anom_zonal[varname].shape[0])
      if 'skint' in varname:
         vmin = -1.2
         vmax = 1.21
         delta= 0.2  
      elif 'precipw' in varname:
         vmin = -0.6
         vmax = 0.61
         delta= 0.1 
                   
      else:
         if 'lw' in varname:
           vmin = -5
           vmax = 5.1
           delta= 1
         else:
           vmin = -4
           vmax = 4.1   
           delta= 1
      
      usedata = anom_zonal[varname][sxidx:exidx,:]
      uselat  = lats    
      levels = np.arange(vmin, vmax, delta)  
      MLS.plot_timeseries( axs[il], xday[sxidx:exidx], uselat, usedata, 
                              yticks=np.arange(-40,41,20), ylims=[-50,50], 
                              cbar=True, xticks=xday[sxidx:exidx:12],xticklabel=np.arange(startyy,2023),
                              vmin=vmin, vmax=vmax, cmap=cmap,levels=levels,
                              title=varname+' anomaly', 
                              ylabel=r'Latitude ($\circ$)', 
                              cbar_ylabel= r'$\Delta$Flux (Wm$^{-2}$)', set_xminor=True, plt_lines=True)                                            
                                          
plt.tight_layout() 
plt.savefig('img/CERES_EBAF_allanom_zonal_mon_allyears.png',format='png', dpi=300 )      
plt.close()
   
# detrend anomaly
detr_data = dict()
reg_data  = dict()
xday      = np.arange(anom_zonal[key].shape[0])
xticks    = xday[::12]  
for key in flux_vars:
   detr_data[key] = np.full( anom_zonal[key].shape, np.nan)
   reg_data[key]  = np.full( (2,nlat), np.nan)
   
for il, key in enumerate(flux_vars):

   fig, axes = plt.subplots(nrows=int(nlat/10), ncols=1, figsize=(9,1.2*int(nlat/10)))
   il        = 0
   
   for ilat in range(nlat):
      
      # linear regression
      nanidx = np.where(~np.isnan(anom_zonal[key][:,ilat]))[0]
      if len(nanidx) > 0:
         slope, intercept, correlation, p_value_slope, std_error = stats.linregress(xday[nanidx], anom_zonal[key][nanidx,ilat])
         regy = (slope * xday) + intercept
         deltay = anom_zonal[key][:,ilat] - regy
         reg_data[key][0,ilat] = slope
         reg_data[key][1,ilat] = intercept
      else:
         print('NAN:', lats[ilat], key)
         deltay = np.full( len(xday), np.nan )  
         regy   = np.full( len(xday), np.nan ) 
         reg_data[key][:,ilat] = np.nan
      
      if ilat%10 == 0: 
         axes[il].plot( xday, anom_zonal[key][:,ilat], color='k', label='Lat = '+str(lats[ilat]) )
         axes[il].plot(xday, regy, color='r',)    # label='regression'
         axes[il].set_ylabel( r'$\Delta$ Flux (Wm-2)' )
         axes[il].legend(loc='upper right', ncol=2)
         axes[il].set_xticks(xticks)
         axes[il].set_xticklabels(np.arange(2005,2023))
         axes[il].axhline(y = 0, color = 'k', lw=0.2, linestyle = '--')
         il += 1
         
      detr_data[key][:,ilat] = deltay   

   plt.tight_layout() 
   plt.savefig('img/CERES_EBAF_fluxanom_linear_allyears_'+key+'.png', format='png', dpi=300 )      
   plt.close()   
   
   

# save            
np.savez('./data/CERES_EBAF_fluxanom_detrend_monthly_mean.npz', SW=detr_data['toa_sw_clr_c_mon'],
         LW=detr_data['toa_lw_clr_c_mon'], Net=detr_data['toa_net_clr_c_mon'],lats=lats)
         
