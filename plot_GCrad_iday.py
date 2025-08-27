#!/usr/bin/env python
#
# DESCRIPTION:
# Plot the emission flux map 
# --- Xi Chen (2021. OCT)
# ----------------------------------------------------------------------

# ----------------------------------------------------------------------
# Dependencies 
# ----------------------------------------------------------------------
import os, sys
import numpy as np
import datetime
import imageio
from netCDF4  import num2date, date2index, date2num

import mylib.GCpylib as Gpy
from mylib.plot_libs import *

sys.path.append('/Dedicated/jwang-data2/xchen/StratAero/SAGE3')
import ompslimb as omps

def add_edge_grid( data2d ):
   '''
   data2d: (lat, lon)
   '''
   output = np.empty( (data2d.shape[0], data2d.shape[1]+1) )
   output[:,:-1] = data2d
   output[:,-1]  = (data2d[:,0] + data2d[:,-1])/2
   
   return output
   
   
def uniformity3x3( data2d, vmax=0, num=0, self_define=False, rat=0 ):

   #-- new array for uniformity
   nx, ny = data2d.shape
   unif = np.empty( (nx, ny,) )
   unif[:] = np.nan
   arr = np.empty( (nx, ny,) )
   mask_unif = arr.astype(bool)
   mask_unif[:] = False
   #print('initialize:', mask_unif, type(mask_unif))

   #-- now calculate max-diff of the 3x3 array
   for ix in range(1, nx-1):
      for iy in range(1, ny-1):
         subdata = data2d[ix-1:ix+2,iy-1:iy+2]
         #unif[ix,iy] = np.nanmax(subdata) - np.nanmin(subdata)
         unif[ix,iy] = np.nanstd(subdata)
         vmean = np.nanmedian(subdata)
         if self_define:
            vmax = rat * vmean
         if unif[ix,iy] > abs(vmax):
            idx = np.argmax( np.abs(subdata) )
            mask_unif[idx] = True

   #-- return uniformity, and mask (True for cloud)
   return unif, mask_unif
  
def std_filter( reg2d, times=5 ):

   idx = (np.abs(reg2d) > 1e-12)
   vmean = np.nanmedian( reg2d[idx] )
   vstd  = np.nanstd( reg2d[idx] )
   thresh0 = vmean - times * vstd
   thresh1 = vmean + times * vstd
   mask  = np.logical_or( np.abs(reg2d) < thresh0, np.abs(reg2d) > thresh1 )
   
   return mask
     
###################
# define files
add_str         = 'Ex_rg10_sm15_mrat15'
GCrundir        = '/Dedicated/jwang-data2/xchen/GC/PyroCb/af_ANYSO_merra2_2by2.5_addCO_1p6emis_benchmark_kpp/OutputDir/' #du_ANYSO_merra2_2by2.5
FLrundir        = '/Dedicated/jwang-data2/xchen/RadF/ANYSO/SMK_1p6/'+add_str+'/' #
onefile         = False
plot_iaod       = True
specs           = ['BCPI','BCPO','OCPI','OCPO']
phase_str       = 'run.Noaer/'#'af_phase1/'
savedir         = 'RF_PyroCb_'+add_str+'/'
#region          = [120,240,-65,-5] # af_phase1
region          = [0,360,-70,-20] # af_phase2

# specify the time to plot
if onefile:
   time  = '20191230_0900z'
else:
   time  = '*'   
# all output files including AOD
#allfiles = sorted( glob.glob( FLrundir + phase_str +'Noaer.*.'+time +'.nc4') )
  #print(files)

z_prof = np.arange(7,31,0.5)
laea = {'proj':'splaea', 'lat_ts':-60,'lat_0':-90,'lon_0':-90, 'bdlat':-5}
region_mass = []
region_smass = []
ispRF = dict()
region_RF = dict()
for isp in range(len(specs)):
   ispRF[specs[isp]] = dict()
   region_RF[specs[isp]] = dict()
region_RF['smoke'] = dict()
region_TR = dict()
for key in ['SW','LW']:
   region_TR[key] = np.array([])

# each file
months = np.arange(3)
for im in months:
 imonth = months[im] + 1
 im_str = '{:0>2d}'.format(imonth)
 mm_str = (datetime.datetime( 2020, imonth, 1)).strftime( '%b' )
 files = sorted( glob.glob( FLrundir + phase_str +'Noaer.'+im_str+'.*.nc4') )
 
 for ifile in files:
   fname    = ifile.split('/')[-1]
   idate    = fname.split('.')[-2][:-1]
   print('begin time:', idate)
   
   fldata  = Gpy.read_nc( ifile, prefix=None )
   ntracer = len(fldata['Tracer_Name']['value'])
   print(fldata.keys(), ntracer, str(fldata['Tracer_Name']['value'][0],'utf-8'))
   
   ntime = len(fldata['time']['value'])
#    lon_bnds   = np.append( fldata['lon_bnds']['value'][:,0],fldata['lon_bnds']['value'][-1,1] )
#    #print('lon_bnds', lon_bnds.shape, lon_bnds) 
#    lat_bnds   = fldata['lat_bnds']['value'][:,0] #np.append( fldata['lat_bnds']['value'][:,0],fldata['lat_bnds']['value'][-1,1] )
#    lons, lats = np.meshgrid( lon_bnds, lat_bnds )
   lons, lats = np.meshgrid( fldata['lon']['value'], fldata['lat']['value'] )
   start_time = datetime.datetime.strptime( idate, '%Y%m%d_%H%M' )
   print(fldata['lon']['value'], fldata['lat']['value'])
   #print(lons, lats)
   region_ilat = np.where((fldata['lat']['value'] >= region[2]) & (fldata['lat']['value'] <= region[3]))[0]
   #print(lons, lats)
   #sys.exit()
   
   # read corresponding GC Met data
   metfile = 'GEOSChem.StateMet.'+idate+'z.nc4'
   metdata = Gpy.read_nc( GCrundir + metfile )
   GCtimes = metdata['time']['value']
   GCtidx  = []
   id_strtime = []
#    fldata['Met_BXHEIGHT'] = metdata['Met_BXHEIGHT']['value']
#    fldata['Met_Z0']       = metdata['Met_Z0']['value']
#    fldata['Met_TropHt']   = metdata['Met_TropHt']['value']
#    trpl = metdata['Met_TropLev']['value'][0,:,:]
#    print(np.nanmin(trpl), np.nanmax(trpl))
   
   for it in range(ntime):
      minutes = fldata['time']['value'][it]
      newtime = start_time + datetime.timedelta( minutes=int(minutes) )
      strtime = newtime.strftime('%Y%m%d_%H%M')
      id_strtime.append( strtime )
      tidx    = np.argmin(np.abs(GCtimes - minutes))
      GCtidx.append( tidx )
      
    
   
   # group variables
#    TOAvars   = []
#    sfcvars   = []
#    heatvars  = []
#    solarvars = []
#    aervars   = []
#    for key in fldata.keys():  
#           if ( len(fldata[key]['value'].shape) == 1 ):
#              continue
#                
#           # fluxes
#           if key.endswith('TOA'):
#              TOAvars.append( key )
#           elif (key.endswith('SFC') and (key != 'ALB_SFC')):
#              sfcvars.append( key )
#           elif key.startswith('TR'):
#              heatvars.append( key )     
#           elif key.startswith('SOL'):
#              solarvars.append( key )           
#           else:  # aerosols
#              aervars.append( key )
   
   # smoke species loop          
   smoke = 0   
   smoke_mass = 0  
   id_RF = dict()
   id_tr = dict()
   id_intptr = dict()
   for bd in ['SW','LW']:
      id_tr['TR_'+bd]   = 0
      id_intptr['TR_'+bd]   = np.full( (ntime,len(z_prof),len(fldata['lat']['value']),len(fldata['lon']['value'])), np.nan )
      for pos in ['TOA','SFC']:  
         id_RF['C'+bd+'_'+pos] = 0
         
   for isp in range(len(specs)):
      
      # read each species
      isp_file = ifile.replace('Noaer',specs[isp])
      isp_fldata  = Gpy.read_nc( isp_file, prefix=None )
      
      # AOD at 0.7-1.3um
      mass  = np.ma.filled( isp_fldata['AMASS']['value'][0,:,:,:,:], fill_value=np.nan) 
      AODp  = np.ma.filled( isp_fldata['AOD']['value'][0,0,:,:,:,:], fill_value=np.nan)
      AODp[AODp < 0] = np.nan
      smoke += AODp
      smoke_mass += mass
      
      #for it in range(ntime):
        # calculate each radiative forcing  
        #-- open a file instance to plot
      figsize=(8.,9)
      fig, axes = plt.subplots(nrows=6, ncols=1, figsize=figsize)
      axs  = axes.flatten()
      imgfile   = '../img/'+savedir+'RF-' + specs[isp]+'-clearsky-'+idate.split('_')[0]+ '.png'
      cmap = plt.cm.bwr
      cmap.set_bad('w',1)
      lons[lons < 0] += 360
            
      iax = 0      
      id_radf = dict()
      for bd in ['SW','LW']:
          # heating rate
          tr_delta = isp_fldata['TR_'+bd]['value'][0,:,:,:,:] - fldata['TR_'+bd]['value'][0,:,:,:,:]
          usedata  = tr_delta * 3600 * 24 # K/s --> K/day
          usedata[np.abs(usedata) > 10] = np.nan
          
          id_tr['TR_'+bd] += usedata
          
          for pos in ['TOA','SFC']:
            d_data0 = fldata['C'+bd+'D'+'_'+pos]['value'][0,:,:,:]
            d_data1 = isp_fldata['C'+bd+'D'+'_'+pos]['value'][0,:,:,:] 
            #d_data0[np.abs(d_data0) < 1e-6] = 0.0
            #d_data1[np.abs(d_data1) < 1e-6] = 0.0
            # radiative forcing 
            inet = d_data1 - isp_fldata['C'+bd+'U'+'_'+pos]['value'][0,:,:,:]
            net0 = d_data0 - fldata['C'+bd+'U'+'_'+pos]['value'][0,:,:,:]
            
            id_isprf = np.mean((inet - net0),axis=0)[region_ilat,:]
            id_isprf[np.abs(id_isprf) > 150] = np.nan            
                        
            # check std
            #mask = std_filter(id_isprf)
            #unif, mask_unif = uniformity3x3( id_isprf, vmax=0, num=0, self_define=True, rat=0.9 )
            #id_isprf[mask_unif] = np.nan

            id_radf['C'+bd+'_'+pos]  = id_isprf
            id_RF['C'+bd+'_'+pos] += id_isprf
            if ifile == files[0] and im == 0:
                  ispRF[specs[isp]]['C'+bd+'_'+pos] = id_isprf
            else:
                  ispRF[specs[isp]]['C'+bd+'_'+pos] = np.vstack((ispRF[specs[isp]]['C'+bd+'_'+pos], id_isprf))                                
            
             # 1. plot Radiative forcing (proj = cyl)
            imax    = np.nanmax(np.abs(id_isprf[:,:]))
            maxid   = np.nanargmax( np.abs(id_isprf[:,:]) )
            vmin    = imax * (-1)
            vmax    = imax     

            m, cm = Gpy.plot_masked_data( lons[region_ilat,:], lats[region_ilat,:], id_isprf,
                      ax=axs[iax], proj='cyl', vmin=vmin, vmax=vmax,
                      mapwidth=3000000, mapheight=1800000,
                      maplat0=46.5, maplon0=-123.5, shading='auto',
                      region=region, lon_0=180, cmap=cmap,
                      cbar=True,delta_lat=40, delta_lon=60,
                      cbar_ylabel=r'W/m$^2$', aspect=50,
                      title=specs[isp] + ' clear-sky '+bd+' RF at '+pos+' '+idate.split('_')[0] )

            x, y = m(region[0], region[2]+5 )
            axs[iax].text(x, y, r'Regional mean RF: {:.3f}W/m$^2$'.format(np.nanmean(id_isprf[:,:])), fontsize=7)   
            x, y = m(region[0], region[2]+12 )
            axs[iax].text(x, y, r'Regional maximum RF: {:.2f}W/m$^2$'.format(id_isprf[:,:].flatten()[maxid]), fontsize=7)          
       
            print( specs[isp], 'C'+bd+'_'+pos, np.nanmean(inet, axis=0)[region_ilat,:].flatten()[maxid], 
                    np.nanmean(net0, axis=0)[region_ilat,:].flatten()[maxid],
                    id_isprf.flatten()[maxid] )
            
             # save
            if ifile == files[0]:
               region_RF[specs[isp]]['C'+bd+'_'+pos] = []
         
            region_RF[specs[isp]]['C'+bd+'_'+pos].append( float(np.nanmean(id_isprf)) )   
            iax += 1          
    
   #pressure    = Gpy.sigmapress( grid_emiss['hyam']['value'], grid_emiss['hybm']['value'], grid_emiss['PS']['value'][52,328] )
   #print(pressure)
   
      # 2. plot net flux (SW + LW)
      for pos in ['TOA','SFC']:
         iflux   = id_radf['CSW_'+pos] + id_radf['CLW_'+pos]
         imax    = np.nanmax(np.abs(iflux))
         maxid   = np.nanargmax( np.abs(iflux) )
         vmin    = imax * (-1)
         vmax    = imax   

         m, cm = Gpy.plot_masked_data( lons[region_ilat,:], lats[region_ilat,:], iflux,
                      ax=axs[iax], proj='cyl', vmin=vmin, vmax=vmax,
                      mapwidth=3000000, mapheight=1800000,
                      maplat0=46.5, maplon0=-123.5, shading='auto',
                      region=region, lon_0=180, cmap=cmap,
                      cbar=True,delta_lat=40, delta_lon=60,
                      cbar_ylabel=r'W/m$^2$', aspect=50,
                      title=specs[isp] + ' clear-sky net RF at '+pos+' '+idate.split('_')[0])
         x, y = m(region[0], region[2]+5  )
         axs[iax].text(x, y, r'Regional mean RF: {:.3f}W/m$^2$'.format(np.nanmean(iflux)), fontsize=7)          
         x, y = m(region[0], region[2]+12 )
         axs[iax].text(x, y, r'Regional maximum RF: {:.2f}W/m$^2$'.format(iflux.flatten()[maxid]), fontsize=7)          
   
         iax += 1    
         
         # save
         if ifile == files[0]:
            region_RF[specs[isp]]['net_'+pos] = []
         
         region_RF[specs[isp]]['net_'+pos].append( float(np.nanmean(iflux)) )   
   
             
      
      plt.tight_layout()
      if im == 0:
         plt.savefig( imgfile, dpi=300 )
      plt.close()
      
   # 3. plot smoke net flux (all species)
   #-- open a file instance to plot
   figsize=(8.,6)
   fig, axes = plt.subplots(nrows=4, ncols=1, figsize=figsize)
   axs  = axes.flatten()
   imgfile   = '../img/'+savedir+'RF-smoke-clearsky-net-'+idate.split('_')[0]+ '.png'
   cmap = plt.cm.bwr
   cmap.set_bad('w',1)
   lons[lons < 0] += 360
            
   iax = 0      
  
   for pos in ['TOA','SFC']:
      id_allnet = 0
      for bd in ['SW','LW']:
         iflux = id_RF['C'+bd+'_'+pos] 
         id_allnet += iflux
         imax    = np.nanmax(np.abs(iflux))
         maxid   = np.nanargmax( np.abs(iflux) )
         vmin    = imax * (-1)
         vmax    = imax   

         m, cm = Gpy.plot_masked_data( lons[region_ilat,:], lats[region_ilat,:], iflux,
                      ax=axs[iax], proj='cyl', vmin=vmin, vmax=vmax,
                      mapwidth=3000000, mapheight=1800000,
                      maplat0=46.5, maplon0=-123.5, shading='auto',
                      region=region, lon_0=180, cmap=cmap,
                      cbar=True,delta_lat=40, delta_lon=60,
                      cbar_ylabel=r'W/m$^2$', aspect=50,
                      title='Smoke clear-sky '+bd+' RF at '+pos+' '+idate.split('_')[0])
         x, y = m(region[0], region[2]+5 )
         axs[iax].text(x, y, r'Regional mean RF: {:.3f}W/m$^2$'.format(np.nanmean(iflux)), fontsize=7)          
         x, y = m(region[0], region[2]+12 )
         axs[iax].text(x, y, r'Regional maximum RF: {:.2f}W/m$^2$'.format(iflux.flatten()[maxid]), fontsize=7)          
   
         iax += 1  
         
         # save
         if ifile == files[0]:
            region_RF['smoke']['C'+bd+'_'+pos] = []
         
         region_RF['smoke']['C'+bd+'_'+pos].append( float(np.nanmean(iflux)) )   
            
      # save
      if ifile == files[0]:
         region_RF['smoke']['net_'+pos] = []
      
      region_RF['smoke']['net_'+pos].append( float(np.nanmean(id_allnet)) )  
                
   plt.tight_layout()
   if im == 0:
      plt.savefig( imgfile, dpi=300 )
   plt.close()
   

   # calculate stratospheric smoke AOD
   for it in range(ntime):
      boxh      = metdata['Met_BXHEIGHT']['value'][GCtidx[it],:,:,:]
      area      = metdata['AREA']['value']
      hgrid     = Gpy.get_hgrid_ilev( boxh ) * 1e-3
      mask      = Gpy.get_trph_lev( hgrid, metdata['Met_TropHt']['value'][GCtidx[it],:,:] )
      
      # calculate stratospheric smoke AOD
      smoke_masked = np.ma.masked_array( smoke[it,:,:,:], mask=mask[:-1,:,:] )
      strat_sAOD = np.sum( smoke_masked, axis=0 )
      strat_smoke = add_edge_grid( strat_sAOD )
      
      # calculate total/stratospheric smoke mass
      total_mass = np.nansum(smoke_mass[it,:,:,:] * boxh, axis=0) * area
      mass_masked = np.ma.masked_array( smoke_mass[it,:,:,:], mask=mask[:-1,:,:] )
      strat_mass = np.sum( mass_masked * boxh, axis=0 ) * area
      
      region_mass.append( np.nansum(total_mass[region_ilat,:]) )
      region_smass.append( np.sum(strat_mass[region_ilat,:]) )
      
      hgrid1 = (hgrid[1:,:,:] + hgrid[:-1,:,:]) /2
      for bd in ['SW','LW']:
        reg_intp_tr = np.empty( (len(region_ilat),len( fldata['lon']['value'])) ) 
        for ilat in region_ilat:
          for ilon in range(len( fldata['lon']['value'])):
            intp_tr = Gpy.intp_hgt_ip( hgrid1[:,ilat,ilon], z_prof, id_tr['TR_'+bd][it,:,ilat,ilon] )
            id_intptr['TR_'+bd][it,:,ilat,ilon] = intp_tr


      
   # 3. plot daily zonal mean TR profile
   figsize=(6.,6)
   fig, axes = plt.subplots(nrows=2, ncols=1, figsize=figsize)
   axs  = axes.flatten()
   imgfile   = '../img/'+savedir+'TR-intpsmoke-zonal-'+idate.split('_')[0]+ 'a.png'
   cmap = plt.cm.bwr
   cmap.set_bad('w',1)
   maxs = dict()
   maxs['SW'] = 0.4
   maxs['LW'] = 0.04
   deltav = dict()
   deltav['SW'] = 0.04
   deltav['LW'] = 0.004
   ndemi = dict()
   ndemi['SW'] = 3
   ndemi['LW'] = 5
      
   iax = 0   
   for bd in ['SW','LW']:   
   
      iflux0 = np.nanmean( id_intptr['TR_'+bd][:,:,region_ilat,:], axis=0 )
      iflux1  = np.copy(iflux0)
      
#       for il in range(iflux0.shape[0]):
#          indata = iflux0[il,:,:]
#          #mask = std_filter(indata)
#          unif, mask_unif = uniformity3x3( indata, vmax=0, num=0, self_define=True, rat=0.9 )
#          indata[mask_unif] = np.nan
#          iflux1[il,:,:] = indata
         
      iflux = np.nanmean(iflux1, axis=2)   
         
      imax    = round(float(np.nanmax(np.abs(iflux))), ndemi[bd]) 
      maxid   = np.nanargmax( np.abs(iflux) )
      vmin    = imax * (-1)
      vmax    = imax
      print( 'TR_'+bd, vmax)
      
      img = Gpy.plot_zonal_prof_contour( fig, axs[iax], fldata['lat']['value'][region_ilat], z_prof, iflux, 
                                 vmin, vmax, cmap, deltav=(vmax-vmin)/20, yticks=np.arange(10,23,2),
                                 cbar=True, clabel='HR (K/d)', ylims=[10,22], ylabel='Altitude (km)', 
                                 xlabel=r'Latitude ($\circ$)', xticks=fldata['lat']['value'][region_ilat][::5],
                                 title='Smoke '+bd+' heating rate '+idate.split('_')[0] )  
                      
      iax += 1 
      
      # save
      if len(region_TR[bd]) == 0:
         region_TR[bd] = iflux
      else:
         region_TR[bd] = np.vstack((region_TR[bd], iflux))
               
   #pressure    = Gpy.sigmapress( grid_emiss['hyam']['value'], grid_emiss['hybm']['value'], grid_emiss['PS']['value'][52,328] )
   #print(pressure)
   plt.tight_layout()
   if im == 0:
      plt.savefig( imgfile, dpi=300 )
   plt.close()   
   
   #sys.exit()
      
      
  # save smoke mass variation
 print('--- Save smoke mass ---')
 print(len(region_mass))
 print(len(region_RF[specs[isp]]['C'+bd+'_'+pos]))
 print(region_TR[bd].shape, len(z_prof))

 np.savez('../data/ANYSO_FU_region_smokemass_1p6_'+add_str+'_'+mm_str+'.npz', lat=fldata['lat']['value'], lon=fldata['lon']['value'],
          total=np.array(region_mass), strat=np.array(region_smass)) 
          
 np.savez('../data/ANYSO_TR_region_daily_1p6_'+add_str+'_'+mm_str+'.npz', lat=fldata['lat']['value'][region_ilat], z_prof=z_prof,
          SW=region_TR['SW'], LW=region_TR['LW'])

  # save RF
 with open('../data/ANYSO_RF_region_daily_1p6_'+add_str+'_'+mm_str+'.json', 'w') as f:
    json.dump(region_RF, f)  
#       
