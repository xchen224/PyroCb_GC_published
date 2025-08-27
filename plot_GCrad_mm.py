#!/usr/bin/env python
#
# DESCRIPTION:
# Plot the emission flux map 
# --- Xi Chen (2021. OCT)
# ----------------------------------------------------------------------

# ----------------------------------------------------------------------
# Dependencies 
# ----------------------------------------------------------------------
import os, sys, pickle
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
   
###################
# define files
add_str         = 'Ex_rg10_sm15_mrat15'
GCrundir        = '/Dedicated/jwang-data2/xchen/GC/PyroCb/af_ANYSO_merra2_2by2.5_addCO_1p6emis_benchmark_kpp/OutputDir/' #du_ANYSO_merra2_2by2.5
FLrundir        = '/Dedicated/jwang-data2/xchen/RadF/ANYSO/SMK_1p6/'+add_str+'/' 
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
allfiles = sorted( glob.glob( FLrundir + phase_str +'Noaer.*.'+time +'.nc4') )
  #print(files)

z_prof = np.arange(7,31,0.5)
laea = {'proj':'splaea', 'lat_ts':-60,'lat_0':-90,'lon_0':-90, 'bdlat':-5}
region_mass = []
region_smass = []
ispRF = dict()
region_RF = dict()
zm_RF     = dict()
for isp in range(len(specs)):
   ispRF[specs[isp]] = dict()
   region_RF[specs[isp]] = dict()
   zm_RF[specs[isp]] = dict()
region_RF['smoke'] = dict()
zm_RF['smoke'] = dict()
ispRF['smoke'] = dict()
region_TR = dict()
for key in ['SW','LW']:
   region_TR[key] = np.array([])

# each file
files = allfiles[31:60]

months = np.arange(7)
# month loop
for im in months:
  imonth = '{:0>2d}'.format(im + 1)
  print('begin month:', imonth)
  files = sorted( glob.glob( FLrundir + phase_str +'Noaer.'+imonth+'.*.nc4') )
  
  im_intptr = dict()
  
  # ncfile loop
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
          id_isptr = tr_delta
          usedata  = tr_delta * 3600 * 24 # K/s --> K/day
          usedata[np.abs(usedata) > 10] = np.nan
          id_tr['TR_'+bd] += usedata
          
          for pos in ['TOA','SFC']:
            # radiative forcing 
            inet = isp_fldata['C'+bd+'D'+'_'+pos]['value'][0,:,:,:] - isp_fldata['C'+bd+'U'+'_'+pos]['value'][0,:,:,:]
            net0 = fldata['C'+bd+'D'+'_'+pos]['value'][0,:,:,:] - fldata['C'+bd+'U'+'_'+pos]['value'][0,:,:,:]
            id_isprf = inet - net0
            id_isprf[np.abs(id_isprf) > 150] = np.nan
            id_radf['C'+bd+'_'+pos]  = id_isprf
            #id_isprf = inet - net0
            #print(id_isprf.shape)
            id_RF['C'+bd+'_'+pos] += id_isprf
            if ifile == files[0]:
               ispRF[specs[isp]]['C'+bd+'_'+pos] = id_isprf
            else:
               ispRF[specs[isp]]['C'+bd+'_'+pos] = np.concatenate((ispRF[specs[isp]]['C'+bd+'_'+pos], id_isprf), axis=0)   
                 
           
            # 1. plot Radiative forcing (proj = cyl)
            imax    = np.nanmax(np.abs(id_isprf[0,region_ilat,:]))
            maxid   = np.nanargmax( np.abs(id_isprf[0,region_ilat,:]) )
            vmin    = imax * (-1)
            vmax    = imax   

              
            iax += 1          
    
   #pressure    = Gpy.sigmapress( grid_emiss['hyam']['value'], grid_emiss['hybm']['value'], grid_emiss['PS']['value'][52,328] )
   #print(pressure)
   
      # 2. plot net flux (SW + LW)
      for pos in ['TOA','SFC']:
         iflux   = id_radf['CSW_'+pos] + id_radf['CLW_'+pos]
         imax    = np.nanmax(np.abs(iflux[0,region_ilat,:]))
         maxid   = np.nanargmax( np.abs(iflux[0,region_ilat,:]) )
         vmin    = imax * (-1)
         vmax    = imax   

  
         iax += 1    
         
         if ifile == files[0]:
            ispRF[specs[isp]]['net_'+pos] = iflux
         else:
            ispRF[specs[isp]]['net_'+pos] = np.concatenate((ispRF[specs[isp]]['net_'+pos], iflux), axis=0)   


      plt.tight_layout()
      #plt.savefig( imgfile, dpi=300 )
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
         imax    = np.nanmax(np.abs(iflux[0,region_ilat,:]))
         maxid   = np.nanargmax( np.abs(iflux[0,region_ilat,:]) )
         vmin    = imax * (-1)
         vmax    = imax   

   
         iax += 1  
         
         # save
         if ifile == files[0]:
            ispRF['smoke']['C'+bd+'_'+pos] = iflux
         else:
            ispRF['smoke']['C'+bd+'_'+pos] = np.concatenate( (ispRF['smoke']['C'+bd+'_'+pos], iflux), axis=0 )   
            
      # save
      if ifile == files[0]:
         ispRF['smoke']['net_'+pos] = id_allnet
      else:
         ispRF['smoke']['net_'+pos] = np.concatenate( ( ispRF['smoke']['net_'+pos], id_allnet), axis=0 )   
                
   plt.tight_layout()
   #plt.savefig( imgfile, dpi=300 )
   plt.close()
   
   # 4. plot smoke ilev=34 heating rate (all species)
   #-- open a file instance to plot
   figsize=(8.,4)
   fig, axes = plt.subplots(nrows=2, ncols=1, figsize=figsize)
   axs  = axes.flatten()
   imgfile   = '../img/'+savedir+'TR-smoke-map-'+idate.split('_')[0]+ '.png'
   cmap = plt.cm.bwr
   cmap.set_bad('w',1)
   lons[lons < 0] += 360
            
   iax = 0 
   ilev = 34
   for bd in ['SW','LW']:
      iflux = np.nanmean(id_tr['TR_'+bd], axis=0)[ilev,:,:]
      bddata = np.nanmean(id_tr['TR_'+bd], axis=0)
      imax    = np.nanmax(np.abs(iflux))
      maxid   = np.nanargmax( np.abs(iflux) )
      vmin    = imax * (-1)
      vmax    = imax  
      if bd == 'SW':
         print('SW HR:', np.nanmax(np.nanmean(bddata,axis=2)), 
                np.unravel_index(np.nanargmax( np.nanmean(bddata,axis=2) ), (id_tr['TR_'+bd].shape[1], id_tr['TR_'+bd].shape[2]) ) ) 

                
      iax += 1  
   plt.tight_layout()
   #plt.savefig( imgfile, dpi=300 )
   plt.close()

   # 4b. plot smoke heating rate zonal mean (all species)
   #-- open a file instance to plot
   figsize=(8.,4)
   fig, axes = plt.subplots(nrows=2, ncols=1, figsize=figsize)
   axs  = axes.flatten()
   imgfile   = '../img/'+savedir+'TR-smoke-zm-'+idate.split('_')[0]+ '.png'
   cmap = plt.cm.bwr
   cmap.set_bad('w',1)
   lons[lons < 0] += 360
            
   iax = 0 
   levs = np.arange(id_tr['TR_SW'].shape[1])
   for bd in ['SW','LW']:
      iflux = np.nanmean( np.nanmean(id_tr['TR_'+bd], axis=0), axis=2)
      imax    = np.nanmax(np.abs(iflux))
      maxid   = np.nanargmax( np.abs(iflux) )
      vmin    = imax * (-1)
      vmax    = imax  
      
      if im == 0:
         img = Gpy.plot_zonal_prof( fig, axs[iax], fldata['lat']['value'][region_ilat], levs, iflux[:,region_ilat], 
                                 vmin, vmax, cmap, deltav=(vmax-vmin)/20, extend='both',
                                 cbar=True, clabel='HR (K/d)', ylims=[0,40], ylabel='Layer', 
                                 xlabel=r'Latitude ($\circ$)', xticks=fldata['lat']['value'][region_ilat][::5],
                                 title='Smoke '+bd+' heating rate '+idate.split('_')[0] )  
                
      iax += 1  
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
        for ilat in region_ilat:
          for ilon in range(len( fldata['lon']['value'])):
            intp_tr = Gpy.intp_hgt_ip( hgrid1[:,ilat,ilon], z_prof, id_tr['TR_'+bd][it,:,ilat,ilon] )
            id_intptr['TR_'+bd][it,:,ilat,ilon] = intp_tr

   
   print('TR_SW:', id_intptr['TR_SW'].shape)   
   # 3. plot daily zonal mean TR profile
   figsize=(6.,6)
   fig, axes = plt.subplots(nrows=2, ncols=1, figsize=figsize)
   axs  = axes.flatten()
   imgfile   = '../img/'+savedir+'TR-intpsmoke-zonal-'+idate.split('_')[0]+ 'b.png'
   cmap = plt.cm.bwr
   cmap.set_bad('w',1)
   maxs = dict()
   maxs['SW'] = 0.4
   maxs['LW'] = 0.04
   deltav = dict()
   deltav['SW'] = 0.04
   deltav['LW'] = 0.004
   ndemi = dict()
   ndemi['SW'] = 1
   ndemi['LW'] = 3
      
   iax = 0   
   for bd in ['SW','LW']:   
   
      iflux0 = np.nanmean( id_intptr['TR_'+bd][:,:,region_ilat,:], axis=0 )
      iflux1  = np.copy(iflux0)
      
#       for il in range(iflux0.shape[0]):
#          indata = iflux0[il,:,:]
#          mask = std_filter(indata)
#          #unif, mask_unif = uniformity3x3( indata, vmax=0, num=0, self_define=True, rat=0.9 )
#          indata[mask] = np.nan
#          iflux1[il,:,:] = indata
      
      iflux = np.nanmean( iflux1, axis=2)   
      
      maxvalue = float(np.nanmax(np.abs(iflux)))
      if maxvalue > 1:
         imax    = round(maxvalue, 1)
      elif maxvalue > 0.1:
         imax    = round(maxvalue, 2) 
      elif maxvalue > 0.01:
         imax    = round(maxvalue, 3) 
      elif maxvalue > 0.001:
         imax    = round(maxvalue, 4)         
      
      maxid   = np.nanargmax( np.abs(iflux) )
      vmin    = imax * (-1)
      vmax    = imax
      if bd == 'SW':
         print( 'TR_'+bd, np.nanmax(iflux))
      
      img = Gpy.plot_zonal_prof_contour( fig, axs[iax], fldata['lat']['value'][region_ilat], z_prof, iflux, 
                                 vmin, vmax, cmap, deltav=(vmax-vmin)/20, yticks=np.arange(10,25,2),
                                 cbar=True, clabel='HR (K/d)', ylims=[10,25], ylabel='Altitude (km)', 
                                 xlabel=r'Latitude ($\circ$)', xticks=fldata['lat']['value'][region_ilat][::5],
                                 title='Smoke '+bd+' heating rate '+idate.split('_')[0] )  
                      
      iax += 1 
      
      # concatenate monthly data
      if ifile == files[0]:
         im_intptr['TR_'+bd] = id_intptr['TR_'+bd]
      else:
         im_intptr['TR_'+bd] = np.concatenate( (im_intptr['TR_'+bd], id_intptr['TR_'+bd]), axis=0 ) 

   plt.tight_layout()
   if im == 0:
      plt.savefig( imgfile, dpi=300 )
   plt.close()  
   

  # -------------------       
  # monthly mean save        
  for bd in ['SW','LW']:         
    region_TR[bd] = np.nanmean(np.nanmean( im_intptr['TR_'+bd][:,:,region_ilat,:], axis=0 ), axis=2 )
    #region_TR0 = np.nanmean( im_intptr['TR_'+bd][:,:,region_ilat,:], axis=0 )
    
#     iflux1  = np.copy(iflux0)
#       
#     for il in range(iflux0.shape[0]):
#          indata = iflux0[il,:,:]
#          mask = std_filter(indata)
#          #unif, mask_unif = uniformity3x3( indata, vmax=0, num=0, self_define=True, rat=0.9 )
#          indata[mask] = np.nan
#          iflux1[il,:,:] = indata
#       
#     iflux = np.nanmean( iflux1, axis=2) 
#       
#     arr_2d = np.reshape(region_TR0, (im_intptr['TR_'+bd].shape[1],-1))
#     #zidx   = ((z_prof >= 10) & (z_prof <= 25))
#     #print(bd, 'mon mean max:', np.nanmax(region_TR[bd][zidx,:,:]))
#     sigma = np.nanstd( arr_2d, axis=)
    
  #sys.exit()    
    
  for isp in range(len(specs)):
    for pos in ['TOA','SFC']: 
       for bd in ['SW','LW']:    
          zm_RF[specs[isp]]['C'+bd+'_'+pos] = np.nanmean( np.nanmean( ispRF[specs[isp]]['C'+bd+'_'+pos][:,region_ilat,:], axis=2), axis=0 )
          region_RF[specs[isp]]['C'+bd+'_'+pos] = np.nanmean( ispRF[specs[isp]]['C'+bd+'_'+pos][:,region_ilat,:])  
       
       zm_RF[specs[isp]]['net_'+pos] = np.nanmean( np.nanmean( ispRF[specs[isp]]['net_'+pos][:,region_ilat,:], axis=2), axis=0 )
       region_RF[specs[isp]]['net_'+pos] = np.nanmean(ispRF[specs[isp]]['net_'+pos][:,region_ilat,:])           
   
  for pos in ['TOA','SFC']: 
    for bd in ['SW','LW']:   
       region_RF['smoke']['C'+bd+'_'+pos] = np.nanmean(ispRF['smoke']['C'+bd+'_'+pos][:,region_ilat,:])
       zm_RF['smoke']['C'+bd+'_'+pos] = np.nanmean( np.nanmean(ispRF['smoke']['C'+bd+'_'+pos][:,region_ilat,:], axis=2), axis=0 ) 
       
    region_RF['smoke']['net_'+pos] = np.nanmean(ispRF['smoke']['net_'+pos][:,region_ilat,:])
    zm_RF['smoke']['net_'+pos] = np.nanmean( np.nanmean(ispRF['smoke']['net_'+pos][:,region_ilat,:], axis=2), axis=0 )
      
      
  # save smoke mass variation
  print('--- Save RF amd TR ---')
  print(region_RF[specs[isp]]['C'+bd+'_'+pos])
  print(region_TR[bd].shape, len(z_prof))

  alldata = dict()
  alldata['region_RF'] = region_RF
  alldata['zm_RF'] = zm_RF
  alldata['TR'] = region_TR
  alldata['lat'] = fldata['lat']['value'][region_ilat]
  alldata['z_prof'] = z_prof
  
  
  with open('../data/ANYSO_FLdata_region_mm'+imonth+'_1p6_'+add_str+'.pickle', 'wb') as handle:
    pickle.dump(alldata, handle, protocol=pickle.HIGHEST_PROTOCOL)




