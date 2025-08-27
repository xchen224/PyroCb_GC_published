import os, sys
#from datetime import datetime, timedelta
from netCDF4  import num2date, date2index, date2num
from scipy import interpolate

sys.path.append('/Users/xchen224/anaconda3/envs/xcpy/lib/python3.7/site-packages/mylib/')
from plot_libs import *
import datetime
import GCpylib as Gpy
import SAGE3_lib as Slib


############
#datadir = '/Dedicated/jwang-data/shared_satData/SAGEIII/v5.20/'
datadir = '/Dedicated/jwang-data/shared_satData/SAGEIII/v5.30/L2/Solar/'
use2emis= True
if use2emis:
   addstr = '1p6emis_0.016BCpyr_0.25rg_'
else:
   addstr = ''   
#GCrundir1= '/Dedicated/jwang-data2/xchen/GC/PyroCb/du_ANYSO_merra2_2by2.5/OutputDir/du_phase2/'
GCrundir= '/Dedicated/jwang-data2/xchen/GC/PyroCb/af_ANYSO_merra2_2by2.5_smoke_'+addstr+'benchmark_kpp2test0.01/OutputDir/'
Metdir  = '/Dedicated/jwang-data2/xchen/GC/PyroCb/af_ANYSO_merra2_2by2.5_addCO_1p6emis_benchmark_kpp/OutputDir/'
yydir   = '2020'
region  = [-180,180,-70,-20]
change_time = datetime.datetime( 2020, 1, 4, 12, 0, 0)
types     = ['SAGEIII', 'GC']
aer_spe = ['smoke','PSC','SO4','SLA','SS']

start_mm = 1
start_dd = 4
end_mm   = 4
end_dd   = 3
GCwav    = [520,1020]
usewav   = 520

start_time = datetime.datetime( int(yydir), start_mm, start_dd, 12, 0, 0 )
end_time   = datetime.datetime( int(yydir), end_mm, end_dd, 12, 0, 0 )

# all output files including AOD
files = sorted( glob.glob( GCrundir + 'GEOSChem.Aerosols.*.nc4') )
#print(files)

# get GC time
GCtime   = []
GCfile   = []
GCfrac   = []
fID      = 0
fileIDs  = []
timeIDs  = []
for ifile in files:
   fname    = ifile.split('/')[-1]
   idate    = fname.split('.')[-2][:-1]
   print('begin time:', idate)
   
   # read Aerosols output
   iaer  = Gpy.read_nc( ifile, vars=['time'] )
      
   ntime = len(iaer['time']['value'])
   for it in range(ntime):
      newtime = num2date(iaer['time']['value'][it],units=iaer['time']['units'])
      yyfrac  = Slib.toYearFraction(newtime)
      GCtime.append( newtime )
      GCfrac.append( yyfrac )
      GCfile.append( ifile )
      fileIDs.append( fID )
      timeIDs.append( it )
   fID += 1

# lat,lon
iaer  = Gpy.read_nc( files[0], vars=['lon','lat'] )
clons, clats = np.meshgrid( iaer['lon']['value'], iaer['lat']['value'] )
# derive GC dataframe
GCdf = pd.DataFrame(list(zip(GCfile,GCtime,GCfrac,timeIDs)), columns =['GCfilename','GCTime','GCfrac','TimeID'])
#print('pd:', GCdf)

# define height grid
z_prof = np.arange(7,31,1) + 0.5
itime = start_time #+ datetime.timedelta(days=62)
all_time_str = []
npixel       = []
npoint       = []
mean_STAOD = dict()
all_prof   = dict()
std_STAOD  = dict.fromkeys(types)
std_prof   = dict.fromkeys(types)
mean_STAOD['SAGEIII'] = []
mean_STAOD['SAGEIII-AE'] = []
mean_STAOD['SAGEIII-trpp'] = []
mean_STAOD['GC-trpp'] = []
for ia in aer_spe:
   mean_STAOD['GC-'+ia] = []
   

GC_all_strat_AOD = dict.fromkeys(aer_spe)
GC_all_ext_prof  = dict()
timeidx     = -1
use_time    = []
   
# time loop   
while (itime <= end_time):
   time_str = itime.strftime('%Y%m%d%H%M')[4:10]
   timeplus = itime + datetime.timedelta(days=1)
   endt_str = timeplus.strftime('%Y%m%d%H%M')[4:10]
   timeidx += 1
   all_time_str.append( time_str )
   print('start ', yydir, time_str)

   #-- read SAGE3 data for the current day in the region
   #data = Slib.read_yeardata( datadir+yydir+'/aer_ext_21Nov.npz', time=[time_str], region=region )
   data = Slib.read_yeardata( datadir+yydir+'/aer_ext_all.npz', time=[time_str, endt_str], region=region, v52=True )
   lons = data['lon']
   lons[lons < 0] += 360
   lats = data['lat']
   bands   = data['bands']
   alt     = data['alt']
   nb      = len(bands)
   npoint.append( len(lons) )
   #print( list(data.keys()) )
   print('number of data:', len(lons), data['aer_ext'].shape)
   #sys.exit()
   
   if len(lons) == 0:
      itime += datetime.timedelta(days=1) 
      continue
      
   use_time.append( timeidx )     
   
   # select channel
   delta_wav = np.abs(data['bands'] - GCwav[0])
   ic1 = np.argmin(delta_wav)
   delta_wav2 = np.abs(data['bands'] - GCwav[1])
   ic2 = np.argmin(delta_wav2)
   if usewav == GCwav[0]:
      ic = ic1
   else:
      ic = ic2   
      
      
   #print( data['bands'][ic], data['bands'][ic1], data['bands'][ic2])
   
   # mean ext profile
   ext_prof  = np.array(data['aer_ext'])
   ext_prof[ext_prof > 1.0e10] = np.nan
   ext_prof[ext_prof < 0] = np.nan
   #mask_ext_prof  = np.ma.masked_invalid(ext_prof)[:,:,ic]
   # v5.20
   mask_ext_prof  = np.ma.masked_invalid(ext_prof[:,ic,:].T)
   #print(ext_prof[:,ic,:], mask_ext_prof)
   sage_ext_prof     = np.mean(mask_ext_prof, axis=0)
   # calculate AE (520 - 1021nm)
   AEprof = - (np.log(ext_prof[:,ic1,:] / ext_prof[:,ic2,:]) / np.log(data['bands'][ic1] / data['bands'][ic2]))
   mask_AE_prof   = np.ma.masked_invalid(AEprof.T)
   #print('masked prof:', mask_ext_prof.shape, sage_ext_prof.shape)
   #print('daily mean:', sage_ext_prof)
   #sys.exit()
   
   
   # mean strat AOD
   sage_strat_AOD = np.nanmean(data['strat_aod'][:,ic])
   sage_std_aod   = np.nanstd(data['strat_aod'][:,ic])
   mean_STAOD['SAGEIII'].append( float(sage_strat_AOD) )
   strat_AE      = - (np.log(data['strat_aod'][:,ic1] / data['strat_aod'][:,ic2]) / np.log(data['bands'][ic1] / data['bands'][ic2]))
   sage_strat_AE = np.nanmean(strat_AE)
   mean_STAOD['SAGEIII-AE'].append( float(sage_strat_AE) )
   mean_STAOD['SAGEIII-trpp'].append( float(np.nanmean(data['trpp'])) )
   print(type(mean_STAOD['SAGEIII'][0]))

   #std_STAOD['SAGEIII'].append( sage_std_aod )
   
   #-- get GC data for the current day at each SAGE location
   for key in GC_all_strat_AOD.keys():
      GC_all_strat_AOD[key] = np.array([])
      GC_all_ext_prof[key]  = np.array([])
   for key2 in ['smokemass','BCmext','OCmext']:
      GC_all_ext_prof[key2]  = np.array([])
   GC_use_time      = 0
   GC_trpp = []
   
   # SAGE pixel loop
   for isa in range( len(lons) ):
   
      ninval = len( np.where(np.isnan(ext_prof[:,ic,isa]))[0] )
      if ninval == len(alt):
         print('Skip sage event: ', itime, isa, ext_prof[:,ic,isa])
         continue
      
      isage_time = data['day'][isa]
      GC_index  = (abs(GCdf['GCfrac'] - isage_time)).idxmin()
      filename  = GCdf.loc[GC_index, 'GCfilename']
      it        = GCdf.loc[GC_index, 'TimeID']
      print( 'SAGE DATA: ', lons[isa], lats[isa])
      print( GCdf.loc[GC_index, 'GCfrac'], isage_time)
      #sys.exit()

      # find the GC grid where SAGE data locate in
      idx  = Gpy.get_cal_pos_grid( clats, clons, [lats[isa]], [lons[isa]])
      #sys.exit()
      
      # read GC file
      iaer  = Gpy.read_nc( filename )
      AOD   = Gpy.totalAOD( iaer, iAOD=True, bands=GCwav )
      #print(AOD['IAOD'].keys(), AOD['IAOD'][str(usewav)+'nm'].keys())
      #sys.exit()

      # read Met data
      pathfile = filename.replace('Aerosols', 'StateMet')
      metfile  = pathfile.replace(GCrundir, Metdir)
      metdata = Gpy.read_nc( metfile )
      iaer['Met_BXHEIGHT'] = metdata['Met_BXHEIGHT']['value']
      iaer['Met_Z0']       = metdata['Met_Z0']['value']
      iaer['Met_TropHt']   = metdata['Met_TropHt']['value']
      
      # read Aerosol mass data
      massfile0 = filename.replace('Aerosols', 'AerosolMass')
      massfile = massfile0.replace(addstr, '1p6emis_0.016BC'+'_') #addstr[:-4]
      massdata = Gpy.read_nc( massfile )
      iaer['TotalOC']     = massdata['TotalOC']['value']
      iaer['AerMassBC']   = massdata['AerMassBC']['value'] # ug/m3

      print('use time:', GCdf.loc[GC_index, 'GCTime'])
         
      # calculate stratospheric smoke AOD
      hgrid     = Gpy.get_hgrid_ilev( iaer['Met_BXHEIGHT'][it,:,:,:] ) * 1e-3
            #print('hgrid:', hgrid[:,10,10], hgrid[:,45,100])
      mask      = Gpy.get_trph_lev( hgrid, iaer['Met_TropHt'][it,:,:] )
            
      ispe_AOD  = dict()
      ispe_AOD['smoke']     = AOD['IAOD'][str(usewav)+'nm']['BCPI'][it,:,:,:] + AOD['IAOD'][str(usewav)+'nm']['OCPI'][it,:,:,:]
      ispe_AOD['PSC']       = AOD['IAOD'][str(usewav)+'nm']['PolarStratCloud'][it,:,:,:]
      ispe_AOD['SLA']       = AOD['IAOD'][str(usewav)+'nm']['StratLiquidAer'][it,:,:,:]
      ispe_AOD['SO4']       = AOD['IAOD'][str(usewav)+'nm']['SO4'][it,:,:,:]
      ispe_AOD['SS']        = AOD['IAOD'][str(usewav)+'nm']['SALA'][it,:,:,:] + AOD['IAOD'][str(usewav)+'nm']['SALC'][it,:,:,:] 
      ispe_AOD['smokemass'] = (iaer['TotalOC'][it,:,:,:] + iaer['AerMassBC'][it,:,:,:]) * 1e-6
      ispe_AOD['BCmext'] = AOD['IAOD'][str(usewav)+'nm']['BCPI'][it,:,:,:] / iaer['Met_BXHEIGHT'][it,:,:,:] / iaer['AerMassBC'][it,:,:,:] * 1e6
      ispe_AOD['OCmext'] = AOD['IAOD'][str(usewav)+'nm']['OCPI'][it,:,:,:] / iaer['Met_BXHEIGHT'][it,:,:,:] / iaer['TotalOC'][it,:,:,:] * 1e6
            
      # species strat AOD
      for ia in aer_spe:
           smoke_masked = np.ma.masked_array( ispe_AOD[ia], mask=mask[1:,:,:] )
           strat_AOD = np.sum( smoke_masked, axis=0 )[idx['xid'],idx['yid']]
           GC_all_strat_AOD[ia] = np.append( GC_all_strat_AOD[ia], strat_AOD )
      GC_trpp.append( iaer['Met_TropHt'][it,:,:][idx['xid'],idx['yid']] )    
            
      # interpolate GC smoke profile
      hgrid2    = Gpy.get_hgrid_lev( iaer['Met_BXHEIGHT'][it,:,:,:] ) * 1e-3
      hgrid_lev = hgrid2[:,idx['xid'],idx['yid']] + np.tile( iaer['Met_Z0'][it,:,:][idx['xid'],idx['yid']].reshape(1,-1) * 1e-3, (hgrid2.shape[0],1) )
      for ia in aer_spe + ['smokemass','BCmext','OCmext']:
          if ia in aer_spe: 
               GC_ext_prof = ispe_AOD[ia][:,idx['xid'],idx['yid']] / iaer['Met_BXHEIGHT'][it,:,idx['xid'],idx['yid']].T * 1e3
          else:
               GC_ext_prof = ispe_AOD[ia][:,idx['xid'],idx['yid']]      
          print(ia, 'hgrid_lev', hgrid_lev.shape, GC_ext_prof.shape)
          for ip in range(len(idx['xid'])):
                  func = interpolate.splrep(hgrid_lev[:,ip], GC_ext_prof[:,ip], s=0)
                  intp_prof = interpolate.splev(z_prof, func, der=0)
                  if len(GC_all_ext_prof[ia]) == 0:
                     GC_all_ext_prof[ia] = intp_prof.reshape(1,-1)
                  else:
                     GC_all_ext_prof[ia] = np.vstack( (GC_all_ext_prof[ia],intp_prof.reshape(1,-1)) ) 
                 
   print(GC_all_ext_prof['smokemass'].shape, GC_all_strat_AOD['smoke'].shape )
   npixel.append( len(GC_all_strat_AOD['smoke']) )
   print(npixel, npoint)
   
   #print( 'Daily mean:')
   #print( np.nanmean(GC_all_ext_prof['smoke'],axis=0) )
   #idx1 = (alt >= z_prof[0]) & (alt <= z_prof[-1])
   #print( sage_ext_prof[idx1] )
   #sys.exit()
   
   # mean for each day
   #GC_ext_prof = np.nanmean(GC_all_ext_prof, axis=0)
   for ia in aer_spe:
      GC_strat_AOD= np.nanmean( GC_all_strat_AOD[ia] )
      mean_STAOD['GC-'+ia].append( GC_strat_AOD )
      #print(ia, type(GC_strat_AOD), type(use_time[0]), )
   
   mean_STAOD['GC-trpp'].append( np.nanmean(GC_trpp) )    
   #std_STAOD['GC'].append( np.nanstd( GC_all_strat_AOD[ia] ) )
   
   # save all data
   if (itime == start_time):
      sage_all_ext_prof = mask_ext_prof
      sage_all_strat_AOD= data['strat_aod'][:,ic]
      #mean_prof['SAGEIII']    = sage_ext_prof.reshape(1,-1)
      #mean_prof['GC']         = GC_ext_prof.reshape(1,-1)
      all_prof['SAGEIII']       = mask_ext_prof
      all_prof['SAGEIII-AE']    = mask_AE_prof
      for ia in aer_spe + ['smokemass','BCmext','OCmext']:
         all_prof['GC-'+ia]         = GC_all_ext_prof[ia]
   else:
      sage_all_ext_prof = np.vstack((sage_all_ext_prof, mask_ext_prof)) 
      sage_all_strat_AOD= np.append( sage_all_strat_AOD, data['strat_aod'][:,ic] )  
      #mean_prof['SAGEIII']    = np.vstack((mean_prof['SAGEIII'], sage_ext_prof.reshape(1,-1)))
      #mean_prof['GC']         = np.vstack((mean_prof['GC'], GC_ext_prof.reshape(1,-1)))
      all_prof['SAGEIII']    = np.vstack((all_prof['SAGEIII'], mask_ext_prof))
      all_prof['SAGEIII-AE'] = np.vstack((all_prof['SAGEIII-AE'], mask_AE_prof))
      for ia in aer_spe + ['smokemass','BCmext','OCmext']:
         all_prof['GC-'+ia]         = np.vstack((all_prof['GC-'+ia], GC_all_ext_prof[ia]))
   #sys.exit()
   
   itime += datetime.timedelta(days=1)  

print(all_prof['GC-smokemass'].shape)
# save prof as npz
np.savez('../data/ext_prof_location_'+addstr+str(usewav)+'_20-70S_01-03.npz', npixel=np.array(npixel), npoint=np.array(npoint), alt=alt, z_prof=z_prof,
          sage_prof=all_prof['SAGEIII'], sage_AEprof=all_prof['SAGEIII-AE'], sage_trpp=mean_STAOD['SAGEIII-trpp'],
          GC_smoke=all_prof['GC-smoke'], GC_PSC=all_prof['GC-PSC'], use_time=np.array(use_time),
          GC_SO4=all_prof['GC-SO4'], GC_SS=all_prof['GC-SS'], GC_SLA=all_prof['GC-SLA'], GC_trpp=mean_STAOD['GC-trpp'], 
          GCm_smoke=all_prof['GC-smokemass'], GCext_BC=all_prof['GC-BCmext'], GCext_OC=all_prof['GC-OCmext'] )

# save strat AOD
data = dict( sage=mean_STAOD['SAGEIII'],sageAE=mean_STAOD['SAGEIII-AE'], GC_smoke=mean_STAOD['GC-smoke'], GC_PSC=mean_STAOD['GC-PSC'], use_time=use_time,
          GC_SO4=mean_STAOD['GC-SO4'], GC_SS=mean_STAOD['GC-SS'], GC_SLA=mean_STAOD['GC-SLA'], all_time=all_time_str )
with open('../data/strat_AOD_location_daily_'+addstr+str(usewav)+'_20-70S_01-03.json', 'w') as f:
    json.dump(data, f)
    


