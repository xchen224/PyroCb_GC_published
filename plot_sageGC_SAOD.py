import os, sys
from datetime import datetime, timedelta
from netCDF4  import num2date, date2index, date2num
from scipy import interpolate
from matplotlib.ticker import MultipleLocator

sys.path.append('/Users/xchen224/anaconda3/envs/xcpy/lib/python3.7/site-packages/mylib/')
from plot_libs import *




############
yydir   = '2020'
region  = [-180,180,-70,-20]
GCwav    = 1020

# get SAOD json file


###########################
# GC averaged at SAGE location
# get SAOD json file
#with open('../data/strat_AOD_location_daily_20-55S_01-03.json','r') as f:
addstr = '1p6emis_0.016BCpyrex_0.25rg_520_'
with open('../data/strat_AOD_location_daily_'+addstr+'20-70S_01-03.json','r') as f:
  data = json.load(f)

nday   = len(data['all_time'])
nvalid = len(data['use_time'])
useid  = data['use_time']
print('valid data:', nday, nvalid)
GCwav  = int(addstr.split('_')[-2])

plt_data = dict()
use_key  = []
for key in data.keys():
  if key.endswith('time'):
     continue
  plt_data[key] = np.full( nday, np.nan )
  plt_data[key][useid] = np.array(data[key])
  plt_data[key][plt_data[key] > 1e10] = np.nan
  use_key.append( key )
  print(key, plt_data[key])   


# ---------------------------
# plot daily mean SAGE and GC strat AOD time series
fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(6,3.5))
colors    = plt.cm.rainbow(np.linspace(0,1,len(use_key)))
wav_label = [str(GCwav), str(GCwav)]
print(wav_label)

xday  = np.arange(nday)
GC_allAOD = 0
for ik, key in enumerate(use_key):  
   axes.scatter( xday, plt_data[key], c=colors[ik], s=5, label=key )  
   if key.startswith('GC'):
      GC_allAOD = GC_allAOD + plt_data[key]
   print(key, np.nanmax(plt_data[key]))   
print('all GC ', np.nanmax(GC_allAOD))
axes.scatter( xday, GC_allAOD, c='k', s=5, label='GC all' )  

if np.nanmax(plt_data['sage']) > 0.04: 
   axes.set_ylim([0,0.05]) 
elif np.nanmax(plt_data['sage']) > 0.01:
   axes.set_ylim([0,0.02])    
axes.set_yticks([0,0.01,0.02,0.03,0.04,0.05]) 
for idd in xday[:nday:15]:
    axes.axvline(idd, color='k', ls='--', lw = 0.5) 
    
axes.legend() 
axes.set_ylabel('SAOD')
axes.set_xticks(xday[:nday:15])
axes.set_xlabel('Days after PyroCb event')                
plt.tight_layout()
plt.savefig( '../img/comp_SAGE3_GC_SAOD_location_time_series_'+addstr+'20-70S_01-03.png', dpi=300 )
plt.close() 

# ---------------------------
# plot daily mean SAGE and GC smoke strat AOD time series
fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(6.7,2.5))
wav_label = [str(GCwav), str(GCwav)]
print(wav_label, np.nanmax(plt_data['sage']))

axes.scatter( xday, plt_data['sage'], c='r', s=5, label='SAGEIII ('+wav_label[0]+'nm)' ) 
axes.scatter( xday, plt_data['GC_smoke'], c='b', s=5, label='GC smoke ('+wav_label[1]+'nm)' ) 
axes.scatter( xday, GC_allAOD, c='k', s=5, label='GC all ('+wav_label[1]+'nm)' ) 
#axes.scatter( xday, plt_data['GC_smoke']+plt_data['GC_PSC'], c='b', s=5, label='GC ('+wav_label[1]+'nm)' )  
   
if np.nanmax(plt_data['sage']) > 0.04: 
   axes.set_ylim([0,0.05]) 
   axes.set_yticks([0,0.01,0.02,0.03,0.04,0.05])  
elif np.nanmax(plt_data['sage']) > 0.01:
   axes.set_ylim([0,0.02])  
   axes.set_yticks([0,0.005,0.01,0.015,0.02]) 

for idd in xday[:nday:15]:
    axes.axvline(idd, color='k', ls='--', lw = 0.5) 
    
axes.legend(loc='upper right',fontsize='small') 
axes.set_ylabel('SAOD')
axes.set_xticks(xday[:nday:15])
axes.set_xlabel('Days after PyroCb event')                
plt.tight_layout()
plt.savefig( '../img/comp_SAGE3_GC_SAOD_location_smoke_time_series_'+addstr+'20-70S_01-03.png', dpi=300 )
plt.close() 


# --------------------------
# combine all experiments in one figure
prefix    = '1p6emis_0.016BC'
addstrs   = [prefix+'pyr_0.25rg_520_',prefix+'pyrex_0.25rg_520_',prefix+'pyr_0.10rg_520_']
casenames = ['InMix pyroCb','ExMix pyroCb','LT smoke']
ncase     = len(casenames)
plt_data  = dict()

for ic in range(len(addstrs)):
   addstr = addstrs[ic]
   with open('../data/strat_AOD_location_daily_'+addstr+'20-70S_01-03.json','r') as f:
     data = json.load(f)

   nday   = len(data['all_time'])
   nvalid = len(data['use_time'])
   useid  = data['use_time']
   print('valid data:', nday, nvalid, list(data.keys()))
   GCwav  = int(addstr.split('_')[-2])

   plt_data[ic] = dict()
   use_key  = []
   GC_allAOD = 0
   for key in data.keys():
     if key.endswith('time'):
        continue
     plt_data[ic][key] = np.full( nday, np.nan )
     plt_data[ic][key][useid] = np.array(data[key])
     plt_data[ic][key][plt_data[ic][key] > 1e10] = np.nan
     use_key.append( key )
     if key.startswith('GC'):
        GC_allAOD = GC_allAOD + plt_data[ic][key] 
        #print( key, plt_data[ic][key] )  
     print(casenames[ic], key, plt_data[ic][key]) 
     
   plt_data[ic]['GC_totalSAOD'] =  GC_allAOD   
     
     

########
# plot daily mean SAGE and GC strat AOD time series
fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(7,3))
#colors    = plt.cm.rainbow(np.linspace(0,1,ncase))
colors    = ['r','g','b']
ecolors   = ['r','g','b']
wav_label = [str(GCwav), str(GCwav)]
print(wav_label)

xday  = np.arange(nday)
# 
# for ik, key in enumerate(use_key):  
#    axes.scatter( xday, plt_data[key], c=colors[ik], s=5, label=key )  
#    
axes.scatter( xday, plt_data[0]['sage'], c='k', s=15, lw=0, label='SAGE III/ISS' )  
for ic in range(ncase):
   if ic < 2:
      axes.scatter( xday, plt_data[ic]['GC_totalSAOD'], c='w', s=15, 
                 edgecolors=ecolors[ic],alpha=0.8, lw=1.0, label=casenames[ic] )  
   else:
      axes.scatter( xday, plt_data[ic]['GC_totalSAOD'], c=ecolors[ic], s=15, 
                 edgecolors=None,lw=0, label=casenames[ic] )   
                 
ax2 = axes.twinx()
if GCwav == 520:
   diff = (plt_data[1]['GC_totalSAOD']-plt_data[0]['GC_totalSAOD'])/plt_data[0]['GC_totalSAOD']*100
   ax2.scatter( xday, diff, c='magenta', s=15, alpha=0.5, lw=0, label='(ExMix - InMix) pyroCb' ) 
   ax2.set_ylim( [0.5, 1.5] )
   ax2.set_yticks([0.6, 0.8, 1.0, 1.2, 1.4], ) 
   ax2.legend(loc='upper left',fontsize='medium',frameon=False, bbox_to_anchor=(0.25,0.15)) 
else:    
   diff = (plt_data[0]['GC_totalSAOD']-plt_data[1]['GC_totalSAOD'])/plt_data[1]['GC_totalSAOD']*100
   ax2.scatter( xday, diff, c='magenta', s=15, alpha=0.5, lw=0, label='(InMix - ExMix) pyroCb' )    
   ax2.set_ylim( [1.1, 2.1] )
   ax2.set_yticks([1.2, 1.4, 1.6, 1.8, 2.0], ) 
   ax2.legend(loc='upper right',fontsize='medium',frameon=False, bbox_to_anchor=(0.75,1.0)) 
ax2.set_ylabel( r'$\Delta$SAOD (%)', color='magenta' )
ax2.tick_params(axis='y', colors='magenta')  
ax2.set_xlim([xday[0]-1, xday[-1]+1])        

if np.nanmax(plt_data[0]['sage']) > 0.04: 
   axes.set_ylim([0,0.05]) 
   axes.set_yticks([0,0.01,0.02,0.03,0.04,0.05]) 
elif np.nanmax(plt_data[0]['sage']) > 0.01:
   axes.set_ylim([0,0.02])    
   axes.set_yticks([0,0.005,0.01,0.015,0.02]) 
for idd in xday[:nday:15]:
    axes.axvline(idd, color='lightgray', ls='--', lw = 0.5) 

axes.set_xlim([xday[0]-1, xday[-1]+1])      
axes.legend(loc='upper right',fontsize='medium',frameon=False) 

axes.set_ylabel('SAOD')
axes.set_xticks(xday[:nday:15])
axes.set_xlabel('Days after PyroCb event')   
axes.xaxis.set_minor_locator(MultipleLocator(1))               
plt.tight_layout()
plt.savefig( '../img/comp_SAGE3_GC_SAOD_location_time_series_'+prefix+'_allcase_'+str(GCwav)+'nm_20-70S_01-03.pdf', dpi=300 )
plt.close() 