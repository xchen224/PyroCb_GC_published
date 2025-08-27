import os, sys
import numpy as np
import datetime, pickle

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as colors
from mpl_toolkits.axes_grid1 import make_axes_locatable

import pyro_lib as pyro



specs = ['RH_lambda_mixshell']
wavs  = [550.0,1020.0]#[520, 1020]
pars      = ['QEXT','MEXT','SSA','REFF','ASY'] #,'PHASE']
symbols   = [r'Q$_{ext}$', r'$\alpha_{ext}$', 'SSA', r'R$_{eff}$','g']
pars2     = ['OcBcRRATIO','OcBcGF']
prefix    = ['InMix','ExMix']
#units     = [r' ($\mu$m$^2$)','', r' ($\mu$m)','']
units     = ['',r' ($\times$10$^4$ cm$^2$/g)','', r' ($\mu$m)','']
fignum    = ['a','b','c','d','e','f']

lutdata = dict()
for ispec in specs:
   lutdata[ispec] = dict()
   for iw in range(len(wavs)):
      with open('../data/MixingMie_'+ispec+'_'+str(wavs[iw])+'nm.pickle', 'rb') as handle:
         lut = pickle.load(handle)
      lutdata[ispec][wavs[iw]] = lut

allr = lut['rg']
allv = lut['sigma']
mratio = lut['mrat'] * 100
smrat  = lut['smrat']
if 'noRH' not in ispec:   
   RHs  = lut['RH']
   iRH = 0 #3
   add_str = 'RH' + str(RHs[iRH])+'_'
else:
   add_str = ''   
print(allr, allv, mratio)
print(list(lutdata[specs[0]][wavs[1]].keys()), allr)
#sys.exit()

r1    = np.arange(0.005,0.1,0.002)
r2    = np.arange(0.1,5.05,0.01)
ri    = np.append(r1, r2)

# ------------------
# plot
# CEXT
# vmins = [0, 0.82, 0, 0]
# vmids = [0.12,0.92,0.2, 0.1]
# vmaxs = [2, 1.0, 0.8, 0.8]
# deltas0= [0.03, 0.04, 0.1, 0.05]
# deltas1= [0.2, 0.02, 0.1, 0.1]
# QEXT
# vmins = [0.1, 0.82, 0, 0]
# vmids = [1.6,0.92,0.2, 0.1]
# vmaxs = [4.6, 1.0, 0.8, 0.8]
# deltas0= [0.3, 0.04, 0.1, 0.05]
# deltas1= [0.5, 0.02, 0.1, 0.1]
# MEXT

# vminsa = [0.2, 0.88, 0, 0]
# vmidsa = [0.7,0.96,0.2, 0.1]
# vmaxsa = [0.8, 1.0, 0.8, 0.8]
# deltas0a= [0.05, 0.02, 0.1, 0.05]
# deltas1a= [0.1, 0.04, 0.1, 0.1]
# vminsb = [0., 0.96]
# vmidsb = [0.1, 0.975]
# vmaxsb = [0.3, 1.0]
# deltas0b= [0.01, 0.01]
# deltas1b= [0.1, 0.01]

vminsa = [3.0,3.0, 0.88, 0, 0]
vmidsa = [3.5,3.5,0.96,0.2, 0.1]
vmaxsa = [4.0,4.0, 1.0, 0.8, 0.8]
deltas0a= [0.05,0.05, 0.02, 0.1, 0.05]
deltas1a= [0.1,0.1, 0.04, 0.1, 0.1]
vminsb = [3.0,3.0, 0.96]
vmidsb = [3.5,3.5, 0.975]
vmaxsb = [4.0,4.0, 1.0]
deltas0b= [0.05,0.05, 0.01]
deltas1b= [0.1,0.1, 0.01]

for isp in range(len(specs)):
   for iw in range(len(wavs)):
   
     if iw == 0:
        vmins = [0.1,0.1, 0.82, 0, 0]
        vmids = [1.9,1.9, 0.92,0.2, 0.1]
        vmaxs = [8.9,8.9, 1.0, 0.8, 0.8]
        deltas0= [0.6,0.6, 0.04, 0.1, 0.05]
        deltas1= [1.,1., 0.02, 0.1, 0.1]
     else:
        vmins = [0.1,0.1, 0.82, 0, 0]
        vmids = [1.6,1.6,0.92,0.2, 0.1]
        vmaxs = [4.6,4.6, 1.0, 0.8, 0.8]
        deltas0= [0.3,0.3, 0.04, 0.1, 0.05]
        deltas1= [0.5,0.5, 0.02, 0.1, 0.1]

   
     # compare external mixing and internal mixing
     for ip in range(len(pars)):
      
       # fix sigma
       fig, axes = plt.subplots( nrows=1, ncols=3, figsize=(9,3) ) #6
       cmap = plt.cm.rainbow
       xx, yy = np.meshgrid( mratio, allr )
       iv   = 3
       ism  = 4
       pltdata = dict()
       
       for ix in range(len(axes)):
          if ix < 2:
             var  = prefix[ix] + pars[ip]        
             if 'noRH' in ispec: 
                pltdata[ix] = lutdata[specs[isp]][wavs[iw]][var][:,iv,:,0]  
             else:           
                print(var)
                if 'mixshell' in ispec:
                   pltdata[ix] = lutdata[specs[isp]][wavs[iw]][var][:,iv,iRH,ism,:,0]
                else:   
                   pltdata[ix] = lutdata[specs[isp]][wavs[iw]][var][:,iv,iRH,:,0]   
             if pars[ip] == 'CEXT':   
                title = prefix[ix] + r' C$_{ext}$' + units[ip] 
             else:
                title = prefix[ix] + ' ' + symbols[ip] + units[ip]   
          else:
             pltdata[ix] = pltdata[0] - pltdata[1]     
             title = r' $\Delta$' + symbols[ip] + units[ip]
          print(xx.shape, pltdata[ix].shape)   
      
          if ix < 2:
             vmin = vmins[ip]
             vmid = vmids[ip]
             vmax = vmaxs[ip]
             delta0 = deltas0[ip]
             delta1 = deltas1[ip]
             levels = np.append( np.arange(vmin,vmid,delta0), np.arange(vmid, vmax+delta1, delta1))
             print(levels)
          else:   
             vmax = np.nanmax(pltdata[ix])
             vmin = np.nanmin(pltdata[ix]) 
             delta = (vmax - vmin)/10
             levels = np.arange(vmin-delta, vmax+delta, delta)
          #img  = axes[ix].pcolormesh( xx, yy, pltdata[ix], shading='nearest', cmap=cmap, vmin=vmin, vmax=vmax ) 
          ctimg = axes[ix].contour(xx, yy, pltdata[ix], levels=levels, colors='k', linewidths=0.8)
          if ix < 2:
             axes[ix].clabel(ctimg, ctimg.levels, inline=True, fontsize=7, fmt='%.2f')
          else:
             axes[ix].clabel(ctimg, ctimg.levels, inline=True, fontsize=7, fmt='%.3f')   
          print('ext max:', np.nanmax(pltdata[ix]), np.nanmin(pltdata[ix]) )

          axes[ix].set_xlim([0, 5]) 
          axes[ix].set_xlabel(r'm$_{BC/OC}$ (%)') 
          axes[ix].set_ylim([0.05,0.4]) 
          axes[ix].set_ylabel(r'r$_g$ ($\mu$m)')   
          axes[ix].set_title(title)
#           cbar = fig.colorbar(img, ax=axes[ix], extend='max', shrink=0.98, pad=0.03, ticks=np.arange(vmin, vmax+0.5, 0.5)) 
#           cbar.ax.set_yticklabels(['{:.1f}'.format(x) for x in np.arange(vmin, vmax+0.5, 0.5)])
#           cbar.ax.set_ylabel( pars[ip] ) 
   
       plt.tight_layout()
       plt.savefig( '../img/MixingMie_'+specs[isp]+'_'+add_str+str(wavs[iw])+'nm_'+pars[ip]+'1.png', dpi=300 )
       plt.close() 


       # fix sigma
       fig, axes = plt.subplots( nrows=1, ncols=3, figsize=(9,3) ) #6
       cmap = plt.cm.rainbow
       xx, yy = np.meshgrid( mratio, allr )
       iv   = 3
       ism  = 4
       pltdata = dict()
       
       for ix in range(len(axes)):
          if ix < 2:
             var  = prefix[ix] + pars[ip]        
             if 'noRH' in ispec: 
                pltdata[ix] = lutdata[specs[isp]][wavs[iw]][var][:,iv,:,0]  
             else:           
                print(var)
                if 'mixshell' in ispec:
                   pltdata[ix] = lutdata[specs[isp]][wavs[iw]][var][:,iv,iRH,ism,:,0]
                else:   
                   pltdata[ix] = lutdata[specs[isp]][wavs[iw]][var][:,iv,iRH,:,0]   
             if pars[ip] == 'CEXT':   
                title = prefix[ix] + r' C$_{ext}$' + units[ip] 
             else:
                title = prefix[ix] + ' ' + symbols[ip] + units[ip]   
          else:
             pltdata[ix] = (pltdata[0] - pltdata[1])/ pltdata[1] * 100    
             title = '{:.0f} nm'.format(wavs[iw]) + r' $\Delta$' + symbols[ip] + ' (%)'
          print(xx.shape, pltdata[ix].shape)   
      
          if ix < 2:
             vmin = vmins[ip]
             vmid = vmids[ip]
             vmax = vmaxs[ip]
             delta0 = deltas0[ip]
             delta1 = deltas1[ip]
             levels = np.append( np.arange(vmin,vmid,delta0), np.arange(vmid, vmax+delta1, delta1))
             print(levels)
          else:   
          
             if pars[ip] == 'SSA':
                levels = np.arange(-10,0,1)
             elif 'EXT' in pars[ip]:
                if pars[ip] == 'MEXT' and iw == 0:
                   levels = np.arange(-5,15,1)   
                else:
                   levels = np.arange(-5,22,3)    
             else:   
                vmax = np.nanmax(pltdata[ix])
                vmin = np.nanmin(pltdata[ix]) 
                delta = (vmax - vmin)/10
                levels = np.arange(vmin-delta, vmax+delta, delta)
             #print(pars[ip], ix, levels)
          #img  = axes[ix].pcolormesh( xx, yy, pltdata[ix], shading='nearest', cmap=cmap, vmin=vmin, vmax=vmax ) 
          ctimg = axes[ix].contour(xx, yy, pltdata[ix], levels=levels, colors='k', linewidths=0.8)
          if ix < 2:
             axes[ix].clabel(ctimg, ctimg.levels, inline=True, fontsize=7, fmt='%.2f')
          else:
             axes[ix].clabel(ctimg, ctimg.levels, inline=True, fontsize=7, fmt='%.1f')   
          #print(pars[ip], ix, ' max:', np.nanmax(pltdata[ix]), np.nanmin(pltdata[ix]) )

          axes[ix].set_xlim([0, 5]) 
          axes[ix].set_xlabel(r'm$_{BC/OC}$ (%)') 
          axes[ix].set_ylim([0.05,0.4]) 
          axes[ix].set_ylabel(r'r$_g$ ($\mu$m)')   
          axes[ix].set_title(title)
#           cbar = fig.colorbar(img, ax=axes[ix], extend='max', shrink=0.98, pad=0.03, ticks=np.arange(vmin, vmax+0.5, 0.5)) 
#           cbar.ax.set_yticklabels(['{:.1f}'.format(x) for x in np.arange(vmin, vmax+0.5, 0.5)])
#           cbar.ax.set_ylabel( pars[ip] ) 
   
       plt.tight_layout()
       plt.savefig( '../img/MixingMie_'+specs[isp]+'_'+add_str+str(wavs[iw])+'nm_'+pars[ip]+'1b.png', dpi=300 )
       plt.close() 

       
       # fix mratio
       fig, axes = plt.subplots( nrows=1, ncols=3, figsize=(9,3)  ) #6
       cmap = plt.cm.rainbow
       xx, yy = np.meshgrid( allv, allr )
       im   = 1
       ism  = 4
       pltdata = dict()
       
       for ix in range(len(axes)):
          if ix < 2:
             var  = prefix[ix] + pars[ip]
             if 'noRH' in ispec: 
                pltdata[ix] = lutdata[specs[isp]][wavs[iw]][var][:,:,im,0]  
             elif 'mixshell' in ispec:
                pltdata[ix] = lutdata[specs[isp]][wavs[iw]][var][:,:,iRH,ism,im,0]
             else: 
                pltdata[ix] = lutdata[specs[isp]][wavs[iw]][var][:,:,iRH,im,0]
             title = var + units[ip]
          else:
             pltdata[ix] = pltdata[0] - pltdata[1]     
             title = 'InMix - ExMix' + units[ip]
          print(xx.shape, pltdata[ix].shape)   
      
          if ix < 2:
             vmin = vmins[ip]
             vmid = vmids[ip]
             vmax = vmaxs[ip]
             delta0 = deltas0[ip]
             delta1 = deltas1[ip]
             levels = np.append( np.arange(vmin,vmid,delta0), np.arange(vmid, vmax+delta1, delta1))
          else:   
             vmax = np.nanmax(pltdata[ix])
             vmin = np.nanmin(pltdata[ix]) 
             delta = (vmax - vmin)/10
             levels = np.arange(vmin, vmax+delta, delta)
          #img  = axes[ix].pcolormesh( xx, yy, pltdata[ix], shading='nearest', cmap=cmap, vmin=vmin, vmax=vmax ) 
          ctimg = axes[ix].contour(xx, yy, pltdata[ix], levels=levels, colors='k', linewidths=0.8)
          if ix < 2:
             axes[ix].clabel(ctimg, ctimg.levels, inline=True, fontsize=7, fmt='%.2f')
          else:
             axes[ix].clabel(ctimg, ctimg.levels, inline=True, fontsize=7, fmt='%.3f')   
          print('ext max:', np.nanmax(pltdata[ix]), np.nanmin(pltdata[ix]) )

          axes[ix].set_xlim([1.5, 2.1]) 
          axes[ix].set_xlabel('$\sigma$')  
          axes[ix].set_ylim([0.05,0.4]) 
          axes[ix].set_ylabel(r'r$_g$ ($\mu$m)')   
          axes[ix].set_title(title)
#           cbar = fig.colorbar(img, ax=axes[ix], extend='max', shrink=0.98, pad=0.03, ticks=np.arange(vmin, vmax+0.5, 0.5)) 
#           cbar.ax.set_yticklabels(['{:.1f}'.format(x) for x in np.arange(vmin, vmax+0.5, 0.5)])
#           cbar.ax.set_ylabel( pars[ip] ) 
   
       plt.tight_layout()
       plt.savefig( '../img/MixingMie_'+specs[isp]+'_'+add_str+str(wavs[iw])+'nm_'+pars[ip]+'2.png', dpi=300 )
       plt.close() 


       # OC/SULF ratio
       if 'mixshell' in ispec:
       
         # fix sigma
         fig, axes = plt.subplots( nrows=1, ncols=3, figsize=(9,3) ) #6
         cmap = plt.cm.rainbow
         xx, yy = np.meshgrid( smrat, allr )
         iv   = 3
         im   = 4
         pltdata = dict()
       
         for ix in range(len(axes)):
          if ix < 2:
             var  = prefix[ix] + pars[ip]        
             pltdata[ix] = lutdata[specs[isp]][wavs[iw]][var][:,iv,iRH,:,im,0]
             if pars[ip] == 'CEXT':   
                title = prefix[ix] + r' C$_{ext}$' + units[ip]
             elif pars[ip] == 'QEXT':   
                title = prefix[ix] + r' Q$_{ext}$' + units[ip]
             elif pars[ip] == 'MEXT':   
                title = prefix[ix] + r' $\alpha_{ext}$' + units[ip]    
             else:
                title = prefix[ix] + ' ' + pars[ip] + units[ip]   
          else:
             pltdata[ix] = pltdata[0] - pltdata[1]     
             title = 'InMix - ExMix' + units[ip]
          print(xx.shape, pltdata[ix].shape)   
      
          if ix < 2:
             vmin = vmins[ip]
             vmid = vmids[ip]
             vmax = vmaxs[ip]
             delta0 = deltas0[ip]
             delta1 = deltas1[ip]
             levels = np.append( np.arange(vmin,vmid,delta0), np.arange(vmid, vmax+delta1, delta1))
             print(levels)
          else:   
             if pars[ip] == 'SSA':
                vmin = -0.03
                vmax = -0.008
                vmid = -0.02
                level1 = np.arange(vmin,vmid,0.01)
                level2 = np.arange(vmid, vmax+0.003, 0.003)
                levels = np.append( level1, level2 )
             else:   
                vmax = np.nanmax(pltdata[ix])
                vmin = np.nanmin(pltdata[ix]) 
                delta = (vmax - vmin)/10
                levels = np.arange(vmin, vmax+delta, delta)
          #img  = axes[ix].pcolormesh( xx, yy, pltdata[ix], shading='nearest', cmap=cmap, vmin=vmin, vmax=vmax ) 
          ctimg = axes[ix].contour(xx, yy, pltdata[ix], levels=levels, colors='k', linewidths=0.8)
          if ix < 2:
             axes[ix].clabel(ctimg, ctimg.levels, inline=True, fontsize=7, fmt='%.2f')
          else:
             axes[ix].clabel(ctimg, ctimg.levels, inline=True, fontsize=7, fmt='%.3f')   
          print('ext max:', np.nanmax(pltdata[ix]), np.nanmin(pltdata[ix]) )

          axes[ix].set_xlim([0, 10]) 
          axes[ix].set_xlabel(r'm$_{OC/SULF}$') 
          axes[ix].set_ylim([0.05,0.4]) 
          axes[ix].set_ylabel(r'r$_g$ ($\mu$m)')   
          axes[ix].set_title(title)
#           cbar = fig.colorbar(img, ax=axes[ix], extend='max', shrink=0.98, pad=0.03, ticks=np.arange(vmin, vmax+0.5, 0.5)) 
#           cbar.ax.set_yticklabels(['{:.1f}'.format(x) for x in np.arange(vmin, vmax+0.5, 0.5)])
#           cbar.ax.set_ylabel( pars[ip] ) 
   
         plt.tight_layout()
         plt.savefig( '../img/MixingMie_'+specs[isp]+'_'+add_str+str(wavs[iw])+'nm_'+pars[ip]+'3.png', dpi=300 )
         plt.close() 


         fig, axes = plt.subplots( nrows=1, ncols=3, figsize=(9,3) ) #6
         cmap = plt.cm.rainbow
         xx, yy = np.meshgrid( smrat, allr )
         iv   = 3
         im   = 4
         pltdata = dict()
       
         for ix in range(len(axes)):
          if ix < 2:
             var  = prefix[ix] + pars[ip]        
             pltdata[ix] = lutdata[specs[isp]][wavs[iw]][var][:,iv,iRH,:,im,0]
             if pars[ip] == 'CEXT':   
                title = prefix[ix] + r' C$_{ext}$' + units[ip]
             elif pars[ip] == 'QEXT':   
                title = prefix[ix] + r' Q$_{ext}$' + units[ip]
             elif pars[ip] == 'MEXT':   
                title = prefix[ix] + r' $\alpha_{ext}$' + units[ip]    
             else:
                title = prefix[ix] + ' ' + pars[ip] + units[ip]   
          else:
             pltdata[ix] = (pltdata[0] - pltdata[1])/ pltdata[1] * 100    
             title = '{:.0f} nm'.format(wavs[iw]) + r' $\Delta$' + symbols[ip] + ' (%)'
          print(xx.shape, pltdata[ix].shape)   
      
          if ix < 2:
             vmin = vmins[ip]
             vmid = vmids[ip]
             vmax = vmaxs[ip]
             delta0 = deltas0[ip]
             delta1 = deltas1[ip]
             levels = np.append( np.arange(vmin,vmid,delta0), np.arange(vmid, vmax+delta1, delta1))
             print(levels)
          else:   
             if pars[ip] == 'SSA':
                levels = np.arange(-10,0,1)
             elif 'EXT' in pars[ip]:
                levels = np.arange(-5,15,1)   
             else:   
                vmax = np.nanmax(pltdata[ix])
                vmin = np.nanmin(pltdata[ix]) 
                delta = (vmax - vmin)/10
                levels = np.arange(vmin, vmax+delta, delta)
          #img  = axes[ix].pcolormesh( xx, yy, pltdata[ix], shading='nearest', cmap=cmap, vmin=vmin, vmax=vmax ) 
          ctimg = axes[ix].contour(xx, yy, pltdata[ix], levels=levels, colors='k', linewidths=0.8)
          if ix < 2:
             axes[ix].clabel(ctimg, ctimg.levels, inline=True, fontsize=7, fmt='%.2f')
          else:
             axes[ix].clabel(ctimg, ctimg.levels, inline=True, fontsize=7, fmt='%.1f')   
          print('ext max:', np.nanmax(pltdata[ix]), np.nanmin(pltdata[ix]) )

          axes[ix].set_xlim([0, 10]) 
          axes[ix].set_xlabel(r'm$_{OC/SULF}$') 
          axes[ix].set_ylim([0.05,0.4]) 
          axes[ix].set_ylabel(r'r$_g$ ($\mu$m)')   
          axes[ix].set_title(title)
#           cbar = fig.colorbar(img, ax=axes[ix], extend='max', shrink=0.98, pad=0.03, ticks=np.arange(vmin, vmax+0.5, 0.5)) 
#           cbar.ax.set_yticklabels(['{:.1f}'.format(x) for x in np.arange(vmin, vmax+0.5, 0.5)])
#           cbar.ax.set_ylabel( pars[ip] ) 
   
         plt.tight_layout()
         plt.savefig( '../img/MixingMie_'+specs[isp]+'_'+add_str+str(wavs[iw])+'nm_'+pars[ip]+'3b.png', dpi=300 )
         plt.close() 


         # different RH
         # fix rg,sigma
         fig, axes = plt.subplots( nrows=1, ncols=3, figsize=(9,3) ) #6
         cmap = plt.cm.rainbow
         xx, yy = np.meshgrid( smrat, RHs )
         iv   = 3
         ir   = 6
         im   = 4
         pltdata = dict()
         
         if pars[ip] == 'REFF':
            continue   
       
         for ix in range(len(axes)):
          if ix < 2:
             var  = prefix[ix] + pars[ip]        
             pltdata[ix] = lutdata[specs[isp]][wavs[iw]][var][ir,iv,:,:,im,0]
             if pars[ip] == 'CEXT':   
                title = prefix[ix] + r' C$_{ext}$' + units[ip]
             elif pars[ip] == 'QEXT':   
                title = prefix[ix] + r' Q$_{ext}$' + units[ip]   
             else:
                title = prefix[ix] + ' ' + pars[ip] + units[ip]   
          else:
             pltdata[ix] = pltdata[0] - pltdata[1]     
             title = 'InMix - ExMix' + units[ip]
          print(xx.shape, pltdata[ix].shape)   
      
          if ix < 2:
             if (pars[ip] in ['CEXT','SSA','QEXT'] and ix == 1) or (pars[ip] == 'SSA' and ix == 0):
                vmin = vminsb[ip]
                vmid = vmidsb[ip]
                vmax = vmaxsb[ip]
                delta0 = deltas0b[ip]
                delta1 = deltas1b[ip]   
             else:
                vmin = vminsa[ip]
                vmid = vmidsa[ip]
                vmax = vmaxsa[ip]
                delta0 = deltas0a[ip]
                delta1 = deltas1a[ip]
             levels = np.append( np.arange(vmin,vmid,delta0), np.arange(vmid, vmax+delta1, delta1))
             print(levels)
          else:   
             vmax = np.nanmax(pltdata[ix])
             vmin = np.nanmin(pltdata[ix]) 
             delta = (vmax - vmin)/10
             print(pars[ip], vmax, vmin, delta)
             levels0 = np.arange(vmin, vmax+delta, delta)
             levels  = np.append( np.append( levels0[0:3:2], levels0[3:6]), levels0[6::2])
          #img  = axes[ix].pcolormesh( xx, yy, pltdata[ix], shading='nearest', cmap=cmap, vmin=vmin, vmax=vmax ) 
          ctimg = axes[ix].contour(xx, yy, pltdata[ix], levels=levels, colors='k', linewidths=0.8)
          axes[ix].clabel(ctimg, ctimg.levels, inline=True, fontsize=7, fmt='%.3f')
          print('ext max:', np.nanmax(pltdata[ix]), np.nanmin(pltdata[ix]) )

          axes[ix].set_xlim([0, 10]) 
          axes[ix].set_xlabel('OC/SULF mass ratio') 
          axes[ix].set_ylim([0,100]) 
          axes[ix].set_ylabel('RH (%)')   
          axes[ix].set_title(title)
#           cbar = fig.colorbar(img, ax=axes[ix], extend='max', shrink=0.98, pad=0.03, ticks=np.arange(vmin, vmax+0.5, 0.5)) 
#           cbar.ax.set_yticklabels(['{:.1f}'.format(x) for x in np.arange(vmin, vmax+0.5, 0.5)])
#           cbar.ax.set_ylabel( pars[ip] ) 
   
         plt.tight_layout()
         plt.savefig( '../img/MixingMie_'+specs[isp]+'_'+add_str+str(wavs[iw])+'nm_'+pars[ip]+'4.png', dpi=300 )
         plt.close() 



     # -------------------------
     # internal mixing parameters
     # fix sigma
     fig, axes = plt.subplots( nrows=1, ncols=2, figsize=(6,3) ) #6
     
     for ip in range(len(pars2)):
       ir   = 2
       iv   = 1
       ism  = 4
       
       var  = pars2[ip]
       if 'noRH' in ispec: 
          pltdata = lutdata[specs[isp]][wavs[iw]][var][ir,iv,:,0] 
       elif 'mixshell' in ispec:
          pltdata = lutdata[specs[isp]][wavs[iw]][var][ir,iv,iRH,ism, :,0]   
       else: 
          pltdata = lutdata[specs[isp]][wavs[iw]][var][ir,iv,iRH,:,0]
       title = var
      
       axes[ip].plot( mratio, pltdata, c='k', lw=0.8)

       axes[ip].set_xlim([0, 5]) 
       axes[ip].set_xlabel('BC/OC mass ratio (%)')  
       axes[ip].set_ylabel(title)   
   
     plt.tight_layout()
     plt.savefig( '../img/MixingMie_'+specs[isp]+'_'+add_str+str(wavs[iw])+'nm_inMixrat.png', dpi=300 )
     plt.close() 

     # -------------------------
     # coating thickness for internal mixing
     # CT = rshell - rcore = rshell * (1 - rcore/rshell) = rshell * (1 - OcBcRRATIO)
     
     ism = 4
     for ir in range(len(allr)):
        
        # dN/dr
        fig, axes = plt.subplots( nrows=2, ncols=4, figsize=(12,6)) #6
        axs  = axes.flatten()
        colors = plt.cm.rainbow(np.linspace(0,1,len(mratio)))
        
        for iv in range(len(axs)): 
           for im in range(len(mratio)):
              if 'noRH' in ispec: 
                 rg = allr[ir] * lutdata[specs[isp]][wavs[iw]]['OcBcGF'][ir,iv,im,0]
                 CT = ri * (1 - lutdata[specs[isp]][wavs[iw]]['OcBcRRATIO'][ir,iv,im,0]) * 1e3
              elif 'mixshell' in ispec:
                 rg = allr[ir] * lutdata[specs[isp]][wavs[iw]]['OcBcGF'][ir,iv,iRH,ism,im,0]
                 CT = ri * (1 - lutdata[specs[isp]][wavs[iw]]['OcBcRRATIO'][ir,iv,iRH,ism,im,0]) * 1e3    
              else:
                 rg = allr[ir] * lutdata[specs[isp]][wavs[iw]]['OcBcGF'][ir,iv,iRH,im,0]
                 CT = ri * (1 - lutdata[specs[isp]][wavs[iw]]['OcBcRRATIO'][ir,iv,iRH,im,0]) * 1e3  
              sigma = np.log( allv[iv] )
              dndr, dndD = pyro.lognor_dis( ri, rg, sigma, name='dN', output='dN')                  
              axs[iv].plot( CT, dndr, c=colors[im], label='BC/OC={:.0f}%'.format(mratio[im])  )   
           axs[iv].set_xlabel('CT (nm)')
           axs[iv].set_xlim([0, 1000])
           axs[iv].set_ylabel('dN/dr')  
           axs[iv].set_title( r'r$_g$={:.2f}, $\sigma$={:.1f}'.format(allr[ir], allv[iv]) ) 
        
        axs[0].legend()   
        plt.tight_layout()
        plt.savefig( '../img/MixingMie_'+specs[isp]+'_'+add_str+str(wavs[iw])+'nm_nr_rg{:.2f}'.format(allr[ir])+'.png', dpi=300 )
        plt.close()   
        
     
        # dN/dCT = dN/dr * dr / dCT
        # dCT = CT2 - CT1 = ( r2 - r1 ) * (1 - OcBcRRATIO) = dr * (1 - OcBcRRATIO)
        fig, axes = plt.subplots( nrows=2, ncols=4, figsize=(12,6)) #6
        axs  = axes.flatten()
        colors = plt.cm.rainbow(np.linspace(0,1,len(mratio)))
        print(len(axs), len(allv))
        
        for iv in range(len(axs)): 
           for im in range(len(mratio)):
              if 'noRH' in ispec: 
                 rg = allr[ir] * lutdata[specs[isp]][wavs[iw]]['OcBcGF'][ir,iv,im,0]
                 scaler = (1 - lutdata[specs[isp]][wavs[iw]]['OcBcRRATIO'][ir,iv,im,0])
              elif 'mixshell' in ispec:
                 rg = allr[ir] * lutdata[specs[isp]][wavs[iw]]['OcBcGF'][ir,iv,iRH,ism,im,0]
                 scaler = (1 - lutdata[specs[isp]][wavs[iw]]['OcBcRRATIO'][ir,iv,iRH,ism,im,0])
              else:
                 rg = allr[ir] * lutdata[specs[isp]][wavs[iw]]['OcBcGF'][ir,iv,iRH,im,0]
                 scaler = (1 - lutdata[specs[isp]][wavs[iw]]['OcBcRRATIO'][ir,iv,iRH,im,0])
              sigma = np.log( allv[iv] )
              dndr, dndD = pyro.lognor_dis( ri, rg, sigma, name='dN', output='dN')
              CT = ri * scaler * 1e3
              axs[iv].plot( CT, dndr / scaler, c=colors[im], label='BC/OC={:.1f}%'.format(mratio[im])  )   
           axs[iv].set_xlabel('CT (nm)')
           axs[iv].set_xlim([0, 500])
           axs[iv].set_ylabel(r'dN/dCT (10$^{-3}$)')  
           axs[iv].set_title( r'r$_g$={:.2f}, $\sigma$={:.2f}'.format(allr[ir], allv[iv]) ) 
        
        axs[3].legend(fontsize='x-small')   
        plt.tight_layout()
        plt.savefig( '../img/MixingMie_'+specs[isp]+'_'+add_str+str(wavs[iw])+'nm_CTdist_rg{:.2f}'.format(allr[ir])+'.png', dpi=300 )
        plt.close()    
 

#####################################
# read Mie LUT


# 
# specs = ['SULF','BC','OC']
# wavs  = [675, 997, 1020]
# #weights = [40, 70, 73, 81]
# weights   = sorted([78.6, 75.2, 73.3, 71.9, 62.0, 53.2, 46.9, 42.0])
# 
# AE1  = dict()
# AE2  = dict()
# kext1 = dict()
# kext2 = dict()
# vol0 = dict()
# for ispec in specs:
#    allext = dict()
#    allQext= dict()
#    for iw in range(len(wavs)):
#       data = np.load('data/'+ispec+'_'+str(wavs[iw])+'nm.npz')
#       allQext[wavs[iw]]= data['Qext']
#       if iw == 0:
#          vol0[ispec] = data['vol']
# 
#    kext1[ispec] = 0.75 * allQext[997] 
#    kext2[ispec] = 0.75 * allQext[1020]
# 
# allr = data['reff']
# allv = data['veff']
# print(kext1['SULF'].shape)
# # ------------------
# # plot kext
# fig, axes = plt.subplots( nrows=3, ncols=3, figsize=(12,6.5) ) #6
# cmap = plt.cm.rainbow
# xx, yy = np.meshgrid( allr, allv )
# 
# 
# for isp in range(len(specs)):
#    if len(kext1[specs[isp]].shape) == 3:
#       pltkext1 = kext1[specs[isp]][:,:,3]
#    else:
#       pltkext1 = kext1[specs[isp]]  
# 
#    vmin = 0 # Dec-Feb
#    vmax = 2.5
#    img  = axes[isp,0].pcolormesh( xx, yy, pltkext1.T, shading='nearest', cmap=cmap, vmin=vmin, vmax=vmax ) 
#    print('ext max:', np.nanmax(pltkext1), np.nanmin(pltkext1) )
# 
#    #axes.set_ylim([15,30]) 
#    #axes.set_xticks(xday[::5])
#    axes[isp,0].set_xlim([0,1]) 
#    axes[isp,0].set_ylabel('Effective variance')  
#    axes[isp,0].set_xlabel(r'Effective Radius ($\mu$m)')   
#    axes[isp,0].set_title(specs[isp]+' kext 997 nm')
#    cbar = fig.colorbar(img, ax=axes[isp,0], extend='both', shrink=0.98, pad=0.03, ticks=np.arange(vmin, vmax+0.5, 0.5)) 
#    cbar.ax.set_yticklabels(['{:.1f}'.format(x) for x in np.arange(vmin, vmax+0.5, 0.5)])
#    cbar.ax.set_ylabel( 'kext ') 
# 
#    vmin = 0 # Dec-Feb
#    vmax = 1.2
#    img  = axes[isp,1].pcolormesh( xx, yy, vol0[specs[isp]].T, shading='nearest', cmap=cmap, vmin=vmin, vmax=vmax ) 
#    print('ext max:', np.nanmax(vol0[specs[isp]]) )
# 
#    axes[isp,1].set_xlim([0,1]) 
#    #axes.set_xticks(xday[::5])
#    axes[isp,1].set_ylabel('Effective variance')  
#    axes[isp,1].set_xlabel(r'Effective Radius ($\mu$m)')   
#    axes[isp,1].set_title(specs[isp]+r' volume per mole ')
#    cbar = fig.colorbar(img, ax=axes[isp,1], extend='both', shrink=0.98, pad=0.03, ticks=np.arange(vmin, vmax+0.2, 0.2)) 
#    cbar.ax.set_yticklabels(['{:.1f}'.format(x) for x in np.arange(vmin, vmax+0.2, 0.2)])
#    cbar.ax.set_ylabel( r'vol ($\mu$m$^3$)') 
# 
#    axes[isp,2].plot( allr, vol0[specs[isp]][:,3], color='r' )
#    axes[isp,2].set_xlim([0,1]) 
#    axes[isp,2].set_ylim([0,1.2]) 
#    #axes.set_xticks(xday[::5])
#    axes[isp,2].set_ylabel('Volume per mole ($\mu$m$^3$)')  
#    axes[isp,2].set_xlabel(r'Effective Radius ($\mu$m)')   
#    axes[isp,2].set_title(specs[isp]+' vol0 for veff={:.1f}'.format(allv[3]))
# 
#    
# plt.tight_layout()
# plt.savefig( 'img/Mie_kext_specs.png', dpi=300 )
# plt.close() 
