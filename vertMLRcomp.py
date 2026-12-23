#---------------
# load modules
#---------------
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import string
from sondeMLRcomp import readobsMLRcoefs, readncMLRcoefs

def vertcomp4plot(mpath, spath, months=[10,4], metrics=['ENSO','IOD'], savefig=False, plotpath='', \
      stations=['Nairobi','KualaLumpur','Samoa','Hilo','Paramaribo']):
   '''
   create bar plots by layer for 4 month/metric combinations specified in months and metrics
   mpath and spath are the locations of the MLR term files, respectively
   different color bars for each station in stations
   set savefig=True to save the figure in plotpath
   '''

   layout = """
   AB
   CD
   LL
   """
   keys = np.array([['A','B'],['C','D']])

   fig, axes = plt.subplot_mosaic(layout, gridspec_kw={'height_ratios': [1, 1, 0.2]}, \
      figsize=(6,7), sharey=True, sharex=False, constrained_layout=True)
   for mm in range(len(months)):
      for ii in range(len(metrics)):
         ax = axes[keys[mm,ii]]
         vertcompO3terms(months[mm], metrics[ii], mpath, spath, stations=stations, ax=ax, \
            dolegend=False)
         ax.tick_params(axis='y', labelrotation=45)
         ax.set_title(metrics[ii] + ', month ' + str(months[mm]))
   # set up legend
   nstats = len(stations)
   handles, labels = ax.get_legend_handles_labels()
   handlesbyrow = handles[::nstats]
   labelsbyrow = labels[::nstats]
   for nn in np.arange(nstats-1)+1:
      handlesbyrow += handles[nn::nstats]
      labelsbyrow += labels[nn::nstats]
   legax = axes['L']
   legax.axis('off')
   legax.legend(handlesbyrow, labelsbyrow, loc='center', fontsize='small', markerscale=0.2, \
      ncols=nstats)
   legax.text(-0.06,.73,'Obs',color='k',transform=legax.transAxes,va='center',ha='right', \
      fontsize='small')
   legax.text(-0.06,.27,'Model',color='k',transform=legax.transAxes,va='center',ha='right', \
      fontsize='small')

   # save figure
   if savefig:
      outfile = plotpath + 'vertMLRobsvmod.png'
      plt.savefig(outfile)

   plt.show()
   return

def vertcompO3terms(month, metric, mpath, spath, \
   stations=['Nairobi','KualaLumpur','Samoa','Hilo','Paramaribo'], ax='none', dolegend='True'):
   '''
   compare observed and modeled MLR terms for ozone for metric for different vertical levels
   mpath and spath are the locations of modeled and observed MLR term files, respectively
   either pass an ax or if 'none', create one
   '''

   # partial columns to read
   pcols = ['850to700', '700to500', '500to300', '300to200']
   npcols = len(pcols)

   # read terms and their 95%Cl for obs for all the partial columns
   [obsdf, obscldf] = readobsterms(month, metric, spath, pcols=pcols, stations=stations)
   [moddf, modcldf] = readmodterms(month, metric, mpath, pcols=pcols, stations=stations)

   # plot
   if ax == 'none':
      fig, ax = plt.subplots(ncols=1, nrows=1, constrained_layout=True)
   oplt = obsdf.transpose().plot.barh(xerr=obscldf.transpose(), ax=ax, width=0.8, alpha=0.5, \
      capsize=2, legend=dolegend)
   moddf.transpose().plot.barh(xerr=modcldf.transpose(), ax=ax, width=0.8, alpha = 0.2, \
      ecolor='gray', hatch='...', edgecolor='k', legend=False)
   ax.set_xlabel(metric + ' Response (DU/deg)')
   ax.set_ylabel('Partial Column')
   return 

def vertcompO3vOH(month, metric, mpath, \
   stations=['Nairobi','KualaLumpur','Samoa','Hilo','Paramaribo'], expID='baseOHvarG'):
   '''
   compare O3 and OH responses to metric for total and partial columns for given month
   for expID simulation, MLR terms stored in mpath
   '''

   # read total and partial column responses from model simulations
   mtermds = readncMLRcoefs(mpath)

   # trim to given month and stations and columns
   mtermds = mtermds.sel(month=month)
   if stations != 'All':
      mtermds = mtermds.sel(station=stations)
   mtermds = mtermds.where(mtermds['coltype'] != 'ftcol', drop=True)
   mtermds = mtermds.assign_coords(layer=('filename', mtermds['coltype'].data))
   mtermds = mtermds.drop_vars(['month','coltype'])

   # select O3 and OH for base or other simulation and convert to dataframe
   baseO3df = mtermds.where((mtermds['specie'] == 'O3') & (mtermds['simulation'] == \
      expID), drop=True).swap_dims({'filename': 'layer'}).drop_vars(['filename', \
      'specie','simulation']).to_dataframe().unstack()
   baseOHdf = mtermds.where((mtermds['specie'] == 'OH') & (mtermds['simulation'] == \
      expID), drop=True).swap_dims({'filename': 'layer'}).drop_vars(['filename', \
      'specie','simulation']).to_dataframe().unstack()

   # plot
   fix, axes = plt.subplots(nrows=1,ncols=2,constrained_layout=True,sharey=True)
   baseO3df[metric].T[::-1].plot.barh(ax=axes[0],title='O3')
   baseOHdf[metric].T[::-1].plot.barh(ax=axes[1],title='OH',legend=False)
   plt.show()

   return
   

def readobsterms(month, metric, spath, pcols=['850to700', '700to500', '500to300', '300to200'], \
   stations='All'):
   '''
   read MLR term for given metric and its 95% confidence limit for sonde partial columns
   spath is location of MLR term file
   '''

   # loop over partial columns
   npcols = len(pcols)
   for pp in range(npcols):
      pcolstr = pcols[pp]+'hPa'
      pcoldf = readobsMLRcoefs(metric, spath, coltype=pcolstr)
      pcolcl = readobsMLRcoefs(metric+'_95Cl', spath, coltype=pcolstr)
      # store chosen month
      if pp == 0:
         obsdf = pcoldf.loc[month].to_frame(pcolstr)
         obscldf = pcolcl.loc[month].to_frame(pcolstr)
      else:
         obsdf[pcolstr] = pcoldf.loc[month]
         obscldf[pcolstr] = pcolcl.loc[month]

   # trim to desired stations
   if stations != 'All':
      obsdf = obsdf.loc[stations]
      obscldf = obscldf.loc[stations]


   return [obsdf, obscldf]

def readmodterms(month, metric, mpath, pcols=['850to700', '700to500', '500to300', '300to200'], \
   stations='All', simulation='baseOHvarG', spec='O3'):
   '''
   read MLR term for given metric and its 95% confidence limit for model partial columns
   '''

   # read dataset of all model term variables for multiple species and simulations
   mtermds = readncMLRcoefs(mpath)
 
   # trim dataset to desired metric, simulation, specie, specie, month, stations
   mtermds = mtermds[[metric, metric+'_95Cl', 'coltype']].where((mtermds['specie'] == spec), \
      drop=True).where(mtermds['simulation'] == simulation, drop=True).sel(month = \
      month)
   if stations != 'All':
      mtermds = mtermds.sel(station=stations)

   # make partial column layers a dimension
   mtermds = mtermds.assign_coords(layer=('filename', mtermds['coltype'].data))
   mtermds = mtermds.swap_dims({'filename': 'layer'})
   mtermds = mtermds.drop_vars(['month','filename','coltype'])
   # only keep pcols layers
   layernames = [pcol + 'hPa' for pcol in pcols]
   mtermds = mtermds.sel(layer = layernames)

   # convert to dataframe with station index, layer columns
   mtermdf = mtermds.to_dataframe()
   mtermds.close()
   mtermdf = mtermdf.unstack(level='layer')

   # split into metric and metric_95Cl dataframes
   moddf = mtermdf[metric]
   modcldf = mtermdf[metric + '_95Cl']

   return [moddf, modcldf]
