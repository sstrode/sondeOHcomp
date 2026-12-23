#---------------
# load modules
#---------------
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import string
from sondeMLRcomp import readncMLRcoefs

def mospeccontribs(month, mpath, metric='ENSO', metric2='IOD', col='tcol', \
   stnlist=['Nairobi','Reunion','KualaLumpur','Samoa','Hilo','Paramaribo'], \
   speclist=['O3','OH','NO2','CO','QV'], saveplts=False, plotpath=''):
   '''
   read in MLR components for given month and metric (ENSO, IOD or trend) from netCDF file in mpath
   can include a second metric (metric2) for comparison (set metric2='none' if not needed)
   choose col as tropospheric column (tcol), free-tropospheric (ftcol), or partial
   columns '300to200hPa', '500to300hPa', '700-500hPa', or '850to700hPa'
   compare senstivity runs to calculate contributions from emiss, lightning
   barplot contributions for each station in stnlist for multiple species
   if saveplts is True, save figure to plotpath
   '''

   # read MLR coefficients
   mtermds = readncMonthCoefs(month, mpath, col=col, stnlist=stnlist)

   # calculate contributions
   [contribds, QstO3ds] = calcContribs(mtermds, metric)
   contribdf = contribds.to_dataframe().unstack('specie').drop(columns='full')
   fulldf = contribds['full'].to_dataframe().unstack('specie')
   if metric2 != 'none':
      [contribds2, QstO3ds2] = calcContribs(mtermds, metric2)
      contribdf2 = contribds2.to_dataframe().unstack('specie').drop(columns='full')
      fulldf2 = contribds2['full'].to_dataframe().unstack('specie')
      
   # make bar plot of contributions
   if metric2 == 'none':
      bplotbyspec(contribdf, month, metric, col=col, speclist=speclist, saveplt=saveplts, \
         plotpath=plotpath)
   else:
      mmbplotbyspec([contribdf,contribdf2,fulldf,fulldf2], month, \
         [metric,metric2], col=col, speclist=speclist, saveplt=saveplts, plotpath=plotpath)   

   return


def mmbplotbyspec(contribdfarr, month, metrics, col='', speclist='', saveplt=False, plotpath=''):
   '''
   create stacked barplot of contributions at each station for multiple metrics
   subplot for each specie
   '''

   # determine species in dataframe
   if speclist == '':
      speclist = contribdf[0]['dyn'].columns.to_list()
   nspecs = len(speclist)
   nmetrics = len(metrics)

   # set up plot
   [fig, axes] = plt.subplots(ncols=nmetrics, nrows=nspecs, sharex=True, figsize=(6.5,8), \
     # figsize=(6,8), \
      layout='constrained')

   # formatted species names
   specnamedict = {'O3':r'$\mathregular{O_3}$', 'OH':'OH', 'NO2':r'$\mathregular{NO_2}$', \
      'CO':'CO', 'QV':'Q', 'NO':'NO'}

   # subplot title prefixes
   letlist = list(string.ascii_lowercase)
   tpre = [letlist[tt] + '. ' for tt in range(nspecs*nmetrics)]

   # loop over metrics
   for mm in range(nmetrics):
      metric = metrics[mm]
      contribdf = contribdfarr[mm]
      contribdf = contribdf.swaplevel(axis=1)
      fulldf = contribdfarr[mm+len(metrics)]['full']
      # loop over species
      for nn in range(nspecs):
         spec = speclist[nn]
         titlestr = tpre[mm + nn*nmetrics] + specnamedict[spec.upper()] + ' ' + metric + \
            ' Response'
         spax = axes[nn, mm]
         contribdf[spec].plot.bar(stacked=True, color=['g','c','m'], title=titlestr, \
            rot=40, ax=spax, legend=False)
         spax.axhline(color='k')
         fulldf[spec].plot(marker='*', linestyle='none', color='k', ax=spax, \
            label='full', rot=40)
         if nn == 2:
            if mm == 0:
               spax.set_ylabel(r'$\gamma$')
            else:
               spax.set_ylabel(r'$\delta$')
         if (nn == 0) and (mm == 0):
            spax.legend(markerscale=0.6, fontsize='x-small', labelspacing=0.2, ncols=2)

   # save figure
   if saveplt:
      pfile = plotpath + 'mo' + str(month) + 'bar.termcontribs.' + "".join(metrics) + '.' + col + '.png'
      plt.savefig(pfile) 

   plt.show()
   return


def bplotbyspec(contribdf, month, metric, col='', speclist='', saveplt=False, plotpath=''):
   '''
   create stacked barplot of contributions at each station
   subplot for each specie
   '''

   # determine species in dataframe
   if speclist == '':
      speclist = contribdf['dyn'].columns.to_list()
   nspecs = len(speclist)

   # set up plot
   [fig, axes] = plt.subplots(ncols=1, nrows=nspecs, sharex=True, figsize=(4,6), \
     # figsize=(6,8), \
      layout='constrained')

   contribdf = contribdf.swaplevel(axis=1)
   # loop over species
   for nn in range(nspecs):
      spec = speclist[nn]
      spax = axes[nn]
      contribdf[spec].plot.bar(stacked=True, color=['g','c','m'], title=spec.upper(), rot=30, \
         ax=spax, legend=False)
      spax.axhline(color='k')
  #    if nn == 1:
  #       spax.legend()
  
   # save figure
   if saveplt:
      pfile = plotpath + 'mo' + str(month) + 'bar.termcontribs.' + metric + '.' + col + '.png'
      plt.savefig(pfile) 

   plt.show()
   return

def calcContribs(mtermds, metric):
   '''
   calculate contributions to metric MLR term from dynamics, emissions, and lightning
   metric can be trend, ENSO, or IOD
   input is dataset based on nc file of MLR terms
   '''

   # break into dataarray for metric for each simulation
   dynda = mtermds[metric].loc[mtermds['simulation'] == 'fixemisOHvar']
   fixlda = mtermds[metric].loc[mtermds['simulation'] == 'fixlgtOHvar']
   baseda = mtermds[metric].loc[mtermds['simulation'] == 'baseOHvarG']

   # separate out QV and stO3, keeping for baseda
   if 'stO3' in baseda.specie:
      QstO3ds = baseda.sel(specie=['QV','stO3'])
   else:
      QstO3ds = baseda.sel(specie='QV').to_dataset(name='QV')

   # create dataset for each contribution
   contribds = dynda.to_dataset(name='dyn')
   contribds['emcont'] = (fixlda - dynda)
   contribds['lgtcont'] = (baseda - fixlda)
   contribds['full'] = baseda
      
   return [contribds, QstO3ds]

def readncMonthCoefs(month, mpath, col='tcol', \
   stnlist=['Nairobi','Reunion','KualaLumpur','Samoa','Hilo','Paramaribo']):
   '''
   read model MLR coefficients for given month and column type for multiple species 
   from netCDF file in mpath
   only keep stnlist stations
   '''

   # read nc file of MLR coefficients
   mtermds = readncMLRcoefs(mpath)

   # trim to desired month, mteric coltype and stations
   mtermds = mtermds.where(mtermds['coltype'] == col, drop=True)
   mtermds = mtermds.sel(month=month).sel(station=stnlist)

   # make specie a dimension
   mtermds = mtermds.assign_coords(specie=('filename', mtermds['specie'].data))
   mtermds = mtermds.swap_dims({'filename': 'specie'})

   # drop unnecessary coords
   mtermds = mtermds.drop_vars(['filename','month'])

   return mtermds


