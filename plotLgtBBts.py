#!/usr/bin/env python

#-------------
# Load modules
#-------------
import matplotlib.pyplot as plt
import matplotlib.dates as dates
import pandas as pd
from readClimInds import readClimInds

def plotEmTs(plotpath, indpath, yrrange=[2000,2021], savefig=False):
   '''
   read timeseries, saved in subdirectory of plotpath, of 30S-30N BB and ligtning emissions 
   for yrrange
   read MEI and DMI indices from files in indpath
   plot timeseries of emissions and MEI and DMI indices
   if savefig is True, save figure in plotpath
   '''

   # read emission timeseries
   emfile = plotpath + 'EOXplotdata/tropicalemists.csv'
   emdf = pd.read_csv(emfile, index_col='time')

   # read climate indices
   emdf = emdf.loc[str(yrrange[0])+'-01-01':str(yrrange[1]+1)+'-01-01']
   emdf.index = pd.to_datetime(emdf.index)
   meiind = readClimInds(yrrange[0], yrrange[1], indpath, filename='meiv2.data')
   dmiind = readClimInds(yrrange[0], yrrange[1], indpath, filename='dmi_had.csv')

   # plot timeseries
   tfig, axes = plt.subplots(ncols=1, nrows=2, sharex=True, figsize=(6,4), constrained_layout=True)
   ax0 = axes[0]
   lplt = ax0.plot(emdf['EmLgt'], color='m', label='LightningNO')
   bplt = ax0.plot(emdf['NObb'], color='g', label='BB')
   ax0.set_ylabel(r'Emissions (kg NO $\mathregular{s^{-1})}$')
   ax0.set_title('a. Tropical Lightning and BB NO')
   ax0.set_xlabel('')
   ax0.legend()
   ax1 = axes[1]
   mplt = ax1.plot(meiind, color='purple', label='MEI')
   dplt = ax1.plot(dmiind, color='teal', label='DMI')
   ax1.set_title('b. Climate Indices')
   ax1.legend()

   if savefig:
      pltfile = plotpath + 'BBlgtEmisTs.png'
      plt.savefig(pltfile)

   plt.show()

   return

