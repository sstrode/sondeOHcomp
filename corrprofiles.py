import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
from readClimInds import readClimInds
from scipy.signal import detrend
import glob

def plotENSOrprof(month, plotpath, indpath, expIDs=['baseOHvarG','fixlgtOHvar','fixemisOHvar'], \
   savefig=False, statnames=['Nairobi','KualaLumpur','Samoa'],species=['O3','OH','NO2']):
   '''
   read in pre-saved statnames station timeseries from subdirectory of plotpath
   for month for expIDs simulations
   calculated correlations of species with metric (ENSO or IOD) for each level and plot
   indpath is location of metric indices files
   if savefig is True, save figure in plotpath
   '''

   metrics = ['ENSO','IOD']

   # read saved profiles
   ppath = plotpath + 'EOXplotdata/'
   pfbase = ppath + 'stnprofts.mo' + str(month) + '.'
   profdf1 = pd.read_csv(pfbase + expIDs[0] + '.csv', index_col='time')
   profdf2 = pd.read_csv(pfbase + expIDs[1] + '.csv', index_col='time')
   profdf3 = pd.read_csv(pfbase + expIDs[2] + '.csv', index_col='time')

   # detrend
   profdf1dt = detrend_multistndf(profdf1)
   profdf2dt = detrend_multistndf(profdf2)
   profdf3dt = detrend_multistndf(profdf3)

   # find years
   yrser = pd.to_datetime(profdf1dt.index).year

   # check if we need to add metric index
   if not ('MEI' in profdf3.columns):
      # read climate indices
      ensind = readClimInds(min(yrser), max(yrser), indpath, months=month, filename='meiv2.data')
      dmiind = readClimInds(min(yrser), max(yrser), indpath, months=month, filename='dmi_had.csv')
      profdf1dt['MEI'] = ensind
      profdf1dt['DMI'] = dmiind
      profdf2dt['MEI'] = ensind
      profdf2dt['DMI'] = dmiind
      profdf3dt['MEI'] = ensind
      profdf3dt['DMI'] = dmiind

   # calculate correlations
   corrdf1 = profdf1dt.groupby(['station','lev']).corr()
   corrdf2 = profdf2dt.groupby(['station','lev']).corr()
   corrdf3 = profdf3dt.groupby(['station','lev']).corr()

   # set up plot
   nstats = len(statnames)
   nspecs = len(species)
   nmetrics = len(metrics)
   clrlist = ['red','blue','gray','cyan','orange']
   cfig, caxes = plt.subplots(nrows=nmetrics,ncols=nstats, constrained_layout=True, figsize=(6,6), \
      sharey=True)

   # loop over metrics
   for mm in range(nmetrics):
      # select correlations for this metric
      metric = metrics[mm]
      if metric == 'ENSO':
         metname = 'MEI'
      else:
         metname = 'DMI'
      corrdf1m = corrdf1[species].loc[slice(None),slice(None),metname]
      corrdf2m = corrdf2[species].loc[slice(None),slice(None),metname]
      corrdf3m = corrdf3[species].loc[slice(None),slice(None),metname]

      for nn in range(nstats):
         cax = caxes[mm, nn]
         stn = statnames[nn]
         rmet1 = corrdf1m.loc[stn,slice(None)]
         rmet2 = corrdf2m.loc[stn,slice(None)]
         rmet3 = corrdf3m.loc[stn,slice(None)]
         for ii in range(nspecs):
            e1,=cax.plot(rmet1[species[ii]], rmet1.index, c=clrlist[ii], label=species[ii])
            e2,=cax.plot(rmet2[species[ii]], rmet2.index, c=clrlist[ii], linestyle='--')
            e3,=cax.plot(rmet3[species[ii]], rmet3.index, c=clrlist[ii], linestyle=':')
         cax.axvline(x=0, c='k')
         cax.set_ylim(1000,200)
         cax.set_xlim(-0.8,0.8)
         cax.set_title(stn)
         cax.set_xlabel('r(' + metname + ')')
         if nn == 0:
            cax.set_ylabel('Pressure (hPa)') 
            if mm == 0:
               cax.legend(loc='best', fontsize='x-small')
            else:
               cax.legend([e1,e2,e3], ['Base','FixLgt','FixEmis'], \
                  loc='lower left', fontsize='x-small')

   # save figure
   if savefig:
      outfile = plotpath + 'mo' + str(month) + 'ENSOIODrprof.png'
      plt.savefig(outfile)

   plt.show()

   return

def detrend_multistndf(profdf):
   '''
   detrend dataframe for each station, level, and specie
   '''

   profdfdt = profdf.copy()
   profdfdt = profdfdt.dropna()
   allstats = profdf['station'].unique()
   for station in allstats:
      statdf = profdf.loc[profdf['station'] == station]
      statdf = statdf.dropna()
      statdfdt = statdf.copy()
      levlist = statdf['lev'].unique()
      for plev in levlist:
         levdf = statdf.loc[statdf['lev'] == plev]
         levdfdt = levdf.copy()
         allspecs = levdf.drop(columns=['station','lev']).columns
         for specie in allspecs:
            levdfdt[specie] = detrend(levdf[specie])
         statdfdt.loc[statdfdt['lev'] == plev] = levdfdt
      profdfdt.loc[profdfdt['station'] == station] = statdfdt

   return profdfdt

