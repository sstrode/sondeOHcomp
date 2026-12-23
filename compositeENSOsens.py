#!/usr/bin/env python

#-------------
# Load modules
#-------------
import numpy as np
import matplotlib.pyplot as plt
import xarray as xr
import pandas as pd
import cartopy as ctpy
from plotMap import plotMap
import datetime as dt
import scipy.stats as stats
from scipy.signal import detrend
from sondemodcomp import readHEGIFTOMcoords, readTropicalStations

def plot_composites(expID, month, mpath, spath, latrng=[-30,30], savefig=False, \
   plotpath='', yeari=2000, yearf=2021, \
   stations=['Paramaribo','Nairobi','Reunion','KualaLumpur','Samoa','Hilo']):
   '''
   overplot O3 and OH from expID simulation averaged over yeari-yearf for month
   mpath is the directory with the model output, 
   spath is the directory for sonde coordinates
   plot station locations on top, using a different color for the specified stations
   limit latitudes to latrng
   if savefig is true, save figure in plotpath
   '''

   # read in global columns
   ayds = readmo_sim_columns(expID,10,mpath,years='all')  
   # limit year range
   ayds = ayds.sel(time=slice(str(yeari)+'-01-01',str(yearf)+'-12-31')) 
   ands = ayds.mean(dim='time')

   # read station coords
   stncoords = readHEGIFTOMcoords(spath)
   stncoords = stncoords.loc[stncoords['Latitude'].abs() <= 30].drop('Izana')
   allstats = stncoords.index.to_list()
   mycoords = stncoords.loc[stations]

   # limit to latrng
   ands = ands.sel(lat=slice(latrng[0],latrng[1]))
   domain = [-180,180,latrng[0],latrng[1]]

   # plot
   ohp = plotMap(ands['tcolOH']*1e9,'',ands.lon,ands.lat,1e1,7e1,domain=domain, \
      cmap=plt.cm.Blues)
   ozp = ands['tcolO3'].plot.contour(add_labels=False, cmap=plt.cm.PuRd)
   plt.clabel(ozp)
   stsp = plt.scatter(x=stncoords['Longitude'], y=stncoords['Latitude'], color='limegreen', \
      edgecolor='k', s=20, transform=ctpy.crs.PlateCarree(), zorder=18)
   mstsp = plt.scatter(x=mycoords['Longitude'], y=mycoords['Latitude'], color='orange', \
      edgecolor='k', s=24, transform=ctpy.crs.PlateCarree(), zorder=19)
   for station in allstats:
      snt = plt.text(stncoords['Longitude'].loc[station],stncoords['Latitude'].loc[station], \
         station, color='k', fontsize='small',zorder=20)
   cbar=plt.colorbar(ohp, orientation='horizontal', shrink=0.5, pad=0.05)
   cbar.ax.set_ylabel(r'tcolOH (nmol m$^{-2}$)', rotation=0, labelpad=12, loc='bottom')
   cbar.ax.yaxis.set_label_position('right')

   # save figures
   if savefig:
      figfile = plotpath + 'OHO3stnloc.png'
      plt.savefig(figfile)

   plt.show()
   return

def plot_compos_difs(expID1, expID2, expID3, month, mpath, spath, indpath, plev='col', \
   savefig=False, plotpath='', specs=['O3','OH','NO2','CO']):
   '''
   plot el nino vs la nina difference for 3 experiments for given month, 
   tropospheric column (if plev=='col') or free tropospheric column and specs species
   mpath, spath, and indpath are locations of model and sonde output and MEI index data, respectively
   if savefig is True, save figure in plotpath
   '''

   # determine season from first month
   seasons = ['DJ','JF','FM','MA','AM','MJ','JJ','JA','AS','SO','ON','ND']
   season = seasons[month-1]
   thresh=0.5

   # find years in each ENSO phase for this season
   yeari = 2000  
   yearf = 2021
   [elyears, layears, neuyears] = getyrsbyphase(yeari, yearf, indpath=indpath, season=season, \
      thresh=thresh)

   nspecs = len(specs)
   [elladif1, pelladif1] = compare_composites(expID1, month, mpath, \
      plev=plev, specs=specs, \
      warmyrs=elyears, coolyrs=layears, neutyrs=neuyears)
   print('expID1 done')
   [elladif2, pelladif2] = compare_composites(expID2, month, mpath, \
      plev=plev, specs=specs, \
      warmyrs=elyears, coolyrs=layears, neutyrs=neuyears)
   print('expID2 done')
   [elladif3, pelladif3] = compare_composites(expID3, month, mpath, \
      plev=plev, specs=specs, \
      warmyrs=elyears, coolyrs=layears, neutyrs=neuyears)
   print('expID3 done')

   # names of species to plot
   if plev == 'col':
      pspecs = ['tcol' + spc for spc in specs]
   elif plev == 'ftcol':
      pspecs = ['ftcol' + spc for spc in specs]
   else:
      pspecs = specs.copy()

   # read station location calculation for tcolO3
   if 'O3' in specs:
      if plev == 'col':
         datmet = 'DU_TP'
         modmet = 'tcolO3'
      elif plev == 'ftcol':
         datmet = 'DU_FTp'
         modmet = 'ftcolO3'
      else:
         datmet='DU_TP'
         modmet='tcolO3'
      [modstndif, mostnpdif, modstnstats] = compare_stncomposites(month, mpath, \
         expID=expID1, maskmod=False, spath=spath, datmetric=datmet, spc=modmet, \
         warmyrs=elyears, coolyrs=layears, neutyrs=neuyears)
      # read station coordinates
      hegstns = modstndif.index.values.tolist()
      hegcoords = readHEGIFTOMcoords(spath, stnlist=hegstns)
      
   # loop over species, plotting
   clrmap = plt.cm.bwr
   plt.rcParams['figure.constrained_layout.use'] = True
   pfig, paxes = plt.subplots(nrows=nspecs, ncols=3, figsize=(6.5,3.5), \
      subplot_kw={'projection': ctpy.crs.PlateCarree(central_longitude=180)})

   pminv = -40 #-30
   pmaxv = -1.0 * pminv
   explabels = [expID1,expID2,expID3]
   for nn in range(nspecs):

      spc = pspecs[nn]

      # plot percent diffs
      pax = paxes[nn,0]
      ps1p1 = plotMap(pelladif1[spc],spc,pelladif1.lon,pelladif1.lat,pminv,pmaxv, ax=paxes[nn,0], cmap=clrmap, \
         domain=[0,359.9,-30,30])
      if spc in ['tcolO3','ftcolO3']:
         hpsp = pax.scatter(x=hegcoords['Longitude'], y=hegcoords['Latitude'], color='k', s=10, \
            transform=ctpy.crs.PlateCarree(), zorder=18)
      pax2 = paxes[nn,1]
      ps1p2 = plotMap(pelladif2[spc],spc,pelladif2.lon,pelladif2.lat,pminv,pmaxv, ax=pax2, cmap=clrmap, \
         domain=[0,359.9,-30,30])
      pax3 = paxes[nn,2]
      ps1p3 = plotMap(pelladif3[spc],spc,pelladif3.lon,pelladif3.lat,pminv,pmaxv,ax=pax3, cmap=clrmap, \
         domain=[0,359.9,-30,30])

   cb = plt.colorbar(ps1p1,ax=paxes, orientation='horizontal', aspect=40, \
      shrink=0.5, extend='both', pad=0.02)
   cb.ax.tick_params(labelsize=9)
   # label experiment
   pfig.text(0.17,0.97,'Base',ha='center')
   pfig.text(0.5,0.97,'FixLgt',ha='center')
   pfig.text(0.85,0.97,'FixEmis',ha='center')

   # save figures
   if savefig:
      indpre = 'ENSO'
      pfigfile = plotpath + indpre + 'compospdif.Mo' + str(month) + '.' + str(plev) + '.png'
      pfig.savefig(pfigfile)

   
   plt.show()
   return

def compare_composites(expID, month, mpath, plev='col', \
   specs=['OH','O3','NO2','EM_LGTNO','EM_CO','CO'], \
   warmyrs=[2002,2004,2006,2009,2015,2018], \
   coolyrs=[2000,2005,2007,2008,2010,2011,2017], \
   neutyrs=[2001,2003,2012,2013,2019]):
   '''
   compare El Nino vs neutral vs. La Nina composites for specs species 
   tropospheric or free tropospheric column
   for month in expID simulation, read from mpath directory
   '''

   # calculate composites for each phase
   [posmn, possd, posds, negmn, negsd, negds, neumn, neusd, neuds] = \
      composite_mod(expID, month, mpath, plev=plev, specs=specs, \
      warmyrs=warmyrs, coolyrs=coolyrs, neutyrs=neutyrs)

   # calculate absolute and % differences from neutral
   elndif = posmn - neumn
   landif = negmn - neumn
   elladif = posmn - negmn
   ellamn = (posmn + negmn) / 2.0
   pelndif = elndif / neumn * 100.0
   plandif = landif / neumn * 100.0
   pelladif = elladif / ellamn * 100.0

   return [elladif, pelladif]

def composite_mod(expID, month, mpath, plev='col', warmyrs=[2002,2004,2006,2009,2015], \
   coolyrs=[2000,2005,2007,2008,2010,2011,2017,2020], neutyrs=[2001,2003,2012,2013], \
   specs=['OH','O3','NO','EM_LGTNO','CO']):
   '''
   create separate composites for warm (El Nino) and cool (La Nina) years 
   for given month read from mpath
   also composite neutral years
   for experiment expID at pressure level plev or for column if plev = 'col'
   retain species listed in specs
   '''

   # which collection to read for press levels
   if 'CO_SEA' in specs:
      pcollect = 'tavg24_3d_dat_Np'
   else:
      pcollect = 'tavg24_3d_dac_Np'
   

   # read and average El Nino years
   if plev == 'col':
      posds = readmo_sim_columns(expID, month, mpath, years=warmyrs, specs=specs, coltype='tcol')
   elif plev == 'ftcol':
      posds = readmo_sim_columns(expID, month, mpath, years=warmyrs, specs=specs, coltype='ftcol')
   posmn = posds.mean(dim='time')
   possd = posds.std(dim='time', skipna=False)

   # read and average La Nina years
   if plev == 'col':
      negds = readmo_sim_columns(expID, month, mpath, years=coolyrs, specs=specs, coltype='tcol')
   elif plev == 'ftcol':
      negds = readmo_sim_columns(expID, month, mpath, years=coolyrs, specs=specs, coltype='ftcol')
   negmn = negds.mean(dim='time')
   negsd = negds.std(dim='time', skipna=False)

   # read and average neutral years
   if plev == 'col':
      neuds = readmo_sim_columns(expID, month, mpath, years=neutyrs, specs=specs, coltype='tcol')
   elif plev == 'ftcol':
      neuds = readmo_sim_columns(expID, month, mpath, years=neutyrs, specs=specs, coltype='ftcol')
   neumn = neuds.mean(dim='time')
   neusd = neuds.std(dim='time', skipna=False)

   return [posmn, possd, posds, negmn, negsd, negds, neumn, neusd, neuds]

def compare_stncomposites(month, mpath, expID='data', yeari=2000, yearf=2019, \
   spc='tcolO3', \
   warmyrs=[2002,2004,2006,2009,2015], \
   coolyrs=[2000,2005,2007,2008,2010,2011,2017], \
   neutyrs=[2001,2003,2012,2013,2019], datmetric='DU_TP', dodetrend=False, \
   maskmod=True, spath=''):
   '''
   compare El Nino vs neutral vs. La Nina composites for spc specie at station locations
   for month in expID simulation or in data if expID is data
   mask the model where data (from files in spath) is missing if maskmod is True
   return abso and percent difference of El Nino - La Nina and its p-value and confidence interval
   datmetric is the HEGIFTOM column definition (DU_TP, DU_p300, DU_FTp, DU_LTp etc)
   spath is location fo sonde data
   if dodetrend is True, detrend data before compositing
   '''

   # read in data from HEGIFTOM stations and limit to months
   if (expID == 'data') or maskmod:
      [o3datdf, o3datunc] = readTropicalStations(yeari,yearf,spath,metric=datmetric)
      obsdf = o3datdf.loc[o3datdf.index.month == month] 

   if expID == 'data':
      stndf = obsdf
   else:
      # read in model output at station locations
      stndf = readHEGstnoutput(expID, mpath, month=month, spc=spc)
      # mask where obs are missing if needed
      if maskmod:
         obsdf.columns = stndf.columns # fix capitalization
         stndf =stndf.mask(obsdf.isna())

   # average over months within a year
 #  stndf = stndf.groupby(stndf.index.year).mean()

   # detrend if desired (and put mean back in)
   if dodetrend:
      dtdf = stndf.copy()
      stations = stndf.columns
      for stn in stations:
         stnser = dtdf[stn].copy()
         stnmn = stnser.mean()
         goodmask = ~stnser.isnull()
         dtdf.loc[goodmask, stn] = detrend(stnser[goodmask]) + stnmn
      stndf = dtdf

   # get mean and stddev of composites by ENSO phase
   [posmn, possd, posdf, negmn, negsd, negdf, neumn, neusd, neudf] = composite_stn(stndf, \
      warmyrs=warmyrs, coolyrs=coolyrs, neutyrs=neutyrs)
 
   # identify stations with less than ythrsh yrs of data for given phase
   ythrsh = 2 #3 
   posgood = posdf.notnull().sum() >= ythrsh
   neggood = negdf.notnull().sum() >= ythrsh
   neugood = neudf.notnull().sum() >= ythrsh
 
   # calculate absolute and % differences from neutral
   elndif = posmn - neumn
   landif = negmn - neumn
   elladif = posmn - negmn
   ellamn = (posmn + negmn) / 2.0
   pelndif = elndif / neumn * 100.0
   plandif = landif / neumn * 100.0
   pelladif = elladif / ellamn * 100.0

   # calculate where pos - neg difference in significant by t-test
   ellastats = stats.ttest_ind(posdf, negdf, nan_policy='omit')
   conf_int = ellastats.confidence_interval(confidence_level=0.95)
   ellastatdf = pd.DataFrame(index=elladif.index, data=ellastats.pvalue, columns=['pvalue'])
   ellastatdf['conf_lobnd'] = conf_int.low
   ellastatdf['conf_hibnd'] = conf_int.high
   ellastatdf['nyrs_met'] = posgood & neggood # True if meets good year criteria for both phases

   return [elladif, pelladif, ellastatdf]

def composite_stn(stndf,warmyrs=[2002,2004,2006,2009,2015], \
   coolyrs=[2000,2005,2007,2008,2010,2011,2017,2020], neutyrs=[2001,2003,2012,2013]):
   '''
   composite warm (El Nino) and cool (La Nina) and neutral years of station dataframe
   '''

   # index dataframe by year only (for single month case)
   yrdf = stndf.copy()
   if stndf.index.dtype == 'datetime64[ns]':
      yrdf['year'] = yrdf.index.year
      yrdf = yrdf.set_index('year')

   # take average and stddev of each phase
   posdf = yrdf.loc[warmyrs]
   negdf = yrdf.loc[coolyrs]
   neudf = yrdf.loc[neutyrs]
   posmn = posdf.mean()
   possd = posdf.std()
   negmn = negdf.mean()
   negsd = negdf.std()
   neumn = neudf.mean()
   neusd = neudf.std()

   return [posmn, possd, posdf, negmn, negsd, negdf, neumn, neusd, neudf]
   
def readmo_sim_columns(expID, month, mpath, coltype='tcol', years='all', \
   specs=['OH','O3','NO2','CO']):
   '''
   read expID model tropopsheric columns from subdirectory of mpath
   coltype indicates column definition (tcol, ftcol, etc)
   select given month and years (years can be 'all' or a list)
   '''

   # file locations
   filepath = mpath + 'global/'
   filepre = filepath + expID + '.' + coltype 
   fileend = '.1999to2021.nc' 

   # loop over species reading
   for spc in specs:
      spcfile = filepre + spc + fileend
      spcds = xr.open_dataset(spcfile)
      if spc == specs[0]:
         modds = spcds.copy() 
      else:
         modds = xr.merge([modds,spcds])
      spcds.close()

   # select specific years and dates
   if years == 'all':
      modds = modds.where(modds.time.dt.month == month, drop=True)
   else:
      dates=pd.to_datetime({'year':years,'month':month,'day':1}).values
      modds = modds.sel(time=dates)

   return modds

def readHEGstnoutput(expID, fpath, month='all', spc='tcolO3'):
   '''
   read simulated expID O3 extracted at HEGFITOM tropical station locations
   from files in fpath
   keep data only for given month unless month='all'
   ''' 

   ffile = fpath + expID + '.stnextract.tropics.' + spc + '.nc'

   # read dataset
   stnmod = xr.open_dataset(ffile)

   # convert to dataframe
   stnmoddf = stnmod[spc].to_pandas()
   stnmod.close()

   # trim to desired month or average multiple months
   if month != 'all':
      stnmoddf = stnmoddf.loc[stnmoddf.index.month == month]

   # remove time from index
   stnmoddf.index = stnmoddf.index.normalize()

   return stnmoddf

def getyrsbyphase(yeari, yearf, indpath='', season='ND', thresh=0.5):
   '''
   determine which years from yeari to yearf are El Nino, La Nina, or neutral based on
   MEIv2 index for selected season, using the thresh threshold
   indpath is location of MEI index file
   '''

   # read index for season
   inddf = readMEIv2(ipath=indpath, yeari=yeari, yearf=yearf, season=season)

   # determine years for each phase
   ellist = inddf[inddf >= thresh].index.to_list()
   lalist = inddf[inddf <= thresh*(-1.0)].index.to_list()
   nelist = inddf[inddf.abs() < thresh].index.to_list()

   return [ellist, lalist, nelist]

def readMEIv2(ipath='', yeari=1979, yearf=2025, season='ND'):
   '''
   read NOAA MEIv2 index, downloaded from https://psl.noaa.gov/enso/mei/ on 7/16/25
   ipath is file location
   '''

   # MEIv2 file
   ifile = ipath + 'meiv2.data'

   # column names
   colnames = ['YEAR','DJ','JF','FM','MA','AM','MJ','JJ','JA','AS','SO','ON','ND']

   # read file
   meidf = pd.read_csv(ifile, names=colnames, skiprows=1, sep=r'\s+', skipfooter=4, \
      index_col='YEAR', engine='python')

   # trim to desired years
   meidf = meidf.loc[yeari:yearf]

   # select desired season
   if season != 'all':
      meidf = meidf[season]

   return meidf
