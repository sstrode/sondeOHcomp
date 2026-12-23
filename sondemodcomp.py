#--------------
# Load modules
#--------------
import xarray as xr
import numpy as np
import pandas as pd
import glob
import csv
from readClimInds import readClimInds
import matplotlib.pyplot as plt
from sklearn.linear_model import LinearRegression
from scipy.signal import detrend
import pdb

def HEGcolvsmod(yeari, yearf, mpath, spath, indpath, spc='O3', col='tcol', month='all', \
      dowrite=False, plotpath='', expID='baseOHvarG', \
      expID2='none', expID3='none', extraspc='none', savefigs=False, savebar=False, \
 #     pstations=['Nairobi','KualaLumpur','Samoa']):
      pstations=['Nairobi','Reunion','KualaLumpur','Samoa','Hilo','Paramaribo']):
   '''
   plots comparing HEGIFTOM tropospheric O3 columns with model simulations in tropics
   mpath is location of model output, spath is location of sonde data, indpath of index data
   if spc other than O3, than just compare simulations to each other
   col can be tcol, ftcol, or partial column with form 700to500pcol
   plot all months if month = all, otherwise just given month 
   if dowrite is set, write out some statistics to file in subdirectory under plotpath
   for MEI vs DMI scatter plots, set extraspc='OH'
   limit stations to just pstations if not 'all'
   save figures to file in plotpath if savefigs is True
   '''

   # get model tropO3 columns extracted at HEGIFTOM locations
   pmoddf = getmodtO3(yeari, yearf, mpath, expID=expID, var=col+spc)
   # read additional model if needed
   if expID2 != 'none':
      pmoddf2 = getmodtO3(yeari, yearf, mpath, expID=expID2, var=col+spc)
   if expID3 != 'none':
      pmoddf3 = getmodtO3(yeari, yearf, mpath, expID=expID3, var=col+spc)

   # read extra specie if needed
   if extraspc != 'none':
      espcdf = getmodtO3(yeari, yearf, mpath, expID=expID, var=col+extraspc)

   # read HEGIFTOM station data
   if pstations == 'all':
      statlist = pmoddf.columns.tolist()
      # remove Izana since not SHADOZ
      if 'Izana' in statlist:
         statlist.remove('Izana')
   else:
      statlist = pstations
   lstatlist = [stn.lower() for stn in statlist]
   if 'pcol' in col:
      hegO3 = readSHADOZpcol(yeari, yearf, spath, stnlist=lstatlist, \
         pbot=int(col[0:3]), ptop=int(col[5:8]))
      hegunc = hegO3.copy() * 0.0
   else:
      if col == 'tcol':
         omet = 'DU_TP'
      elif col == 'ftcol':
         omet = 'DU_FTp'
      [hegO3, hegunc] = readTropicalStations(yeari, yearf, spath, \
         stnlist=lstatlist, metric=omet)

   # rename data columns to include capitalization
   for vv in range(len(statlist)):
      hegO3.rename(columns={lstatlist[vv]:statlist[vv]}, inplace=True)
      hegunc.rename(columns={lstatlist[vv]:statlist[vv]}, inplace=True)

   # get original coordinates and sort sites by longitude
   stncoords = readHEGIFTOMcoords(spath, stnlist=statlist)
   stncoords.sort_values('Longitude', inplace=True)

   # remove stations with > thresh missing data
   ndates = len(hegO3.index)
   thresh = ndates * 0.9
   nmiss = hegO3.isna().sum()
   overthresh = nmiss > thresh
   allstations = hegO3.columns
   stn4drop = allstations.where(overthresh, other=np.nan).dropna()

   # combine multiple models' dataframes into array
   if expID2 == 'none':
      pmoddfarr = [pmoddf[statlist]]
      simnames = [expID]
   elif expID3 == 'none':
      pmoddfarr = [pmoddf, pmoddf2[statlist]]
      simnames = [expID, expID2]
   else:
      pmoddfarr = [pmoddf, pmoddf2, pmoddf3[statlist]]
      simnames = [expID, expID2, expID3]
   if extraspc != 'none':
      pmoddfarr.append(espcdf[statlist])
      simnames.append(extraspc)

   # select only desired month
   if month != 'all':
      hegO3 = hegO3.loc[hegO3.index.month == month]
      hegunc = hegunc.loc[hegunc.index.month == month]
      for mm in range(len(pmoddfarr)):
         pmoddfarr[mm] = pmoddfarr[mm].loc[pmoddfarr[mm].index.month == month]

   # how much good data per station
   ngooddf = hegO3.notnull().sum()   

   # plot timeseries for each station for obs and model
   if month == 'all':
      plttype = 'allmo'
   else:
      plttype = 'mo' + str(month)
   pts = plotTimeseries(stncoords, hegO3, hegunc, pmoddfarr, spc=spc, \
      saveplt=savefigs, outpath=plotpath, ptype=plttype, col=col)

   # bar plot means
   [pbr, psc] = barbylon(stncoords, hegO3, pmoddfarr, simnames, col=col, \
      saveplts=savebar, outpath=plotpath, ptype=plttype)

   # calculate and plot seasonal cycle and anomalies at each station
   if month == 'all':
      hegO3cyc = hegO3.groupby(hegO3.index.month).mean()
      hegunccyc = hegunc.groupby(hegunc.index.month).mean()
      for modn in range(len(pmoddfarr)):
         pmodcyc = pmoddfarr[modn].groupby(pmoddfarr[modn].index.month).mean()
         pmoddfarr[modn]['month'] = pmoddfarr[modn].index.month
         if modn == 0:
            pmodcycarr = [pmodcyc]
         else:
            pmodcycarr.append(pmodcyc)
      # plot seasonal cycle
      cts = plotTimeseries(stncoords, hegO3cyc, hegunccyc, pmodcycarr, spc=spc, \
         col=col, saveplt=savefigs, outpath=plotpath, ptype='seascyc')

      # calculate de-seasonalized anomales
      schegO3 = hegO3.copy()
      scmoddfarr = []
      dsmoddfarr = []
      hegO3['month'] = hegO3.index.month
      # calculate repeating seasonal cycle
      for stn in schegO3.columns.tolist():
         schegO3[stn] = hegO3['month'].map(hegO3cyc[stn])
      # subtract seasonal cycle
      dshegO3 = hegO3 - schegO3
      dshegO3 = dshegO3.drop(columns='month')
      # repeat for simulations
      for modn in range(len(pmoddfarr)):
         scmoddf = pmoddfarr[modn].copy()
         for stn in schegO3.columns.tolist():
            scmoddf[stn] = pmoddfarr[modn]['month'].map(pmodcycarr[modn][stn])
            scmoddfarr.append(scmoddf)
         # subtract model seasonal cycle
         dsmoddfarr.append(pmoddfarr[modn].drop(columns='month') - scmoddf.drop(columns='month'))

      # plot obs and model anomalies, including against climate indices
      inddf = plotvsindices(yeari,yearf,dshegO3, dsmoddfarr, indpath=indpath, month='all', col=col, \
         saveplt=savefigs, outpath=plotpath)
      nounc = hegunc.copy()
      nounc = nounc * np.nan
      ants = plotTimeseries(stncoords, dshegO3, nounc, dsmoddfarr, spc=spc+'anom', \
         col=col, saveplt=savefigs, outpath=plotpath, ptype='dseas')

      # plot correlations
      ancordf = hegO3.corrwith(pmoddfarr[0]).drop('month').to_frame('totr')
      ancordf['seasr'] = schegO3.corrwith(scmoddfarr[0])
      ancordf['deseasr'] = dshegO3.corrwith(dsmoddfarr[0])
      cfig, bax = plt.subplots(ncols=1,nrows=1,layout='constrained')
      ancordf.dropna().plot.bar(title='correlation coefs',rot=40, ax=bax, fontsize=12)
      # add number of samples
      for bb in range(len(ancordf.dropna())):
         bax.text(x=bb, y=ancordf.dropna().max(axis=1).iloc[bb]+0.02, s=str(ngooddf.iloc[bb]), ha='center')

   else: #not all months
      plt.show()
      # plot with indices
      inddf = plotvsindices(yeari, yearf, hegO3, pmoddfarr, indpath=indpath, month=month, col=col, \
         saveplt=savefigs, outpath=plotpath)

      # correlations
      ancordf = hegO3.corrwith(pmoddfarr[0])
      print(ancordf)
      cfig, bax = plt.subplots(ncols=1, nrows=1, layout='constrained')
      ancordf.plot.bar(title='correlation coeff for month '+str(month), rot=40, ax=bax, fontsize=12)
      for bb in range(len(ancordf)):
         bax.text(x=bb, y=ancordf.iloc[bb]+0.02, s=str(ngooddf.iloc[bb]), ha='center')
   if savebar:
      rbarpfile = plotpath + 'corrbars.'+col+'.'+spc+'.'+plttype+'.png'
      plt.savefig(rbarpfile)
   plt.show()

   # ENSO vs IDO scatter
   if month != 'all':
      ENSvIODscatplt(inddf, month, hegO3, pmoddfarr, col, spc=spc, expID=expID, \
      savefig=savefigs, dowrite=dowrite, outpath=plotpath)

   return

def ENSvIODscatplt(inddf, month, hegO3, modO3arr, col='tcol', spc='O3', expID='', \
   savefig=False, dowrite=False, outpath=''):
   '''
   scatterplot MEI vs. DMI (from inddf) for given month each year
   color coding by tcolO3 (or col + spc) for model (modO3arr) and obs (hegO3)
   if dowrite, write out plots and statistics in outpath
   '''

   # set up figure
   statnames = hegO3.columns
   nspecs = len(modO3arr)
   nstats = len(statnames)
   sfix, saxes = plt.subplots(ncols=nstats, nrows=nspecs+1, layout='constrained', figsize=(6,5), \
      # figsize=(6,3), \
      sharex=True, sharey=True)

   modO3 = modO3arr[0]
   if nspecs > 1:
      modOH = modO3arr[1] * 1e9
   if spc == 'OH':
      modO3 *= 1e9

   # detrend
   hegO3dt = hegO3.copy()
   modO3dt = modO3.copy()
   modOHdt = modOH.copy()
   for station in hegO3dt.columns:
      onestatdf = hegO3dt[station].dropna()
      onestatmod = modO3dt[station].dropna()
      onestatoh = modOHdt[station].dropna()
      onestatdt = pd.DataFrame(data=detrend(onestatdf), columns=[station], \
         index=onestatdf.index)
      onestatmoddt = pd.DataFrame(data=detrend(onestatmod), columns=[station], \
         index=onestatmod.index)
      onestatohdt = pd.DataFrame(data=detrend(onestatoh), columns=[station], \
         index=onestatoh.index)
      hegO3dt[station] = onestatdt
      modO3dt[station] = onestatmoddt
      modOHdt[station] = onestatohdt

   # account for missing dates when all stations NAN
   if len(hegO3) != len(inddf):
      phegO3 = pd.merge(inddf, hegO3, left_index=True, right_index=True, how='left')
   else:
      phegO3 = hegO3.copy()

   # loop over stations
   for nn in range(nstats):
      # obs
      sax = saxes[0,nn]
      osplt = sax.scatter(inddf['MEI'], inddf['DMI'], c=phegO3[statnames[nn]], marker='o')
      plt.colorbar(mappable=osplt, ax=sax)
      # model
      msax = saxes[1,nn]
      msplt = msax.scatter(inddf['MEI'], inddf['DMI'], c=modO3[statnames[nn]], marker='s')
      plt.colorbar(mappable=msplt, ax=msax)
      if nspecs > 1:
         m2sax = saxes[2,nn]
         m2splt = m2sax.scatter(inddf['MEI'], inddf['DMI'], c=modOH[statnames[nn]], marker='s')
         plt.colorbar(mappable=m2splt, ax=m2sax)
      sax.set_title(statnames[nn])
      if nn == 0:
         sax.set_ylabel('Obs\nDMI')
         msax.set_ylabel('Model '+spc+'\nDMI')
         if nspecs > 1:
            m2sax.set_ylabel('Model OH\nDMI')
      if nn == 1:
         if nspecs > 1:
            m2sax.set_xlabel('MEI')
         else:
            msax.set_xlabel('MEI')

      # calculate some statistics
      if nspecs > 1:
         jointdf = inddf.copy()
         jointdf['obs'] = hegO3dt[statnames[nn]]
         jointdf['mod'] = modO3dt[statnames[nn]]
         jointdf['modoh'] = modOHdt[statnames[nn]]
         jointdf = jointdf.dropna()
         X = jointdf[['MEI','DMI']]
         y = jointdf[['obs','mod','modoh']]
         # correlation
         rdf = jointdf.corr()
         restr = [f"{rr:.2g}" for rr in rdf[['obs','mod','modoh']].loc['MEI'].values]
         ristr = [f"{rr:.2g}" for rr in rdf[['obs','mod','modoh']].loc['DMI'].values]
         restr.insert(0,'r_MEI')
         ristr.insert(0,'r_DMI')
         print(statnames[nn] + 'obs O3 r vs. MEI,DMI,modO3,modOH',rdf.loc['obs'])
         print(statnames[nn]+' ENSO r DMI, obs, mod, OH: ',rdf.loc['MEI'])
         print('IOD r MEI, obs, mod, OH: ', rdf.loc['DMI'])
         # multiple regression r
         rmodel = LinearRegression()
         rmodel.fit(X,y)
         rpred = rmodel.predict(X)
         robs = np.corrcoef(y['obs'],rpred[:,0])
         rmod = np.corrcoef(y['mod'],rpred[:,1])
         rmodoh = np.corrcoef(y['modoh'],rpred[:,2])
         print('multiple regression on MEI and DMI')
         print(statnames[nn]+' r obs, mod, oh: ',robs[0,1],rmod[0,1],rmodoh[0,1])
         # partial correlation
         print('partial correlation with MEI, accounting for DMI')
         pro = partial_corr(jointdf,'obs','MEI','DMI')
         prm = partial_corr(jointdf,'mod','MEI','DMI')
         proh = partial_corr(jointdf,'modoh','MEI','DMI')
         print('obs, mod, modOH: ', pro, prm, proh)
         print('partial correlation with DMI, accounting for MEI')
         prod = partial_corr(jointdf,'obs','DMI','MEI')
         prmd = partial_corr(jointdf,'mod','DMI','MEI')
         prohd = partial_corr(jointdf,'modoh','DMI','MEI')
         print('obs, mod, modOH: ', prod, prmd, prohd)
         if dowrite:
            outfile = outpath + 'EOXplotdata/' + expID + '.ENSOIODrs.' + statnames[nn] + '.' + col + \
               '.mo' + str(month) + '.csv'
            with open(outfile, 'w', newline='', encoding='utf-8') as file:
               writer = csv.writer(file)
               writer.writerow(['statistic','obs','modO3','modOH'])
               writer.writerow(restr)
               writer.writerow(ristr)
               writer.writerow(['mr',f"{robs[0,1]:.2g}",f"{rmod[0,1]:.2g}",f"{rmodoh[0,1]:.2g}"])
               writer.writerow(['pr_MEI_DMI',f"{pro:.2g}",f"{prm:.2g}",f"{proh:.2g}"])
               writer.writerow(['pr_DMI_MEI',f"{prod:.2g}",f"{prmd:.2g}",f"{prohd:.2g}"])

   if savefig:
      soutfile = outpath + 'MEIvIODscat' + spc + '.mo'+str(month) + '.' + col + expID + '.png'
      plt.savefig(soutfile)

   plt.show()
   return
      
def barbylon(stncoords, hegO3, modO3arr, simnames, col='tcol', saveplts=False, \
   outpath='', ptype='allmo'):
   '''
   make bar plot of obs and simulated means, with bars sorted by longitude
   if saveplts, save to file in outpath directory using plttype in filename
   '''

   if saveplts:
      barpfile = outpath + 'meanbars.' + col + '.' + ptype + '.png'
      scpfile = outpath + 'meanscat.' + col + '.' + ptype + '.png'

   # mask model where obs are missing
   nsims = len(modO3arr)
   for nn in range(nsims):
      modO3arr[nn] = modO3arr[nn].mask(hegO3.isna())

   # modify simnames for publication plots
   simnames[0] = 'Model'

   # combine multiple simulations' means and standard deviations in single dataframe
   modmeans = modO3arr[0].mean().to_frame(simnames[0])
   moddevs = modO3arr[0].std().to_frame(simnames[0])
   if nsims > 1:
      for nn in range(1,nsims):
         modmeans[simnames[nn]] = modO3arr[nn].mean()
         moddevs[simnames[nn]] = modO3arr[nn].std()

   # combine with obs and station coords
   meandf = stncoords.join(hegO3.mean().to_frame('Obs')).join(modmeans)
   devdf = stncoords.join(hegO3.std().to_frame('Obs')).join(moddevs)

   # bar plot
   bfig, bax = plt.subplots(nrows=1, ncols=1, layout='constrained') 
   bplt = meandf.drop(columns=['Latitude','Longitude']).plot.bar(yerr=devdf, rot=40, \
      color=['k','r','b','c'], ecolor='gray', ax=bax, legend=True, fontsize=12)
   bax.set_ylabel(col+'O3 (DU)')
   if saveplts:
      plt.savefig(barpfile)

   # calculate some statistics
   # normalized mean bias in %
   nmb = np.sum(meandf[simnames[0]] - meandf['Obs']) / meandf['Obs'].sum() * 100.0
   # correlation
   r2df=meandf[['Obs',simnames[0]]].corr()**2
   r2 = r2df[simnames[0]].loc['Obs']

   # scatter plot
   splt = meandf.plot.scatter(x='Obs', y=simnames[0], c='Longitude', vmin=-180, vmax=180, \
      xlim=(10,45), ylim=(10,45), edgecolor='k', cmap=plt.cm.twilight_shifted, figsize=(5,4), \
      fontsize=12) #plt.cm.cool)
   # 1-1 line and statistics
   plt.plot(np.linspace(10,45,6),np.linspace(10,45,6),'--')
   plt.text(25,40,'nmb = ' + f"{nmb:.2g}" + '%')
   plt.text(25,38,'r2 = ' + f"{r2:.2g}")
   if saveplts:
      plt.savefig(scpfile)
   
   return [bplt, splt]

def getmodtO3(yeari, yearf, modpath, expID='baseOHvarG', var='tcolO3'):
   '''
   get model tropO3 columns extracted at HEGIFTOM locations for yeari to yearf
   modpath is the directory with the extracted model output
   '''

   # read extracted model output
   modfile = modpath + expID + '.stnextract.tropics.'+var+'.nc'
   stnmod = xr.open_dataset(modfile)
   stnmod = stnmod.sel(time=slice(str(yeari)+'-01-01',str(yearf)+'-12-31'))
   # convert to dataframe
   moddf = stnmod.to_dataframe()
   if 'pcol' in var:
      [pcpre, spcnm] = var.split('pcol')
      vname = 'pcol' + spcnm
   else:
      vname = var
   pmoddf = moddf.reset_index().pivot(index='time', columns='station', values=vname)

   return pmoddf

def plotTimeseries(stncoords,hegO3,hegunc,pmoddfarr,spc='O3',col='tcol', \
   saveplt=False,outpath='',ptype='allmo',lonsort=False):
   '''
   plot timeseries of model simulations and obs (if spc=O3) for each station
   for spc other than O3, just plot model simulations
   save to file if saveplt, in which case use ptype to determine filename and save
   in directory specified by outpath
   '''

   # order in which to plot stations
   if lonsort:
      stnsort = stncoords.index.tolist()
   else:
      stnsort = hegO3.columns.to_list()
   nstats = len(stnsort)

   # how many simulations for plot
   nsims = len(pmoddfarr)
   pmoddf = pmoddfarr[0]
   if nsims > 1:
      pmoddf2 = pmoddfarr[1]
   if nsims > 2:
      pmoddf3 = pmoddfarr[2]
   if nsims > 3:
      pmoddf4 = pmoddfarr[3]

   # location to save figures
   outbase = outpath + 'tseries.' + col + spc + '.' + ptype + '.'

   # loop over stations plotting, npp stations per figure
   npp = 7 #4
   fignum = 0
   for nn in range(nstats):
      stn = stnsort[nn]
      if np.mod(nn,npp) == 0:
         # save previous figure if needed
         if saveplt and (fignum > 0):
            outfile = outbase + str(fignum) + '.png'
            print(outfile)
            plt.savefig(outfile)
         fignum = fignum + 1
         [fig, axes] = plt.subplots(ncols=1, nrows=npp, sharex=True, figsize=(6,7), \
            #figsize=(6,9) (10,7), \
            layout='constrained')
      fax = axes[np.mod(nn,npp)]
      ptitle = stn + ': lat=' + str(stncoords.loc[stn]['Latitude']) + ', lon=' + \
         str(stncoords.loc[stn]['Longitude'])
      if spc in ['O3','O3anom']:
         tplt = fax.errorbar(x=hegO3.index, y=hegO3[stn], yerr=hegunc[stn], color='k', \
            marker='s', ecolor='gray', markersize=1, elinewidth=1, label='Obs')
      mplt = fax.plot(pmoddf[stn], color='r', label='Model')
      if nsims > 1:
         mplt2 = fax.plot(pmoddf2[stn], color='b')
      if nsims > 2:
         mplt3 = fax.plot(pmoddf3[stn], color='c')
      if nsims > 3:
         mpst4 = fax.plot(pmoddf4[stn], color='g')
      if spc == 'O3':
         fax.set_ylim(0,55)
      fax.set_title(ptitle)
      if nn == 3:
         fax.set_ylabel(col+spc+' (DU)')
      if nn == 0:
         fax.legend(ncols=2, reverse=True, fontsize='x-small', loc='lower right')

   if saveplt:
      outfile = outbase + str(fignum) + '.png'
      plt.savefig(outfile)

   plt.show()

   return


def readTropicalStations(yeari, yearf, spath, stnlist='default', metric='DU_TP'):
   '''
   read tropical HEGIFTOM stations for years from yeari to yearf for given metric
   from files under spath
   return value, uncertainty 
   '''

   # list of tropical stations to read
   if stnlist == 'default':
      stnlist = ['ascension','costarica','fiji','hanoi','hilo','irene','izana', \
         'kualalumpur','nairobi','natal','paramaribo','reunion','samoa', \
         'sancristobal','watukosek']
   nstats = len(stnlist)

   # loop over stations and merge data from multiple stations
   for stn in range(nstats):
      station = stnlist[stn]
      # read station data and uncertainty
      stndf = readHEGcolumns(stnlist[stn].lower(), spath, metric=metric, \
         yeari=yeari, yearf=yearf)
      # store in data and uncertainty dataframes
      if stn == 0:
         o3df = stndf[metric].to_frame(station)
         uncdf = stndf['Unc_'+metric].to_frame(station)
      else:
         o3df = o3df.join(stndf[metric].rename(station), how='outer')
         uncdf = uncdf.join(stndf['Unc_'+metric].rename(station), how='outer')         

   return [o3df, uncdf]

def readSHADOZpcol(yeari, yearf, spath, stnlist='default', pbot=850, ptop=700):
   '''
   read SHADOZ monthly partial columns for given pbot to ptop pressure
   read data from files in subdirectory under spath for the stations in stnlist
   '''

   # read file
   sfile = spath + 'SHADOZpartialcol/SHADOZ_partial_col_' + str(pbot) + 'to' + str(ptop) + '.csv'
   pcdf = pd.read_csv(sfile)

   # create date index
   pcdf['date'] = pd.to_datetime(pcdf[['Year','Month']].assign(Day=1))
   pcdf.set_index('date', inplace=True)
   pcdf.drop(columns=['Year','Month'], inplace=True)

   # trim to requested years
   pcdf = pcdf.loc[str(yeari)+'-01-01':str(yearf)+'-12-31']

   # trim apostrophes from station names and make all lower case
   pcdf.columns = [col.strip("'").replace(" ","").lower() for col in pcdf.columns]

   # only keep desired stations
   if stnlist != 'default':
      lcstnlist = [stnm.lower() for stnm in stnlist]
      pcdf = pcdf[lcstnlist]

   return pcdf

def plotvsindices(yeari, yearf, hego3, modo3arr, indpath='', month='all', col='', \
   saveplt=False, outpath=''):
   '''
   plot timeseries of observed (hego3) and modeled O3 (modo3arr) for col columntype
   alongside ENSO and IOD indices (read from file in indpath)
   for for specified month, yeari to yearf
   if saveplt, save plot in outpath directory
   '''

   # read in indices
   ensind = readClimInds(yeari, yearf, indpath, months=month, filename='meiv2.data')
   dmiind = readClimInds(yeari, yearf, indpath, months=month, filename='dmi_had.csv')
   inddf = ensind.rename(columns={'ind':'MEI'})
   inddf['DMI'] = dmiind

   # station info
   stations = hego3.columns
   nstats = len(stations)

   # plot timeseries and shade according to climate indices
   fig, axes = plt.subplots(ncols=1, nrows=nstats+1, sharex=True, layout='constrained', \
      figsize=(5,5)) 

   # plot indices
   ax = axes[0]
   ymax=2.5
   ymin = -1*ymax
   indplt = inddf['MEI'].plot(title='Climate Indices', ax=ax, color='purple', \
      ylim=(ymin,ymax), ylabel='MEI')
   ax2 = ax.twinx()
   indplt2 = inddf['DMI'].plot(ax=ax2, color='green', ylim=(-1,1), ylabel='DMI')
   if month == 'all':
      fillbyindex(ax, inddf, ymin, ymax)
   else:
      linesbyindex(ax, inddf, ymax)

   # loop over stations plotting
   rdf = hego3.corrwith(modo3arr[0])
   for nn in range(nstats):
      station = stations[nn]
      sax = axes[nn+1]
      oplt = hego3[station].plot(color='k', ax=sax, title=station, label='obs', marker='o', markersize=3)
      mplt = modo3arr[0][station].plot(color='red', ax=sax, label='model', marker='o', markersize=3)
      ymin, ymax = sax.get_ylim()
      t = sax.text(40,ymin*1.1, 'r='+f"{rdf[station]:.2g}", c='k', fontsize=10)
      if month == 'all':
         fillbyindex(sax, inddf, ymin, ymax)
         if nn == 2:
            sax.legend(ncols=6, framealpha=0.9, loc='upper left', columnspacing=1)
      if nn == 1:
         sax.set_ylabel('tcolO3 (DU)')
      if nn == 0:
         sax.legend(loc='upper left', fontsize=9, markerscale=0.8, ncols=2)

   # location to save figures
   if saveplt:
      if month == 'all':
         monstr = 'allmo'
      else:
         monstr = str(month) 
      outfile = outpath + 'tseriesinds.' + col + '.mo'+ monstr + '.png'
      plt.savefig(outfile)

   print('ts and indices plotted')
   plt.show()

   return inddf

def fillbyindex(ax, inddf, ymin, ymax):
   '''
   add shading to plot according to ENSO or IOD index
   '''

   epf = ax.fill_between(inddf.index,ymin,ymax,alpha=0.3,where=(inddf['MEI'] > 0.5), color='r', \
      label='MEI +')
   enf = ax.fill_between(inddf.index,ymin,ymax,alpha=0.3,where=(inddf['MEI'] < -0.5), color='b', \
      label='MEI -')
   dpf = ax.fill_between(inddf.index,ymin,ymax,alpha=0.6,where=(inddf['DMI'] > 0.25), color='none', \
      hatch='//',edgecolor='limegreen',label='DMI +')
   dnf = ax.fill_between(inddf.index,ymin,ymax,alpha=0.6,where=(inddf['DMI'] < -0.25), color='none', \
      hatch='xxx',edgecolor='darkgreen',label='DMI -')

   return

def linesbyindex(ax, inddf, ymax):
   '''
   add lines and markers according to ENSO or IOD index
   '''

   # ENSO lines  
   enspos = inddf.loc[inddf['MEI'] > 0.5].index
   ensneg = inddf.loc[inddf['MEI'] < -0.5].index
   for edate in enspos:
      ax.axvline(x=edate, color='red', linestyle='-', alpha=0.7)
   for edate in ensneg:
      ax.axvline(x=edate, color='b', linestyle='-', alpha=0.7)

   # DMI markers
   dmipos = inddf.loc[inddf['DMI'] > 0.25].index
   dmineg = inddf.loc[inddf['DMI'] < -0.25].index
   ax.scatter(dmipos,np.repeat([ymax*0.8],len(dmipos)),marker='*',color='limegreen')
   ax.scatter(dmineg,np.repeat([ymax*0.8],len(dmineg)),marker='v',color='gray')

   return

def readHEGcolumns(station, spath, metric='DU_TP', yeari='none', yearf='none'):
   '''
   read HEGIFTOM O3 tropospheric columns (for def given by metric) for given station
   if yeari or yearf is not none, trim date range to yeari start and/or yearf end
   data in subdirectory under spath
   '''

   # file to read
   hpath = spath + '/HEGIFTOM/'
   filepre = hpath + 'O3S_' + station + '_'
   fileend = '_L3_v3.csv'
   hfile = glob.glob(filepre + '*' + fileend)

   # read file
   stndf = pd.read_csv(hfile[0])

   # create dates from year and month and use as index
   stndf['date'] = pd.to_datetime(stndf[['year','month']].assign(Day=1))
   stndf.set_index('date', inplace=True)

   # trim desired metric
   uncmetric = 'Unc_' +  metric
   stndf = stndf[[metric, uncmetric]]

   # filter bad (negative) data
   stndf = stndf.where(stndf[metric] >= 0.0)

   # trim date range if yeari or yearf is not none
   if yeari != 'none':
      stndf = stndf.loc[stndf.index.year >= yeari]
   if yearf != 'none':
      stndf = stndf.loc[stndf.index.year <= yearf]

   return stndf

def readHEGIFTOMcoords(spath, stnlist='all'):
   '''
   read in lat and lon of HEGIFTOM stations in stnlist, or all stations (default)
   from file in subdirectory of spath
   return as dataframe
   '''

   # file to read
   coordpath = spath + '/HEGIFTOM/'
   stnfile = coordpath + 'StationCoords_wmods.csv'

   # read the file
   coorddf = pd.read_csv(stnfile, index_col='station')

   # trim to desired stations if stnlist not all
   if stnlist != 'all':
      coorddf = coorddf.loc[stnlist]

   return coorddf


def partial_corr(df, xvar, yvar, zvar):
   '''
   calculate the partial correlation of x with y accounting for z
   r_p = (rxy - rxz*rzy) / (sqrt(1-rxz^2)*sqrt(1-rzy^2))
   '''

   corrdf = df.corr()

   rxy = corrdf[xvar][yvar]
   rxz = corrdf[xvar][zvar]
   rzy = corrdf[zvar][yvar]
   rpart = (rxy - (rxz * rzy)) / (np.sqrt(1.0-(rxz**2)) * np.sqrt(1.0-(rzy**2)))

   return rpart
