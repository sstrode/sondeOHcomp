#---------------
# load modules
#---------------
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt

def plotobsvmodENSIOD(mpath, spath, stnlist=['Nairobi','Reunion','KualaLumpur','Samoa','Hilo','Paramaribo'], savefigs=False, plotpath='', spec='O3', col='tcol'):
   '''
   plot seasonal cycle of ENSO and IOD terms side by side for the stations in stnlist
   for species in spec and column type in col
   mpath is location for model MLR terms, spath for obs MLR terms
   save the figure in plotpath directory if savefigs is true
   '''

   # read in coefficients and their 95% confidence interval for O3 obs
   # for ENSO
   odfe = readobsMLRcoefs('ENSO', spath, coltype=col)
   ocldfe = readobsMLRcoefs('ENSO_95Cl', spath, coltype=col)
   # for IOD
   odfi = readobsMLRcoefs('IOD', spath, coltype=col)
   ocldfi = readobsMLRcoefs('IOD_95Cl', spath, coltype=col)

   # read in model MLR coeffs and confidence intervals
   mtermds = readncMLRcoefs(mpath)

   # select specie, coltype, and stations
   mtermds = mtermds.where(mtermds['specie'] == spec, drop=True)
   mtermds = mtermds.where(mtermds['coltype'] == col, drop=True)
   mtermds = mtermds.sel(station=stnlist)

   # make simulation a dimension
   mtermds = mtermds.assign_coords(simulation=('filename', mtermds['simulation'].data))
   mtermds = mtermds.swap_dims({'filename': 'simulation'})

   # plot
   nstats = len(stnlist)
   fig = plt.figure(figsize=(6,8), layout='constrained')
   subfigs = fig.subfigures(1,2)
   if spec == 'O3':
      wobs = True
   else:
      wobs = False
   # loop over indices
   cinds = ['ENSO','IOD']
   for ii in range(len(cinds)):
      metric = cinds[ii]
      subfig = subfigs[ii]
      saxes = subfig.subplots(nstats,1, sharex=True)
      subfig.suptitle(metric)
      # loop over stations
      for stn in range(nstats):
         station = stnlist[stn]
         sax = saxes[stn]
         # errorplot of each simulation's ENSO or IOD terms
         if wobs:
            if metric == 'IOD':
               ostndf = odfi.loc[:,station]
            else:
               ostndf = odfe.loc[:,station]
            if metric == 'IOD':
               ostncldf = ocldfi.loc[:,station]
            else:
               ostncldf = ocldfe.loc[:,station]
            oplt = sax.errorbar(x=ostndf.index, y=ostndf.values.squeeze(), \
               yerr=ostncldf.values.squeeze(), color='k', marker='X', ecolor='k', \
               markersize=4, label='Obs', capsize=4)
         bplt = sax.errorbar(x=mtermds['month'], \
            y=mtermds[metric].sel(station=station).sel(simulation='baseOHvarG'), \
            yerr=mtermds[metric+'_95Cl'].sel(station=station).sel(simulation='baseOHvarG'), \
            color='deeppink', marker='s', ecolor='deeppink', markersize=4, label='Base', \
            capsize=3)
         lplt = sax.errorbar(x=mtermds['month'], \
            y=mtermds[metric].sel(station=station).sel(simulation='fixlgtOHvar'), \
            yerr=mtermds[metric+'_95Cl'].sel(station=station).sel(simulation='fixlgtOHvar'), \
            color='slateblue', marker='o', ecolor='slateblue', markersize=3, \
            label='FixLgt',capsize=2)
         eplt = sax.errorbar(x=mtermds['month'], \
            y=mtermds[metric].sel(station=station).sel(simulation='fixemisOHvar'), \
            yerr=mtermds[metric+'_95Cl'].sel(station=station).sel(simulation='fixemisOHvar'), \
            color='g', marker='^', ecolor='g', markersize=2, label='FixEmis',capsize=1)

         # plot 0 line
         sax.plot(mtermds.month, np.repeat([0],12), 'k:')
         sax.set_title(station)
         if (stn == 0) and (ii == 1):
            sax.legend(ncol=4, markerscale=0.2, fontsize='x-small', handlelength=1, columnspacing=1)
      sax.set_xlabel('Month')
      sax.set_xticks(np.arange(12)+1)

   # add y-axis label  
   if spec == 'O3': 
      fig.supylabel(r'$\mathregular{O_3}$ Response (DU $\mathregular{deg^{-1}})$')
   else:
      fig.supylabel(spec + r' Response (mol $\mathregular{m^{-2}}$ $\mathregular{deg^{-1}})$')

   if savefigs:
      soutfile = plotpath + 'scyc.obsmodterms.ENSOIOD.' + col + spec + '.png'
      fig.savefig(soutfile)


   plt.show()

   return

def readobsMLRcoefs(metric, spath, coltype='tcol'):
   '''
   read the MLR coefficients associated with the given metric for HEGIFTOM obs
   from files in subdirectories under spath
   possible metrics are ENSO, IOD, and trend, and their confidence limits
   '''

   # files to read
   if coltype in ['tcol','ftcol']:
      fpath = spath + 'HEGIFTOM/MLRterms/'
   else:
      fpath = spath + 'SHADOZpartialcol/MLRterms/'
   if coltype == 'tcol':
      ffile = fpath + 'monthly_' + metric + '_obs.csv'
   elif coltype == 'ftcol':
      ffile = fpath + 'HEG_DU_FTp_' + metric + '.csv'
   else:
      ffile = fpath + 'SHADOZ_' + coltype + '_' + metric.replace('_95Cl','_Cl') + '.csv'

   # read the file
   odf = pd.read_csv(ffile, header=0)
   # set index to month number
   odf.index += 1
   odf.index.name = 'Month'

   # remove excess parentheses in column names and capitalize first letters
   odf.columns = [col.strip("'").title() for col in odf.columns]
   odf.columns = [col.replace(' ','') for col in odf.columns]
   odf = odf.rename(columns={'Costarica':'CostaRica', 'Kualalumpur':'KualaLumpur'})

   return odf

def readncMLRcoefs(mpath):
   '''
   read the MLR coefficients for model species for 3 runs from a netCDF file
   in subdirectory under mapth
   '''

   # file to read
   npath = mpath + 'MLRstnterms/'
   nfile = npath + 'GEOS_91_file_MLR_2000_2021_output.nc'

   # read dataset
   cds = xr.open_dataset(nfile)

   # extract filenames and their info, plus station names and put into reformatted dataset
   cds = parseFilenames(cds)

   # rename variables
   cds = cds.rename({'monthly_trend':'Trend', 'monthly_95':'Trend_95Cl', 'monthly_enso':'ENSO', 'monthly_enso_ci':'ENSO_95Cl', 'monthly_iod':'IOD', 'monthly_iod_ci':'IOD_95Cl'})

   return cds

def parseFilenames(cds):
   '''
   convert file and station names to strings and parse filenames for simulation, specie, level
   '''

   # convert filenames and station names from byte array to string
   nfnames = cds.sizes['filename']
   nchars = cds.sizes['characters']
   nstats = cds.sizes['station_size']
   nchars2 = cds.sizes['characters2']
   #file names and info they contain
   fnames = [] 
   simnames = []
   coltype = []
   species = []
   for ff in range(nfnames):
      # get input file name
      bfarr = cds['filename'][:,ff].values
      ffarr = [bf.decode() for bf in bfarr]
      fname = ''
      for cc in range(nchars):
         fname = fname + ffarr[cc]
      fname = fname.strip()
      fnames.append(fname)

      # parse file name
      finfo = fname.split('.')
      simnames.append(finfo[0]) 
      [levstr, spc] = finfo[3].split('col')
      species.append(spc)
      if 'p' in levstr:
         coltype.append(levstr[:-1] + 'hPa')
      else:
         coltype.append(levstr + 'col')      

   # station names
   stnames = []
   for nn in range(nstats):
      bstarr = cds['station_name'][:,nn].values
      starr = [bst.decode() for bst in bstarr]
      stname = ''
      for cc2 in range(nchars2):
         stname = stname + starr[cc2]
      stnames.append(stname.strip())

   # reorganize dataset with streamlined dimensions and new variables
   cds = cds.drop_dims(['characters','characters2'])
   cds['filename'] = fnames
   cds['latitude'] = cds['latitude'].isel(filename=1) # make 1D
   cds['longitude'] = cds['longitude'].isel(filename=1)
   cds['specie'] = xr.DataArray(species, dims='filename', coords={'filename':fnames})
   cds['simulation'] = xr.DataArray(simnames, dims='filename', coords={'filename':fnames})
   cds['coltype'] = xr.DataArray(coltype, dims='filename', coords={'filename':fnames})
   cds = cds.rename_dims(dims_dict={'station_size': 'station', 'month_size': 'month'})
   cds = cds.assign_coords(month=('month', np.arange(12)+1))
   cds = cds.assign_coords(station=('station', stnames))
   
   return cds



