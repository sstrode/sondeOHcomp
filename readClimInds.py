import pandas as pd
import pdb

def readClimInds(yeari, yearf, indpath, months='all', filename='meiv2.data', monames='bynum', singlecol=True):
   '''
   read climate index such as mei or tni from filename in standard PSL format files 
   located in indpath directory
   subset to yeari to yearf, and for particular months if months is not "all"
   if monames is 'bynum', make columns 'mon1 mon2 etc'; otherwise use what's given
   if singlecol is true, make dates a single column rather than 1 column per month
   '''

   # file to read
   ifile = indpath + filename

   # read file's start and end dates from first line
   f2r = open(ifile,'r')
   dstr = f2r.readline()
   f2r.close()
   fdates = dstr.split()

   # how many lines to read
   nyears = int(fdates[1]) - int(fdates[0]) + 1

   # read the file
   if monames == 'bynum':
      monames = ['mon' + str(mo+1) for mo in range(12)]
   colnames = ['year'] + monames
   inddf = pd.read_csv(ifile, skiprows=1, nrows=nyears, names=colnames, index_col='year', sep=r'\s+')

   # trim to yeari to yearf
   inddf = inddf.loc[yeari:yearf]

   # trim to desired months 
   if months != 'all':
      inddf = inddf['mon' + str(months)]

   # combine months into single timeseries (assumes columns have 'mon' prefix)
   if singlecol:
      longdf = pd.wide_to_long(inddf.reset_index(),'mon',i='year',j='month')
      longdf = longdf.rename(columns={'mon':'ind'})
      longdf = longdf.reset_index()
      longdf['day'] = 1 #pick start of the month
      longdf['date'] = pd.to_datetime(longdf[['year','month','day']])
      inddf = longdf.set_index('date').drop(columns=['year','month','day']).sort_index()

   return inddf
