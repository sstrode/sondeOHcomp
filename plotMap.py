import numpy as np
import cartopy as ctpy
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.patheffects as PathEffects
from matplotlib.ticker import AutoMinorLocator
from cartopy.mpl.ticker import LongitudeFormatter, LatitudeFormatter
from cartopy.mpl.geoaxes import GeoAxes

# script based on plotMap routine in the FireCaseStudy.ipynb notebook available from the NASA ARSET website: https://appliedsciences.nasa.gov/get-involved/training/english/arset-tools-analyzing-nasa-air-quality-model-output Part 3 Notebooks and Data 

def plotMap(var, varname, lons, lats, vmin, vmax, domain=[-180,180,-90,90], centerlon=0, cmap=plt.cm.Oranges, ax='none'):
  '''
  plot var on a map for specified domain and title with varname
  pass in a geoaxes subplot as ax 
  '''

  # remove singleton dimension if present
  var = var.squeeze()

  if ax == 'none':
    ax = plt.axes(projection=ctpy.crs.PlateCarree(centerlon))

  lon_ticks = np.linspace(domain[0],round(domain[1]),5) 
  lat_ticks = np.linspace(domain[2],domain[3],5) 
  lon_formatter = LongitudeFormatter(zero_direction_label = True)
  lat_formatter = LatitudeFormatter()
  ax.xaxis.set_major_formatter(lon_formatter)
  ax.yaxis.set_major_formatter(lat_formatter)
  ax.set_xticks(lon_ticks, crs = ctpy.crs.PlateCarree())
  ax.set_yticks(lat_ticks, crs = ctpy.crs.PlateCarree())

  #Set lat/lon ticks and gridlines
  ax.tick_params(length = 0,  labelsize = 8)
  ax.coastlines()
  if domain == [0,360,-90,90]:
     ax.set_global()
  else:
     ax.set_extent(domain,crs=ctpy.crs.PlateCarree())

  if varname != 'none':
     ax.set_title(varname, ma = 'center', size = 10) 
  cmap.set_bad("grey", alpha=0)
  im = ax.pcolormesh(lons,lats,var,cmap=cmap,vmin = vmin,vmax = vmax, shading='nearest', transform=ctpy.crs.PlateCarree())

  return im 
