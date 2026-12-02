'''
B3Am_prep.py
---
Compute and plot array response vector using parameters specified in params.py
---
Claudia Finger 
claudia.finger@ieg.fraunhofer.de
last modified 2023-04-21

modifications 2025-06-05
- changed figure layout: split figure into three separate ones
'''
# load python libraries
import numpy as np
import math
from scipy import sparse
import matplotlib.pyplot as plt

# load B3Ampy functions
from b3am import FK_resolution as fkr
# load parameters
import params

#params.kmin = params.kmax/(params.k_res) # avoid 0

print('Preparing array response vector for '+params.indir+params.indata)
################################
### load station coordinates ###
################################
data = np.loadtxt(params.stationfile,dtype=str,delimiter=',')
params.nstations = data.shape[0]
coords = np.zeros((params.nstations,2))
for ii in range(params.nstations):
	coords[ii,0] = data[ii][1]
	coords[ii,1] = data[ii][2]

###########################################
### calculate distance between stations ###
##########################################
dist = np.zeros((params.nstations,params.nstations))
for ii in range(params.nstations):
    for jj in range(params.nstations):
        dist[ii,jj] = np.sqrt((coords[ii,0]-coords[jj,0])**2+(coords[ii,1]-coords[jj,1])**2)
dist[dist==0] = np.nan
dmax = np.nanmax(dist)
dmin = np.nanmin(dist)

##############################
### get resolutions for FK ###
##############################
params = fkr.FK_resolution(params,coords)
kmax_plot = 2*params.kmax 		# max. wavenumber to plot ARF in
kgrid_plot = np.linspace(0,kmax_plot,2*params.k_res)
#Compute polar grid from angle and wavenumber grids
k = (sparse.kron(kgrid_plot, np.concatenate((np.cos(params.kth),np.sin(params.kth))).reshape((2,params.kth.size)) ) ).toarray()
km = 1/np.sqrt(params.nstations)*np.exp(1j*2*math.pi*np.dot(coords,k))
#sum over all stations
km_sum = np.sum(km,axis=0).reshape(kgrid_plot.size,params.kth.size)
#normalise
km_sum = np.real(np.abs(km_sum/np.nanmax(np.abs(km_sum))))**2


#kmin is 0, shift here
params.kmin = 3e-5

##################################
### plot array response vector ###
##################################
fig,axs=plt.subplots(1,2,figsize=(6,4),layout='constrained')
axs[0].scatter(coords[:,0],coords[:,1],s=50,c='k')
axs[0].set_xlabel('Easting (m)')
axs[0].set_ylabel('Northing (m)')
axs[0].set_aspect('equal')

axs[1].hist(dist.flatten(),color='k',bins=20)
axs[1].set_xlabel('inter-station distance (m)')
axs[1].set_ylabel('count')
axs[1].set_aspect(4*np.nanmax(dist)/params.nstations**2)
fig.savefig(params.outdir+'station_network.png',dpi=300,bbox_inches='tight')


fig=plt.figure(figsize=(6,2.5),layout='constrained')
ax=fig.add_subplot(121,polar=True,anchor='S')
ax.grid(False)
ax.pcolormesh(params.kth,kgrid_plot,km_sum,cmap='gray_r',shading='auto') #pcolormesh
ax.set_rticks([params.kmin,params.kmax,kmax_plot])
circle = plt.Circle((0, 0), params.kmin, transform=ax.transData._b, edgecolor="blue",facecolor='none',lw=2,alpha=1,label='k min')
ax.add_artist(circle)
circle = plt.Circle((0, 0), params.kmax, transform=ax.transData._b, edgecolor="red",facecolor='none',lw=2,alpha=1,label='k max')
ax.add_artist(circle)

ax2=fig.add_subplot(122,anchor='S')
for ii in range(km_sum.shape[1]):
	plt.plot(kgrid_plot,km_sum[:,ii],'k')
plt.axvline(x=params.kmin,c='b',label='$k_{min}$')
plt.axvline(x=params.kmax,c='r',label='$k_{max}$')
plt.axhline(y=0.5,c='grey',ls='--')
ax2.set_aspect(kmax_plot/2)
ax2.legend(loc='lower left',bbox_to_anchor=(0,1))
ax2.set_xticks((params.kmin,params.kmax))
ax2.set_xlabel('wavenumber k (/m)')

fig.savefig(params.outdir+'array_response_function.png',dpi=300)


fig,axs = plt.subplots(1,1,figsize=(6,4))
axs.plot((params.fmin,params.fmax),(params.fmin/params.kmax,params.fmax/params.kmax),c='r',label='$k_{max}=$'+str(np.round(params.kmax,7))+' /m')
axs.plot((params.fmin,params.fmax),(params.fmin/params.kmin,params.fmax/params.kmin),c='b',label='$k_{min}=$'+str(np.round(params.kmin,7))+' /m')
axs.plot((params.fmin,params.fmax),(params.fmin/params.kmin,params.fmin/params.kmin),c='k')
axs.plot((params.fmin,params.fmax),(params.fmax/params.kmax,params.fmax/params.kmax),c='k')
axs.plot((params.fmin,params.fmin),(params.fmax/params.kmax,params.fmin/params.kmin),c='k')
axs.plot((params.fmax,params.fmax),(params.fmax/params.kmax,params.fmin/params.kmin),c='k',label='resolvable range')
axs.legend()
axs.set_xticks((params.fmin,params.fmax))
axs.set_yticks((params.fmax/params.kmax,params.fmin/params.kmin))
axs.set_ylabel('velocity (m/s)')
axs.set_xlabel('frequency (Hz)')
axs.set_ylim(0,3*params.fmin/params.kmin)
fig.savefig(params.outdir+'resolution_limits.png',dpi=300)

