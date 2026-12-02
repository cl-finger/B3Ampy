'''
Read results_*.txt output from B3Am_main and create histograms. 
Filter results using vmin/vmax.
Normalise histograms per frequency.
Optional: Apply moving average smoothing (recommended when only stacking a few days
Save histograms as .npy to be read by next script to get picks.

#results dim: 0: time windows, 1: parameters with:
        #0: wave type
        #1: frequency (Hz) 
        #2: backazimuth (deg)
        #3: dip (deg)
        #4: ellipticity
        #5: rotation y (deg)
        #6: wavenumber (/m)
        #7: velocity (m/s)
        #8: max absolute beam power
        #9: signal-to-noise ratio 
        #10: time window number

assumptions:
    number of time windows are the same for all days and all frequencies
    number of frequencies are the same for all days
    same wavenumber, ell, dip, ... resolution for all days and frequencies
'''
import numpy as np
import glob
import os
import math
import matplotlib.pyplot as plt
from cmcrameri import cm
import re
from matplotlib.gridspec import GridSpec
import matplotlib.ticker as ticker
import params

indir_dir = params.outdir
outdir_pics = params.outdir
path = params.outdir

vmin = 2000 #m/s, velocity limits for cleaning wavenumber-frequency histograms
vmax = 6000 #m/s 


### LOAD B3AM RESULTS ###
path = indir_dir
filenames = glob.glob(path+'results_f*.txt') #these are not ordered by freq!
no_f = len(filenames)
for ii in range(no_f):
	data = np.loadtxt(filenames[ii],skiprows=1,delimiter=',')
	no_tw = int(data.shape[0])
	if ii == 0:
		results = np.empty((no_f,data.shape[0],data.shape[1]))
	results[ii,:,:] = data
# sort results by frequency
print('total number of results (no_f,no_tw,parameters) is',results.shape)

### LOAD B3AM RESOLUTIONS ###
frequencies = np.sort(np.unique(results[:,:,1]))
frequencies = frequencies[np.isfinite(frequencies)]
frequencies = frequencies[frequencies>0]
delta_f = 0.5*(frequencies[1]-frequencies[0])
bins_frequencies = np.linspace(frequencies[0]-delta_f,frequencies[-1]+delta_f,frequencies.size+1,endpoint=True)

kgrid = np.load(path+'kgrid.npy')
delta_k = 0.5*(kgrid[1]-kgrid[0])
bins_k = np.linspace(kgrid[0]-delta_k,kgrid[-1]+delta_k,kgrid.size+1,endpoint=True)
kres = kgrid.size

kth = np.load(path+'kth.npy')*180/math.pi
delta_th = 0.5*(kth[1]-kth[0])
bins_th = np.linspace(kth[0]-delta_th,kth[-1]+delta_th,kth.size+1,endpoint=True)

np.save(outdir_pics+'frequencies.npy',frequencies) #save frequencies for plotting later
np.save(outdir_pics+'delta_k.npy',delta_k)

# replace inf with nan (e.g. when v = f/k and k = 0)
results = np.nan_to_num(results,  posinf=np.nan, neginf=np.nan, copy=True)

### CLEAN B3AM RESULTS ###
# discard of velocities outside of resolvable range
for ff in range(no_f):
	for tt in range(no_tw):
		if results[ff,tt,7]>vmax:
			results[ff,tt,:] = np.nan
		if results[ff,tt,7]<vmin:
			results[ff,tt,:] = np.nan
		if results[ff,tt,6] == 0: #wavenumber = 0
			results[ff,tt,:] = np.nan
		if results[ff,tt,6] == np.max(kgrid): #max. wavenumber has way too many picks
			results[ff,tt,:] = np.nan

### DETECTIONS AND WAVECOMP ###
# Precompute match indices once: shape (no_f, no_tw)
match_idx = np.searchsorted(frequencies, results[:, :, 1])
valid = match_idx < no_f  # True if exact match in frequencies
mm_grid = results[:, :, 0]  # shape same as above

detections = np.zeros((no_f, 5))

slice_match = match_idx[valid]
slice_mm = mm_grid[valid]
# Combined index for bincount: mm * no_f + ii
combined = slice_mm * no_f + slice_match
counts = np.bincount(combined.astype(int), minlength=5 * no_f)
detections = counts.reshape(5, no_f).T

detections_ = detections[:,[3,4,2,0,1]] #reorder so retro R is first only for the next plot
colors=cm.batlow([0.1,0.25,0.5,0.75,0.9])
labels = 'retrograde Rayleigh','prograde Rayleigh','SH/Love','P','SV'
fig,axs = plt.subplots(2,1,figsize=(6,4),layout='constrained')
y_offset = np.zeros(no_f)
for mm in range(5):
    axs[0].bar(x=frequencies,height=detections_[:,mm]*100/np.sum(detections_),width=frequencies[1]-frequencies[0],bottom=y_offset,color=colors[mm],label=labels[mm])
    y_offset = y_offset + detections_[:,mm]*100/np.sum(detections_)
axs[0].set_ylabel('time window count (%)')
axs[0].set_xlabel('frequency (Hz)')
axs[0].set_xlim((np.min(frequencies),np.max(frequencies)))
axs[0].legend(loc='lower left', bbox_to_anchor=(1, 0))

for mm in range(5):
    axs[1].plot(frequencies,detections_[:,mm],color=colors[mm],label=labels[mm])
axs[1].set_ylabel('time window count')
axs[1].set_xlabel('frequency (Hz)')
axs[1].set_xlim((np.min(frequencies),np.max(frequencies)))
axs[1].legend(loc='lower left', bbox_to_anchor=(1, 0))

fig.savefig(outdir_pics+'wavetype_detections.png',dpi=300)

#reshape results
results_stacked = results.reshape(no_f*no_tw,11)
detections = detections.reshape(no_f,5)

#add stacked detections for retro + pro
detections_ = np.zeros((detections.shape[0],detections.shape[1]+1))
detections_[:,:5] = detections
detections_[:,5] = detections[:,4]+detections[:,3]
detections = detections_

results = results_stacked



hist_fk = np.zeros((6,bins_frequencies.size-1,bins_k.size-1))
hist_ft = np.zeros((6,bins_frequencies.size-1,bins_th.size-1))
for mm in range(6):
	if mm<5:
		mask = results[:,0]==mm
	elif mm == 5:
		mask = (results[:,0]==mm-1) | (results[:,0]==mm-2) 
	results_ = results[mask,:]
	hist_fk[mm,:,:],hist_fk_y,hist_fk_x = np.histogram2d(results_[:,1], results_[:,6],bins=[bins_frequencies,bins_k],weights = results_[:,9],density = True)
	hist_ft[mm,:,:],hist_ft_y,hist_ft_x = np.histogram2d(results_[:,1], results_[:,2],bins=[bins_frequencies,bins_th],weights = results_[:,9],density = True)
	

	#normalise per frequency
	row_max = np.nanmax(hist_fk[mm, ff, :])
	if np.isfinite(row_max) and row_max > 0:
    		hist_fk[mm, ff, :] = hist_fk[mm, ff, :] / row_max
	else:
    		hist_fk[mm, ff, :] = 0.0
        
	#clean histogram based on detections
	for ff in range(no_f):
		if detections[ff,mm]<0.3*np.max(detections[:,mm]):
			hist_fk[mm,ff,:] = 0

	H_fk = np.array([hist_fk,hist_fk_y,hist_fk_x],dtype=object)
	H_ft = np.array([hist_ft,hist_ft_y,hist_ft_x],dtype=object)

	#0: P, 1: SV, 2: SH, 3: retro, 4: pro
	wt = ('P waves', 'SV waves', 'Love waves','retrograde Rayleigh waves','prograde Rayleigh waves','all Rayleigh waves')
	#fig,axs = plt.subplots(6,2,figsize=(12,12),layout='constrained')
	fig = plt.figure(figsize=(10, 36), layout='constrained')
	gs = GridSpec(12, 2, figure=fig, width_ratios=[2, 1])
	# Left column: 6 tall plots, each spanning 2 rows
	axs_left = []
	for ii in range(6):
		row_start = ii * 2
		ax = fig.add_subplot(gs[row_start:row_start+2, 0])
		axs_left.append(ax)
	axs_right = []
	for i in range(12):
		if i % 2 == 0:  # Even rows: polar (top of each pair)
			ax = fig.add_subplot(gs[i, 1], projection='polar')
		else:  # Odd rows: rectangular
			ax = fig.add_subplot(gs[i, 1])
		axs_right.append(ax)
        
	for mm in range(6):
		axs_left[mm].pcolormesh(hist_fk_y, hist_fk_x, hist_fk[mm,:,:].T, cmap=cm.batlow,vmin = 0,vmax = np.nanmax(hist_fk[mm,:,:]))
		axs_left[mm].grid('on',color='white',alpha=0.2)
		axs_left[mm].plot((np.min(hist_fk_y),np.max(hist_fk_y)),(np.min(hist_fk_y)/vmin,np.max(hist_fk_y)/vmin),c='w',label='$v_{min} = $'+str(vmin)+' m/s, '+'$v_{max} = $'+str(vmax)+' m/s')
		axs_left[mm].plot((np.min(hist_fk_y),np.max(hist_fk_y)),(np.min(hist_fk_y)/vmax,np.max(hist_fk_y)/vmax),c='w')#,label='$v_{max} = $'+str(vmax)+' m/s')
		axs_left[mm].set_ylim(np.min(kgrid),np.max(kgrid))
		axs_left[mm].set_yticks(np.linspace(np.min(kgrid),np.max(kgrid),5))
		axs_left[mm].set_yticklabels(np.round(np.linspace(np.min(kgrid),np.max(kgrid),5)*1000,2))
		axs_left[mm].set_ylabel('wavenumber (/km)')
		axs_left[mm].set_xlabel('frequency (Hz)')
		axs_left[mm].legend(title=wt[mm],loc='upper left')
            
		f1 = np.round(0.25*np.max(frequencies),2)
		f2 = np.round(0.5*np.max(frequencies),2)
		axs_right[mm*2].pcolormesh(np.radians(hist_ft_x),hist_ft_y,hist_ft[mm,:,:],cmap=cm.batlow,vmin=0,vmax=np.nanmax(hist_ft[mm,:,:]),shading='auto')
		axs_right[mm*2].set_yticks((f1,f2))
		axs_right[mm*2].set_yticklabels((str(f1)+' Hz',str(f2)+' Hz'))
		axs_right[mm*2].tick_params(axis='y', colors='white',labelsize=8) #make radial labels white and a bit smaller
		axs_right[mm*2].set_xlabel('backazimuth (degree)', ha='center')

		axs_right[mm*2+1].plot(frequencies,detections[:,mm],c='k')
		axs_right[mm*2+1].axhline(0.3*np.max(detections[:,mm]),c='k',ls='--',label='detection cut off')
		axs_right[mm*2+1].set_xlabel('frequency (Hz)')
		axs_right[mm*2+1].set_ylabel('# detections')
		axs_right[mm*2+1].legend()
		axs_right[mm*2+1].ticklabel_format(style='sci', axis='y', scilimits=(0,0))
	fig.savefig(outdir_pics+'Hist_all.png',dpi=300)

#save
np.save(outdir_pics+'Hist_fk.npy',H_fk)
np.save(outdir_pics+'Hist_ft.npy',H_ft)
np.save(outdir_pics+'Hist_detections.npy',detections)

