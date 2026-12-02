'''
Load wavenumber-frequency histograms created with B3Am_post_hist.py and pick maximal wavenumber per frequency
'''
import numpy as np
from scipy import signal
import matplotlib.pyplot as plt
from cmcrameri import cm
from matplotlib.gridspec import GridSpec
import params

outdir_pics = params.outdir # path where pictures and picks will be stored

#which input to load
kmin = 0.00003 # min. wavenumber to clean picks
vmin = 2000
vmax = 6000

#load histograms
H_fk = np.load(outdir_pics+'Hist_fk.npy',allow_pickle=True)
H_ft = np.load(outdir_pics+'Hist_ft.npy',allow_pickle=True)
detections = np.load(outdir_pics+'Hist_detections.npy',allow_pickle=True)
print('Got histograms with size '+str(H_fk.shape)+' and '+str(H_ft.shape)+' and detections '+str(detections.shape))

#load frequencies and resolution
frequencies = np.load(outdir_pics+'frequencies.npy')
delta_k = np.load(outdir_pics+'delta_k.npy')
kgrid = np.load(outdir_pics+'kgrid.npy')
kmax = np.max(kgrid)

def get_peak_of_hist(bins,results_1dhist,threshold):
    #find local peaks
    peaks,properties = signal.find_peaks(results_1dhist,height=threshold,distance = 0.15*bins.size,prominence=threshold * 0.5) #distance in indexes, prominence ensures peaks rise above noise
    peak_heights = properties['peak_heights']
    vel_max = bins[peaks] #in units
    widths = signal.peak_widths(results_1dhist, peaks, rel_height=0.5) # width at half height
    vel_max_widths = (bins[1]-bins[0])*widths[0] #convert to real units, assumes linear sampling
    return vel_max,vel_max_widths,peak_heights

#0: P, 1: SV, 2: SH, 3: retro, 4: pro
wt = ('P waves', 'SV waves', 'Love waves','retrograde Rayleigh waves','prograde Rayleigh waves','all Rayleigh waves')
wt_pics = ('P','SV','SH','RR','PR','R')
Picks = np.zeros((6,frequencies.size,6)) #(days, # wavetypes,freq,(f,k,kerr,mode,th,f where th),# picks)
hist_fk = H_fk[0]
hist_fk_y = H_fk[1]
hist_fk_x = H_fk[2]
hist_ft = H_ft[0]
hist_ft_y = H_ft[1]
hist_ft_x = H_ft[2]
for mm in range(6):
	for ff in range(frequencies.size):
		hist_fk[mm,ff,:] = np.convolve(hist_fk[mm,ff,:],np.ones(3)/3,mode='same')

	k_pick = np.zeros((hist_fk.shape[1]))
	k_width = np.zeros((hist_fk.shape[1]))
	k_pick[:] = np.nan
	k_width[:] = np.nan
	for ff in range(hist_fk.shape[1]): #loop over freq
            peaks,widths,heights = get_peak_of_hist(hist_fk_x,hist_fk[mm,ff,:],0.6*np.nanmax(hist_fk[mm,:,:]))
            #sort peaks by absolute amplitude (peak heights)
            sort_idx = np.argsort(np.abs(heights))[::-1]
            peaks_sorted = peaks[sort_idx]
            widths_sorted = widths[sort_idx]
            heights_sorted = heights[sort_idx]
            # store
            pick = peaks_sorted+delta_k
            width = widths_sorted
            height = heights_sorted
           
            #remove picks with width = inf
            pick  = np.nan_to_num(pick, posinf=np.nan, neginf=np.nan)
            width  = np.nan_to_num(width, posinf=np.nan, neginf=np.nan)
            height  = np.nan_to_num(height, posinf=np.nan, neginf=np.nan)
            #remove picks with width < kmin/4, width = 0 and width>kmax/2 and pick >kmax and pick<kmin/4
            for ii in range(pick.size):
                if np.abs(width[ii])<kmin/4:
                    width[ii] = np.nan
                    pick[ii] = np.nan
                    height[ii] = np.nan
                elif width[ii] == 0:
                    width[ii] = np.nan
                    pick[ii] = np.nan
                    height[ii] = np.nan
                elif np.abs(width[ii])>kmax/2:
                    width[ii] = np.nan
                    pick[ii] = np.nan
                    height[ii] = np.nan
                elif np.abs(pick[ii])>kmax:
                    width[ii] = np.nan
                    pick[ii] = np.nan
                    height[ii] = np.nan
                elif np.abs(pick[ii])<kmin/4:
                    width[ii] = np.nan
                    pick[ii] = np.nan
                    height[ii] = np.nan
            #extract only non-nan values
            if np.count_nonzero(~np.isnan(pick)) == 1:
                k_pick[ff] = pick[~np.isnan(pick)]
                k_width[ff] = width[~np.isnan(width)]
            elif np.count_nonzero(~np.isnan(pick)) >1:
                width = width[~np.isnan(pick)]
                height = height[~np.isnan(pick)]
                pick = pick[~np.isnan(pick)]
                # if more than one pick, use only highest
                sort_idx = np.argsort(np.abs(height))[::-1]
                pick = pick[sort_idx]
                width = width[sort_idx]
                height = height[sort_idx]
                k_pick[ff] = pick[0]
                k_width[ff] = width[0]
        
	#get dominant source direction
	th_max_x,th_max_y  = np.unravel_index(hist_ft[mm,:,:].argmax(), hist_ft[mm,:,:].shape)
	th_max_f = hist_ft_y[th_max_x]
	th_max_th = hist_ft_x[th_max_y]
        
        #sort k picks into modes (mode number can only increase with increasing frequency)
	mode = np.zeros(frequencies.size)
	mode[np.isnan(k_pick)] = np.nan
	for ii in range(2,frequencies.size):
            if ~np.isnan(k_pick[ii]):
                if ~np.isnan(k_pick[ii-1]):
                    if np.abs(k_pick[ii]-k_pick[ii-1])<kmin/2:
                        mode[ii] = mode[ii-1]
                    else:
                        mode[ii] = mode[ii-2]+1
                else:
                    mode[ii] = np.nanmax(mode)
            else:
                mode[ii] = np.nanmax(mode)
	mode[mode>2] = 2
	mode[np.isnan(mode)]=0
	mode=mode.astype(int)
	print(mode) 
	Picks[mm,:,0] = frequencies
	Picks[mm,:,1] = k_pick
	Picks[mm,:,2] = k_width
	Picks[mm,:,3] = mode
	Picks[mm,0,4] = th_max_th
	Picks[mm,0,5] = th_max_f

	colors=cm.grayC([0.1,0.5,0.9])
	fig = plt.figure(figsize=(10, 6), layout='constrained')
	gs = GridSpec(2, 2, figure=fig, width_ratios=[2, 1])
	axk = fig.add_subplot(gs[:,0])
	axt = fig.add_subplot(gs[0,1],projection='polar')
	axd = fig.add_subplot(gs[1,1])
	axk.pcolormesh(hist_fk_y, hist_fk_x, hist_fk[mm,:,:].T, cmap=cm.batlow,vmin = 0,vmax = np.nanmax(hist_fk[mm,:,:]))
	axk.grid('on',color='white',alpha=0.2)
	axk.plot((np.min(hist_fk_y),np.max(hist_fk_y)),(np.min(hist_fk_y)/vmin,np.max(hist_fk_y)/vmin),c='w',label='$v_{min} = $'+str(vmin)+' m/s, '+'$v_{max} = $'+str(vmax)+' m/s')
	axk.plot((np.min(hist_fk_y),np.max(hist_fk_y)),(np.min(hist_fk_y)/vmax,np.max(hist_fk_y)/vmax),c='w')#,label='$v_{max} = $'+str(vmax)+' m/s')
	for ii in range(k_pick.size):
                axk.errorbar(frequencies[ii],k_pick[ii],yerr=0.5*k_width[ii],color=colors[mode[ii]],fmt='.',alpha=0.5,lw=1)
	axk.set_ylim(np.min(kgrid),np.max(kgrid))
	axk.set_yticks(np.linspace(np.min(kgrid),np.max(kgrid),5))
	axk.set_yticklabels(np.round(np.linspace(np.min(kgrid),np.max(kgrid),5)*1000,2))
	axk.set_ylabel('wavenumber (/km)')
	axk.set_xlabel('frequency (Hz)')
	axk.legend(title=wt[mm],loc='upper left')

	f1 = np.round(0.25*np.max(frequencies),2)
	f2 = np.round(0.5*np.max(frequencies),2)
	axt.pcolormesh(np.radians(hist_ft_x),hist_ft_y,hist_ft[mm,:,:],cmap=cm.batlow,vmin=0,vmax=np.nanmax(hist_ft[mm,:,:]),shading='auto')
	axt.plot(np.radians(th_max_th),th_max_f,'*k')
	axt.set_yticks((f1,f2))
	axt.set_yticklabels((str(f1)+' Hz',str(f2)+' Hz'))
	axt.tick_params(axis='y', colors='white',labelsize=8) #make radial labels white and a bit smaller
	axt.set_xlabel('backazimuth ($\degree$)', ha='center')

	axd.plot(frequencies,detections[:,mm],c='k')
	axd.axhline(0.3*np.max(detections[:,mm]),c='k',ls='--',label='detection cut off')
	axd.set_xlabel('frequency (Hz)')
	axd.set_ylabel('# detections')
	axd.legend()
	axd.ticklabel_format(style='sci', axis='y', scilimits=(0,0))
	fig.savefig(outdir_pics+wt_pics[mm]+'_hist_pick.png',dpi=300)

np.save(outdir_pics+'Picks.npy',Picks)
