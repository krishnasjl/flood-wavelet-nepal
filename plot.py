import glob
import numpy as np
import xarray as xr
import pywt
from scipy.signal import find_peaks

# load and join up all the downloaded files (2010 - 2019, Jun-Oct)
files = glob.glob("*.nc")
files = sorted(files)
ds = xr.concat([xr.open_dataset(f) for f in files], dim='valid_time')
ds = ds.sortby('valid_time')
dis = ds['avg_dis']

RIVERS = {
    'Narayani': (27.8, 27.4, 83.9, 84.5),
    'Karnali': (29.0, 28.6, 81.0, 81.6),
    'Koshi': (27.0, 26.6, 86.8, 87.3)
}

WINDOW = 32
PERIOD_DAYS = 15
LEAD = 10
THRESH = 2.0
YEARS = range(2010, 2020)
rng = np.random.default_rng(0)

peak_means = []
other_means = []

pre_days = pre_high = other_days = other_high = 0
for name,(n,s_,w,e) in RIVERS.items():
    box = dis.sel(latitude=slice(n,s_), longitude=slice(w,e))
    idx = box.mean(dim='valid_time').argmax(dim=['latitude','longitude'])
    point = box.isel(idx)
    print(name, 'point', float(point.latitude), ',', float(point.longitude))

    for year in YEARS:
        ser = point.sel(valid_time=slice(f'{year}-06-01', f'{year}-10-31')).to_series()
        if len(ser) < 100:
            print('  skip', year, '(not enough data)')
            continue
        ser = ser.asfreq('D').interpolate()
        x = ser.values

        peaks, _ = find_peaks(x, prominence=0.3*np.nanstd(x)*3, distance=15)

        scale = PERIOD_DAYS*pywt.central_frequency('morl')
        power = np.full_like(x,np.nan)
        for i in range(WINDOW, len(x)):
            past = x[i-WINDOW:i+1]
            past = past - past.mean()
            cf, _ = pywt.cwt(past, [scale], 'morl')
            power[i] = np.abs(cf[0,-1])**2
        norm = power / np.nanmedian(power)

        pre_mask = np.zeros_like(x,dtype=bool)
        for p in peaks:
            pre_mask[max(p-LEAD,0):p] = True
            before = norm[max(p-LEAD,0):p]
            before = before[~np.isnan(before)]
            if len(before):
                peak_means.append(before.mean())

        valid = ~np.isnan(norm)
        pre_days += int((pre_mask & valid).sum())
        pre_high += int(((norm>THRESH) & pre_mask & valid).sum())
        other = valid & ~pre_mask
        other_days += int(other.sum())
        other_high += int(((norm>THRESH) & other).sum())

        starts = [i for i in range(WINDOW, len(x)-LEAD)
                    if not pre_mask[i:i+LEAD].any()]
        for i in rng.choice(starts, size=min(60,len(starts)), replace=False):
            other_means.append(np.nanmean(norm[i:i+LEAD]))

peak_means = np.array(peak_means)
other_means = np.array(other_means)

print('Peaks:',len(peak_means))
print('Fraction of days where power is above', THRESH)
print('  10 days prior to peaks:', pre_high / pre_days, '(', pre_high, 'of', pre_days, ')')
print('  all other days:', other_high / other_days, '(', other_high, 'of', other_days, ')')

obs = peak_means.mean()
count = sum(rng.choice(other_means,size=len(peak_means),replace=True).mean()>=obs for _ in range(1000))
print('mean power before peaks:', obs)
print('mean power in random window:', other_means.mean())
print('p-value:', count / 1000)