# flood-wavelet-nepal

Wavelet analysis of GloFAS river discharge before the monsoon floods in Nepal.

## Question:

Is there an increase in the wavelet power (at a 15 day period) in the 10 days prior to the flood peak?

## Data:

- Dataset: GloFAS historical (Copernicus Emergency Management Service) system version 5.0 LISFLOOD model
- Product: Consolidated, average river discharge over the last 24hr
- Years: 2010-2019 June-Oct
- Area: 26N to 30N, 80E to 88E
- Format: NetCDF-4. Files not included here, but can be downloaded from the Copernicus Early Warning Data Store with the settings above.
- Note that this is modelled data, not station measurements.

## Method:

Rivers used were the Narayani, Karnali and Koshi. For each river, the grid point with the maximum mean flow within a defined box. Flood peaks found using scipy.find_peaks(). Backward looking Morlet wavelet power (15 day period) using just the previous 32 days and normalised by the median. Comparison to the 10 days prior to the peaks versus all other days. Also a permutation test.

## Results:

There were 52 peaks. Wavelet power >2 on 35% of the days before the peak and 36% of the rest of the days. P-value = 0.128. No reliable early signal was detected with this method.

## Requirements:

numpy, xarray, netCDF4, PyWavelets, scipy

To run put the .nc files into the same folder as plot.py and then type python3 plot.py
