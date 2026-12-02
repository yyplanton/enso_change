# Stronger CMIP6 Consensus on ENSO Amplification and Associated with Eastern Pacific Wet Bias

Submitted to [Geophysical Research Letters](https://agupubs.onlinelibrary.wiley.com/journal/19448007)

## Getting started
#### Install
This method uses [pip](https://pip.pypa.io/en/stable/installation/)  
Download the repository: `git clone <repo>`  
Enter the directory: `cd enso_change`  
If you haven't already installed virtualenv: `pip install virtualenv`  
Create your new environment (called 'enso_change'): `virtualenv enso_change`  
Activate your new environment: `source enso_change/bin/activate`  
Install the requirements in the current environment: `pip install -r requirements.txt`
#### Data
Data for all figures are already available with the repository.  
## Paper
#### Links
URL or DOI: TO BE ADDED
#### Abstract
Climate models disagree on how El Niño–Southern Oscillation (ENSO) amplitude responds to anthropogenic warming, partly
because internal variability obscures forced changes. We use large ensembles to calibrate a method that separates
internal variability from inter-model spread in forced changes, using all available ensemble members. Applied to CMIP5
and CMIP6, it reveals comparable inter-model spread but a stronger and more consistent increase in ENSO sea surface
temperature variability in CMIP6, historically and under most future scenarios. In CMIP5, projected ENSO amplification
is negatively correlated with present-day eastern Pacific precipitation (r = −0.61): wetter models project less
strengthening. The smaller wet bias in CMIP6 may therefore contribute to its clearer consensus, although the
relationship is statistical and its mechanism remains unidentified. Within CMIP6, the best predictor of ENSO
amplification is the weakening of the zonal sea surface temperature gradient.
#### Figure 1
The polynomial method systematically underestimates the internal variability remaining after ensemble averaging.
Evolution of ENSO amplitude relative to 1956-2005 (E) in MIROC6 SMILE using (a) 1, (b) 2 and (c) 50 members. Solid grey,
solid green and dashed blue lines indicate individual members, multi-member mean and a 2nd order polynomial fit to the
multi-member mean, respectively. Green shading indicates residuals from the polynomial, whose variance provides an
estimate of RIV (Residual Internal Variability in the multi-member mean). (d) Distribution of RIV estimates from
randomly sampled MIROC6 ensemble members as a function of sample size (thick marks: median; boxes: 25th–75th
percentiles; whiskers: 1st–99th percentiles). The green curve shows the mean estimated RIV. Green and purple diamonds
respectively indicate the internal variability (IV) computed with the polynomial method and with the variance across all
50 MIROC6 members (reference IV). (e) Ratio of mean estimated RIV to reference IV, averaged across 15 SMILEs with at
least 20 members, as a function of sample size. The solid green, dashed red, and dotted black curves indicate the
uncorrected estimate, the corrected estimate (using the equation shown in the panel, with y₀ = 0.61), and the
theoretical inverse dependence on ensemble size (1/n), respectively.
#### Figure 2
Internal variability masks CMIP6 inter-model consensus on ENSO amplitude changes. Evolution of ENSO amplitude relative
to 1956-2005 (E) in (a–d) CMIP6 and (e–h) CMIP5 simulations: (a,e) historical, (b,f) SSP1-2.6/RCP2.6, (c,g) SSP2-4.5/
RCP4.5, and (d,h) SSP5-8.5/RCP8.5. Red and green indicate CMIP6 and CMIP5, respectively. Thick solid curves show the
multi-model mean (MMM), while thin dashed curves indicate its 5th–95th percentile confidence interval associated with
residual internal variability (equation 8). Light brown (CMIP6) and maroon (CMIP5) shading show the 20th–80th percentile
raw inter-model spread, estimated using one member per model. Red (CMIP6) and green (CMIP5) shading show the
corresponding spread in forced responses, estimated from ensemble means after correcting for residual internal
variability. Horizontal blue lines indicate the 20th–80th percentile range of unforced ENSO amplitude changes estimated
from piControl simulations (see section 2.2.3).
#### Figure 3
Present-day eastern Pacific precipitation (CMIP5) and projected SST gradient changes (CMIP6) are linked to ENSO
amplification. Maps of (a) mean precipitation over 1956–2005 and (c) projected relative SST changes between 1956–2005
and 2050–2099, per degree of global warming, under RCP8.5/SSP5-8.5. Shading indicates CMIP6 minus CMIP5, while contours
show their multi-model average. Purple boxes define the regions used to compute the precipitation and zonal SST gradient
indices. (b,d) Distributions of (b) mean precipitation in the eastern equatorial Pacific (box in a) and (d) projected
changes in the zonal SST gradient (western minus eastern Pacific SST; boxes in c), per degree of global warming, for
CMIP5 (green) and CMIP6 (red). Thick horizontal lines indicate medians, dashed lines the 25th–75th percentiles, and
whiskers the full range. The dashed black lines in (b) indicate observed precipitation. Percentages of models for which
(b) precipitation is greater than observed and (d) zonal gradient change is positive (i.e., strengthening of the
gradient) are indicated next to CMIP5 and CMIP6 distributions. (e,f) Relationships between ENSO amplitude changes and
(e) present-day precipitation or (f) projected zonal SST gradient changes. ENSO amplitude changes are computed between
1956–2005 and 2050–2099, per degree of global warming. Symbols distinguish RCP/SSP2.6, 4.5, and 8.5 scenarios. Reported
correlations and partial correlation (controlling for the other explaining parameter) are averaged across scenarios;
stars indicate the number of scenarios for which p < 0.01. (g–j) Evolution of ENSO amplitude relative to 1956–2005 for
the driest (brown) and wettest (blue) CMIP6 model groups, under (g) historical, (h) SSP1-2.6, (i) SSP2-4.5, and (j)
SSP5-8.5 simulations. Curves indicate group means; shading shows the 20th–80th percentile spread in forced responses,
corrected for residual internal variability.
#### Definitions
- ENSO amplitude change:
  * Nino3.4 SSTA std relative computed over 30-year moving window relative to Nino3.4 SSTA std relative computed over
1956-2005
- Interannual anomalies:
  * monthly mean seasonal cycle (computed over a given epoch) removed
- Regions:
  * Nino3.4 (N3.4): [5S-5N ; 120-170W]
  * tropic: [20S-20N ; 0-360E]
- Variables:
  * precipitation (PR) from [CMAP](https://psl.noaa.gov/data/gridded/data.cmap.html) (Xie & Arkin,
[1997](https://doi.org/10.1175/1520-0477(1997)078<2539:GPAYMA>2.0.CO;2)) and
[GPCPv2.3](https://psl.noaa.gov/data/gridded/data.gpcp.html) (Adler et al.,
[2003](https://doi.org/10.1175/1525‐7541(2003)004<1147:TVGPCP>2.0.CO;2))
  * precipitation (PR) and surface temperature (TS) from 44 [CMIP5](https://esgf-node.ornl.gov/search) and 72
[CMIP6](https://esgf-node.ornl.gov/search) model ensembles
