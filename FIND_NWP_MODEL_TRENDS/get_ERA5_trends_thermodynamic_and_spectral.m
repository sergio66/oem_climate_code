function era5 = get_ERA5_trends_thermodynamic_and_spectral(iNumYears,iNorD,iAorOrL);

load('/home/sergio/git/oem_climate_code/AIRS_gridded_STM_May2021_trendsonlyCLR/h2645structure.mat');

if nargin == 0
  iNumYears = 20;
  iNumYears = 23;

  iNorD = +1;
  iAorOrL = 0;
elseif nargin == 1
  iNorD = +1;
  iAorOrL = 0;

elseif nargin == 2
  iAorOrL = 0;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%% this part of code only works for 5,10,15,20,25
if iNumYears >= 0
  iNumYearsX = roundN(iNumYears,5);  %% only have spectra for 5,10,15,20,23 ie 2022-2007,2012,2017,2022,2025
  if iNumYearsX == 0
    iNumYearsX = 5;
  end
else
  iNumYearsX = -4; %% only have spectra for -4   ie 2018-2022
end

if iNumYears == 22 | iNumYears == 23
  iNumYearsX = iNumYears;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if iNumYears ~= iNumYearsX
  fprintf(1,' WARNING : get_ERA5_trends_thermodynamic_and_spectral.m using ERA5 trends from %2i years in stead of %2i years \n',iNumYearsX,iNumYears);
end

if iNumYearsX < 0
  iStart2002 = -1;
  titlestr = ['ERA5 const tracegas ' num2str(2022 - abs(iNumYearsX)) '/08-2022/08'];
  iEorMstrSPECTRA = 'NIGHTorAVG';
  iEorMFstr = '/ERA5_ConstG/reconstruct_era5_spectra_geo_rlat';
else
  iStart2002 = +1;
  titlestr = ['ERA5 vary tracegas 2002/08-' num2str(2002 + abs(iNumYearsX)) '/08'];
  iEorMstrSPECTRA = 'NIGHTorAVG';
  iEorMFstr = '/ERA5/reconstruct_era5_spectra_geo_rlat';
end

fprintf(1,'get_ERA5_trends_thermodynamic_and_spectral.m calling getdata_NWP with iNorD,iAorOrL.iNumYearsX = %2i %2i %2i \n',iNorD,iAorOrL,iNumYearsX);
era5 = getdata_NWP(5,iNorD,iAorOrL,iNumYearsX);

%% from get_the_model_spectral_trends.m
disp('get_ERA5_trends_thermodynamic_and_spectral.m : loading in ERA5 spectral and geo trends')
for ii = 1 : 64
  if mod(ii,10) == 0
    fprintf(1,'+')
  else
    fprintf(1,'.')
  end
  if iNumYears <= 20  
    fname = ['/home/sergio/MATLABCODE/oem_pkg_run/FIND_NWP_MODEL_TRENDS/SimulateTimeSeries/' iEorMstrSPECTRA '/' iEorMFstr num2str(ii,'%02i') '.mat'];
    fname = ['/home/sergio/MATLABCODE/oem_pkg_run/FIND_NWP_MODEL_TRENDS/SimulateTimeSeries/' iEorMstrSPECTRA '/' iEorMFstr num2str(ii,'%02i') '_2002_09_2022_08.mat'];
  elseif iNumYears <= 23
    fname = ['/home/sergio/MATLABCODE/oem_pkg_run/FIND_NWP_MODEL_TRENDS/SimulateTimeSeries/' iEorMstrSPECTRA '/' iEorMFstr num2str(ii,'%02i') '_2002_09_2025_08.mat']; %%% OOOER have not done this yet
    fname = ['/home/sergio/MATLABCODE/oem_pkg_run/FIND_NWP_MODEL_TRENDS/SimulateTimeSeries/' iEorMstrSPECTRA '/' iEorMFstr num2str(ii,'%02i') '_2002_09_2022_08.mat'];
    %% the rise of chip
    fname = ['/home/sergio/git/oem_climate_code/AIRS_gridded_STM_May2021_trendsonlyCLR/SyntheticTimeSeries_ERA5_AIRSL3_CMIP6/STS/'  iEorMstrSPECTRA '/' iEorMFstr num2str(ii,'%02i') '_2002_09_2025_08.mat'];        
  end
  
  if iStart2002 == -1
    fname = ['/home/sergio/MATLABCODE/oem_pkg_run/FIND_NWP_MODEL_TRENDS/SimulateTimeSeries/' iEorMstrSPECTRA '/' iEorMFstr num2str(ii,'%02i') '_2018_09_2022_08.mat'];
  end

  if exist(fname)
    junk = load(fname,'fchanx');  fchanx   = junk.fchanx;
    junk = load(fname,'thesave'); thesave = junk.thesave.xtrendSpectral;
    ind = (ii-1)*72 + (1:72);
    era5.era5_spectral_rates(:,ind) = thesave;
  else
    era5.era5_spectral_rates(:,ind) = 0;
    fchanx = h.vchan;
  end
  
end
fprintf(1,'\n');

era5.vchan = h.vchan;
figure(5); clf; plot(era5.vchan,nanmean(era5.era5_spectral_rates,2)); plotaxis2; title(titlestr);
axis([640 1640 -0.1 +0.1])
