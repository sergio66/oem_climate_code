%% see driver_computeERA5_monthly_trends_desc_or_asc.m
%% monthly, 18 years x 12 months/year = 216
%% monthly, 19 years x 12 months/year = 228

addpath0

% addpath /home/sergio/MATLABCODE/
% addpath /home/sergio/MATLABCODE/TIME
% addpath /home/sergio/MATLABCODE/
% addpath /home/sergio/MATLABCODE/PLOTTER
% addpath /home/sergio/MATLABCODE/COLORMAP
% addpath /home/sergio/MATLABCODE/COLORMAP/LLS
% addpath /home/sergio/MATLABCODE/oem_pkg_run_sergio_AuxJacs/StrowCodeforTrendsAndAnomalies/
% addpath /home/sergio/MATLABCODE/CONVERT_GAS_UNITS/Strow_humidity/convert_humidity/
% addpath /home/sergio/MATLABCODE/CONVERT_GAS_UNITS/IDL_WV_ROUTINES/atmos_phys/MATLAB/
% addpath /home/sergio/MATLABCODE/CONVERT_GAS_UNITS

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

load('llsmap5.mat');

if ~exist('iDorA')
  iDorA = -1; %% asc
  iDorA = +1; %% desc
end

clear iaFound

timespan = 18;  %% AIRS
timespan = 19;  %% AIRS
timespan = 12;  %% AMPI6
timespan = 07;  %% CrIS NSR
timespan = 06;  %% OCO2
timespan = 20;  %% AIRS
timespan = 23;  %% AIRS
fprintf(1,'timespan = %2i years \n',timespan)

if timespan == 06
  %% OCO2
  savestr_version = 'Jan2015_Dec2021_OCO2_06yr';
  StartY = 2015; StartYM = 1;    %% start 01/2015
  StopY  = 2021; StopYM  = 12;   %% stop  12/2021  
  savestr_version = 'Sep2014_Aug2021_OCO2_06yr';
  StartY = 2014; StartYM = 09;   %% start 01/2015
  StopY  = 2021; StopYM  = 08;   %% stop  12/2021  
elseif timespan == 07
  %% CrIS NSR
  savestr_version = 'May2012_Apr2019_07yr';
  StartY = 2012; StartYM = 5;   %% start 05/2012
  StopY  = 2019; StopYM  = 4;   %% stop  04/2019  
elseif timespan == 12
  %% AMIP6
  savestr_version = 'Sept2002_Aug2014_12yr';
  StartY = 2002; StartYM = 9;   %% start 09/2002
  StopY  = 2014; StopYM  = 8;   %% stop  08/2014
%%
elseif timespan == 16
  %% HUH
  savestr_version = 'Sept2017_15yr';
  StartY = 2002; StartYM = 9;   %% start 09/2002
  StopY  = 2018; StopYM  = 8;   %% stop  08/2017  
elseif timespan == 18
  %% AIRS
  savestr_version = 'Sept2002_Aug2020_18yr';
  StartY = 2002; StartYM = 9;   %% start 09/2002
  StopY  = 2020; StopYM  = 8;   %% stop  08/2020
elseif timespan == 19
  %% AIRS
  savestr_version = 'Sept2002_Jul2021_19yr';
  StartY = 2002; StartYM = 9;   %% start 09/2002
  StopY  = 2021; StopYM  = 7;   %% stop  08/2021  
  savestr_version = 'Sept2002_Aug2021_19yr';
  StartY = 2002; StartYM = 9;   %% start 09/2002
  StopY  = 2021; StopYM  = 8;   %% stop  08/2021  
elseif timespan == 22
  %% AIRS
  savestr_version = 'Sept2002_Aug2024_22yr';
  StartY = 2002; StartYM = 9;   %% start 09/2002
  StopY  = 2024; StopYM  = 8;   %% stop  08/2024
elseif timespan == 23
  %% AIRS
  savestr_version = 'Sept2002_Aug2025_26yr';
  StartY = 2002; StartYM = 9;   %% start 09/2002
  StopY  = 2025; StopYM  = 8;   %% stop  08/2025
else
  error('huh check timespan')
end

iNumYears = timespan;
iaMax = iNumYears*12;

comment = 'see computeERA5_trends.m';
comment = 'see driver_computeERA5_monthly_trends_desc_or_asc_64latbins.m';
if iNumYears == 18 
  if iDorA > 0
    load ERA5_atm_data_2002_09_to_2020_08_desc.mat
  else
    load ERA5_atm_data_2002_09_to_2020_08_asc.mat
  end
elseif iNumYears == 19 | iNumYears == 12 | iNumYears == 07 | iNumYears == 06
  if iDorA > 0
    load ERA5_atm_data_2002_09_to_2021_08_desc.mat
  else
    load ERA5_atm_data_2002_09_to_2021_08_asc.mat
  end
elseif iNumYears == 20 | iNumYears == 22 | iNumYears == 23
  if iDorA > 0
    %load ERA5_atm_N_cld_data_2002_09_to_2024_08_desc.mat
    load MEAN_PROFILES/ERA5_atm_N_cld_data_2002_09_to_2025_08_desc.mat    
  else
    %load ERA5_atm_N_cld_data_2002_09_to_2024_08_asc.mat
    load MEAN_PROFILES/ERA5_atm_N_cld_data_2002_09_to_2025_08_asc.mat    
  end
else
  error('can only handle 06,07,12,18,19,20,22,23 years right now')
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

disp('can start afresh from here eg    clear all; load ERA5_atm_N_cld_data_2002_09_to_2024_08_desc.mat');
disp('can start afresh from here eg    clear all; load ERA5_atm_N_cld_data_2002_09_to_2024_08_desc.mat');
disp('can start afresh from here eg    clear all; load ERA5_atm_N_cld_data_2002_09_to_2024_08_desc.mat');
%% check these :::: iOLR = +1; iCldORClr = +1; iDorA = +1; yymmS = [2002 09]; yymmE = [2024 08];  iTrendsOrAnoms = +1; find_computeERA5_monthly_trends_foutname

plevs = load('/home/sergio/MATLABCODE/airslevels.dat');
pN = plevs(1:end-1)-plevs(2:end);
pD = log(plevs(1:end-1)./plevs(2:end));
plays = flipud(pN./pD);

load latB64.mat
rlat65 = latB2; rlon73 = -180 : 5 : +180;
rlon = -180 : 5 : +180;  rlat = latB2;
rlon = 0.5*(rlon(1:end-1)+rlon(2:end));
rlat = 0.5*(rlat(1:end-1)+rlat(2:end));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dayOFtime = change2days(pall.yy,pall.mm,pall.dd,2002);
iaIndexUse = zeros(size(dayOFtime));

dayOFtimeS = change2days(StartY,StartYM,01,2002);
if StopYM == 2
  dayOFtimeE = change2days(StopY,StopYM,  28,2002);
elseif length(intersect(StopYM,[1 3 5 78 10 12])) == 1
  dayOFtimeE = change2days(StopY,StopYM,  31,2002);
else
  dayOFtimeE = change2days(StopY,StopYM,  30,2002);
end
usetime = find(dayOFtime >= dayOFtimeS & dayOFtime < dayOFtimeE);
iaIndexUse(usetime) = 1;

iAorOorL = -1; %% land
iAorOorL = +1; %% ocean 
iAorOorL = 0;  %% all 
clear trend*

fERA5 = '/home/sergio/KCARTA/WORK/RUN_TARA/GENERIC_RADSnJACS_MANYPROFILES/RTP/summary_19years_all_lat_all_lon_2002_2021_monthlyERA5.rp.rtp';
fERA5 = '/home/sergio/KCARTA/WORK/RUN_TARA/GENERIC_RADSnJACS_MANYPROFILES/RTP/summary_23years_all_lat_all_lon_2002_2025_monthlyERA5.op.rtp';

computeERA5_surface_trends_64latbins
computeERA5_atmos_trends_64latbins
pause(1)

computeERA5_surface_anoms_64latbins
computeERA5_atmos_anoms_64latbins
pause(1)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% save the results

if iNumYears == 06
  if iDorA > 0 & iAorOorL == 0
    save MEAN_PROILES/ERA5_atm_data_2014_09_to_2021_08_trends_desc_64latbins.mat comment trend* anom*
  else
    error(';ksjg')
  end
elseif iNumYears == 07
  if iDorA > 0 & iAorOorL == 0
    save MEAN_PROILES/ERA5_atm_data_2012_05_to_2019_04_trends_desc_64latbins.mat comment trend* anom*
  elseif iDorA < 0 & iAorOorL == 0
    save MEAN_PROILES/ERA5_atm_data_2012_05_to_2019_04_trends_asc_64latbins.mat comment trend* anom*
  elseif iDorA > 0 & iAorOorL == 1
    save MEAN_PROILES/ERA5_atm_data_2012_05_to_2019_04_trends_desc_64latbins_ocean.mat comment trend* anom*
  elseif iDorA < 0 & iAorOorL == 1
    save MEAN_PROILES/ERA5_atm_data_2012_05_to_2019_04_trends_asc_64latbins_ocean.mat comment trend* anom*
  elseif iDorA > 0 & iAorOorL == -1
    save MEAN_PROILES/ERA5_atm_data_2012_05_to_2019_04_trends_desc_64latbins_land.mat comment trend* anom*
  elseif iDorA < 0 & iAorOorL == -1
    save MEAN_PROILES/ERA5_atm_data_2012_05_to_2019_04_trends_asc_64latbins_land.mat comment trend* anom*
  end
elseif iNumYears >= 12
  if iDorA > 0
    fnamesave_anom_trend = ['MEAN_PROFILES/ERA5_atm_data_2002_09_to_' num2str(2002+iNumYears) '_08_trends_desc_64latbins.mat'];
  else
    fnamesave_anom_trend = ['MEAN_PROFILES/ERA5_atm_data_2002_09_to_' num2str(2002+iNumYears) '_08_trends_asc_64latbins.mat'];
  end
end
saver = ['save ' fnamesave_anom_trend ' comment trend* anom* dayOFtime StartY StopY StartYM StopYM'];
eval(saver);

disp('now run look_at_anomalies_computeERA5_monthly_trends_desc_or_asc_64latbins.m')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
make_plot_computeERA5_monthly_trends_desc_or_asc_64latbins_A  %% these are anoms
pause(1)
make_plot_computeERA5_monthly_trends_desc_or_asc_64latbins_B  %% these are trends
pause(1)
