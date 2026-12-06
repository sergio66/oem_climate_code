% set_anomaly_info.m sets the anomalydatafile name
% set_anomaly_info.m sets the anomalydatafile name
% set_anomaly_info.m sets the anomalydatafile name
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[mmjunk,nnjunk] = size(anom.avg16_btanom);
if driver.i16daytimestep > mmjunk
  fprintf(1,'oh oh looking for timestep %3i but there are only %3i data points in anomdata file for latbin %2i \n',driver.i16daytimestep,mmjunk,ix)
  driver.rateset.rates = zeros(2645,1);
  driver.rateset.unc_rates = 0.01*ones(size(driver.rateset.rates));
  return

else
  iSetType = 1;  % only use facx
  iSetType = 2;  % use noise_16day_avg_mission.mat plus facx
  iSetType = 3;  % use btn_avg.mat                 plus facx
  iSetType = 4;  % OH BOY, placeholder for now

  facx = 0.01; %%% till june 21, 2019

  %% easiest : use same noise for all channels
  facx = 0.1;    %%% test
  facx = 0.001;  %%% test --> has big problems around 2007 (some anomalies are not fit)
  facx = 0.005;  %%% test
  facx = 0.0025; %%% test --> maybe best YAY YAY YAY

  if iSetType == 2
    disp('  get_rates : unc iSetType = 2')
    %% this is next step : spectral, but for any time step scale by sqrt(average counts x 16)
    anom_noise = load('noise_16day_avg_mission.mat');
    anom_noise = anom_noise.btn_av(ix,:);
  elseif iSetType == 3
    disp('  get_rates : unc iSetType = 3')
    %% this is harder :  spectra and for individual timesteps scale by sqrt(average counts x 16)
    anom_noise = load('btn_avg.mat');  %% see get_anomaly_noise.m but this is for 40 latbins AMT paper

    if driver.i16daytimestep > 362
      iJunkTimeStep = 362;
    else
      iJunkTimeStep = driver.i16daytimestep;
    end
    %% anom_noise = squeeze(anom_noise.btn_avg(ix,iJunkTimeStep,:));
    anom_noise = squeeze(nanmean(squeeze(nanmean(anom_noise.btn_avg,1)),1));

  elseif iSetType == 4
    disp(' ')
    disp('  oh boy, placeholder anom_noise.btn_avg for now')
    disp('  oh boy, placeholder anom_noise.btn_avg for now')
    disp('  oh boy, placeholder anom_noise.btn_avg for now')
    disp(' ')    
    l1c_nedt = instr_chans2645('airs',2);
    %% there are 12000 obs per 16 day tile, half are day, half are night
    %% then lets say we take top 10% for clear, we actually take Q3 = 0.99-0.95 == 5% = 0.05
    %% and then there are 72 lonbins
    Nobs = 120000/2 * 0.05 * 72;
    anom_noise = l1c_nedt/sqrt(Nobs);

    %% see get_rates.m
      %% use the ideas from AIRS stability paper
      %{
        %% see driver_put_together_QuantileChoose_trends.m for conversion from mean_BT to NedT(T(\nu))
        addpath /home/sergio/KCARTA/MATLAB
        airs_noise = instr_chans2645('airs',2);
        load h2645structure.mat
        junk = squeeze(mean_BT(ix,iy,:));
        junk = nedt_T0_T1(h.vchan,airs_noise,250*ones(h.nchan,1),real(junk));
        airs_noiseTtrue(ix,iy,:) = junk;

        junk = squeeze(airs_noiseTtrue(ix,iy,:));
        N = 0.01 * 12000; %% assume 12000 obs per 16 day interval per tile, and d(quantile) ~ 0.01 ... 
        driver.rateset.unc_rates = junk/sqrt(N);
      %}
      %% see driver_put_together_QuantileChoose_trends.m for airs_noiseTtrue
    
  end

  %% see ../AIRS_new_clear_scan_August2019_AMT2020PAPER/get_rates.m
  % badones = [];;
  % lala = find(isnan(anom_noise) | isinf(anom_noise));
  % anom_noise(lala) = facx;
  % if (length(intersect(badones(:,1),driver.iibin)) == 1) & (length(intersect(badones(:,2), driver.i16daytimestep)) == 1)
  %   disp('bad one bad one ... x2 for noise bad voodoo daddy')
  %   anom_noise = anom_noise * 2;
  % end 

  switch driver.rateset.ocb_set
    case {'obs','tracegas'}
      driver.rateset.rates = (real(anom.avg16_btanom(driver.i16daytimestep,:)))';               %%% oops this is a buuuuuuuuuuuuuug till Nov 2026
      driver.rateset.rates = (real(anom.btavgAnomFinal(:,driver.actualbtavgAnomFinalIndex)));   %%% this is what we need!!!         after Nov 2026                 
      fprintf(1,'anomaly spectra : loaded in %s and brought in the %5i spectrum out of %5i \n',driver.rateset.datafile,driver.actualbtavgAnomFinalIndex,length(anom.btavgAnomFinal))
      driver.rateset.unc_rates = 0.01*ones(size(driver.rateset.rates)); %%% till june 21, 2019
      if iSetType == 1
        driver.rateset.unc_rates = facx*ones(size(driver.rateset.rates)); %%% after june 21, 2019, yay use facx = 0.0025
      elseif iSetType >= 2
        driver.rateset.unc_rates = anom_noise;                            %%% after june 24, 2019
      end
    case {'cal'}
      driver.rateset.rates = (real(anom.avg16_btanom(driver.i16daytimestep,:)))';
      driver.rateset.unc_rates = 0.01*ones(size(driver.rateset.rates)); %%% till june 21, 2019
      if (iSetType == 1)    
        driver.rateset.unc_rates = facx*ones(size(driver.rateset.rates)); %%% after june 21, 2019, yay use facx = 0.0025
      elseif (iSetType >= 2)
        driver.rateset.unc_rates = anom_noise;                            %%% after june 24, 2019
      end
    otherwise
      error('anom for obs + cal only')
  end  
end

