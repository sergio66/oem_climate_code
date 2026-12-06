%% driver_put_together_QuantileChoose_anomalies_zonalavg.m --> stand_alone_make_globalavg_TWP_and_N_average_anomalies_zonalavg.m
%% driver_put_together_QuantileChoose_anomalies_zonalavg.m --> stand_alone_make_globalavg_and_N_average_anomalies_zonalavg.m
%% driver_put_together_QuantileChoose_anomalies_zonalavg.m --> stand_alone_make_globalavg_and_64_average_anomalies_zonalavg.m

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%% OLD ON TAKI %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% (ONLY global + tropics ONLY) x 500 timesteps = 01000 points to fit; if each processor needs to do 020 of these, we need 01000/020 = 50 procesors; or 750 processors to do everything
ia_OorC_DataSet_Quantile = [+2 17 03 -9999];
  iNumAnomTimeSteps = 500; iNumAnomTiles = 30; iNumAnomJobsPerProc =  050;   
  anomalydatafile = 'anomalyD_zonalavg_globalavg_and_TWPlat35lon66_and_28_averages_timeseries_Q03_numyears_22_iNumAnomTimeSteps_500.mat';  
    %% needs 500*30/250 = 60 processors   btavgAnomFinal = [2645x15000] = 500*28 anomaly time series + 1 global + 1 tropical
  anomalydatafile = 'anomalyD_zonalavg_globalavg_and_TWPlat35avg_and_28_averages_timeseries_Q03_numyears_22_iNumAnomTimeSteps_500.mat';    
    %% needs 500*30/250 = 60 processors   btavgAnomFinal = [2645x15000] = 500*28 anomaly time series + 1 global + 1 tropical

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%% NEW ON CHIP %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

ia_OorC_DataSet_Quantile = [+2 30 01 -9999]; %% ocb_set = 2 : AMSU obs fit,    dataset = 30, iQuantile = 01    20 year anomalies, 2002/09-2022/08 AMSU obs Q(0.50-->1) -- technically this is "allsky average' but should be clear

%%%%%%%%%%%%%%%%%%%%%%%%%

%%% ia_OorC_DataSet_Quantile = [+2 20 01 -9999]; %% ocb_set = 2 : AIRS obs fit,    dataset = 20, iQuantile = 03    23 year anomalies, 2002/09-2025/08 AIRS obs Q(0.50-->1), but based on all 72 tiles in one latbin
%%% ie choose ONE latbin, do anomalies for all 72 lonbins
%%5 so eventually you can get 64x72x 525 anomaly retrievals .......
%%%   iNumAnomTimeSteps = 523; iNumAnomTiles = 72; iNumAnomJobsPerProc =  523; 
%%%   anomalydatafile = 'ANOM64/btanomALL_D_35_Q03_numyears_23_iNumAnomTimeSteps_525.mat'; 
%%%    %% needs 72 processors   btavgAnomFinal = [2645x33995] = 523*64 anomaly time series + 523*1 glob   
% --> driver_put_together_QuantileChoose_anomalies.m:401:          btanomTWP_35_66A.m    loops over 64 latbins; for each latbin save 72 lonbins
%%% mamoo = load('ANOM64/btanomALL_D_35_Q03_numyears_23_iNumAnomTimeSteps_525.mat');
%%%                btanomXD: [72x2645x523 double]
%%%                 comment: 'see driver_put_together_QuantileChoose_anomalies.m'
%%%                     ddD: [8 25 11 28 12 28 14 30 15 31 16 4 20 5 20 7 23 8 24 10 26 11 27 12 28 14 25 21 1 17 2 18 3 19 6 22 7 23 9 25 10 26 12 28 13 29 13 30 16 31 17 3 19 4 20 5 21 9 25 10 ... ] (1x523 double)
%%%                     hhD: [16.4091 4.5662 0.4725 12.9496 5.3159 5.1120 6.3365 1.9433 5.8244 4.9986 5.5254 5.0033 5.3095 4.9941 22.6505 4.9842 5.0191 2.4070 4.9641 4.2331 4.8528 4.3706 4.7793 ... ] (1x523 double)
%%%       iNumAnomTimeSteps: 525
%%%    iNumAnomTimeStepsXYZ: 523
%%%                     ind: [2449 2450 2451 2452 2453 2454 2455 2456 2457 2458 2459 2460 2461 2462 2463 2464 2465 2466 2467 2468 2469 2470 2471 2472 2473 2474 2475 2476 2477 2478 2479 2480 2481 ... ] (1x72 double)
%%%                     mmD: [9 9 10 10 11 11 12 12 1 1 2 3 3 4 4 5 5 6 6 7 7 8 8 9 9 10 10 11 12 12 1 1 2 2 3 3 4 4 5 5 6 6 7 7 8 8 9 9 10 10 11 12 12 1 1 2 2 3 3 4 4 5 5 6 6 7 7 8 9 9 10 10 11 ... ] (1x523 double)
%%%                  rtimeD: [1.4102e+09 1.4116e+09 1.4130e+09 1.4145e+09 1.4158e+09 1.4172e+09 1.4185e+09 1.4199e+09 1.4213e+09 1.4227e+09 1.4241e+09 1.4254e+09 1.4268e+09 1.4282e+09 1.4296e+09 ... ] (1x523 double)
%%%                     yyD: [2002 2002 2002 2002 2002 2002 2002 2002 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2004 2004 2004 ... ] (1x523 double)

%%%%%%%%%%%%%%%%%%%%%%%%%

ia_OorC_DataSet_Quantile = [+2 20 01 -9999]; %% ocb_set = 2 : AIRS obs fit,    dataset = 20, iQuantile = 03    23 year anomalies, 2002/09-2025/08 AIRS obs Q(0.50-->1), but based on GLOBAL and 64 avg latbins
  iNumAnomTimeSteps = 523; iNumAnomTiles = 65; iNumAnomJobsPerProc =  550; 
  anomalydatafile = 'anomalyA_zonalavg_globalavg_and_64_averages_timeseries_Q03_numyears_23.00_iNumAnomTimeSteps_525.mat'; 
    %% needs 523*65/550 = 62 processors   btavgAnomFinal = [2645x33995] = 523*64 anomaly time series + 523*1 glob   
% --> driver_put_together_QuantileChoose_anomalies_zonalavg.m:353: disp('and use btanomD AS IS  or run one of the below codes eg stand_alone_make_globalavg_and_N_average_anomalies_zonalavg')
% --> driver_put_together_QuantileChoose_anomalies_zonalavg.m:394: stand_alone_make_globalavg_and_N_average_anomalies_zonalavg        
%                                                                   %% global                       and 28 latbins, so you basically have to do all (28zonal+1global)*500stimeteps = 14500 datapoints ug
% mamoo = load('anomalyA_zonalavg_globalavg_and_64_averages_timeseries_Q03_numyears_23.00_iNumAnomTimeSteps_525.mat');
%           anomavg: [64x2645 double]
%    btavgAnomFinal: [2645x33995 double]
%           comment: 'see stand_alone_make_global_avg_and_N_averages_anomalies_zonalavg.m' -->> should be stand_alone_make_globalavg_and_N_average_anomalies.m
%                dd: [8 25 11 28 12 28 14 30 15 31 16 4 20 5 20 7 23 8 24 10 26 11 27 12 28 14 25 21 1 17 2 18 3 19 6 22 7 23 9 25 10 26 12 28 13 29 13 30 16 31 17 3 19 4 20 5 21 9 25 10 26 12 ... ] (1x523 double)
%                hh: [16.4091 4.5662 0.4725 12.9496 5.3159 5.1120 6.3365 1.9433 5.8244 4.9986 5.5254 5.0033 5.3095 4.9941 22.6505 4.9842 5.0191 2.4070 4.9641 4.2331 4.8528 4.3706 4.7793 4.8864 ... ] (1x523 double)
%                mm: [9 9 10 10 11 11 12 12 1 1 2 3 3 4 4 5 5 6 6 7 7 8 8 9 9 10 10 11 12 12 1 1 2 2 3 3 4 4 5 5 6 6 7 7 8 8 9 9 10 10 11 12 12 1 1 2 2 3 3 4 4 5 5 6 6 7 7 8 9 9 10 10 11 11 12 ... ] (1x523 double)
%        newLatGrid: [65x1 double]
%             rtime: [1.4102e+09 1.4116e+09 1.4130e+09 1.4145e+09 1.4158e+09 1.4172e+09 1.4185e+09 1.4199e+09 1.4213e+09 1.4227e+09 1.4241e+09 1.4254e+09 1.4268e+09 1.4282e+09 1.4296e+09 ... ] (1x523 double)
%          usethese: {1x65 cell}
%                yy: [2002 2002 2002 2002 2002 2002 2002 2002 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2003 2004 2004 2004 2004 ... ] (1x523 double)
