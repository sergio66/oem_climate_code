addpath0

% addpath /asl/matlib/science/
% addpath /asl/matlib/h4tools
% addpath /asl/matlib/aslutil
% addpath /home/sergio/MATLABCODE
% addpath /home/sergio/MATLABCODE/PLOTTER
% addpath /home/sergio/MATLABCODE/COLORMAP
% addpath /home/sergio/MATLABCODE/TIME

%{ 
%% these are made by driver_put_together_QuantileChoose_anomalies_zonalavg.m

 -rw-rw-r-- 1 sergio pi_sergio 686358563  Sep  3 21:11 /home/sergio/nogit/JUNK/TILES_saveresults/ANOMS_RAW/anomaly_iQAX_3_zonalavg_ALL_Q03_numyears_23.00_iNumAnomTimeSteps_525_D.mat
%-rw-rw-r-- 1 sergio pi_strow   654295802 Sep 10 18:49 /asl/s1/sergio/JUNK/                                anomaly_iQAX_4_zonalavg_ALL_Q01_numyears_22.00_iNumAnomTimeSteps_500_A.mat
%-rw-rw-r-- 1 sergio pi_strow   654000927 Sep 10 18:48 /asl/s1/sergio/JUNK/                                anomaly_iQAX_4_zonalavg_ALL_Q01_numyears_22.00_iNumAnomTimeSteps_500_D.mat
%-rw-rw-r-- 1 sergio pi_strow   654737499 Sep  9 20:31 /asl/s1/sergio/JUNK/                                anomaly_iQAX_3_zonalavg_ALL_Q03_numyears_22.00_iNumAnomTimeSteps_500_A.mat
%-rw-rw-r-- 1 sergio pi_strow   654599069 Sep  9 20:31 /asl/s1/sergio/JUNK/                                anomaly_iQAX_3_zonalavg_ALL_Q03_numyears_22.00_iNumAnomTimeSteps_500_D.mat
%-rw-rw-r-- 1 sergio pi_strow  8592493709 Sep  1 18:06 /asl/s1/sergio/JUNK/                                anomaly_ALL_Q03_numyears_22.00_iNumAnomTimeSteps_500_D.mat
%-rw-rw-r-- 1 sergio pi_strow  8593706139 Sep  1 15:33 /asl/s1/sergio/JUNK/                                anomaly_ALL_Q03_numyears_22.00_iNumAnomTimeSteps_500_A.mat

%%%%% can use this as standalone %%%%%

%% load in raw input
load /asl/s1/sergio/JUNK/anomaly_iQAX_3_zonalavg_ALL_Q03_numyears_22.00_iNumAnomTimeSteps_500_D.mat
load /home/sergio/nogit/JUNK/TILES_saveresults/ANOMS_RAW/anomaly_iQAX_3_zonalavg_ALL_Q03_numyears_23.00_iNumAnomTimeSteps_525_D.mat
iDorA = +1; iQuant = 3;  %% Q0.90 for paper, iQAX = 3

%% load in raw input
load /asl/s1/sergio/JUNK/anomaly_iQAX_4_zonalavg_ALL_Q01_numyears_22.00_iNumAnomTimeSteps_500_D.mat
load /home/sergio/nogit/JUNK/TILES_saveresults/ANOMS_RAW/anomaly_iQAX_3_zonalavg_ALL_Q03_numyears_23.00_iNumAnomTimeSteps_525_D.mat

%% [sergio@chip-login1 AIRS_gridded_STM_May2021_trendsonlyCLR]$ grep -in 'anomalyA_zonalavg_globalavg_and_64_averages_timeseries_Q03_numyears_23.00_iNumAnomTimeSteps_525.ma' *.m
%% grep: compute_or_load_ceres_olr_trends_new.m: No such file or directory
%% grep: make_trends_anomalies_ceres_2022.m: No such file or directory
%% grep: quickanom.m: No such file or directory
%% set_anomaly_info.m:23:  anomalydatafile = 'anomalyA_zonalavg_globalavg_and_64_averages_timeseries_Q03_numyears_23.00_iNumAnomTimeSteps_525.mat'; %% needs 523*65/550 = 62 processors   btavgAnomFinal = [2645x33995] = 523*64 anomaly time series + 523*1 glob
%% stand_alone_make_globalavg_and_64_average_anomalies_zonalavg.m:34:mama_output = load('anomalyA_zonalavg_globalavg_and_64_averages_timeseries_Q03_numyears_23.00_iNumAnomTimeSteps_525.mat');
%% load in output after running this script code
mama_output = load('anomalyA_zonalavg_globalavg_and_64_averages_timeseries_Q03_numyears_23.00_iNumAnomTimeSteps_525.mat');

%% equivalent in driver_gather_gridded_anomaly_retrieval_results.m or in stand_alone_make_globalavg_and_64_average_anomalies_zonalavg.m
%% window with stand_alone_make_globalavg_and_64_average_anomalies_zonalavg.m
  ijunk = find(f_ind >= 1231,1); pcolor(1:523,1:64,squeeze(btanomD(:,ijunk,:))); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
  ijunk = find(f_ind >= 1419,1); pcolor(1:523,1:64,squeeze(btanomD(:,ijunk,:))); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
  ijunk = find(f_ind >= 721,1);  pcolor(1:523,1:64,squeeze(btanomD(:,ijunk,:))); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
    wonk = mama_output.btavgAnomFinal(ijunk,:); wonk = reshape(wonk,523,65)'; wonk = wonk(2:65,:); pcolor(1:523,1:64,wonk); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
    pcolor(1:523,1:64,wonk-squeeze(btanomD(:,ijunk,:))); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
%% window with driver_gather_gridded_anomaly_retrieval_results.m
  ijunk = find(f2645 >= 1231,1); pcolor(1:523,1:64,squeeze(rates_3D(ijunk,2:65,:))); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
  ijunk = find(f2645 >= 1419,1); pcolor(1:523,1:64,squeeze(rates_3D(ijunk,2:65,:))); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
  ijunk = find(f2645 >= 721,1);  pcolor(1:523,1:64,squeeze(rates_3D(ijunk,2:65,:))); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
%% equivalent in driver_gather_gridded_anomaly_retrieval_results.m or in stand_alone_make_globalavg_and_64_average_anomalies_zonalavg.m


iDorA = +1; iQuant = 1;  %% Q00  = allsky avg

stand_alone_make_globalavg_and_64_average_anomalies_zonalavg
%} 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% note that h.vchan(ind) ---> f_ind

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%if ~exist('btanomD')
%  load /asl/s1/sergio/JUNK/anomaly_ALL_Q03.mat
%  daysSince2002 = change2days(yy,mm,dd,2002);
%  load h2645structure.mat
%end

%% /home/sergio/MATLABCODE/oem_pkg_run_sergio_AuxJacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/CERES_L3_TRENDS/driver_compute_sarta_radiance_rrtm_flux.m 
%%  sarta2ecRad conversion : ecrad = 3.5788 sarta + 88.73
%% can estimate these two :
%%    first element : integral is 2*pi/2 ~ 3.14        (2*pi for azimuth, and 1/2 for mu du)
%%    second element : we need 0 to 600 cm-1; the radiance at 600 is typically 120 mW/m2/sr/cm1-1
%%      so that triangle is 1/2 base height = (1/2) * (600) *  (110/1000) * 2 * pi /2 = 103 W/m2

disp('just load in the huge mat file with anomalies, and rerun stand_alone_make_globalavg_and_64_average_anomalies_zonalavg.m');  
disp('just load in the huge mat file with anomalies, and rerun stand_alone_make_globalavg_and_64_average_anomalies_zonalavg.m');  
disp('just load in the huge mat file with anomalies, and rerun stand_alone_make_globalavg_and_64_average_anomalies_zonalavg.m');  

if iDorA > 0
  if ~exist('daysSince2002A')
    daysSince2002A = change2days(yyD,mmD,ddD,2002);
  end
  btanomX = btanomD;
  fluxanomaly = fluxanomD * 3.5788;
  yyX = yyD; mmX = mmD; ddX = ddD;
  yymm = yyX + (mmX-1)/12 + (ddX-1)/30/12;
  disp('stand_alone_make_globalavg_and_N_average_anomalies_zonalavg.m using btanomD')
else
  if ~exist('daysSince2002A')
    daysSince2002A = change2days(yyA,mmA,ddA,2002);
  end
  btanomX = btanomA;
  fluxanomaly = fluxanomA * 3.5788;
  yyX = yyA; mmX = mmA; ddX = ddA;
  yymm = yyX + (mmX-1)/12 + (ddX-1)/30/12;
  disp('stand_alone_make_globalavg_and_N_average_anomalies_zonalavg.m using btanomA')
end

if ~exist('iNumAnomTimeSteps')
  [~,ind,iNumAnomTimeSteps] = size(btanomX);
  ind = 1 : ind;
  iNumYears = iNumAnomTimeSteps/23;
end

if ~exist('h') | ~exist('p')
  %[h,ha,p,pa] = rtpread('/asl/rtp/airs/airs_l1c_v674/clear/2023/ecmwf_airicrad_day022_clear.rtp');
  %[h,ha,p,pa] = rtpread('/home/sergio/KCARTA/WORK/RUN_TARA/GENERIC_RADSnJACS_MANYPROFILES/RTP/summary_20years_all_lat_all_lon_2002_2022_monthlyERA5.rp.rtp');
  read_fileMean17years
  [h,ha,p,pa] = rtpread(fileMean17years);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~exist('rlat65')
  do_XX_YY_from_X_Y
  [salti, landfrac] = usgs_deg10_dem(Y,X);  
  lf = landfrac; lf = lf(:);
  [mmjunk,nnjunk] = size(XX);
  if mmjunk == 1
    XX = XX';
    YY = YY';
  end
end

coslat = cos(rlat*pi/180)*ones(1,iNumAnomTimeStepsXYZ);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~exist('oni')
  get_oni_data
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

whos btavg*
disp('clearing all btavg*')
clear btavg*

alone_anom = 'anomaly_chID_1520_Q03.mat';
if exist(alone_anom)
  alone = load(alone_anom);
end  
clear btavg* usethese anomavg trendavg

i1231 = find(f_ind >= 1231,1);

iCnt = 1;
usethese{iCnt} = 1 : 64;
for ii = 1 : length(ind)
  moo = squeeze(btanomX(:,ii,:));
  btavg_cos(ii,:)  = nansum(moo.*coslat)./nansum(coslat);
  %xbtavg_cos(ii,:) = nanmean(moo.*coslat);
end
figure(1); clf
pcolor(2002+daysSince2002A/365,h.vchan(ind),btavg_cos); colorbar; shading flat;
%pcolor(2002+daysSince2002A/365,h.vchan(ind),btavg_cos-xbtavg_cos); colorbar; shading flat;

figure(2); clf
if iNumAnomTimeSteps < 460
  %plot(2002+daysSince2002A/365,xbtavg_cos(i1231,:),'bx-',2002+daysSince2002A/365,nanmean(alone.btanomX.*coslat,1),'linewidth',2); plotaxis2; xlim([2002 2027])
  plot(2002+daysSince2002A/365,btavg_cos(i1231,:),'b',2002+daysSince2002A/365,nanmean(alone.btanomX.*coslat,1),'linewidth',2); plotaxis2; xlim([2002 2027])
else
  plot(2002+daysSince2002A/365,btavg_cos(i1231,:),'b'); plotaxis2; title('BT 1231 cos wgt anomaly'); xlim([min(2002+daysSince2002A/365) max(2002+daysSince2002A/365)]); 
end

figure(3); clf
if exist('onidd')
  wow = btavg_cos(i1231,:);  PW = polyfit(daysSince2002A,wow,1); YPW = polyval(PW,daysSince2002A);
  plot(onidd,oni,'k',2002+daysSince2002A/365,10*smooth(btavg_cos(i1231,:)-YPW,16*2),'r','linewidth',2); xlim([2002 2027])
  plotaxis2; hl = legend('ONI','BT1231 anomaly vers2 CORRECT COSWGT','location','best');
  %xow = xbtavg_cos(i1231,:); PX = polyfit(daysSince2002A,xow,1); YPX = polyval(PX,daysSince2002A);
  %plot(onidd,oni,'k',2002+daysSince2002A/365,10*smooth(xbtavg_cos(i1231,:)-YPX,16*2),'b',2002+daysSince2002A/365,10*smooth(btavg_cos(i1231,:)-YPW,16*2),'r','linewidth',2); xlim([2002 2027])
  %plotaxis2; hl = legend('ONI','BT1231 anomaly vers1','BT1231 anomaly vers2 CORRECT COSWGT','location','best');
else
  wow = btavg_cos(i1231,:);  PW = polyfit(daysSince2002A,wow,1); YPW = polyval(PW,daysSince2002A);
  onidd = 2002+daysSince2002A/365;
  oni = zeros(size(onidd));
  plot(onidd,oni,'k',2002+daysSince2002A/365,10*smooth(btavg_cos(i1231,:)-YPW,16*2),'r','linewidth',2); xlim([2002 2027])
  plotaxis2; hl = legend('ONI','BT1231 anomaly vers2 CORRECT COSWGT','location','best');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

newLatGrid = [-90 -70 -50 -30 -10 +10 +30 +50 +70 +90];
newLatGrid = [-90:+10:+90];
newLatGrid = [-90 -75 -60 [-55:5:+55] +60 +75 +90];

newLatGrid = rlat65;

if ~exist('btavg_newlat0')    %% global average
  iCnt = 0;
  for iCnt = 0 : 0
    clear junk
    usethese{iCnt+1} = find(rlat >= -90 & rlat < +90);
    usethese{iCnt+1} = find(rlat >= newLatGrid(1)-0.01 & rlat <= newLatGrid(end)+0.01);
    xusethese = usethese{iCnt+1};
    fprintf(1,'global avg %2i of %2i need to use %3i in average \n',iCnt, length(newLatGrid)-1, length(xusethese));    
    junkcoslat = coslat(xusethese,:);
    for ii = 1 : length(ind)
      moo = squeeze(btanomX(:,ii,:));
      moo = moo(xusethese,:);
      if length(xusethese) > 1
        junk(ii,:) = nansum(moo.*junkcoslat)./nansum(junkcoslat);
      else
        junk(ii,:) = moo;
      end
    end
    str = ['btavg_newlat' num2str(iCnt) ' = junk;'];
    eval(str);
  end
end
  
if ~exist('btavg_newlat1')
  for iCnt = 1 : length(newLatGrid)-1
    clear junk
    usethese{iCnt+1} = find(rlat >= newLatGrid(iCnt)-0.01 & rlat <= newLatGrid(iCnt+1)+0.01);
    xusethese = usethese{iCnt+1};
    fprintf(1,'zonal avg %2i of %2i need to use %3i in average \n',iCnt, length(newLatGrid)-1, length(xusethese));
    junkcoslat = coslat(xusethese,:);
    for ii = 1 : length(ind)
      moo = squeeze(btanomX(:,ii,:));
      moo = moo(xusethese,:);
      if length(xusethese) > 1
        junk(ii,:) = nansum(moo.*junkcoslat)./nansum(junkcoslat);
      else
        junk(ii,:) = moo;
      end
    end
    str = ['btavg_newlat' num2str(iCnt) ' = junk;'];
    eval(str);
  end

  %%%%%%%%%%%%%%%%%%%%%%%%%

  %% for iCnt = 1 : length(newLatGrid)-1
  %%   str = ['btavg_newlat' num2str(iCnt) ' = btavg_newlat' num2str(iCnt+1) ';'];
  %%   eval(str);
  %% end

  %btavgAnomFinal = [btavg0 btavg1 btavg2 btavg3 btavg4 btavg5 btavg6 btavg7 btavg8 btavg9];
  btavgAnomFinal = [];
  %%for ii = 1 : length(newLatGrid)-1
  for ii = 0 : length(newLatGrid)-1
    str = ['btavgAnomFinal = [btavgAnomFinal btavg_newlat' num2str(ii) '];'];
    eval(str);
  end

  %%%%%%%%%%%%%%%%%%%%%%%%%

  disp('remember -0.06 K/yr trend for 792 Q branch  ==> 20 years we would span 0 to -0.06*20 = -1.2K, so on average the 792 Q branch anomaly should be -0.6 K')
  disp('remember -0.06 K/yr trend for 792 Q branch  ==> 20 years we would span 0 to -0.06*20 = -1.2K, so on average the 792 Q branch anomaly should be -0.6 K')
  disp('remember -0.06 K/yr trend for 792 Q branch  ==> 20 years we would span 0 to -0.06*20 = -1.2K, so on average the 792 Q branch anomaly should be -0.6 K')
  fprintf(1,'looping and slowly plotting %2i latgrids \n',length(newLatGrid)-1)
  for iCnt = 1 : length(newLatGrid)-1
    str = ['junk = btavg_newlat' num2str(iCnt) ';'];
    eval(str);
    figure(1); clf; pcolor(2002+daysSince2002A/365,f_ind,junk); colorbar; caxis([-1 +1]*2); shading flat; ylim([640 1640]); title(num2str(iCnt)); colormap(usa2);
    figure(2); clf; plot(f_ind,nanmean(junk,2)); xlim([640 1640]); ylabel('Mean Anomaly'); ylim([-1 +1]); 
      title(['Mean Anomaly for WideLatbin ' num2str(iCnt)]); plotaxis2;
    for ii = 1 : length(ind)
      P = polyfit(daysSince2002A,junk(ii,:),1);
      quicktrend(ii) = P(1)*365;
    end
    figure(3); clf; plot(f_ind,quicktrend,'r'); xlim([640 1640]); ylim([-1 +1]/10); ylabel('BT trend'); title(num2str(iCnt)); plotaxis2;
      title(['Mean BT Trend for WideLatbin ' num2str(iCnt)]); plotaxis2;
    trendavg(iCnt,:) = quicktrend;
    anomavg(iCnt,:) = nanmean(junk,2);
    pause(1);
  end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure(4); clf; pcolor(f_ind,meanvaluebin(newLatGrid),anomavg); colormap(usa2); colorbar; caxis([-1 +1]); xlim([640 1640]); shading flat; 
  title('mean spectral anomaly')
figure(5); clf; pcolor(f_ind,meanvaluebin(newLatGrid),anomavg/(iNumYears/2)); colormap(usa2); colorbar; caxis([-1 +1]/(iNumYears/2)); xlim([640 1640]); shading flat; 
  title(['mean of mean spectral anomaly'])
figure(6); clf; pcolor(f_ind,meanvaluebin(newLatGrid),trendavg); colormap(usa2); colorbar; caxis([-1 +1]*0.15); xlim([640 1640]); shading flat; 
  title('spectral trends')

iCnt = 1;
  %str = ['junk = btavg' num2str(iCnt) ';'];
  %eval(str);
  junk = btavg_cos;
  figure(1); clf; pcolor(2002+daysSince2002A/365,f_ind,junk); colorbar; caxis([-1 +1]*2); shading flat; ylim([640 1640]); title('Cosine Avg Anom'); colormap(usa2);
  figure(2); clf; pcolor(2002+daysSince2002A/365,f_ind,junk); colorbar; caxis([-1 +1]*1); shading flat; ylim([780  980]); title('Cosine Avg Anom'); colormap(usa2);
  figure(3); clf; plot(2002+daysSince2002A/365,junk);                title('Cosine Avg Anom');   xlim([min(2002+daysSince2002A/365) max(2002+daysSince2002A/365)]); 

  %i900 = find(h.vchan >= 900,1); 
  i900 = find(f_ind >= 900,1); 
  figure(4); plot(2002+daysSince2002A/365,smooth(junk(i900,:),3)); plotaxis2;title('Cosine Avg Anom 900 cm-1');   xlim([min(2002+daysSince2002A/365) max(2002+daysSince2002A/365)]); 

  %% see list from Mitchell_Goldberg-Dissertation.pdf at beginning of driver_put_together_QuantileChoose_anomalies.m');
  iboo = 0; 
  % iboo = iboo + 1; ijunk = find(h.vchan >= 0667.019,1); iaChan(iboo) = ijunk;
  % iboo = iboo + 1; ijunk = find(h.vchan >= 0681.457,1); iaChan(iboo) = ijunk;
  % iboo = iboo + 1; ijunk = find(h.vchan >= 0704.436,1); iaChan(iboo) = ijunk;
  % iboo = iboo + 1; ijunk = find(h.vchan >= 0723.029,1); iaChan(iboo) = ijunk;
  % iboo = iboo + 1; ijunk = find(h.vchan >= 0801.099,1); iaChan(iboo) = ijunk;
  % iboo = iboo + 1; ijunk = find(h.vchan >= 0900.000,1); iaChan(iboo) = ijunk;
  % iboo = iboo + 1; ijunk = find(h.vchan >= 0960.000,1); iaChan(iboo) = ijunk;
  % iboo = iboo + 1; ijunk = find(h.vchan >= 1040.083,1); iaChan(iboo) = ijunk;
  % iboo = iboo + 1; ijunk = find(h.vchan >= 1231.300,1); iaChan(iboo) = ijunk;
  % iboo = iboo + 1; ijunk = find(h.vchan >= 1419.100,1); iaChan(iboo) = ijunk;
  % iboo = iboo + 1; ijunk = find(h.vchan >= 1519.070,1); iaChan(iboo) = ijunk;
  % iboo = iboo + 1; ijunk = find(h.vchan >= 1598.490,1); iaChan(iboo) = ijunk;

  iboo = iboo + 1; ijunk = find(f_ind >= 0667.019,1); iaChan(iboo) = ijunk;
  iboo = iboo + 1; ijunk = find(f_ind >= 0681.457,1); iaChan(iboo) = ijunk;
  iboo = iboo + 1; ijunk = find(f_ind >= 0704.436,1); iaChan(iboo) = ijunk;
  iboo = iboo + 1; ijunk = find(f_ind >= 0723.029,1); iaChan(iboo) = ijunk;
  iboo = iboo + 1; ijunk = find(f_ind >= 0801.099,1); iaChan(iboo) = ijunk;
  iboo = iboo + 1; ijunk = find(f_ind >= 0900.000,1); iaChan(iboo) = ijunk;
  iboo = iboo + 1; ijunk = find(f_ind >= 0960.000,1); iaChan(iboo) = ijunk;
  iboo = iboo + 1; ijunk = find(f_ind >= 1040.083,1); iaChan(iboo) = ijunk;
  iboo = iboo + 1; ijunk = find(f_ind >= 1231.300,1); iaChan(iboo) = ijunk;
  iboo = iboo + 1; ijunk = find(f_ind >= 1419.100,1); iaChan(iboo) = ijunk;
  iboo = iboo + 1; ijunk = find(f_ind >= 1519.070,1); iaChan(iboo) = ijunk;
  iboo = iboo + 1; ijunk = find(f_ind >= 1598.490,1); iaChan(iboo) = ijunk;

  figure(5); plot(2002+daysSince2002A/365,junk(iaChan,:)); plotaxis2;title('Cosine Avg Anom at some channels');   xlim([min(2002+daysSince2002A/365) max(2002+daysSince2002A/365)]); 
  figure(5); clf; for ii = 1 : length(iaChan); plot(2002+daysSince2002A/365,smooth(junk(iaChan(ii),:),3),'linewidth',2); hold on; end; hold off
    plotaxis2; hl = legend(num2str(f_ind(iaChan)),'location','best','fontsize',8);

  figure(5); clf; baboo = find(f_ind(iaChan) <= 802); for ii = 1 : length(baboo); plot(2002+daysSince2002A/365,smooth(junk(iaChan(baboo(ii)),:),3),'linewidth',2); hold on; end; hold off
    plotaxis2; hl = legend(num2str(f_ind(iaChan(baboo))),'location','best','fontsize',8); title('Temperature Sounding');
  figure(6); clf; baboo = [5 6 7 9]; for ii = 1 : length(baboo); plot(2002+daysSince2002A/365,smooth(junk(iaChan(baboo(ii)),:),3),'linewidth',2); hold on; end; hold off
    plotaxis2; hl = legend(num2str(f_ind(iaChan(baboo))),'location','best','fontsize',8); title('Window Channels');
  figure(7); clf; baboo = find(f_ind(iaChan) > 1400); for ii = 1 : length(baboo); plot(2002+daysSince2002A/365,smooth(junk(iaChan(baboo(ii)),:),5),'linewidth',2); hold on; end; hold off
    plotaxis2; hl = legend(num2str(f_ind(iaChan(baboo))),'location','best','fontsize',8); title('WV Sounding');
  figure(8); clf; baboo = find(f_ind(iaChan) <= 802); for ii = 1 : length(baboo); plot(2002+daysSince2002A/365,smooth(junk(iaChan(baboo(ii)),:),3),'linewidth',2); hold on; end; hold off
    plotaxis2; hl = legend(num2str(f_ind(iaChan(baboo))),'location','best','fontsize',8); title('Temperature Sounding'); xlim([2020 2025])
  figure(9); clf; baboo = [5 6 7 9]; for ii = 1 : length(baboo); plot(2002+daysSince2002A/365,smooth(junk(iaChan(baboo(ii)),:),3),'linewidth',2); hold on; end; hold off
    plotaxis2; hl = legend(num2str(f_ind(iaChan(baboo))),'location','best','fontsize',8); title('Window Channels'); xlim([2020 2025])
  figure(10); clf; baboo = find(f_ind(iaChan) > 1400); for ii = 1 : length(baboo); plot(2002+daysSince2002A/365,smooth(junk(iaChan(baboo(ii)),:),5),'linewidth',2); hold on; end; hold off
    plotaxis2; hl = legend(num2str(f_ind(iaChan(baboo))),'location','best','fontsize',8); title('WV Sounding'); xlim([2020 2025])

  for ii = 1 : length(ind)
    P = polyfit(daysSince2002A,junk(ii,:),1);
    quicktrend(ii) = P(1)*365;
  end
  figure(11); clf; plot(f_ind(ind),quicktrend); xlim([640 1640]); ylim([-1 +1]/10); ylabel('BT trend from Cosine Avg Anom'); title(num2str(iCnt)); plotaxis2;
  figure(12); clf; plot(f_ind(ind),2*nanmean(junk,2)/iNumYears,'b',f_ind(ind),quicktrend,'r'); 
    xlim([640 1640]); ylim([-1 +1]/10); plotaxis2; legend('Cosine Avg Anom/iNumYears/2','BT trend from Cosine Avg Anom','location','best','fontsize',10); 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%{
modis_ceres_era5_anoms

do_ceres_vs_umbc_anomalies_zonalavg

look_for_anomalous_UTLS_WV_zonalavg
%}

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if iDorA == +1
  yy = yyD; 
  mm = mmD; 
  dd = ddD; 
  hh = hhD; 
  rtime = rtimeD;
  fout = ['anomalyD_zonalavg_globalavg_and_' num2str(length(newLatGrid)-1) '_averages_timeseries_Q' num2str(iQuant,'%02d') '_numyears_' num2str(iNumYears,'%6.2f') '_iNumAnomTimeSteps_' num2str(iNumAnomTimeSteps) ];
else
  yy = yyA; 
  mm = mmA; 
  dd = ddA; 
  hh = hhA; 
  rtime = rtimeA;
  fout = ['anomalyA_zonalavg_globalavg_and_' num2str(length(newLatGrid)-1) '_averages_timeseries_Q' num2str(iQuant,'%02d') '_numyears_' num2str(iNumYears,'%6.2f') '_iNumAnomTimeSteps_' num2str(iNumAnomTimeSteps) ];
end
if iQAX == 3
  fout = [fout '.mat'];                       %% orig, iQAX = 3
else
  fout = [fout '_iQAX_' num2str(iQAX) '.mat']; %% new
end
comment = 'see driver_put_together_QuantileChoose_anomalies_zonalavg.m --> stand_alone_make_globalavg_and_64_average_anomalies_zonalavg.m';
saver = ['save -v7.3 ' fout ' btavgAnomFinal yy mm dd hh rtime comment usethese newLatGrid anomavg'];

error('now do the saving .....')
iSave = -1; 
iSave = input('save so that can process anomalies with clust_run_retrieval_setlatbin_AIRS_loop_lonbin.m    -1/+1  : ');
if iSave > 0
  eval(saver);
  fprintf(1,'saving to %s \n',fout)
  lser = ['! ls -lth ' fout]; eval(lser)  
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

