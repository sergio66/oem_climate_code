reshape_btabgAnomFinal = reshape(data_anom.btavgAnomFinal,2645,iNumAnomTimeStepsXYZ,iNumAnomTiles);
for jjunk = 1 : iNumAnomTiles  %% 1 = global avg, 2 : 29 = latins
  for ijunk = 1 : length(f2645)
    P = nanpolyfit(dtime,squeeze(reshape_btabgAnomFinal(ijunk,:,jjunk)),1);
    trend_btabgAnomFinal(jjunk,ijunk) = P(1)*365.25;
  end
end
reshape_btabgAnomFinal_mean = squeeze(nanmean(reshape_btabgAnomFinal,2));
figure(1); 
  plot(f2645,reshape_btabgAnomFinal_mean(:,1)/10,f2645,trend_btabgAnomFinal(1,:))
  plotaxis2;
  legend('global mean anomaly/10','global mean trend','location','best');
  title('Note : ANOMALY = 10 * TREND \newline so adjust cov matrices if needed')
  disp('ret to continue'); pause;

junk_globalavg_rawdata = data_anom.btavgAnomFinal(:,1:iNumAnomTimeSteps);       %'Raw from data',
junk_globalavg_spectral_deltan00 = spectral_deltan00(:,1:iNumAnomTimeSteps);    %'after CO2/CH4/N2O removed'
for ii = 1 : 2645
  P = nanpolyfit(1:iNumAnomTimeSteps,junk_globalavg_rawdata(ii,:),1);
  trend_globalavg_raw(ii) = P(1)*365/16;
  P = nanpolyfit(1:iNumAnomTimeSteps,junk_globalavg_spectral_deltan00(ii,:),1);
  trend_globalavg(ii) = P(1)*365/16;
end

figure(2); clf; plot(f2645,trend_globalavg_raw,'b',f2645,trend_globalavg,'r'); title('Global Avg Quick dBT/dt'); plotaxis2; xlim([645 1620])
  hl = legend('Raw from data','after CO2/CH4/N2O removed','location','best','fontsize',10);

figure(3); clf; plot(f2645,trend_globalavg_raw*20,'b',f2645,trend_globalavg*20,'r',...
                      f2645,data_anom.btavgAnomFinal(:,1),f2645,data_anom.btavgAnomFinal(:,iNumAnomTimeSteps)); title('Global Avg Quick dBT/dt'); plotaxis2; xlim([645 1620])
  hl = legend('20 x (Raw data)','20 x (after CO2/CH4/N2O removed)','TimeStep 1','TimeStep Nyears','location','best','fontsize',10);

figure(4); clf; 
  plot(yymm,smooth(junk_globalavg_spectral_deltan00(i0723,:),23),'r.-',...
       yymm,smooth(junk_globalavg_spectral_deltan00(i0900,:),23),'gx-',...
       yymm,smooth(junk_globalavg_spectral_deltan00(i1305,:),23),'k.-',...
       yymm,smooth(junk_globalavg_spectral_deltan00(i1419,:),23),'bo-',...
       yymm,smooth(junk_globalavg_rawdata(i0723,:),23),'r--',...
       yymm,smooth(junk_globalavg_rawdata(i0900,:),23),'y--',...
       yymm,smooth(junk_globalavg_rawdata(i1305,:),23),'k--',...
       yymm,smooth(junk_globalavg_rawdata(i1419,:),23),'c--',...
       'linewidth',2)
plotaxis2; hl = legend('723 CO2 (700 mb)','900 Window','1305 CH4','1419 WV (300 mb)','location','best','fontsize',8); xlim([2002 2025]);
title('Fitted (obs-cal) data in thick \newline raw data in dashes')

figure(5); clf
  plot(yymm,save_cov_set.xb_trace(1:6,1:iNumAnomTimeSteps),'linewidth',2); hl = legend('CO2','N2O','CH4','CFC11','CFC12','ST','location','best');
  set(gca,'fontsize',10); title('xb(trace gas + ST)');
figure(5); clf
  plot(yymm,save_cov_set.xf_trace(1:6,1:iNumAnomTimeSteps),'linewidth',2); hl = legend('CO2','N2O','CH4','CFC11','CFC12','ST','location','best');
  set(gca,'fontsize',10); title('xfinal(trace gas + ST)');
figure(5); clf
  wah = save_cov_set.xf_trace(1:6,1:iNumAnomTimeSteps);
  plot(yymm,wah(1,:),'b',yymm,wah(2,:),'m',yymm,wah(3,:),'g',yymm,wah(4,:),'y',yymm,wah(5,:),'k',yymm,wah(6,:),'r','linewidth',2); hold on; 
  wah = save_cov_set.xb_trace(1:6,1:iNumAnomTimeSteps);
  plot(yymm,wah(1,:),'b--',yymm,wah(2,:),'m--',yymm,wah(3,:),'g--',yymm,wah(4,:),'y--',yymm,wah(5,:),'k--',yymm,wah(6,:),'r--','linewidth',2); hold on; 
  hl = legend('CO2','N2O','CH4','CFC11','CFC12','ST','location','best');
  set(gca,'fontsize',10); title('xb(trace gas + ST)');

figure(6); clf
  plot(yymm,save_cov_set.xb_wvz(:,1:iNumAnomTimeSteps),'linewidth',2); set(gca,'fontsize',10); title('xb(WV)');
figure(6); clf
  plot(yymm,save_cov_set.xb_tzz(:,1:iNumAnomTimeSteps),'linewidth',2); set(gca,'fontsize',10); title('xb(TZ)');
figure(6); clf
  plot(yymm,save_cov_set.xb_ozz(:,1:iNumAnomTimeSteps),'linewidth',2); set(gca,'fontsize',10); title('xb(OZ)');

figure(7); clf; 
  rates_global = rates(:,1:iNumAnomTimeSteps);
  fits_global  = fits(:,1:iNumAnomTimeSteps);
  plot(f2645,nanmean(rates_global'-fits_global'),f2645,nanmean(rates_global')); plotaxis2; xlim([645 1620])
    hl = legend('rates-fits','rates','location','best','fontsize',10); title('Global set')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
figure(8); clf;
rates_3D = reshape(rates,2645,iNumAnomTimeSteps,iNumAnomTiles);
rates_2D = squeeze(nanmean(rates_3D(:,:,iStartOffset : iNumAnomTiles),3));

fits_3D = reshape(fits,2645,iNumAnomTimeSteps,iNumAnomTiles);
fit_2D  = squeeze(nanmean(fits_3D(:,:,iStartOffset : iNumAnomTiles),3));

%  rates_2D      2645x523                11066680  double
%  rates_3D      2645x65x523            719334200  double
%% equivalent in driver_gather_gridded_anomaly_retrieval_results.m or in stand_alone_make_globalavg_and_64_average_anomalies_zonalavg.m
%{
%% window with stand_alone_make_globalavg_and_64_average_anomalies_zonalavg.m
  ijunk = find(f_ind >= 1231,1); pcolor(1:523,1:64,squeeze(btanomD(:,ijunk,:))); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
  ijunk = find(f_ind >= 1419,1); pcolor(1:523,1:64,squeeze(btanomD(:,ijunk,:))); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
  ijunk = find(f_ind >= 721,1);  pcolor(1:523,1:64,squeeze(btanomD(:,ijunk,:))); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
%% window with driver_gather_gridded_anomaly_retrieval_results.m
  ijunk = find(f2645 >= 1231,1); pcolor(1:523,1:64,squeeze(rates_3D(ijunk,:,2:65))); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
  ijunk = find(f2645 >= 1419,1); pcolor(1:523,1:64,squeeze(rates_3D(ijunk,:,2:65))); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
  ijunk = find(f2645 >= 721,1);  pcolor(1:523,1:64,squeeze(rates_3D(ijunk,:,2:65))); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*5);
%% equivalent in driver_gather_gridded_anomaly_retrieval_results.m or in stand_alone_make_globalavg_and_64_average_anomalies_zonalavg.m
%}
pcolor(f2645,mtime(1:length(dtime)),rates_2D'); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*3); xlim([645 1620]); title('TimeSeries of mean(3D anoms)')
ijunk = find(f2645 >= 0721.0,1); pcolor(mtime(1:length(dtime)),rlat,squeeze(rates_3D(ijunk,:, iStartOffset : iNumAnomTiles))'); shading interp; colorbar; colormap(usa2); title('TimeSeries of BT 0721'); caxis([-1 +1]*5)
ijunk = find(f2645 >= 1231.0,1); pcolor(mtime(1:length(dtime)),rlat,squeeze(rates_3D(ijunk,:, iStartOffset : iNumAnomTiles))'); shading interp; colorbar; colormap(usa2); title('TimeSeries of BT 1231'); caxis([-1 +1]*5)
ijunk = find(f2645 >= 1419.3,1); pcolor(mtime(1:length(dtime)),rlat,squeeze(rates_3D(ijunk,:, iStartOffset : iNumAnomTiles))'); shading interp; colorbar; colormap(usa2); title('TimeSeries of BT 1419'); caxis([-1 +1]*5)
plot(mtime(1:length(dtime)),squeeze(rates_3D(1520,:, iStartOffset : iNumAnomTiles)))

ijunk = find(f2645 >= 0721.0,1); 
ijunk = find(f2645 >= 1304.0,1); 
wunk = rates_3D(ijunk,:,iStartOffset : iNumAnomTiles); gunk = rates_3D(ijunk,:,iStartOffset : iNumAnomTiles) - fits_3D(ijunk,:,iStartOffset : iNumAnomTiles);
  pcolor(mtime(1:length(dtime)),rlat,squeeze(gunk)'); shading interp; colorbar; colormap(usa2); title('TimeSeries of BT 0721'); caxis([-1 +1]*5)

rates_global_sum = zeros(size(rates_global));
fits_global_sum  = zeros(size(rates_global));
for ii = iStartOffset : iNumAnomTiles
  ind = (1:iNumAnomTimeSteps) + (ii-1)*iNumAnomTimeSteps;
  coslat = cos(rlat(ii-iStartOffset+1)*pi/180);
  fprintf(1,'ii rlat(ii) cos(rlat) ind(1) ind(end) = %3i %8.6f %8.6f %6i %6i \n',ii,rlat(ii-iStartOffset+1),coslat,ind(1),ind(end));
  rates_global_sum = coslat * rates(:,ind) + rates_global_sum;
  fits_global_sum  = coslat * fits(:,ind) + fits_global_sum;
end
rates_global_sum = rates_global_sum/sum(cos(rlat*pi/180));
fits_global_sum = fits_global_sum/sum(cos(rlat*pi/180));
figure(8); clf
  plot(f2645,nanmean(rates_global_sum'-fits_global_sum'),f2645,nanmean(rates_global_sum')); plotaxis2; xlim([645 1620])
    hl = legend('rates-fits','rates','location','best','fontsize',10); title('Sum over latbins')
  
figure(9); clf
  plot(f2645,nanmean(rates_global'-rates_global_sum'),f2645,nanmean(rates_global')); plotaxis2; xlim([645 1620])
    hl = legend('rates- rates sum','rates','location','best','fontsize',10); title('Sum over latbins')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% disp('see Mitchell_Goldberg-Dissertation.pdf for list of chans : wget https://aosc.umd.edu/sites/default/files/dissertations-theses/Mitchell%20Goldberg-Dissertation.pdf')
% 
%   disp('Fig 5.8        667.766 cm-1       1 mb')
%   disp('Fig 5.9        667.715 cm-1       2 mb')
%   disp('Fig 5.9        667.270 cm-1      15 mb')
%   disp('Fig 5.8        667.018 cm-1      25 mb')
%   disp('Fig 4.4        681.457 cm-1      90 mb')
%   disp('Fig 4.5        704.436 cm-1     350 mb')
%   disp('Fig 4.6        723.029 cm-1     700 mb')
%   disp('Fig 4.7        801.099 cm-1     850 mb')
%   disp(' ')
%   disp('Fig 4.8        1519.07 cm-1     315 mb')
%   disp('Fig 4.9        1598.49 cm-1     490 mb  MidTropWV')
%   disp('Fig 5.10       1519.07 cm-1     315 mb  UTWV')
%   disp('Fig 5.1        1520.87 cm-1     315 mb???')
%   disp(' ')
%   disp('Fig 5.4        1040.03 cm-1     80 mb???')
%   disp(' ')

ratesTz_3D = reshape(resultsT,iNumAnomTimeSteps,iNumAnomTiles,length(pavg));
ratesWV_3D = reshape(resultsT,iNumAnomTimeSteps,iNumAnomTiles,length(pavg));
spectral_deltan00_3D = reshape(spectral_deltan00,2645,iNumAnomTimeSteps,iNumAnomTiles);

iPX = find(pavg >= 800,1);    iChan = find(f2645 >= 801,1); 
iPX = find(pavg >= 500,1);    iChan = find(f2645 >= 715,1);
iPX = find(pavg >= 100,1);    iChan = find(f2645 >= 681,1);
  junkTorQ = squeeze(ratesTz_3D(:,iStartOffset:iNumAnomTiles,iPX))'; junkBTraw = squeeze(rates_3D(iChan,:,iStartOffset:iNumAnomTiles))'; junkBT = squeeze(spectral_deltan00_3D(iChan,:,iStartOffset:iNumAnomTiles))';

iPX = find(pavg >= 300,1);    iChan = find(f2645 >= 1519,1);
iPX = find(pavg >= 800,1);    iChan = find(f2645 >= 1380,1);
  junkTorQ = squeeze(ratesWV_3D(:,iStartOffset:iNumAnomTiles,iPX))'; junkBTraw = squeeze(rates_3D(iChan,:,iStartOffset:iNumAnomTiles))'; junkBT = squeeze(spectral_deltan00_3D(iChan,:,iStartOffset:iNumAnomTiles))';
 
for ijunk = 1 : 64
  P = nanpolyfit(dtime,junkTorQ(ijunk,:),1);
  trend_junkTorQ(ijunk) = P(1)*365.25;
  P = nanpolyfit(dtime,junkBT(ijunk,:),1);
  trend_junkBT(ijunk) = P(1)*365.25;
  P = nanpolyfit(dtime,junkBTraw(ijunk,:),1);
  trend_junkBTraw(ijunk) = P(1)*365.25;
end
figure(10); clf; pcolor(mtime(1:length(dtime)),rlat,junkTorQ); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*2); title('QorT(x mb)')
figure(11); clf; pcolor(mtime(1:length(dtime)),rlat,junkBT); shading interp; colorbar; colormap(usa2); caxis([-1 +1]*2); title('BT(x mb)')
figure(12); plot(rlat,trend_junkBT,'b',rlat,trend_junkBTraw,'c',rlat,trend_junkTorQ,'r'); plotaxis2; legend('BT anom trend','BTraw anom trend','Q or T retrieval trend','location','best');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

bonk = find(yymm <= 2022.75);
for ll = 1 : iNumAnomTiles
  for ii = 1 : 2645
    P = nanpolyfit(dtime(1:iNumAnomTimeSteps),squeeze(rates_3D(ii,:,ll)),1);
    trend_btzonalraw(ll,ii) = P(1)*365.25;
    P = nanpolyfit(dtime(1:iNumAnomTimeSteps),squeeze(spectral_deltan00_3D(ii,:,ll)),1);
    trend_btzonal00(ll,ii) = P(1)*365.25;
    P = nanpolyfit(dtime(bonk),squeeze(rates_3D(ii,bonk,ll)),1);
    trend_20yrbtzonalraw(ll,ii) = P(1)*365.25;
    P = nanpolyfit(dtime(bonk),squeeze(spectral_deltan00_3D(ii,bonk,ll)),1);
    trend_20yrbtzonal00(ll,ii) = P(1)*365.25;
  end
end

figure(16); pcolor(f2645,rlat,trend_btzonalraw(2:iNumAnomTiles,:)); shading flat; colorbar; caxis([-1 +1]*0.1); xlim([645 1620]); colormap(usa2); title('Raw trends')
figure(17); pcolor(f2645,rlat,trend_btzonal00(2:iNumAnomTiles,:));  shading flat; colorbar; caxis([-1 +1]*0.1); xlim([645 1620]); colormap(usa2); title('Trends with CO2/CH4/N2O removed')
figure(14); pcolor(f2645,rlat,trend_20yrbtzonalraw(2:iNumAnomTiles,:)); shading flat; colorbar; caxis([-1 +1]*0.1); xlim([645 1620]); colormap(usa2); title('20 yr Raw trends')
figure(15); pcolor(f2645,rlat,trend_20yrbtzonal00(2:iNumAnomTiles,:));  shading flat; colorbar; caxis([-1 +1]*0.1); xlim([645 1620]); colormap(usa2); title('20 yr Trends with CO2/CH4/N2O removed')

actualtrends = load('iType_20_iQAX_3_convert_sergio_clearskygrid_obsonly_Q03.mat');
actualtrends = squeeze(nanmean(actualtrends.b_desc,1));
figure(18); pcolor(f2645,rlat,actualtrends); shading flat; colorbar; caxis([-1 +1]*0.1); xlim([645 1620]); colormap(usa2); title('Actual 23yr Raw trends')
figure(19); pcolor(f2645,rlat,actualtrends-trend_btzonalraw(2:iNumAnomTiles,:)); shading flat; colorbar; caxis([-1 +1]*0.1); xlim([645 1620]); colormap(usa2); title('Actual 23yr Raw trends - Raw trends')
