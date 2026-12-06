%{
I think this might be better
  /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/clust_zonalavg_fits_quantiles.m
Compare output of this code 
    (driver_put_together_QuantileChoose_anomalies_zonalavg.m) 
   /home/sergio/nogit/JUNK/TILES_saveresults/ANOMS_RAW/anomaly_iQAX_3_zonalavg_ALL_Q03_numyears_24.00_iNumAnomTimeSteps_548_D.mat
against output of 
    (/home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/clust_zonalavg_fits_quantiles.m) eg
  /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/DATAObsStats_StartSept2002_CORRECT_LatLon/LatBin01/trendsNanomalies_zonalavg_fits_quantiles_LatBin01_timesetps_001_548_V1.mat
%}

disp('WARNING see /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/clust_zonalavg_fits_quantiles.m')
%error('WARNING see /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/clust_zonalavg_fits_quantiles.m')
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

addpath0

% addpath /home/sergio/MATLABCODE/COLORMAP
% addpath /home/sergio/MATLABCODE
% addpath /asl/matlib/h4tools
% addpath /asl/matlib/rtptools

disp('WARNING this only allows timeseries of zonal averages!!!!!!!!')
disp('eg   latbin 32 or latbin 23-45')
disp('so cannot do eg timeseries of tile 2345 only')
disp('see eg driver_put_together_QuantileChoose_anomalies.m for that')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% https://www.arm.gov/publications/proceedings/conf05/extended_abs/mlawer_ej.pdf
RRTM_bands0 = [10 250 500 630 700 820 980 1080 1180 1390 1480 1800 2080 2250 2380 2600 3000];
wx = 10:1:3000; rx = ttorad(wx,300); 
fluxx = trapz(wx,rx)/1000;
for ii = 2 : length(RRTM_bands0)
  junk = find(wx > RRTM_bands0(ii-1) & wx <= RRTM_bands0(ii));
  fluxx(ii) = trapz(wx(junk),rx(junk))/1000;
end

RRTM_bands = RRTM_bands0(4:end);

dirCode = '/home/sergio/MATLABCODE/oem_pkg_run_sergio_AuxJacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/';
dirData = '/home/sergio/MATLABCODE/oem_pkg_run_sergio_AuxJacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/DATAObsStats_StartSept2002_CORRECT_LatLon/';

dirCode = '/home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/';
dirData = '/home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/DATAObsStats_StartSept2002_CORRECT_LatLon/';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

disp('see /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/driver_bt1231_timeseries_YY0MM0DD0_YYEMMEDDE_0001_4608.m')
disp('ls -lt /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/driver_bt1231_timeseries_YY0MM0DD0_YYEMMEDDE_0001_4608.m')
disp('-rw-rw-r-- 1 sergio pi_sergio 7221 Sep  3 13:24 /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/driver_bt1231_timeseries_YY0MM0DD0_YYEMMEDDE_0001_4608.m')

disp('see Mitchell_Goldberg-Dissertation.pdf for list of chans : wget https://aosc.umd.edu/sites/default/files/dissertations-theses/Mitchell%20Goldberg-Dissertation.pdf')

  disp('Fig 5.8        667.766 cm-1       1 mb')
  disp('Fig 5.9        667.715 cm-1       2 mb')
  disp('Fig 5.9        667.270 cm-1      15 mb')
  disp('Fig 5.8        667.018 cm-1      25 mb')
  disp('Fig 4.4        681.457 cm-1      90 mb')
  disp('Fig 4.5        704.436 cm-1     350 mb')
  disp('Fig 4.6        723.029 cm-1     700 mb')
  disp('Fig 4.7        801.099 cm-1     850 mb')
  disp(' ')
  disp('Fig 4.8        1519.07 cm-1     315 mb')
  disp('Fig 4.9        1598.49 cm-1     490 mb  MidTropWV')
  disp('Fig 5.10       1519.07 cm-1     315 mb  UTWV')
  disp('Fig 5.1        1520.87 cm-1     315 mb???')
  disp(' ')
  disp('Fig 5.4        1040.03 cm-1     80 mb???')
  disp(' ')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

disp('Look at /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/clust_tile_anomalies_quantiles.m')
disp('Look at /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/clust_tile_anomalies_quantiles.m')
disp('Look at /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/clust_tile_anomalies_quantiles.m')

disp('Look at /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/clust_zonalavg_fits_quantiles.m')
disp('Look at /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/clust_zonalavg_fits_quantiles.m')
disp('Look at /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/clust_zonalavg_fits_quantiles.m')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

load h2645structure.mat

iNumYears = 20;    iNumAnomTimeSteps = 454; % 365/16 = 22.8125; floor(iNumYears*22.8125 - 2) = 454!!!! (about 23 timesteps/year, 2 are missing because of missing AIRS data)
iNumYears = 21.75; iNumAnomTimeSteps = 496; % 365/16 = 22.8125; floor(iNumYears*22.8125 - 2) = 498!!!! (about 23 timesteps/year, 2 are missing because of missing AIRS data)
iNumYears = 22;    iNumAnomTimeSteps = 500; % 365/16 = 22.8125; floor(iNumYears*22.8125 - 2) = 500!!!! (about 23 timesteps/year, 2 are missing because of missing AIRS data)
iNumYears = 23;    iNumAnomTimeSteps = 525; % 365/16 = 22.8125; floor(iNumYears*22.8125 - 2) = 527!!!! (about 23 timesteps/year, 2 are missing because of missing AIRS data)
iNumYears = 24;    iNumAnomTimeSteps = 548; % 365/16 = 22.8125; floor(iNumYears*22.8125 - 2) = 548!!!! (about 23 timesteps/year, 2 are missing because of missing AIRS data)

iQAX = input('Enyter iQAX [1,3,4] 3=default : ');
if length(iQAX) == 0
  iQAX = 3;
end

iClrorCld = +1;
iClrorCld = -1;

iCnt = 0;
for jj = 1 : 64
  fprintf(1,'latbin %2i of 64 \n',jj);
  for ii = 1 : 72
    iCnt = iCnt + 1;
    if iNumYears == 20
      fname = ['LatBin' num2str(jj,'%02d') '/LonBin' num2str(ii,'%02d') '/iQAX_' num2str(iQAX) '_fits_LonBin' num2str(ii,'%02d') '_LatBin' num2str(jj,'%02d')];
      fname = [dirData fname '_V1_200200090001_202200080031_Anomaly_TimeStepsX457.mat'];
    elseif iNumYears == 21.75
      fname = ['LatBin' num2str(jj,'%02d') '/LonBin' num2str(ii,'%02d') '/iQAX_' num2str(iQAX) '_fits_LonBin' num2str(ii,'%02d') '_LatBin' num2str(jj,'%02d')];
      fname = [dirData fname '_V1_Anomaly_TimeSteps498.mat'];
    elseif iNumYears == 22
      fname = ['LatBin' num2str(jj,'%02d') '/LonBin' num2str(ii,'%02d') '/iQAX_' num2str(iQAX) '_fits_LonBin' num2str(ii,'%02d') '_LatBin' num2str(jj,'%02d')];
      fname = [dirData fname '_V1_Anomaly_TimeSteps502.mat'];
    elseif iNumYears == 23
      fname = ['LatBin' num2str(jj,'%02d') '/LonBin' num2str(ii,'%02d') '/iQAX_' num2str(iQAX) '_fits_LonBin' num2str(ii,'%02d') '_LatBin' num2str(jj,'%02d')];
      fname = [dirData fname '_V1_Anomaly_TimeSteps525.mat'];
    elseif iNumYears == 24
      fname = ['LatBin' num2str(jj,'%02d') '/LonBin' num2str(ii,'%02d') '/iQAX_' num2str(iQAX) '_fits_LonBin' num2str(ii,'%02d') '_LatBin' num2str(jj,'%02d')];
      fname = [dirData fname '_V1_Anomaly_TimeSteps548.mat'];
    else
      error('unknown iNumYears')
    end
    iaFound(iCnt) = 0;   
    if exist(fname)
      iaFound(iCnt) = +1;
    end
  end
end
fprintf(1,'found %4i of 4608 anomaly files that look like %s \n',sum(iaFound),fname);
disp(' ')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% iHuge = -1;  %% one channel only
% iHuge = +1;  %% all channels
% iHuge = +2;  %% f < 1620 cm-1 LW and MW only
% iHuge = +3;  %% 400 good QA channels
% iHuge = input('Enter (-1/default) save one channel, all tiles, all timesteps or (+1) save all channels, all tiles, all timesteps (huge memory) or (+2) save f < 1650 cm-1, all timesteps (+3) 450 good channels : ');
% if length(iHuge) == 0
%   iHuge = -1;
% end
iHuge = +1; %% all channels, only allowed option here

do_XX_YY_from_X_Y

%if iHuge > 0
%  iDorA = input('+1 Desc/default or -1 Asc : ');
%  if length(iDorA) == 0
%    iDorA = +1;
%  end
%end 
iDorA = 0; %% both day and night

iaFound = zeros(size(iaFound));

iNumAnomTimeStepsXYZ = iNumAnomTimeSteps - 2;
fprintf(1,'iNumAnomTimeSteps = %3i setting iNumAnomTimeStepsXYZ = %3i ---check this, may be wrong pre-declarations!!!! \n',iNumAnomTimeSteps,iNumAnomTimeStepsXYZ)

%% cos64lat = cos(reshape(YY,4608,1)*pi/180)*ones(1,iNumAnomTimeStepsXYZ);
coslat = cos(reshape(YY,4608,1)*pi/180)*ones(1,iNumAnomTimeStepsXYZ);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if iHuge == +1
  disp('wow : lotsa lotsa memory! making the btanom and fluxanom .... 48 G')
  if iDorA > 0
    btanomD   = nan(2645,iNumAnomTimeStepsXYZ,64); %% too much memory!
    fluxanomD = nan(64,iNumAnomTimeStepsXYZ,length(RRTM_bands));
  elseif iDorA < 0
    btanomA   = nan(2645,iNumAnomTimeStepsXYZ,64); %% too much memory!
    fluxanomA = nan(64,iNumAnomTimeStepsXYZ,length(RRTM_bands));
  else
    btanomD   = nan(2645,iNumAnomTimeStepsXYZ,64); %% too much memory!
    fluxanomD = nan(64,iNumAnomTimeStepsXYZ,length(RRTM_bands));
    btanomA   = nan(2645,iNumAnomTimeStepsXYZ,64); %% too much memory!
    fluxanomA = nan(64,iNumAnomTimeStepsXYZ,length(RRTM_bands));
  end
  monitor_memory_whos
  ind = 1 : 2645;
else
  error('only accept iHuge == +1 here')
end

bt1231_D = nan(1,64);
bt1231_A = nan(1,64);
btChID_D = nan(1,64);
btChID_A = nan(1,64);

disp('reading in anomalies')

iCnt = 0;
iQuant = 3;
iQuant = 5;
iQuant = input('Enter quantile : 1 .. 5 (03 is deafult) : ');
if length(iQuant) == 0
  iQuant = 3;
end

iChIX  = 0213;  %% 0704 cm-1     find(h.vchan >= 0704,1)
iChIX  = 1145;  %% 1040 cm-1     find(h.vchan >= 1040,1)
iChIX  = 2025;  %% 1519 cm-1     find(h.vchan >= 1519,1)
iChIX  = 1520;  %% 1231 cm-1     find(h.vchan >= 1231,1)
iChIX  = 1511;  %% 1226.82 cm-1  find(h.vchan >= 1226.65,1)
iChIX  = 1861;  %% 1419 cm-1     find(h.vchan >= 1419,1)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

iChID = iChIX;
iChIA = iChIX;

%% fname = '/home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/DATAObsStats_StartSept2002_CORRECT_LatLon/LatBin64/LonBin72/iQAX_3_fits_LonBin72_LatBin64_V1_200200090001_202200080031_Anomaly_TimeStepsX457.mat'
%% Look at /home/sergio/git/oem_climate_jacs/TILES_TILES_TILES_MakeAvgCldProfs2002_2020/Code_for_TileTrends/clust_tile_anomalies_quantiles.m
%%   which loads in   fn_summary = sprintf('../DATAObsStats_StartSept2002_CORRECT_LatLon/LatBin%1$02d/LonBin%2$02d/iQAX_3_summarystats_LatBin%1$02d_LonBin%2$02d_timesetps_001_%3$03d_V1.mat',lati,loni,i16daysSteps);

f2645 = instr_chans2645;
f2645 = h.vchan;

fprintf(1,'iChIX = 1520 and %04i  --> %8.3f    %8.3f cm-1 \n',iChIX,f2645(1520),f2645(iChIX))

%% this is irrelevant if using ALL channels of f < 620 cm-1 ... but is needed in case using only 480 great channels;
%% this is irrelevant if using ALL channels of f < 620 cm-1 ... but is needed in case using only 480 great channels;
%% this is irrelevant if using ALL channels of f < 620 cm-1 ... but is needed in case using only 480 great channels;
i1231 = find(ind == 1520);
iXCh  = find(ind == iChIX);
f_ind = f2645(ind);
fprintf(1,'f2645(1520)  --> h.vchan(i1231)     : %8.6f %8.6f \n',f2645(1520),h.vchan(ind(i1231)))
fprintf(1,'f2645(iChIX) --> h.vchan(ind(iXCh)) : %8.6f %8.6f \n',f2645(iChIX),h.vchan(ind(iXCh)))
%% this is irrelevant if using ALL channels of f < 620 cm-1 ... but is needed in case using only 480 great channels;
%% this is irrelevant if using ALL channels of f < 620 cm-1 ... but is needed in case using only 480 great channels;
%% this is irrelevant if using ALL channels of f < 620 cm-1 ... but is needed in case using only 480 great channels;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for jj = 1 : 64
  fprintf(1,' \n latbin %2i of 64  will loop over 72 lonbins .... \n',jj);
  figure(1); clf; plot(bt1231_D'); title('BT 1231 desc'); 
  figure(2); clf; plot(btChID_D'); title('BT ChID desc'); 
  datime = 2002.75 + (1:iNumAnomTimeStepsXYZ)*16/365;

  if iDorA == +1
    figure(3); clf; junkjunk = squeeze(btanomD(i1231,:,:))';  pcolor(datime,1:64,junkjunk); shading interp; colormap(usa2); colorbar; caxis([-1 +1]*5); title('BT 1231 anom D');
    figure(4); clf; junkjunk = squeeze(btanomD(iXCh,:,:))';   pcolor(datime,1:64,junkjunk); shading interp; colormap(usa2); colorbar; caxis([-1 +1]*5); title('BT ChID anom D');
  elseif iDorA == -1 
    figure(3); clf; junkjunk = squeeze(btanomA(i1231,:,:))';  pcolor(datime,1:64,junkjunk); shading interp; colormap(usa2); colorbar; caxis([-1 +1]*5); title('BT 1231 anom A');
    figure(4); clf; junkjunk = squeeze(btanomA(iXCh,:,:))';   pcolor(datime,1:64,junkjunk); shading interp; colormap(usa2); colorbar; caxis([-1 +1]*5); title('BT ChID anom A');
  else
    figure(3); clf; junkjunk = squeeze(btanomD(i1231,:,:))';  pcolor(datime,1:64,junkjunk); shading interp; colormap(usa2); colorbar; caxis([-1 +1]*5); title('BT 1231 anom D');
    figure(4); clf; junkjunk = squeeze(btanomD(iXCh,:,:))';   pcolor(datime,1:64,junkjunk); shading interp; colormap(usa2); colorbar; caxis([-1 +1]*5); title('BT ChID anom D');
    figure(5); clf; junkjunk = squeeze(btanomA(i1231,:,:))';  pcolor(datime,1:64,junkjunk); shading interp; colormap(usa2); colorbar; caxis([-1 +1]*5); title('BT 1231 anom A');
    figure(6); clf; junkjunk = squeeze(btanomA(iXCh,:,:))';   pcolor(datime,1:64,junkjunk); shading interp; colormap(usa2); colorbar; caxis([-1 +1]*5); title('BT ChID anom A');
  end
  pause(0.1) 
  for ii = 1 : 72
    if mod(ii,10) == 0 
      fprintf(1,'+')
    else
      fprintf(1,'.')
    end
    iCnt = iCnt + 1;
    if iNumYears == 20
      fname = ['LatBin' num2str(jj,'%02d') '/LonBin' num2str(ii,'%02d') '/iQAX_' num2str(iQAX) '_fits_LonBin' num2str(ii,'%02d') '_LatBin' num2str(jj,'%02d')];
      fname = [dirData fname '_V1_200200090001_202200080031_Anomaly_TimeStepsX457.mat'];
    elseif iNumYears == 21.75
      fname = ['LatBin' num2str(jj,'%02d') '/LonBin' num2str(ii,'%02d') '/iQAX_' num2str(iQAX) '_fits_LonBin' num2str(ii,'%02d') '_LatBin' num2str(jj,'%02d')];
      fname = [dirData fname '_V1_Anomaly_TimeSteps498.mat'];
    elseif iNumYears == 22
      fname = ['LatBin' num2str(jj,'%02d') '/LonBin' num2str(ii,'%02d') '/iQAX_' num2str(iQAX) '_fits_LonBin' num2str(ii,'%02d') '_LatBin' num2str(jj,'%02d')];
      fname = [dirData fname '_V1_Anomaly_TimeSteps502.mat'];
    elseif iNumYears == 23
      fname = ['LatBin' num2str(jj,'%02d') '/LonBin' num2str(ii,'%02d') '/iQAX_' num2str(iQAX) '_fits_LonBin' num2str(ii,'%02d') '_LatBin' num2str(jj,'%02d')];
      fname = [dirData fname '_V1_Anomaly_TimeSteps525.mat'];      
    elseif iNumYears == 24
      fname = ['LatBin' num2str(jj,'%02d') '/LonBin' num2str(ii,'%02d') '/iQAX_' num2str(iQAX) '_fits_LonBin' num2str(ii,'%02d') '_LatBin' num2str(jj,'%02d')];
      fname = [dirData fname '_V1_Anomaly_TimeSteps548.mat'];
    else
      error('unknown iNumYears')
    end
    iaFound(iCnt) = 0;   
    if exist(fname)
      iaFound(iCnt) = +1;
      a = load(fname,'bt_anom_desc','bt_desc','bt_anom_asc','bt_asc','rad_anom_asc','rad_anom_desc');
      junkD = a.bt_anom_desc;
      junkA = a.bt_anom_asc;
      junkradA = squeeze(a.rad_anom_asc(iQuant,:,:));   
      junkradD = squeeze(a.rad_anom_desc(iQuant,:,:));
      if iHuge == +1 | iHuge == +2 | iHuge == +3
        if iDorA > 0
          btanomD(:,:,jj) = squeeze(junkD(iQuant,ind,:))/72 + btanomD(:,:,jj);
          fluxanomD(jj,:,1) = trapz(h.vchan,junkradD)/1000/72 + fluxanomD(jj,:,1);  %% total
          for flfl = 1 : length(RRTM_bands)-1
            junk = find(h.vchan >= RRTM_bands(flfl) & h.vchan < RRTM_bands(flfl+1));
            fluxanomD(jj,:,flfl+1) = trapz(h.vchan(junk),junkradD(junk,:))/1000/72 + fluxanomD(jj,:,flfl+1);  %% rrtm components            
          end
        elseif iDorA < 0
          btanomA(:,:,jj) = squeeze(junkA(iQuant,ind,:))/72 + btanomA(:,:,jj);
          fluxanomA(jj,:,1) = trapz(h.vchan,junkradA)/1000/72 + fluxanomA(jj,:,1);  %% total
          for flfl = 1 : length(RRTM_bands)-1
            junk = find(h.vchan >= RRTM_bands(flfl) & h.vchan < RRTM_bands(flfl+1));
            fluxanomA(jj,:,flfl+1) = trapz(h.vchan(junk),junkradA(junk,:))/1000/72 + fluxanomA(jj,:,flfl+1);  %% rrtm components
          end
        elseif iDorA == 0
          btanomA(:,:,jj) = squeeze(junkA(iQuant,ind,:))/72 + btanomA(:,:,jj);
          fluxanomA(jj,:,1) = trapz(h.vchan,junkradA)/1000/72 + fluxanomA(jj,:,1);  %% total
          btanomD(:,:,jj) = squeeze(junkD(iQuant,ind,:))/72 + btanomD(:,:,jj);
          fluxanomD(jj,:,1) = trapz(h.vchan,junkradD)/1000/72 + fluxanomD(jj,:,1);  %% total
          for flfl = 1 : length(RRTM_bands)-1
            junk = find(h.vchan >= RRTM_bands(flfl) & h.vchan < RRTM_bands(flfl+1));
            fluxanomD(jj,:,flfl+1) = trapz(h.vchan(junk),junkradD(junk,:))/1000/72 + fluxanomD(jj,:,flfl+1);  %% rrtm components
            fluxanomA(jj,:,flfl+1) = trapz(h.vchan(junk),junkradA(junk,:))/1000/72 + fluxanomA(jj,:,flfl+1);  %% rrtm components
          end
          %% plot(1:500,squeeze(sum(fluxanomA(1,:,2:14),3)),'b.-',1:500,squeeze(fluxanomA(1,:,1)),'r',1:500,squeeze(fluxanomA(1,:,2:14)),'k')
          %% plot(RRTM_bands,squeeze(fluxanomD(1,500,1:14)),'ro-',RRTM_bands,squeeze(fluxanomA(1,500,1:14)),'bx-'); plotaxis2;  %% remember, the first one is the SUM!!!!!
          %% semilogy(RRTM_bands,abs(squeeze(fluxanomD(1,500,1:14))),'ro-',RRTM_bands,abs(squeeze(fluxanomA(1,500,1:14))),'bx-'); plotaxis2;
        end
      end
      bt1231_D(jj) = a.bt_desc(i1231,iQuant)/72 + bt1231_D(jj);
      btChID_D(jj) = a.bt_desc(iXCh,iQuant)/72  + btChID_D(jj);
      bt1231_A(jj) = a.bt_asc(i1231,iQuant)/72 + bt1231_A(jj);
      btChID_A(jj) = a.bt_asc(iXCh,iQuant)/72  + btChID_A(jj);
    end  %% iaFound
  end    %% loop ii
end      %% loop jj
fprintf(1,'\n');

figure(1); clf; plot(bt1231_D'); title('BT 1231 desc'); 
figure(2); clf; plot(btChID_D'); title('BT ChID desc'); 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if iDorA > 0
  btanomD = permute(btanomD,[3 1 2]);
  put_together_QuantileChoose_anomalies_plots_AND_save_D_zonalavg
elseif iDorA > 0
  btanomA = permute(btanomA,[3 1 2]);
  put_together_QuantileChoose_anomalies_plots_AND_save_A_zonalavg
else
  btanomD = permute(btanomD,[3 1 2]);
  btanomA = permute(btanomA,[3 1 2]);
  put_together_QuantileChoose_anomalies_plots_AND_save_D_zonalavg
  put_together_QuantileChoose_anomalies_plots_AND_save_A_zonalavg
end

disp('just load in the huge mat file with anomalies, and rerun make_globalavg_and_N_average_anomalies.m');  
disp('just load in the huge mat file with anomalies, and rerun make_globalavg_and_N_average_anomalies.m');  
disp('just load in the huge mat file with anomalies, and rerun make_globalavg_and_N_average_anomalies.m');  

yymm = yyA + (mmA-1)/12 + (ddA-1)/30/12;
figure(1); plot(yymm,squeeze(nanmean(fluxanomD,1)))
figure(1); plot(yymm,squeeze(nanmean(fluxanomD(:,:,1),1)))

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

show_fluxband_anomaly_timeseries

disp('technically from eg put_together_QuantileChoose_anomalies_plots_AND_save_D_zonalavg,m, all you need to doo is load in')
disp('       /home/sergio/nogit/JUNK/TILES_saveresults/ANOMS_RAW/anomaly_iQAX_3_zonalavg_ALL_Q03_numyears_23.00_iNumAnomTimeSteps_525_D.mat')
disp('and use btanomD AS IS  or run one of the below codes eg stand_alone_make_globalavg_and_N_average_anomalies_zonalavg')

error('gslkjglkgjlksj')

%{
>> whos btanomD yyD mmD ddD hhD rtimeD comment bt1231_D RRTM_bands fluxanomD ind f_ind
  Name               Size                      Bytes  Class     Attributes

  RRTM_bands         1x14                        112  double
  bt1231_D           1x64                        512  double
  btanomD           64x2645x523            708267520  double
  comment            1x67                        134  char
  ddD                1x523                      4184  double
  f_ind           2645x1                       10580  single
  fluxanomD         64x523x14                3748864  double
  hhD                1x523                      4184  double
  ind                1x2645                    21160  double
  mmD                1x523                      4184  double
  rtimeD             1x523                      4184  double
  yyD                1x523                      4184  double
%}

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

disp('this is the core averaging code')
disp('this is the core averaging code')
disp('this is the core averaging code')
disp('choose which     stand_alone_make_globalavg_and_*zonal*    you want to run :  ');
disp('can eg load /home/sergio/nogit/JUNK/TILES_saveresults/ANOMS_RAW/anomaly_iQAX_3_zonalavg_ALL_Q03_numyears_23.00_iNumAnomTimeSteps_525_D.mat;  === see put_together_QuantileChoose_anomalies_plots_AND_save_D_zonalavg above')
disp('  btanomD: [64x2645x523 double]')
disp('  f_ind           2645x1                       10580  single')
disp('  fluxanomD         64x523x14                3748864  double')
disp('  rtimeD             1x523                      4184  double')
disp('   64_average_anomalies_zonalavg, N_average_anomalies_zonalavg, tropics_N_zaverage_anomalies_zonal, TWP_and_N_average_anomalies_zonalavg')
error('nyuk')

iDoThis = -1;
if iHuge > 0 & iDoThis > 0
  iX = 1;
  if iX > 0
    %% iQuant = 3;
    
    stand_alone_make_globalavg_and_64_average_anomalies_zonalavg       %% global                       and 64 latbins, so you basically have to do all (64zonal+1global)*500timesteps = 32500 datapoints ugh!!! to see global, and then 64 zonal

    stand_alone_make_globalavg_and_N_average_anomalies_zonalavg        %% global                       and 28 latbins, so you basically have to do all (28zonal+1global)*500stimeteps = 14500 datapoints ugh!!! to see global, and then 28 zonal

    stand_alone_make_globalavg_tropics_N_zaverage_anomalies_zonal      %% global and tropics           and 01 latbins, so you can zip through (1global +1trop)*500stimesteps = 1000 datapoints and see how things look for global and tropical
    
    stand_alone_make_globalavg_TWP_and_N_average_anomalies_zonalavg    %% global and tropic_Lat36Lon36 and 01 latbins, so you can zip through (1global +1trop)*500timesteps = 1000 datapoints and see how things look for global and tropical

%{
No need for these since clust_run_retrieval_setlatbin_AIRS_loop_lonbin.m read in the info and reads in approproate ERA5 rtp file for the timesep, averages profiles, then calls SARTA to make jacs
    profiles_for_jac_stand_alone_make_globalavg_and_64_average_anomalies_zonalavg
    profiles_for_jac_stand_alone_make_globalavg_and_N_average_anomalies_zonalavg
    profiles_for_jac_stand_alone_make_globalavg_tropics_N_zaverage_anomalies_zonal
    profiles_for_jac_stand_alone_make_globalavg_TWP_and_N_average_anomalies_zonalavg

%}

  end
end

