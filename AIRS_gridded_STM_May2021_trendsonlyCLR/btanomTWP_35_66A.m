a = load(fname,'yy_desc','mm_desc','dd_desc','hh_desc','rtime_desc');
yyD = a.yy_desc;
mmD = a.mm_desc;
ddD = a.dd_desc;
hhD = a.hh_desc;
rtimeD = a.rtime_desc;

a = load(fname,'yy_asc','mm_asc','dd_asc','hh_asc','rtime_asc');
yyA = a.yy_asc;
mmA = a.mm_asc;
ddA = a.dd_asc;
hhA = a.hh_asc;
rtimeA = a.rtime_asc;

comment = 'see driver_put_together_QuantileChoose_anomalies.m';
if iDorA > 0
  saver = ['save btanomTWP_35_66_Q' num2str(iQuant,'%02d') '_numyears_' num2str(ceil(iNumYears)) '_iNumAnomTimeSteps_' num2str(iNumAnomTimeSteps) '.mat'];
  saver = [saver ' btanomTWP_35_66D yyD mmD ddD hhD rtimeD comment iNumAnomTimeStepsXYZ iNumAnomTimeSteps'];
elseif iDorA < 0
  saver = ['save btanomTWP_35_66_Q' num2str(iQuant,'%02d') '_numyears_' num2str(ceil(iNumYears)) '_iNumAnomTimeSteps_' num2str(iNumAnomTimeSteps) '.mat'];
  saver = [saver ' btanomTWP_35_66A yyA mmA ddA hhA rtimeA comment iNumAnomTimeStepsXYZ iNumAnomTimeSteps'];
else
  saver = ['save btanomTWP_35_66_Q' num2str(iQuant,'%02d') '_numyears_' num2str(ceil(iNumYears)) '_iNumAnomTimeSteps_' num2str(iNumAnomTimeSteps) '.mat'];
  saver = [saver ' btanomTWP_35_66A btanomTWP_35_66D yyD mmD ddD hhD rtimeD comment iNumAnomTimeStepsXYZ iNumAnomTimeSteps'];
end
eval(saver)
ix1519 = find(f2645 >= 1519,1)
ix1558 = find(f2645 >= 1558,1)
ix1419 = find(f2645 >= 1419,1)
ix1231 = find(f2645 >= 1231,1)
yymmjunk = yyD + (mmD-1)/12 + (ddD-1)/12/30;
plot(yymmjunk,btanomTWP_35_66D([1520 1861],:)); legend('1231','1419');
plot(yymmjunk,smooth(btanomTWP_35_66D(1520,:),23),yymmjunk,smooth(btanomTWP_35_66D(1861,:),23),yymmjunk,smooth(btanomTWP_35_66D(2025,:),23)); plotaxis2; legend('1231','1419','1519');
plot(yymmjunk,smooth(btanomTWP_35_66D(1520,:),5),yymmjunk,smooth(btanomTWP_35_66D(1861,:),5),yymmjunk,smooth(btanomTWP_35_66D(2084,:),5),'linewidth',2); plotaxis2; legend('1231','1419','1558');

%mamoo = load('anomaly_tile_2515_timeseries_Q03.mat')
%mamoo.yymm = mamoo.yy + (mamoo.mm-1)/12 + (mamoo.dd-1)/12/30;
%plot(mamoo.yymm,smooth(mamoo.btavgAnomFinal(1520,:),5),mamoo.yymm,smooth(mamoo.btavgAnomFinal(1861,:),5),mamoo.yymm,smooth(mamoo.btavgAnomFinal(2084,:),5),'linewidth',2); plotaxis2; legend('1231','1419','1558');

%% this is HUGE
%  mazoo = load('/asl/s1/sergio/JUNK/anomaly_ALL_Q03.mat');
% sum(sum(squeeze(mazoo.btanom(iTWP-1,:,:))-mamoo.btavgAnomFinal))   %% iTWP = 2515, play with 2514 or 2516
% sum(sum(squeeze(mazoo.btanom(iTWP,:,:))-mamoo.btavgAnomFinal))
% sum(sum(squeeze(mazoo.btanom(iTWP-1,:,:))-mamoo.btavgAnomFinal))
% sum(sum(squeeze(mazoo.btanom(iTWP+1,:,:))-mamoo.btavgAnomFinal)) YAY

% wazoo = load('/asl/s1/sergio/AIRSPRODUCTS_JACOBIANS/TRP/wgtfcn_jac.mat');
% pcolor(wazoo.fout,1:97,wazoo.jout'); shading interp; xlim([640 1640])
%for pp = 1 : 2378
%  moo = find(
%eval(saver)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% very slow
% wah = squeeze(nanmean(btanomD,3));
% wah = wah(:,1520);
if iDorA >= 0
  wah = squeeze(btanomD(:,1520,:));
else  
  wah = squeeze(btanomA(:,1520,:));
end  
wah = nanmean(wah,2);
figure(5); pcolor(reshape(wah,72,64))
figure(5); pcolor(X,Y,reshape(wah,72,64)); shading interp; colorbar
cst = load('/home/sergio/MATLABCODE/PLOTTER/coast.mat');
hold on; plot(cst.long,cst.lat,'k'); hold off;
addpath /home/sergio/git/matlabcode/COLORMAP
colormap(usa2); caxis([-1 +1]*2);
title('BT1231 mean anom over 500 timesteps')

comment = 'see driver_put_together_QuantileChoose_anomalies.m --> btanomTWP_35_66A.m';
latSS = 01; latEE = 64;
latSS = 01; latEE = 35;
latSS = 36; latEE = 64;

for latbin = latSS : latEE
  fprintf(1,'latbin = %2i \n',latbin);
  ind = (latbin-1)*72 + (1:72);  
  if iDorA > 0
    saver = ['save ANOM64/btanomALL_D_' num2str(latbin,'%2i') '_Q' num2str(iQuant,'%02d') '_numyears_' num2str(ceil(iNumYears)) '_iNumAnomTimeSteps_' num2str(iNumAnomTimeSteps) '.mat'];
    saver = [saver ' btanomXD yyD mmD ddD hhD rtimeD comment iNumAnomTimeStepsXYZ iNumAnomTimeSteps ind'];
    btanomXD = squeeze(btanomD(ind,:,:));
  elseif iDorA < 0
    saver = ['save ANOM64/btanomALL_A_' num2str(latbin,'%2i') '_Q' num2str(iQuant,'%02d') '_numyears_' num2str(ceil(iNumYears)) '_iNumAnomTimeSteps_' num2str(iNumAnomTimeSteps) '.mat'];
    saver = [saver ' btanomXA yyA mmA ddA hhA rtimeA comment iNumAnomTimeStepsXYZ iNumAnomTimeSteps ind'];
    btanomXA = squeeze(btanomA(ind,:,:));    
  else
    saver = ['save ANOM64/btanomALL_AD_' num2str(latbin,'%2i') '_Q' num2str(iQuant,'%02d') '_numyears_' num2str(ceil(iNumYears)) '_iNumAnomTimeSteps_' num2str(iNumAnomTimeSteps) '.mat'];
    saver = [saver ' btanomXD btanomXA yyD mmD ddD hhD rtimeD comment iNumAnomTimeStepsXYZ iNumAnomTimeSteps ind'];
    btanomXD = squeeze(btanomD(ind,:,:));
    btanomXA = squeeze(btanomA(ind,:,:));        
  end
  eval(saver);
end

