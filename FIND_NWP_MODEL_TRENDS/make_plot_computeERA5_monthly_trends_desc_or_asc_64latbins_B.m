%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ../AIRS_gridded_STM_May2021_trendsonlyCLR/statistical_significance_ludescherPNAS_lag1_functions.m
% also see strow_override_defaults_latbins_AIRS_fewlays.m
% if driver.i16daytimestep < 0
%   nc_cor = nc_rates(driver);
%   driver.rateset.unc_rates = driver.rateset.unc_rates.*nc_cor;    %% THIS IS AN ARRAY
%   %driver.rateset.unc_rates = driver.rateset.unc_rates *sqrt(1/8); %% this accounts for counting ....
% end
%
% where from nc_rates.m
%    nc = (1+lagcor_obs_anom(iibin,:))./(1-lagcor_obs_anom(iibin,:));
%    nc = sqrt(nc);
%    nc_cor = real(nc');

plays100 = load('/home/sergio/git/matlabcode/airslevels.dat');
plays100 = plevs2plays(plays100); plays100 = flipud(plays100(1:100));

figure(1); pcolor(rlat,plays100,trend64_ptemp); colormap(llsmap5); caxis([-1 +1]*0.15); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([1 1000]); title('dT(z)/dt')
figure(2); pcolor(rlat,plays100,trend64_ptemp_err); colormap(llsmap5); caxis([0 +1]*0.05); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([1 1000]); title('dT(z)/dt unc'); colormap(jet)
figure(3); pcolor(rlat,plays100,trend64_ptemp_lag); colormap(llsmap5); caxis([0.75 +1]*1.1); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([1 1000]); title('dT(z)/dt lag1'); colormap(jet)
nc_cor = real(sqrt((1+trend64_ptemp_lag)./(1-trend64_ptemp_lag)));
figure(4); pcolor(rlat,plays100,trend64_ptemp_err.*nc_cor); colormap(llsmap5); caxis([0 +1]*0.50); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([1 1000]); title('dT(z)/dt unc.*corr'); colormap(jet)

figure(1); pcolor(rlat,plays100,trend64_gas_1); colormap(llsmap5); caxis([-1 +1]*0.01); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([1 1000]); title('dWVfrac(z)/dt')
figure(2); pcolor(rlat,plays100,trend64_gas_1_err); colormap(llsmap5); caxis([0 +1]*0.001); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([1 1000]); title('dWVfrac(z)/dt unc'); colormap(jet)
figure(3); pcolor(rlat,plays100,trend64_gas_1_lag); colormap(llsmap5); caxis([0.75 +1]*1.1); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([1 1000]); title('dWVfrac(z)/dt lag1'); colormap(jet)
nc_cor = real(sqrt((1+trend64_gas_1_lag)./(1-trend64_gas_1_lag)));
figure(4); pcolor(rlat,plays100,trend64_gas_1_err.*nc_cor); colormap(llsmap5); caxis([0 +1]*0.010); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([1 1000]); title('dWVfrac(z)/dt unc.*corr'); colormap(jet)

figure(1); pcolor(rlat,plays100,trend64_RH); colormap(llsmap5); caxis([-1 +1]*0.5); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([1 1000]); title('dRH(z)/dt')
figure(2); pcolor(rlat,plays100,trend64_RH_err); colormap(llsmap5); caxis([0 +1]*0.1); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([1 1000]); title('dRH(z)/dt unc'); colormap(jet)
figure(3); pcolor(rlat,plays100,trend64_RH_lag); colormap(llsmap5); caxis([0.75 +1]*1.1); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([1 1000]); title('dRH(z)/dt lag1'); colormap(jet)
nc_cor = real(sqrt((1+trend64_RH_lag)./(1-trend64_RH_lag)));
figure(4); pcolor(rlat,plays100,trend64_RH_err.*nc_cor); colormap(llsmap5); caxis([0 +1]*1); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([1 1000]); title('dRH(z)/dt unc.*corr'); colormap(jet)

figure(1); pcolor(rlat,plays100,trend64_ptemp); colormap(llsmap5); caxis([-1 +1]*0.15); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([10 1000]); title('dT(z)/dt')
figure(2); pcolor(rlat,plays100,trend64_gas_1); colormap(llsmap5); caxis([-1 +1]*0.01); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([10 1000]); title('dWVfrac(z)/dt')
figure(3); pcolor(rlat,plays100,trend64_RH); colormap(llsmap5); caxis([-1 +1]*0.5); colorbar; shading interp; set(gca,'ydir','reverse'); set(gca,'yscale','log'); ylim([10 1000]); title('dRH(z)/dt')
