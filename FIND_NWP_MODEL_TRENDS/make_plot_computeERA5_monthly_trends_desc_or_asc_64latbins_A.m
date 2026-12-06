
yymm = 2002 + dayOFtime/365.25;
figure(1); clf
plot(yymm,smooth(nanmean(anom64_olr_clr,1),5),'b',yymm,smooth(nanmean(anom64_olr,1),5),'k',yymm,smooth(nanmean(anom64_stemp,1),5),'r','linewidth',2); 
  plotaxis2; hl = legend('OLR CLR','OLR','SKT'); xlabel('Time');

figure(2); clf
plot(rlat,smooth(nanmean(anom64_olr_clr,2),5),'b',rlat,smooth(nanmean(anom64_olr,2),5),'k',rlat,smooth(nanmean(anom64_stemp,2),5),'r','linewidth',2); 
  plotaxis2; hl = legend('OLR CLR','OLR','SKT'); xlabel('Latitude');

plevs = load('/home/sergio/MATLABCODE/airslevels.dat');
plays = flipud(meanvaluebin(plevs));

figure(3); clf
pcolor(yymm,1:100,squeeze(nanmean(anom64_ptemp,2))); shading interp; colorbar; caxis([-1 +1]*2); set(gca,'ydir','reverse'); title('mean T anomaly'); xlabel('Time'); ylabel('Layer')
pcolor(yymm,plays,squeeze(nanmean(anom64_ptemp,2))); shading interp; colorbar; caxis([-1 +1]*2); set(gca,'ydir','reverse'); title('mean T anomaly'); xlabel('Time'); ylabel('P [mb]')
  set(gca,'yscale','log'); ylim([10 1000])
colormap(usa2);

figure(4); clf
pcolor(yymm,1:100,squeeze(nanmean(anom64_gas_1,2))); shading interp; colorbar; caxis([-1 +1]*2/10); set(gca,'ydir','reverse'); title('mean fracWV anomaly'); xlabel('Time'); ylabel('Layer')
pcolor(yymm,plays,squeeze(nanmean(anom64_gas_1,2))); shading interp; colorbar; caxis([-1 +1]*2/10); set(gca,'ydir','reverse'); title('mean fracWV anomaly'); xlabel('Time'); ylabel('P [mb]')
  set(gca,'yscale','log'); ylim([10 1000])
colormap(usa2);

figure(5); clf
pcolor(yymm,1:100,squeeze(nanmean(anom64_RH,2))); shading interp; colorbar; caxis([-1 +1]*5); set(gca,'ydir','reverse'); title('mean RH anomaly'); xlabel('Time'); ylabel('Layer')
pcolor(yymm,plays,squeeze(nanmean(anom64_RH,2))); shading interp; colorbar; caxis([-1 +1]*5); set(gca,'ydir','reverse'); title('mean RH anomaly'); xlabel('Time'); ylabel('P [mb]')
  set(gca,'yscale','log'); ylim([10 1000])
colormap(usa2);

figure(6); pcolor(anom64_stemp); shading interp; colormap(usa2); caxis([-1 +1]*2); colorbar; title('SKT anom')
figure(7); pcolor(anom64_mmw);   shading interp; colormap(usa2); caxis([-1 +1]*2); colorbar; title('MMW anom')
