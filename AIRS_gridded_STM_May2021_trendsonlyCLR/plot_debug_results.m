%disp('Hit return for next latitude'); pause
pause(0.1)

iNumYears = driver.iNumYears;
read_fileMean17years

print_cloud_params(hMean17years,pMean17years,driver.iibin); 

if ~isfield(pMean17years,'plays')
  pMean17years = make_rtp_plays(pMean17years);
end
pMean17yearsx = pMean17years;

junk = pMean17years.plays(1:101,driver.iibin);
for iii = 1 : driver.jacobian.numlays
  junk2 = driver.jacobian.wvjaclays_used{iii}-6;
  playsRET(iii) = mean(junk(junk2));
end

pMean17yearsx.stemp(iDebug) = pMean17years.stemp(iDebug) + driver.oem.finalrates(6);
junk = driver.oem.finalrates(driver.jacobian.ozone_i);
  njunk = pMean17years.nlevs(driver.iibin);
  junk2 = interp1(log10(playsRET(1:length(junk))),junk,log10(pMean17years.plays(1:njunk,driver.iibin)),[],'extrap');
  bad = find(isnan(junk2) | isinf(junk2)); junk2(bad) = 0;    
  pMean17yearsx.gas_3(1:njunk,driver.iibin) = pMean17years.gas_3(1:njunk,driver.iibin) .* (1+junk2);

junk = driver.oem.finalrates(driver.jacobian.temp_i);
  njunk = pMean17years.nlevs(driver.iibin);
  junk2 = interp1(log10(playsRET(1:length(junk))),junk,log10(pMean17years.plays(1:njunk,driver.iibin)),[],'extrap');
  bad = find(isnan(junk2) | isinf(junk2)); junk2(bad) = 0;    
  pMean17yearsx.ptemp(1:njunk,driver.iibin) = pMean17years.ptemp(1:njunk,driver.iibin) + junk2;

junk = driver.oem.finalrates(driver.jacobian.water_i);
  njunk = pMean17years.nlevs(driver.iibin);
  junk2 = interp1(log10(playsRET(1:length(junk))),junk,log10(pMean17years.plays(1:njunk,driver.iibin)),[],'extrap');
  bad = find(isnan(junk2) | isinf(junk2)); junk2(bad) = 0;    
  pMean17yearsx.gas_1(1:njunk,driver.iibin) = pMean17years.gas_1(1:njunk,driver.iibin) .* (1+junk2);
  semilogy(junk,playsRET(1:length(junk)),'b.-',junk2,pMean17years.plays(1:njunk,driver.iibin)); set(gca,'ydir','reverse');
  ylim([10 1050]); axx = axis; line([axx(1) axx(2)],[pMean17years.spres(driver.iibin) pMean17years.spres(driver.iibin)]);

mmw0 = mmwater_rtp(hMean17years,pMean17years);
mmwX = mmwater_rtp(hMean17years,pMean17yearsx);
fprintf(1,'d(percent mmw)/d(ST) = %8.6f percent mm/K \n',100*(mmwX(driver.iibin)-mmw0(driver.iibin))/mmw0(driver.iibin)/driver.oem.finalrates(6))

if topts.iNlays_retrieve >= 97
  %disp('ret to plot retrievals'); pause
  pause(1)
  plot_retrieval_latbins
else
  %disp('ret to plot retrievals'); pause
  pause(1)
  plot_retrieval_latbins_fewlays
end

figure(5); clf
plot(f,driver.oem.fitXcomponents); plotaxis2; 
if topts.dataset < 30 
  xlim([640 1640]); 
  xlabel('AIRS Wavenumber cm-1')
else
  xlabel('AMSU Frequency GHz')
end
title('Components of fit'); hl = legend('trace gases','ST','WV(z)','T(z)','O3(z)','location','best','fontsize',10);
% printarray([aux.pavg; driver.oem.xb(driver.jacobian.water_i)']','[p(water) xb(water)]')

figure(6); clf
if topts.dataset < 30 
  plot(f,driver.rateset.rates); 
  xlim([640 1640]); 
  xlabel('AIRS Wavenumber cm-1')
else
  plot(f,driver.rateset.rates,'.-'); 
  xlabel('AMSU Frequency GHz')
end
plotaxis2;     ylabel('dBT/dt [K/yr]')
