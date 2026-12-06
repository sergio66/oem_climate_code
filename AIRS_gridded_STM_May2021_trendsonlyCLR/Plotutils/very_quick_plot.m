%% see Plotutils/plot_one_latlonbin_fewlays.m
addpath /home/sergio/MATLABCODE
addpath /home/sergio/MATLABCODE/PLOTTER

plevs = load('/home/sergio/git/matlabcode/airslevels.dat');
pN = plevs(1:end-1)-plevs(2:end);
pD = log(plevs(1:end-1)./plevs(2:end));
plays = pN./pD;
plays = flipud(plays(1:100));

for iijunk = 1 : length(driver.jacobian.wvjaclays_used)
  junk = driver.jacobian.wvjaclays_used{iijunk}-5;
  playsRET(iijunk) = mean(plays(junk));
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear junk
for iijunk = 1
  junk.chanset(:,iijunk) = zeros(1,2645);

  g = driver.jacobian.chanset;
  junk.chanset(g,iijunk) = 1;
 
  junk.traceNstemp(:,iijunk) = driver.oem.finalrates(1:6);
  junk.wv_ret(:,iijunk)      = driver.oem.finalrates(driver.jacobian.water_i);
  junk.temp_ret(:,iijunk)    = driver.oem.finalrates(driver.jacobian.temp_i);
  junk.ozone_ret(:,iijunk)   = driver.oem.finalrates(driver.jacobian.ozone_i);

  junk.traceNstemp_sigs(:,iijunk) = driver.oem.finalsigs(1:6);
  junk.wv_ret_sigs(:,iijunk)      = driver.oem.finalsigs(driver.jacobian.water_i);
  junk.temp_ret_sigs(:,iijunk)    = driver.oem.finalsigs(driver.jacobian.temp_i);
  junk.ozone_ret_sigs(:,iijunk)   = driver.oem.finalsigs(driver.jacobian.ozone_i);

  junk.tz_ak40(iijunk,:,:) = driver.oem.ak_temp;
  junk.wv_ak40(iijunk,:,:) = driver.oem.ak_water;
  junk.o3_ak40(iijunk,:,:) = driver.oem.ak_ozone;

  junk.input_rates(:,iijunk) = driver.rateset.rates;
  junk.fit_to_rates(:,iijunk) = driver.oem.fit;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
figure(1); clf; plot(junk.wv_ret,playsRET,'linewidth',2); plotaxis2;
  set(gca,'ydir','reverse'); ylim([10 1000]); title('WV frac rate'); hl=legend('UMBC','ERA5','location','best');
figure(2); clf; semilogy(junk.temp_ret,playsRET,'linewidth',2);plotaxis2;
  set(gca,'ydir','reverse'); ylim([10 1000]); title('T(z) rate'); hl=legend('UMBC','ERA5','location','best');
if ~exist('f2645')
  f2645 = instr_chans2645;
end
figure(3); clf; plot(f2645,driver.rateset.rates,'b',f2645,driver.oem.fit,'r'); plotaxis2; legend('data','fit','location','best');
fprintf(1,'iibin = %4i UMBC CO2rate/stemprate  = %8.6f ppm/yr %8.6f K/yr  \n',driver.iibin,junk.traceNstemp([1 6],1))
clear junk
