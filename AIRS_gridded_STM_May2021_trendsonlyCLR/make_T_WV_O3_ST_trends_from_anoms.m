clear trendTz trendWV trendO3

if ~exist('dtime')
  quick_dtime_for_anomalies
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

printarray(diff(dtime(1:10)),'diff(dtime(1:10)) is obviously about 16 days so dtime is in days')

iNumLay6 = 6;
waha = reshape(results,iNumAnomTimeSteps,iNumAnomTiles,6);
for jjunk = 1 : iNumAnomTiles  %% 1 = global avg, 2 : 29 = latins     or 1 = global avg, 2 = tropics, 3 : 30 = latins
  for ijunk = 1 : iNumLay6
    P = nanpolyfit(dtime,squeeze(waha(:,jjunk,ijunk)),1);
    trendScalar(jjunk,ijunk) = P(1)*365.25;
  end
end

waha = reshape(resultsT,iNumAnomTimeSteps,iNumAnomTiles,iNumLay);
for jjunk = 1 : iNumAnomTiles  %% 1 = global avg, 2 : 29 = latins
  for ijunk = 1 : iNumLay
    P = nanpolyfit(dtime,squeeze(waha(:,jjunk,ijunk)),1);
    trendTz(jjunk,ijunk) = P(1)*365.25;
  end
end

waha = reshape(resultsWV,iNumAnomTimeSteps,iNumAnomTiles,iNumLay);
for jjunk = 1 : iNumAnomTiles  %% 1 = global avg, 2 : 29 = latins
  for ijunk = 1 : iNumLay
    P = nanpolyfit(dtime,squeeze(waha(:,jjunk,ijunk)),1);
    trendWV(jjunk,ijunk) = P(1)*365.25;
  end
end

waha = reshape(resultsO3,iNumAnomTimeSteps,iNumAnomTiles,iNumLay);
for jjunk = 1 : iNumAnomTiles  %% 1 = global avg, 2 : 29 = latins
  for ijunk = 1 : iNumLay
    P = nanpolyfit(dtime,squeeze(waha(:,jjunk,ijunk)),1);
    trendO3(jjunk,ijunk) = P(1)*365.25;
  end
end

iFig = iFig + 1; figure(iFig); clf; 
  junkST = trendScalar(iStartOffset:iNumAnomTiles,6); 
  junk = setdiff(1:length(results),1:(iStartOffset-1)*iNumAnomTimeStepsXYZ);;
  junkBT1231 = reshape(spectral_deltan00(1520,junk),iNumAnomTimeStepsXYZ,length(junkST));
  for jjunk = 2 : iNumAnomTiles  %% 1 = global avg, 2 : 29 = latins     or 1 = global avg, 2 = tropics, 3 : 30 = latins
    P = nanpolyfit(dtime,junkBT1231(:,jjunk-1),1);
    trendjunk(jjunk-1) = P(1)*365.25;
  end
  plot(rlat,trendjunk,'b',rlat,junkST,'r'); title('(b) BT1231 (r) ST trends'); 
  plotaxis2; ylabel('dBT1231/dt and dSKT/dt [Kyr]'); xlabel('Latitude')

iFig = iFig + 1; figure(iFig); clf; junk = trendTz(iStartOffset:iNumAnomTiles,:); pcolor(rlat,pavg,junk'); 
  xlabel('Latitude'); ylabel('Pressure [mb]');
  shading interp;  colorbar; colormap(llsmap5); caxis([-1 +1]*0.15); title('UMBC T trends'); set(gca,'ydir','reverse'); ylim([10 1000]); set(gca,'yscale','log')

iFig = iFig + 1; figure(iFig); clf; junk = trendWV(iStartOffset:iNumAnomTiles,:); pcolor(rlat,pavg,junk'); 
  shading interp;  colorbar; colormap(llsmap5); caxis([-1 +1]*0.015); title('UMBC WV trends'); set(gca,'ydir','reverse'); ylim([10 1000])
  xlabel('Latitude'); ylabel('Pressure [mb]');

iFig = iFig + 1; figure(iFig); clf; junk = trendO3(iStartOffset:iNumAnomTiles,:); pcolor(rlat,pavg,junk'); 
  shading interp;  colorbar; colormap(llsmap5); caxis([-1 +1]*0.015); title('UMBC O3 trends'); set(gca,'ydir','reverse'); ylim([10 1000]); set(gca,'yscale','log')
  xlabel('Latitude'); ylabel('Pressure [mb]');

iFig = iFig + 1; figure(iFig); clf; 
  junkco2 = results(:,1);
  junkco2 = reshape(junkco2,iNumAnomTimeStepsXYZ,length(junkST)+1);
  pcolor(rlat,yymm,junkco2(:,iStartOffset:length(junkST)+1));; shading interp; colormap jet; colorbar; title('CO2')

  plot(yymm,junkco2(:,iStartOffset:length(junkST)+1));; title('CO2')
  for ijunk = 1 : length(junkST)+1
    smjunkco2(:,ijunk) = smooth(junkco2(:,ijunk),15);
  end
  plot(yymm,smjunkco2(:,iStartOffset:length(junkST)+1),'c',yymm,nanmean(smjunkco2(:,iStartOffset:length(junkST)+1),2),'r');; title('CO2')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

