if ~exist('pavgjunk')
  for iii = 1 : length(jacobian.wvjaclays_used)
    %iavg = jacobian.wvjaclays_used{iNumLay}-6;
    iavg = jacobian.wvjaclays_used{iii}-jacobian.wvjaclays_offset;
    pavgjunk(iii) = mean(plays(iavg));
  end
end
if length(pavgjunk) == iNumLay - 1
  pavgjunk = [pavgjunk 990];
end

bah = nanmean(reshape(rtime,iNumAnomTimeSteps,iNumAnomTiles),2);
[yyy,mmm,ddd] = tai2utcSergio(bah);
yymmx = yyy + (mmm-1)/12 + (ddd-1)/12/30;

figure(3);
  junk = reshape(results(:,6),iNumAnomTimeSteps,iNumAnomTiles);
  junk = junk(1:iix,iStartOffset:iNumAnomTiles);
  for ijunk = iStartOffset:iNumAnomTiles
    P = polyfit(yymmx(1:iix),junk(:,ijunk-1),1);
    junkSTtrend(ijunk-1) = P(1);
  end
  plot(rlat,junkSTtrend); plotaxis2; title('dST/dt');

figure(4)
  [mmjunk,nnjunk] = size(resultsT);
  junk = reshape(resultsT,iNumAnomTimeSteps,iNumAnomTiles,nnjunk);
  junk = squeeze(junk(1:iix,:,:));
  for ijunk = iStartOffset:iNumAnomTiles
    for ljunk = 1 : nnjunk 
      P = polyfit(yymmx(1:iix),squeeze(junk(:,ijunk-1,ljunk)),1);
      junkTtrend(ijunk-1,ljunk) = P(1);
    end
  end
  pcolor(rlat,1:nnjunk,junkTtrend'); title('dTz/dt'); colormap(usa2); set(gca ,'ydir','reverse'); shading interp; caxis([-1 +1]*0.15); colorbar
  pcolor(rlat,pavgjunk,junkTtrend'); title('dTz/dt'); colormap(usa2); set(gca ,'ydir','reverse'); shading interp; caxis([-1 +1]*0.15); colorbar

figure(5)
  [mmjunk,nnjunk] = size(resultsWV);
  junk = reshape(resultsWV,iNumAnomTimeSteps,iNumAnomTiles,nnjunk);
  junk = squeeze(junk(1:iix,:,:));
  for ijunk = iStartOffset:iNumAnomTiles
    for ljunk = 1 : nnjunk 
      P = polyfit(yymmx(1:iix),squeeze(junk(:,ijunk-1,ljunk)),1);
      junkWVtrend(ijunk-1,ljunk) = P(1);
    end
  end
  pcolor(rlat,1:nnjunk,junkWVtrend'); title('dWVfracz/dt'); colormap(usa2); set(gca ,'ydir','reverse'); shading interp; caxis([-1 +1]*0.15/10); colorbar
  pcolor(rlat,pavgjunk,junkWVtrend'); title('dWVfracz/dt'); colormap(usa2); set(gca ,'ydir','reverse'); shading interp; caxis([-1 +1]*0.15/10); colorbar
  pause(0.1)
