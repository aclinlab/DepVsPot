% Modified by Andrew from Miesenbock lab version, Dec 2017
% changed y-axis so that each fly's trace will match the y-axis label
% so flies' movements now go from -0.5 to +0.5 instead of -1 to +1

%% Prepare traces for plotting

fb.data.Time(1,1)=0;
% Remove Discontinuities
[cXrd, badidxs] = removediscontinuities(fb.data.cX);
cXrd = 0.5*cXrd;

% Prepare for plotting on the same pair of axes
s=size(cXrd);
rows=s(1,1);
nflies=fb.nflies;

% this is so every fly can be plotted offset vertically by 1 rather than
% all on top of each other
stepper=1:nflies;
spacer=repmat(stepper,rows,1);

% reshape the digital outs into a 2d matrix to prepare them for plotting
digitalOuts2D = reshape(fb.digitalOuts,size(fb.digitalOuts,1),2*size(fb.digitalOuts,2),1);
outputlines=size(digitalOuts2D,2);
% halve the values so they fit in a space of 1
digitalOuts2D = 0.5*digitalOuts2D;
digitalOutsNames = reshape(fb.digitalOutsForEpochDef,2*size(fb.digitalOutsForEpochDef,1),1);

% how much space do you have to leave for the digital outs?
spaceForDigitalOuts = outputlines+1;

% prepare the cX data
cXForPlotting1a=plus(spacer, cXrd);
cXForPlotting1b=cXForPlotting1a;%plus(spaceForDigitalOuts, cXForPlotting1a);

% Prep EE data for plotting
EEspecial=0.5*fb.data.EE(:, 1:nflies);
EEforPlotting1a=plus(spacer, EEspecial);
EEforplotting1b=EEforPlotting1a;%plus(spaceForDigitalOuts, EEforPlotting1a);

% make the steppers for the digital outs
stepperCont=(-outputlines:-1);%1:outputlines;
spacerCont=repmat(stepperCont,rows,1);
controlOutsforPlot=plus(spacerCont,digitalOuts2D);

%-----------------------------------------------
%% Plot tracking data
%Put the figure at a particular place and size on the screen
scrsz = get(0,'ScreenSize');
fig1=figure;%('Position',[1 scrsz(4)/1.2 scrsz(3)/2.5 scrsz(4)/1.2]);

%plot the digital outs
plot(fb.data.Time, controlOutsforPlot);

%plot EE shock data
hold on;
plot(fb.data.Time, EEforplotting1b, 'Color',[0.8 0.8 0.8]);

%colorcode the line plots
%colorcode2=jet(nflies);

%plot tracking data
hold on;
plot(fb.data.Time, cXForPlotting1b);

%% annotate each fly's trace with the decisions in the before and after trials
endTime = fb.data.Time(end);
for lineidx=1:nflies
    bef=num2str(fbm.decsBefore(lineidx));
    aft=num2str(fbm.decsAfter(lineidx));
    change=num2str(fbm.decisionsChanges(lineidx));
	text(60,lineidx,bef)%,'BackgroundColor',[1 1 .6])
    text(double(endTime-120),lineidx,aft)%,'BackgroundColor',[1 1 .6])
    text(double(endTime-60),lineidx,change)%,'BackgroundColor',[.7 .9 .7])
end

nDigitalOuts = length(digitalOutsNames);
for d =1:nDigitalOuts
    text(0,d-nDigitalOuts-.6,digitalOutsNames{d});
end

meanbef=num2str(nanmean(fbm.decsBefore));
meanaft=num2str(nanmean(fbm.decsAfter));
meanchange=num2str(nanmean(fbm.decisionsChanges));

text(60,0,meanbef)%,'BackgroundColor',[1 1 .6])
text(double(endTime-120),0,meanaft)%,'BackgroundColor',[1 1 .6])
text(double(endTime-60),0,meanchange,'BackgroundColor',[.7 .9 .7])

%% format axes
axis([0 max(fb.data.Time) -outputlines nflies+1]);
xlabel('Time (s)')
ylabel('Conditions and flies')
set(gca,'YTick',1:nflies)
%title(fnameTitle);
hold off

% I can't figure out what this is for --Andrew
% for ploidx=(spaceForDigitalOuts):2:(2*nflies+spaceForDigitalOuts)
%     ylineA=ploidx;
%     ylineB=0:20:max(fb.data.Time);
%     hold on;
%     plot(ylineB, ylineA, 'k:');
% end

hold off
hold off
hold off
 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% This code was moved over from fbmetrics20060911 - it made more sense to
%% have here, but if I ever want to use it, will have to adapt it properly!
%% (AdamCC 20070115)
% % If there are too many changes metrics to feed into plotOpSum for now,
% % then only use the last, relevant one.
% sizeCha=size(decisionsChanges);
% chas=sizeCha(1,1);
% if chas == 1
%     fbm.decisionsChanges=decisionsChanges;
%     fbm.decisionsChangesGroup=decisionsChangesGroup;
%     fbm.timeChanges=timeChanges;
%     fbm.timeChangesGroup=timeChangesGroup;
% elseif chas > 1
%     fbm.decisionsChanges=decisionsChanges(chas,:);
%     fbm.decisionsChangesGroup=decisionsChangesGroup(chas,:);
%     fbm.timeChanges=timeChanges(chas,:);
%     fbm.timeChangesGroup=timeChangesGroup(chas,:);
% end

% try
%    subplot(3,2,2);
%    circlesize=55;
%    scatter(fbm.timeChanges, fbm.decisionsChanges,circlesize,colorcode2);

%    xlabel ('fbm.timeChanges');
%    ylabel ('fbm.decisionChanges');
    %title(fnameTitle);

%    timChaMean=mean(fbm.timeChanges);
%    timChaErr=((std(fbm.timeChanges))/sqrt(nflies));
%    timChaErrLine=[timChaMean-timChaErr:timChaErr:timChaMean+timChaErr];
%    decChaMean=mean(fbm.decisionsChanges);
%    decChaMean2=repmat(decChaMean, 1, 3);
%    decChaErr=((std(fbm.decisionsChanges))/sqrt(nflies));
%    hold on;
%    errorbar(timChaMean,decChaMean,decChaErr,'r*-');
%    hold on;
%    plot(timChaErrLine, decChaMean2, 'r-');
    %errorbar(X,Y,L,U,symbol) plots X versus Y with error bars specified by L
    %and U. X, Y, L, and U must be the same length. If X, Y, L, and U are matrices, then each
    %column produces a separate line. The error bars are each drawn a distance of U(i) above and L(i)
    %below the points in (X,Y). symbol is a string that controls the line type, plotting symbol, and
    %color of the error bars.


%    xline1=0;
%    xline2=[-120:2:120];
%    yline1=0;
%    yline2=[-120:2:120];
%    hold on;
%    plot(xline1, xline2, 'k:');
%    hold on;
%    plot(yline2, yline1, 'k:');
%    axis([-100 100 -100 100]);
% catch
%     fprintf('\nno Changes chart \n')
% end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Plot second trial vs first trial, did not bother with the ntrials case as
%it is unusual I will ever need it
%try
%nflies=fb.nflies;
%trialLocs=(find(fbm.epochtags==1));
% ntrials=(length(find(fbm.epochtags==1)));
% 
% subplot(3,2,4);
% scatter(fbm.trainedOdorTimePC((trialLocs(1)),:), fbm.trainedOdorTimePC((trialLocs(2)),:),circlesize, colorcode2);
% axis([0 100 0 100]);
% xlabel ('timeratio before');
% ylabel ('timeratio after');
% title('Before/after timePC');
% 
% hold on;
% xline3=[1:50:150];
% yline3=xline3;
% yline4=(xline3)-40;
% yline5=(xline3)+40;
% hold on;
% plot(xline3, yline3, 'k', xline3, yline4, 'k', xline3, yline5, 'k');
% catch
%     nepochs=length(fbm.epochtags);
%     epochz=[1:1:nepochs]';
%     epogrid=repmat(epochz,1,20);
%     subplot(3,2,4);
%     for timidx=1:(nflies * nepochs)
%         scatter(epogrid(timidx),fbm.timeRatioLeftPC(timidx),'.c');
%         %     grid on;
%         axis([0 nepochs+1 0 100]);
%         hold on;
%     end
% 
%     for epoidx2=1:nepochs
%         meanTimeRatioLeftPC=mean(fbm.timeRatioLeftPC(epoidx2,:));
%         hold on;
%         scatter(epogrid(epoidx2), meanTimeRatioLeftPC,'*r');
% 
%         axis([0 nepochs+1 0 100]);
%     end
%     xlabel('epoch');
%     ylabel('timeLeft (%)');
% end
% 
% 
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% try
% nflies=fb.nflies;
% trialLocs=(find(fbm.epochtags==1));
% ntrials=(length(find(fbm.epochtags==1)));
% 
% subplot(3,2,6);
% scatter(fbm.trainedOdorDecsPC((trialLocs(1)),:), fbm.trainedOdorDecsPC((trialLocs(2)),:),circlesize, colorcode2);
% axis([0 100 0 100]);
% xlabel ('decisions before');
% ylabel ('decisions after');
% title('before/after scatterplot');
% % grid on;
% hold on;
% xline3=[1:50:150];
% yline3=xline3;
% yline4=(xline3)-40;
% yline5=(xline3)+40;
% hold on;
% plot(xline3, yline3, 'k', xline3, yline4, 'k', xline3, yline5, 'k');
% 
% 
% catch
%     nepochs=length(fbm.epochtags);
%     epochz=[1:1:nepochs]';
%     epogrid=repmat(epochz,1,20);
%     subplot(3,2,6);
%     for decidx=1:(nflies * nepochs)
%         scatter(epogrid(decidx),fbm.decisionsLeftPC(decidx),'.c');
%         %     grid on;
%         axis([0 nepochs+1 0 100]);
%         hold on;
%     end
% 
%     for epoidx2=1:nepochs
%         meandecisionsLeftPC=mean(fbm.decisionsLeftPC(epoidx2,:));
%         hold on;
%         scatter(epogrid(epoidx2), meandecisionsLeftPC,'*r');
%         axis([0 nepochs+1 0 100]);
%     end
%     xlabel('epoch');
%     ylabel('decisionsLeft (%)');
% end
% 
% 
% 

% 
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% nepochs=length(fbm.epochtags);
% epochz=[1:1:nepochs]';
% epogrid=repmat(epochz,1,20);
% subplot(3,2,5);
% for speidx=1:(nflies * nepochs)
%     scatter(epogrid(speidx),fbm.speedMean(speidx),'.c');
% %     grid on;
%     axis([0 nepochs+1 -0.25 max(max(fbm.speedMean))+0.25]);
%     hold on;
% end
% 
% for epoidx2=1:nepochs
%     meanSpeedMean=mean(fbm.speedMean(epoidx2,:));
%     hold on;
%     scatter(epogrid(epoidx2), meanSpeedMean,'*r');
% %     E = (std(fbm.speedMean(epoidx2)));
% %     errorbar(epogrid(epoidx2),mean(fbm.speedMean(epoidx2)),E)
%     axis([0 nepochs+1 -0.25 max(max(fbm.speedMean))+0.25]);
% end
% xlabel('epoch');
% ylabel('mean walking speed');
% % 
% 


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A new figure to put operant shock data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Put the figure at a particular place and size on the screen
% scrsz = get(0,'ScreenSize');
% figure;%('Position',[scrsz(3)/2.5 scrsz(4)/1.2 scrsz(3)/2.5 scrsz(4)/1.2])
% 
% 
% subplot(3,2,1);
% scatter(sum(fbm.epochShocks,1),fbm.decisionsChanges, circlesize, colorcode2);
% axis([0 50 -100 100]);
% xlabel ('n-shocks');
% ylabel ('decs changes');
% %title(fnameTitle);
% 
% subplot(3,2,2);
% scatter(sum(fbm.epochShocks,1),fbm.timeChanges, circlesize, colorcode2);
% axis([0 50 -100 100]);
% xlabel ('n-shocks');
% ylabel ('time changes');
% title('shock/time');
















