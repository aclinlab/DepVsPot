function fbm=fbmetrics(fb, varargin)

%script to perform analysis on fb files and return a structure called fbm
%which contains epoch and associated odor information, time ratio
%percentage and decisions ratio data.  It plugs these last two into
%(nepochs)x(nflies)matrices
%In any epoch, if the fly doesn't make more than mindecs decisions
%(entries/exits in the decision zone) - currently set to 2 decision - then
%both the decisions and the time score for that epoch will be set to NaN.

%Revision history:
%AdamCC started 20050510
%modified 20060309
%modified 20060911 by AdamCC to accomodate UV laser data (without having to
%modify in Excel.
%Modified by Alistair Muldal on 25/03/11 to exclude flies that don't make a
%criterion number of decisions from both the decision and time ratio scores
%Modified by Andrew Lin Dec 2017 to tidy up the code and allow arbitrary
%digital out channels rather than keeping backward compatibility to the
%pre-2010 AIR/MCH/OCT channels

if nargin==2
    if strcmp(varargin{1},'gen')
        generalization = true;
    else
        error('unknown second argument into fbmetrics');
    end
else
    generalization = false;
end


%% If UV laser was used, move it over to fb.data.SHOCK
uvOn=isfield(fb.data, 'UV');
if uvOn==1
    uvSum=sum(fb.data.UV);
    if uvSum>0
        fb.data.SHOCK=fb.data.UV;
    end
else
end


%% define epochs
% this does not use the exptTag output of findEpochs: why not?
[fbm.epochtags, fbm.odorStates, fbm.startBins, fbm.endBins]=findEpochs(fb);
epochEnds=horzcat(fbm.startBins, fbm.endBins);

%% figure out how many flies and how many epochs in the experiment
nflies=fb.nflies;
nepochs=length(fbm.epochtags);

%% calculate the decisions and decisions ratios for the left side of the chamber for each epoch/fly
fbm.decisionsLeftPC=zeros(nepochs,nflies);
fbm.decisionsTotal=zeros(nepochs,nflies);

for flyidx=1:nflies
    for epoidx=1:nepochs
        [decisionsLeftPC , decisionsTotal, Left2RightFull, Right2LeftFull, LeftReversal, RightReversal] = ...
            countDecisions(fb.data.cX(epochEnds(epoidx,1):epochEnds(epoidx,2),flyidx));
        fbm.decisionsLeftPC(epoidx, flyidx)=decisionsLeftPC;
        fbm.decisionsTotal(epoidx, flyidx)=decisionsTotal;
        fbm.Left2RightFull(epoidx, flyidx) = Left2RightFull;
        fbm.Right2LeftFull(epoidx, flyidx) = Right2LeftFull;
        fbm.LeftReversal(epoidx, flyidx) = LeftReversal;
        fbm.RightReversal(epoidx, flyidx) = RightReversal;
    end
end

% if you start on the LEFT side, % of decisions where you STAY vs
% leave
fbm.decsLeftStayPC = fbm.LeftReversal ./ (fbm.LeftReversal + fbm.Left2RightFull) * 100;
fbm.startLeft = fbm.LeftReversal + fbm.Left2RightFull;
% if you start on RIGHT, % of decisions where you ENTER left vs
% turn around
fbm.decsLeftEnterPC = fbm.Right2LeftFull ./ (fbm.Right2LeftFull + fbm.RightReversal) * 100;
fbm.startRight = fbm.Right2LeftFull + fbm.RightReversal;


%% calculate the timeratio spent on the left side of the chambers

fbm.timeRatioLeftPC=zeros(nepochs,nflies);
for flyidx=1:nflies
    for epoidx=1:nepochs
        if isnan(fbm.decisionsLeftPC(epoidx, flyidx))
            fbm.timeRatioLeftPC(epoidx, flyidx) = NaN;
            fbm.decsLeftStayPC(epoidx, flyidx) = NaN;
            fbm.decsLeftEnterPC(epoidx, flyidx) = NaN;
        else
            fbm.timeRatioLeftPC(epoidx, flyidx) = ...
                timeRatio(fb.data.cX(epochEnds(epoidx,1):epochEnds(epoidx,2),flyidx));
        end
    end
end


%% calculate the mean speed for each epoch/fly
fbm.speedMean=zeros(nepochs,nflies);
framesPerSecond=28.56;

%define half chamber length in mm, but this may not be true if the region of interest (ROI) is
%imprecisely drawn
halfChamberLength=25;

for flyidx=1:nflies
    for epoidx=1:nepochs
        try
            ROIspeed=abs(diff(fb.data.cX(epochEnds(epoidx,1):epochEnds(epoidx,2),flyidx)));
            meanROISpeedPerFrame=mean(ROIspeed);
            meanROISpeedPerSecond=(meanROISpeedPerFrame*framesPerSecond);
            meanmmSpeedPerSecond=meanROISpeedPerSecond*halfChamberLength;
            fbm.speedMean(epoidx, flyidx)=meanmmSpeedPerSecond;
        catch
            fbm.speedMean (epoidx, flyidx)= NaN(1,1);
        end
    end
end

% what is the point of this??
clear flyidx

%% Figure out the trained odor, and the preference PCs for each of the epochs

[fbm.trainedOdorDecsPC, fbm.trainedOdorTimePC, fbm.trainedOdor, fbm.decsTrainedOdorEnterPC, fbm.decsTrainedOdorStayPC]=relateTrainedOdor(fb,fbm, generalization);

%find the trials as defined by the epoch tags (0=wait, 1=trial, 2=classic train 3=operant train)
trialLocs=(find(fbm.epochtags==1));
fbm.trialLocs=trialLocs;
fbm.ntrials=(length(fbm.trialLocs));

%calculate the PC changes
try
    for triidx=1:fbm.ntrials
        fbm.trialDecs(triidx,:)=fbm.trainedOdorDecsPC(trialLocs(triidx),:);
        fbm.trialDecsEnter(triidx,:)=fbm.decsTrainedOdorEnterPC(trialLocs(triidx),:);
        fbm.trialDecsStay(triidx,:)=fbm.decsTrainedOdorStayPC(trialLocs(triidx),:);
    end
    fbm.decsBefore=fbm.trialDecs(1,:);
    fbm.decsAfter=fbm.trialDecs(triidx,:);
    fbm.decsEnterBefore=fbm.trialDecsEnter(1,:);
    fbm.decsEnterAfter=fbm.trialDecsEnter(triidx,:);
    fbm.decsStayBefore=fbm.trialDecsStay(1,:);
    fbm.decsStayAfter=fbm.trialDecsStay(triidx,:);
    fbm.decisionsChanges=fbm.decsAfter-fbm.decsBefore;
    fbm.decsEnterChanges=fbm.decsEnterAfter-fbm.decsEnterBefore;
    fbm.decsStayChanges=fbm.decsStayAfter-fbm.decsStayBefore;

catch
    fprintf('\n No decisions changes. fbmetrics \n')
end

try
    for triidx=1:fbm.ntrials
        fbm.trialTims(triidx,:)=fbm.trainedOdorTimePC(trialLocs(triidx),:);
    end
    fbm.timeBefore=fbm.trialTims(1,:);
    fbm.timeAfter=fbm.trialTims(triidx,:);
    fbm.timeChanges=fbm.timeAfter-fbm.timeBefore;
    
catch
    fprintf('\n No time changes (maybe only one trial?). fbmetrics \n')
end

% 
% % % % Calculate the mean changes for both kinds (decs and time), the Normal SEM, the bootstrap SE and the permutation p-value
% % % % This uses code moved and adapted from odorChanges which used normal SEM -AdamCC 20070115
% % % 
% take mean, SEnorm, SEboot, CIboot and Pvalue of the pairwise changes metrics
fbm.decChaMean=nanmean(fbm.decisionsChanges);
fbm.decChaSEMnorm=nanstd(fbm.decisionsChanges)/sqrt(sum(~isnan(fbm.decisionsChanges)));


% % _______________________________
% % NOTE: Following two lines are sometimes commented out:
% try
%     [decChaMean2, fbm.decMeanSEboot, fbm.decMinusCIboot, fbm.decPlusCIboot]= boot(decChaNew', 0.95);
%     fbm.decsPv = permPpaired(fbm.decsBefore(decOKLocs), fbm.decsAfter(decOKLocs));
% catch
%     fprintf('\n Decisions boot not done. fbmetrics20060911 \n')
% end
% % _______________________________
% 
% fbm.timChaMean=mean(fbm.timeChanges);
% fbm.timChaSEMnorm=std(fbm.timeChanges)/sqrt(length(fbm.timeChanges));
% [timChaMean2, fbm.timMeanSEboot, fbm.timMinusCIboot, fbm.timPlusCIboot]= boot(fbm.timeChanges', 0.95);
% fbm.timePv = permPpaired(fbm.timeBefore, fbm.timeAfter);


%% Count shocks for each epoch for each fly
    
try
    shocksDif=diff(fb.data.EE, 1, 1);
    shocksDif1=vertcat(zeros(1, fb.nflies), shocksDif);
    for eidx=1:nepochs
        for flyidx=1:fb.nflies
            fbm.epochShocks(eidx,flyidx)=sum((shocksDif1(fbm.startBins(eidx):fbm.endBins(eidx), flyidx) > 0));
        end
    end

    for eidx=1:nepochs
        for flyidx=1:fb.nflies
            fbm.epochShockTime(eidx,flyidx)=(sum(fb.data.EE(fbm.startBins(eidx):fbm.endBins(eidx), flyidx))) / framesPerSecond;
        end
    end

catch
    pause(0.05);
    fprintf('\n No shock metrics, no EE data OR not relevant. fbmetrics\n')
end






