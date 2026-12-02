function [trainedOdorDecsPC, trainedOdorTimePC, trainedOdor, trainedOdorDecsEnterPC, trainedOdorDecsStayPC]=relateTrainedOdor(fb,fbm,varargin)

%adamcc 20050512
% find out which odor is trained and calculate changes in preference
% between trials in olfactory behavior dat.

%modified 20060912 to figure out trained odor in an operant experiment 
%hopefully flexible enough to incorporate both kinds of training

if nargin==3
    if ~islogical(varargin{1})
        error('optional argument into relateTrainedOdor must be boolean')
    else
        generalization = varargin{1};
    end
else
    generalization = false;
end



% % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % % Below code for testing only
% 
% clear all
% close all
% clc
% cd D:\matlabData\mats
% % load('D:\matlabData\mats\20060908_2333_logfile.mat')
% % load('D:\matlabData\mats\20060906_1842_logfile.mat')
% load('D:\matlabData\mats\20060713_1642_logfile.mat')
% 
% % % load('20050915_2059_logfile.mat');
% 
% % % If UV laser was used, move it over to fb.data.SHOCK
% % uvOn=isfield(fb.data, 'UV');
% % if uvOn==1
% %     fb.data.SHOCK=fb.data.UV;
% % end
% 
% %define epochs
% [fbm.epochtags, fbm.odorStates, fbm.startBins, fbm.endBins]=findEpochs20060912(fb);
% epochEnds=horzcat(fbm.startBins, fbm.endBins);
% 
% %figure out how many flies and how many epochs in the experiment
% nflies=fb.nflies;
% nepochs=length(fbm.epochtags);
% 
% %calculate the decisions and decisions ratios for the left side of the chamber for each epoch/fly
% gaussfwhm=50;
% fbm.decisionsLeftPC=zeros(nepochs,nflies);
% fbm.decisionsTotal=zeros(nepochs,nflies);
% for flyidx=1:nflies
%     for epoidx=1:nepochs
%         [decisionsLeftPC , decisionsTotal]=decisions3(fb.data.cX(epochEnds(epoidx,1):epochEnds(epoidx,2),flyidx), gaussfwhm);
%         fbm.decisionsLeftPC(epoidx, flyidx)=decisionsLeftPC;
%         fbm.decisionsTotal(epoidx, flyidx)=decisionsTotal;
%     end
% end
% 
% %calculate the timeratio spent on the left side of the chambers
% fbm.timeRatioLeftPC=zeros(nepochs,nflies);
% for flyidx=1:nflies
%     for epoidx=1:nepochs
%         timeRatioLeftPC=timeratio(fb.data.cX(epochEnds(epoidx,1):epochEnds(epoidx,2),flyidx));
%         fbm.timeRatioLeftPC(epoidx, flyidx)=timeRatioLeftPC;
%     end
% end
% 
% %calculate the mean speed for each epoch/fly
% fbm.speedMean=zeros(nepochs,nflies);
% framesPerSecond=30;
% %define half chamber length in mm, but this may not be true if the region of interest (ROI) is
% %imprecisely drawn
% halfChamberLength=25;
% for flyidx=1:nflies
%     for epoidx=1:nepochs
%         try
%             smoothedPosition=spm_conv((fb.data.cX(epochEnds(epoidx,1):epochEnds(epoidx,2),flyidx)), gaussfwhm);
%             ROIspeed=abs(diff(smoothedPosition));
%             meanROISpeedPerFrame=mean(ROIspeed);
%             meanROISpeedPerSecond=(meanROISpeedPerFrame*framesPerSecond);
%             meanmmSpeedPerSecond=meanROISpeedPerSecond*halfChamberLength;
%             fbm.speedMean(epoidx, flyidx)=meanmmSpeedPerSecond;
%         catch
%             fbm.speedMean (epoidx, flyidx)= NaN(1,1);
%         end
%     end
% end
% 
% clear flyidx
% % Above code for testing only
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if isfield(fb.data, 'EE');
    % loop through the flies until you find one that gets shocked
    % (previous version only checked the first fly!)
    foundShocks = 0;
    for flyidx=1:fb.nflies
        shockVector = fb.data.EE(:,flyidx);
        if sum(shockVector)>0
            foundShocks = 1;
            break;
        end
    end
    if (foundShocks==0)
        error('Did not find any shocks logged\n');
    end
else
    fprintf ('\n Neither kind of shocks logged \n')
end


%define the odor state during training
shockLocs=find(shockVector==1);

% what is the position of the fly when the first shock comes?
positionSnap=fb.data.cX(shockLocs(1), 1);

%get the trained odor for when the fly is getting shocked. This is designed
%for operant, but conveniently should also work in the classical,
%mirror-image chamber scenario too.
% if the fly is on the left side, the trained odor is the channel
% config on the left side - otherwise it's on the right side
if positionSnap <= 0
    trainedOdor=fb.digitalOuts(shockLocs(1),:,1);
elseif positionSnap > 0
    trainedOdor=fb.digitalOuts(shockLocs(1),:,2);
end

useOdorAlone = false;
if generalization
    % check if in any of the test epochs, neither side matches the trained
    % odor
    testepochs = find(fbm.epochtags==1);
    matches = false(length(testepochs),1);
    for i=1:length(testepochs)
        % if either side matches, then set match to true
        for s=1:size(fbm.odorStates,3) % left vs right
            if isequal(fbm.odorStates(testepochs(i),:,s), trainedOdor)
                matches(i) = true;
            end
        end
    end
    % if it doesn't match in ALL test epochs
    if sum(matches) < length(matches)
        % if it matches in one but not both test epochs, throw an error
        if sum(matches)
            error('CS+ is used in one test epoch but not the other')
        end
        % now we know the CS+ isn't present in ANY epoch
        % find the odor channel that is no odor
        oilChannels = contains(fb.digitalOutsForEpochDef,'Oil');
        hasOil = false(length(testepochs),1);
        for i=1:length(testepochs)
            % if any side matches, set hasOil(i) to true
            hasOil(i) = sum(dot(squeeze(fbm.odorStates(testepochs(i),:,:)),oilChannels)) > 0;
        end
        if sum(hasOil) < length(hasOil)
            error('at least one of the test trials has odor on both sides, if you want to generalize A to A'' vs B, you need to write new code for that')
        end
        useOdorAlone = true;
    end
end

if useOdorAlone
    

end

%what are the odor states on the left side of the chamber
leftOdorStates=fbm.odorStates(:,:,1);

%define some concise versions of the time and decisions percent data and a
%new matrix for inter-trial changes to be recorded
decL=fbm.decisionsLeftPC;
timL=fbm.timeRatioLeftPC;

nepochs=length(fbm.epochtags);
% %loop over various flies and epochs and calculate the percentage preference
% %for the trained odor
% NOTE if the chamber has the same odor on both side, this is not going to
% take this into account!!!!
trainedOdorDecsPC = zeros(nepochs, fb.nflies);
trainedOdorTimePC = zeros(nepochs, fb.nflies);
trainedOdorDecsEnterPC = zeros(nepochs, fb.nflies);
trainedOdorDecsStayPC = zeros(nepochs, fb.nflies);

if useOdorAlone
    % the odor is on the left iff the oil is on the right - the only way to
    % get useOdorAlone==true is if it's oil on one side, odor on the other
    % side
    oilOnRight = find(oilChannels(:,2)==1);
    trainedOdorOnLeft = fbm.odorStates(:,oilOnRight,2);
else
    trainedOdorOnLeft = false(nepochs,1);
    for eidx=1:nepochs
        trainedOdorOnLeft(eidx) = isequal(trainedOdor, leftOdorStates(eidx,:));
    end
end

for flyidx=1:fb.nflies
    for eidx=1:nepochs
        if trainedOdorOnLeft(eidx) %trainedOdor == leftOdorStates(eidx,:) 
            trainedOdorDecsEnterPC(eidx,flyidx)=fbm.decsLeftEnterPC(eidx,flyidx);
            trainedOdorDecsStayPC(eidx,flyidx)=fbm.decsLeftStayPC(eidx,flyidx);
            trainedOdorDecsPC(eidx,flyidx)=decL(eidx,flyidx);
            trainedOdorTimePC(eidx,flyidx)=timL(eidx,flyidx);
        else
            trainedOdorDecsEnterPC(eidx,flyidx)=100-fbm.decsLeftStayPC(eidx,flyidx);
            trainedOdorDecsStayPC(eidx,flyidx)=100-fbm.decsLeftEnterPC(eidx,flyidx);
            trainedOdorDecsPC(eidx,flyidx)=100-(decL(eidx,flyidx));
            trainedOdorTimePC(eidx,flyidx)=100-(timL(eidx,flyidx));
        end

    end
end

