function [epochtag,odorStates, startBins, endBins, exptTag]=findEpochs(fb)
%Define epochs in a behavioral dataset that fall between
%odor changes and logging breaks.
%In this version epochs are defined as the spaces between odor condition changes and
%between logging breaks, but may make others.
%Also makes a string matrix of the odor states and tags each epoch based on
%whether it is a trial, training or wait

% Revision history:
%AdamCC 20050510
%20060912 Adam Claridge-Chang modified to accomodate the new EE shock digital output data and disrimate
%between operant and classical epochs within this new scheme.  Outputs a
%little tag for the whole experiment (exptTag, 2=classical, 3= operant)
% Revised by Andrew Lin Dec 2017 to use fb.digitalOutsForEpochDef instead
% of original hard-coded LEFTMCH, LEFTOCT etc
%

%% use discontinuities in digital control channels to mark the epochs

delta=30; % this is to correct for labview time problems when dealing with differnt ports. 30 indicates 1 sec and should be safe.
          %IF A USER WILL MAKE CHANGES FASTER THAN 1 SECOND THIS WILL NOT
          %WORK
          %ALSO IF YOU CHANGE THE FRAME RATE THEN THEN DELTA SHOULD BE
          %UPDATED

%This is to ignore the right port which is slower then the left port. 
%WARNING this will backfire if you ever use a script that doesn't change
%the left port... for example you want to train odor vs air.
%this is left over from the pre-2011 system and probably isn't necessary,
%leaving this commented out in case this solves a future problem.
%Let's not do this for now... probably would be better to
%set a minimum window where you'd count the two switches as happening
%simultaneously
%%%%%%%%%%%%%%%%%%%%%to do: find the minimum window
% digitalOutsCat2=digitalOutsCat(:,:,1); 

%find when a condition changes from one row (ie timepoint) to the next...
digitalOutsDif = diff(fb.digitalOuts);

%takes the absolute value of all changes in the digital controls...
digitalOutsDifAbs=abs(digitalOutsDif);

%sums them across the 2nd and 3rd dimensions...
digitalOutsDifAbsSum=sum(sum(digitalOutsDifAbs,3), 2);

%and finds the transitions
digitalOutsTransitionsMinusOne=find(digitalOutsDifAbsSum>0);
digitalOutsTransitions=digitalOutsTransitionsMinusOne + 1;

%finds large (ie intentional) discontinuities in the log data by searching
%the fb.data.Time variable
%this is irrelevant for now as logging doesnt work this way
breaktime=60;
loggingDiff=diff(fb.data.Time);
loggingBreaksMinusOne=find(loggingDiff>breaktime);
loggingBreaks=loggingBreaksMinusOne + 1;

%if there are logging break(s), include them in the totalEdges matrix
if isempty(loggingBreaks)
    edges=vertcat(digitalOutsTransitions, loggingBreaks);
    internalEdges=sort(edges);
else
    internalEdges=digitalOutsTransitions;
end

% Define startbins and endbins
startBins= (vertcat(0, (internalEdges(1:end-1)))) + 1;
endBins= (internalEdges);
% throw away epochs that are less than minEpochLength long
minEpochLength = 1;
binLengths = endBins - startBins;
startBins(binLengths<minEpochLength) = [];
endBins(binLengths<minEpochLength) = [];

% endBins= (vertcat((internalEdges),length(digitalOutsCat)));

%% Tag each epoch with what sort of epoch it is: nothing, test, or train (and what type of training)
% Find each epoch's odorstates
% You find the states delta frames into the epoch - because if you take the
% first frame in the epoch, there might have been a slight error in
% labview's recording

odorStates = fb.digitalOuts(startBins+delta,:,:);
% % this is to turn a matrix of 0s and 1s into a vector of strings
% % char(48) gives '0' and char(49) gives '1' because of the ASCII code
% I commented it out because there's no need not to use numbers
% odorStates = char(odorStatesNum+48);
nepochs=size((startBins),1);

epochtagr = zeros(nepochs,1);
shockStates = zeros(nepochs,1);
if isfield(fb.data, 'EE');
    %sum the operant shock data along the rows
    EErowSum=sum(fb.data.EE,2);
    %then sum within each epoch
    EEepochSum = zeros(nepochs,1);
    for sIdx=1:nepochs
        EEepochSum(sIdx)=sum(EErowSum(startBins(sIdx):endBins(sIdx)));
    end
    
    %tag each epoch with a numeric name
    %0=wait,
    %1=trial,
    %2=classical train,
    %3=operant train
    
    for eidx=1:nepochs   
        % tag 0 'wait' if none of the odors are open
        thisOdorState = odorStates(eidx,:,:);
        if sum(thisOdorState(:))==0
            epochtagr(eidx) = 0;
        % if there are no shocks...
        elseif EEepochSum(eidx)==0 
            % tag 1 'trial' if the two sides aren't the same
            if ~isequal(thisOdorState(:,:,1),thisOdorState(:,:,2))
                epochtagr(eidx) = 1;
            % tag 2 'classical train' if the two sides
            % are the same (this is presentation of CS-)
            else
                epochtagr(eidx) = 2;
            end
        % if there are shocks...
        elseif EEepochSum(eidx)>0
            shockStates(eidx) = 1;
            % tag 2 'classical train' if the two sides are the same
            if isequal(thisOdorState(:,1),thisOdorState(:,2))
                epochtagr(eidx) = 2;
                exptTag = 2;
            % tag 3 'operant train' if the two sides are different
            else
                epochtagr(eidx) = 3;
                exptTag = 3;
            end
        else
            fprintf ('\n Could not define the epochs - see relevant findEpochs code \n')
        end
    end
    
else
    fprintf ('\n Could not find the shocks (fb.EE), defined everything as either wait=0 or train=2, except for 2nd and last epoch, which are trials=1 \n')
    for eidx=1:nepochs
        thisOdorState = odorStates(eidx,:,:);
        if sum(thisOdorState(:)==0)
            epochtagr(eidx)=0;
        else
            epochtagr(eidx)=2;
        end
    end
    epochtagr(2)=1;
    epochtagr(nepochs)=1;
end


%Put into column vector
epochtag=epochtagr(:);


