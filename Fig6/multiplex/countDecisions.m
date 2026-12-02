function [decisionsLeftPC , decisionsTotal, Left2RightFull, Right2LeftFull, LeftReversal, RightReversal, tr2, decisionTimes, entryTimes]=countDecisions(inputVector,varargin)

% backward compatibility: Adam's original code doesn't return tr2 or
% decisionTimes (this was added by Andrew in Jan 2025) so they need to 
% be at the end as many calling functions won't expect them as outputs.
% new edit 260722
% add another return parameter: entryTimes to get the timepoints of each
% decision (same logic as decisionTimes which is the length of each
% decision)

%Adam CC 20050510
%Finds transitions, counts long-interval transitions and reversal as 
%decisions, but using ternary position data.  Counts decisions and calculates their ratio

% % for testing
% clear all
% close all
% clc
% 
% cd D:\matlabData\mats
% load('20060920_1537_2XOP.mat');
% 
% inputVector=fb.data.cX(:,1);
% gaussfwhm=50;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Modified by Alistair Muldal 25/03/11

%Defaults

% Decision zone:
% 
%                    <-0.4->
%  __________________________________________
% [_________________|_______|________________]
% 
% Filter zone:
% 
%              <----2*halfwidth---->
%  __________________________________________
% [___________|____________________|_________]

%Minimum number of times the fly must enter/exit filter window in order
%to be counted
mindecs=2;
halfwidth=0.3;

%If it fails to do so, decision score gets assigned NaN
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% gettingTimes is a flag for backward compatibility for any functions that
% call this function without providing the timeVector
if ~isempty(varargin)
    timeVector = varargin{1};
    gettingTimes = true;
else
    gettingTimes = false;
end

if size((inputVector), 2)>1
    error('Input data must be a single column vector');
end


x=inputVector;

%set up ternary data, and redfine as three unique values
ternaryPositionData=ternarylocationfunc(x);
ternaryPositionData(ternaryPositionData==1) = 3;
ternaryPositionData(ternaryPositionData==-1) = -2;

ternaryFilterData=ternarylocationfunc_filter(x,halfwidth);
ternaryFilterData(ternaryFilterData==1) = 3;
ternaryFilterData(ternaryFilterData==-1) = -2;

%take transitions and then find center entries and exits only
t2 = diff(ternaryPositionData,1,1);
entryExitPoints = find(t2~=0);
transvec = t2(t2~=0);

t2f = diff(ternaryFilterData,1,1);
transvecf = t2f(t2f~=0);

%create a character array using 'm' as the centerpoint
tr2=char(transvec + double('m'))';

tr2f=char(transvecf + double('m'))';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Count the number of reversal entries and fullway transition entries

%For the decision zone
Left2RightFullPoints=strfind(tr2,'op');
Right2LeftFullPoints=strfind(tr2,'jk');
LeftReversalPoints=strfind(tr2,'ok');
RightReversalPoints=strfind(tr2,'jp');

% pull together all decisions
decisionsPoints = sort([Left2RightFullPoints Right2LeftFullPoints LeftReversalPoints RightReversalPoints]);
if gettingTimes
    entryTimes = timeVector(entryExitPoints(decisionsPoints));
    exitTimes = timeVector(entryExitPoints(decisionsPoints+1));
end

Left2RightFull=length(strfind(tr2,'op'));
Right2LeftFull=length(strfind(tr2,'jk'));
LeftReversal=length(strfind(tr2,'ok'));
RightReversal=length(strfind(tr2,'jp'));

%For the filter zone:
Left2RightFullf=length(strfind(tr2f,'op'));
Right2LeftFullf=length(strfind(tr2f,'jk'));
LeftReversalf=length(strfind(tr2f,'ok'));
RightReversalf=length(strfind(tr2f,'jp'));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Count decisions
LeftDecisions=(Right2LeftFull + LeftReversal);
RightDecisions=(Left2RightFull + RightReversal);
TotalDecisions=(LeftDecisions + RightDecisions);

%For the filter window
LeftDecisionsf=(Right2LeftFullf + LeftReversalf);
RightDecisionsf=(Left2RightFullf + RightReversalf);
TotalDecisionsf=(LeftDecisionsf + RightDecisionsf);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%take the percentage and plug this and the total decisions into the
%fbmetrics structure

%Filtering condition. ie even if the fly entered and exited the decision
%zone enough times, if it didn't also enter and leave the filter zone (ie
%it just stuck around the decision boundary a lot), then throw the data
%away
if TotalDecisionsf<mindecs
    leftDecisionsRatioPC=NaN;
    decisionsTotal=NaN;
    tr2 = '';
    decisionTimes=NaN;
else
    leftDecisionsRatioPC=((LeftDecisions/TotalDecisions)*100);
    if gettingTimes
        if length(entryTimes)~=TotalDecisions
            length(entryExitTimes)
            TotalDecisions
            tr2
            error('length(entryExitTimes)~=2*TotalDecisions')
        end
        decisionTimes = zeros(TotalDecisions,1);
        for i=1:TotalDecisions
            decisionTimes(i) = exitTimes(i) - entryTimes(i);
        end
    else
        decisionTimes = NaN;
    end
end



decisionsTotal=TotalDecisions;
decisionsLeftPC=leftDecisionsRatioPC;
