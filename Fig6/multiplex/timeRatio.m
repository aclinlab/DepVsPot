function timeRatioLeftPC=timeratio_alistair(inputVector)
%
%function fbmetrics=timeratio(inputVector)
%AdamCC edited 20050510
%Calculates the ratios of time spent in the two odors.  Note "Z" is a
%concatenated matrix of position data (cX001 etc) that has been turned into binary position data.
%Also note that time is represented in "frame time."

% clear all
% close all
% clc
% 
% cd /Users/adamcc/Documents/matlab
% load 20050229_2211_acc_cs_amch_training_laser20pc_before.mat

% % define nflies
 % s=size(fb.data.cX);
 % nflies=s(1,2);

%calculate total above zero and divide by total number of bins

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Modified by Alistair 31/03/11
%Time spent in the decision zone should not count towards the time ratio,
%therefore using ternarylocationfunc instead of binarylocationfunc
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


bvec=ternarylocationfunc(inputVector);	
leftindex=sum(find(bvec==-1));
total=sum(find(abs(bvec)==1));
timeRatioLeftPC=(leftindex/total)*100;