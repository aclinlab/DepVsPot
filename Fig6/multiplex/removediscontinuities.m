function [cX, badidxs] = removediscontinuities(cX)
 
% This function returns a corrected cX (position vector) and badidxs, the
% list of indices of zeros (which indicate either discontinuities or valid
% zero-crossings).  
%
% Luke Sjulson, 5/2/05


% 
% % for testing
% clear all
% close all
% clc
% cd('/home/miesenlab/labshare1/matlab/work/behavfly');
% load testdata.mat
% cX = fb.data.cX001;
% cX2 = cX;

% start of actual function

% % doing it based on velocity
% adcX = abs(diff(cX));
% badidxs = find(adcX>thresh);
% histvec = 0:.01:ceil(max(adcX*100))./100;
% badhist = histc(adcX, histvec);


% doing it based on zeros
badidxs = find(cX==0);

% iterating over "bad" indices
for idx = 1:length(badidxs);
    if (badidxs(idx))== 1
        cX(badidxs(idx)) = cX(badidxs(idx));
    else
        cX(badidxs(idx)) = cX(badidxs(idx)-1);
    end;
end;

% % for testing
% subplot(2,1,1);plot(cX2);
% subplot(2,1,2);plot(cX)

% % for testing
% histvec = -1:.01:1;
% hv = histc(cX, histvec);
% hv2 = histc(cX2, histvec);
% 
% figure
% subplot(2,1,1);plot(histvec, hv);
% subplot(2,1,2);plot(histvec, hv2);
