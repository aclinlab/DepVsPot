%% Summary of this script: 
% (--> indicates a call to another custom script or function)
% 1. Read in text log storing digital outs, shocks and fly positions
% 2. Load data into the struct 'fb' (stands for 'fly behavior')
% 3. Process the position data (smooth it, remove tracking artifacts)
%       --> removeTrackingArtifacts
%       --> smoothPaths
%           --> savitzkyGolayFilt and savitzkyGolay
% 4. Calculate behavior metrics (% time spent on, and % decisions toward,
%    the side with the trained odor, etc.) - these are stored in the struct
%    'fbm' ('fly behavior metrics')
%       --> fbmetrics
%           --> findEpochs
%           --> countDecisions and timeRatio, which both call:
%               --> ternarylocationfunc and ternaylocdationfunc_filter
%           --> relateTrainedOdor
% 5. Save the data in .mat files
% 6. Print some summary statistics to the command window (could delete this...)
%       --> odorChanges
% 7. Plot the fly position traces and learning scores
%       --> plotTracesAnnotated
%           --> removediscontinuities (may be redundant?)
%       --> plotOpSum
%% How to access the data (e.g. to paste into Excel)
% if you type fbm at the command line, Matlab will show you what metrics
% have been stored in the struct fbm
% then you can print out individual fields like
% fbm.decisionsChanges' (the ' is to transpose it into a column array)
% to copy to Excel, type:
% copy(fbm.decisionsChanges)
%% Key parameters and where they're located:
% - numColumns, in this file - how many columns in the text file
% - fb.digitalOutsForEpochDef, in this file - defines which digital outs to use to define
%   epochs
% - artifactThreshold, this file - the threshold jump from one frame to the next, for determining if
%   it was a tracking artifact rather than a bona fide movement
% - spanPC, in smoothPaths - the smoothing window for the Savitzky-Golay
%   smoothing filter
% - delta, in findEpochs - a fudge factor to ignore changes in digital outs
%   that occur within delta frames of another change - because sometimes
%   digital outs aren't perfectly synchronised
% - cp, in ternarylocationfunc - the half-width of the decision zone
% - framesPerSec and halfChamberLength, in fbmetrics - needed to determine
%   the walking speed of the flies in mm/s
% - mindecs, in countDecisions - the minimum # of times a fly must enter
%   and exit the decision zone for that fly to be included in the data

% Revision history
% Last modified Dec 2017 by Andrew Lin

%% 1. Read the column headers and data from the file.

clear all;
%close all;
tic

%open file
[fname, pathname] = uigetfile('*.txt', 'Please choose a TXT LOG file');
% pathname
% fname
fid = fopen(strcat(pathname,fname),'r');

H=waitbar(0.2,'Reading log data');

% skip through the header until you get to the BEGINDATA marker
stillLookingForDataStart = 1;
while stillLookingForDataStart
    nextLine = fgetl(fid);
    if strcmp(nextLine,'BEGINDATA');
        stillLookingForDataStart = 0;
    end
end

%Read the first line of the file containing the header information
headerline = fgetl(fid);

%generate a string of the format of the file for the textscan command. 
numColumns = 51; % number of columns in the text file
f=[];
for i=1:numColumns
    f=strcat(f,'%f32');
end
    
%The file pointer is now at the beginning of the second line. Use TEXTSCAN to read the columns of data.
data = textscan(fid,f,'Delimiter','\t');
%close file
fclose(fid);


%% 2. Convert the column headers into individual elements stored in a cell array.

waitbar(0.3,H,'Generating fb. structure');

headers = textscan(headerline,'%s'); %,'Delimiter','\t');
% headers{1} % this is for debugging
 
fb.nflies=20;

% order on text file is Time, then numValveChannels valve channels, then 20
% shock channels then 20 chamber positions
numValveChannels = 10;

for i=1:(numValveChannels+1)
    fldname=headers{1}{i};
    fb.data.(fldname)=data{i};
end

% this is if there is only one shock column
% fb.data.EE = data{numValveChannels+2};
% fb.data.EE = repmat(fb.data.EE,1,fb.nflies);
% fb.data.cX = cell2mat(data((numValveChannels+3):(numValveChannels+2+fb.nflies)));

% this is if there are separate shock columns for each chamber
fb.data.EE = cell2mat(data((numValveChannels+2):(numValveChannels+1+fb.nflies)));
fb.data.cX = cell2mat(data((numValveChannels+2+fb.nflies):(numValveChannels+1+2*fb.nflies)));

%% 3. Process the position data (remove tracking artifacts, smooth it)

% artifactThreshold is the threshold jump from one frame to the next, for determining if
% it was a tracking artifact rather than a bona fide movement
artifactThreshold = 0.2;
fb.data.cX = removeTrackingArtifacts(fb.data.cX, artifactThreshold);
fb.data.cX = smoothPaths(fb.data.cX);

%% 4. Calculate behaviour metrics
waitbar(0.45,H,'Calculating behaviour metrics')

% First, categorize the digital outs according to left and right and match
% up the odor channels

fb.digitalOutsForEpochDef = {
    'Od3L','Od3R';
    'Od4L','Od4R';
    'OilL','OilR'};
% fb.digitalOutsForEpochDef must be an n x 2 cell matrix
% where the first and second column are the left and right side
% respectively
% and the rows are the different odors (must be in the same order on left
% and right side)
% Because the way we tell if it's a test or trial, or operant vs classical,
% is by seeing if the left odor is the same as the right odor
% for example:
% LEFTodor1 RIGHTodor1 
% LEFTodor2 RIGHTodor2 
if (size(fb.digitalOutsForEpochDef,2)~=2)
    error('fb.digitalOutsForEpochDef must be an n x 2 matrix');
end
fb.digitalOuts = zeros(length(fb.data.Time), size(fb.digitalOutsForEpochDef,1), 2);
for i=1:length(fb.digitalOutsForEpochDef)
    for j=1:2
        fb.digitalOuts(:,i,j) = fb.data.(fb.digitalOutsForEpochDef{i,j});
    end
end

fbm=fbmetrics(fb, 'gen');

%% Save the analysed data in .mat files
%Parse the file name and write the fb and fbm structs into a .mat file with the same
%file name

waitbar(0.5,H,'Saving .mat output files')

% get rid of the '.txt' suffix
filePrefix = fname(1:(end-4));

% save fb and fbm in filePrefix.mat
save_name=strcat(pathname,filePrefix,'.mat');
save(save_name,'fb','fbm');

% Save just the decision changes and time changes in filePrefix-flies.mat
save_name=strcat(pathname,filePrefix,'-flies.mat');
decs_times=[fbm.decisionsChanges(~isnan(fbm.decisionsChanges))',fbm.timeChanges(~isnan(fbm.decisionsChanges))'];
save(save_name,'decs_times');

%% summarize averages
waitbar(0.6,H,'Calculating averages')

%odorChanges

%% draw summary plots
waitbar(0.7,H,'Generating summary plots')

plotTracesAnnotated;
% plotOpSum;

% makeplots

close(H)
